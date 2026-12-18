"""Phase II / Step05A: freeze and construct signed association candidate graphs."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, csv, hashlib, io, json, re, sys, zipfile
import numpy as np
import scipy
from scipy.stats import rankdata

ROOT=Path(__file__).resolve().parents[1]
PIN='924bc0b2d348d55b8d52a2609ee8be3926f85b344a9307f0cda69fed85ac76cc'
DISC=['COPD_mRNA','COPD_miRNA','LUAD_mRNA','LUAD_miRNA']
RULES={
    'mRNA':{'lenient':(0.30,40,40),'primary':(0.40,20,20),'strict':(0.50,10,10)},
    'crossmodal':{'lenient':(0.30,100,10),'primary':(0.40,50,5),'strict':(0.50,25,3)}
}
def require(cond,msg):
    if not cond: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def digest(b):return hashlib.sha256(b).hexdigest()
def jread(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def jwrite(p,x):Path(p).write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+'\n',encoding='utf-8')
def read_csv(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def csvout(p,rows,fields=None):
    if fields is None: fields=list(rows[0])
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def verify_review(run):
    bundle=ROOT/'Data'/'Step04F_local_review.zip'
    require(sha(bundle)==PIN,'Bundled Step04F review hash mismatch')
    require(sha(run/'Step04F_review_bundle.zip')==PIN,'Step04F run is not the exact reviewed run')
    with zipfile.ZipFile(bundle) as z:
        manifest=json.loads(z.read('output_sha256.json'))
        require(len(manifest)==6,'Step04F review manifest incomplete')
        for n,h in manifest.items():
            require(Path(n).name==n and digest(z.read(n))==h and sha(run/n)==h,'Step04F review file mismatch: '+n)
        require(json.loads(z.read('summary.json'))['status']=='EXPRESSION_PREPARATION_COMPLETE_REVIEW_REQUIRED','Step04F status invalid')
        rows=list(csv.DictReader(io.StringIO(z.read('expression_preprocessing_summary.csv').decode('utf-8-sig'))))
        reports={r['dataset']:r for r in rows}
        overlap=list(csv.DictReader(io.StringIO(z.read('expression_eligible_overlaps.csv').decode('utf-8-sig'))))
        ml=json.loads(z.read('miRNA_locus_link_eligibility.json'))
    require(len(reports)==7 and set(DISC).issubset(reports),'Missing dataset report')
    loc=run/'LOCAL_ONLY';local=jread(loc/'local_artifact_sha256.json')
    require(set(local)=={p.name for p in loc.iterdir() if p.is_file() and p.name!='local_artifact_sha256.json'},'Local file manifest inventory mismatch')
    for n,h in local.items():
        require(Path(n).name==n and sha(loc/n)==h,'Local source hash mismatch: '+n)
    for scope,r in reports.items():
        require(local.get(scope+'_processed.npz')==r['matrix_sha256'],'Matrix not anchored to reviewed digest: '+scope)
    require('expression_eligible_mature_precursor_links.csv' in local,'Locus link inventory missing')
    return loc,reports,overlap,ml,len(local)
def load_scope(loc,scope,r):
    with np.load(loc/(scope+'_processed.npz'),allow_pickle=False) as dat:
        ids=dat['ids'];samples=dat['sample_aliases'];groups=dat['groups'];x=dat['expression'];prime=dat['primary_samples'];eligible=dat['primary_eligible']
        require(x.shape==(len(ids),len(samples)) and prime.shape==(len(samples),) and eligible.shape==(len(ids),) and groups.shape==samples.shape,'Shape mismatch: '+scope)
        require(prime.dtype==bool and eligible.dtype==bool,'Invalid masks: '+scope)
        require(len(set(ids))==len(ids) and len(set(samples))==len(samples),'Duplicate identifiers: '+scope)
        require(np.array_equal(prime,groups==r['primary_group']),'Primary group mismatch: '+scope)
        require((len(ids),len(samples),int(prime.sum()),int(eligible.sum()))==tuple(int(r[k]) for k in ('canonical_rows','samples_total','primary_samples','primary_eligible')),'Reviewed counts mismatch: '+scope)
        ids=ids[eligible].astype(str)
        pattern=r'HGNC:\d+' if scope.endswith('_mRNA') else (r'MIMAT\d+' if scope.startswith('COPD') else r'MI\d+')
        require(all(re.fullmatch(pattern,s) for s in ids),'Canonical identifier namespace mismatch: '+scope)
        order=np.argsort(ids,kind='stable')
        return ids[order],x[eligible][:,prime][order].astype(np.float64),samples[prime].astype(str)
def aligned(a,b):
    require(np.array_equal(a,b),'Primary subject aliases differ between paired modalities; stopping')
def unit_ranks(x):
    require(x.ndim==2 and len(x)>0 and x.shape[1]>=3 and np.isfinite(x).all(),'Invalid expression matrix')
    z=rankdata(x,axis=1,method='average').astype(np.float64)
    z-=z.mean(axis=1,keepdims=True)
    norms=np.linalg.norm(z,axis=1)
    require(np.all(norms>0),'Constant rank vector in expression-eligible set')
    return z/norms[:,None]
def extract_top(score,k,threshold,offset=0):
    """Stable top-k; ties resolve by the sorted target identifier index."""
    n,m=score.shape;k=min(k,m)
    if k==0:return tuple(np.empty(0,dtype=t) for t in (np.int32,np.int32,np.int32,np.float64))
    ix=np.argpartition(score,m-k,axis=1)[:,m-k:]
    cutoff=np.maximum(threshold,np.take_along_axis(score,ix,axis=1).min(axis=1))
    aa=[];bb=[];rr=[];vv=[]
    for i,c in enumerate(cutoff):
        ix=np.flatnonzero(score[i]>=c)
        if not len(ix):continue
        ix=ix[np.lexsort((ix,-score[i,ix]))][:k]
        aa.append(np.full(len(ix),offset+i,dtype=np.int32));bb.append(ix.astype(np.int32))
        rr.append(np.arange(1,len(ix)+1,dtype=np.int32));vv.append(score[i,ix])
    return tuple(np.concatenate(v) if v else np.empty(0,dtype=t) for v,t in zip((aa,bb,rr,vv),(np.int32,np.int32,np.int32,np.float64)))
def block_tops(a,b,k,threshold,symmetric=False,block=128,label=''):
    """Both signs ranked independently; pairwise Spearman = dot of unit rank vectors."""
    require(a.shape[1]==b.shape[1],'Sample dimensions disagree')
    acc={s:[[],[],[],[]] for s in ('positive','negative')}
    for start in range(0,len(a),block):
        rho=np.clip(np.round(a[start:start+block]@b.T,12),-1,1)
        for s in acc:
            score=rho.copy() if s=='positive' else -rho
            if symmetric:
                j=np.arange(len(score));score[j,start+j]=-np.inf
            arr=extract_top(score,k,threshold,start)
            for dst,src in zip(acc[s],arr):dst.append(src)
        if label and ((start//block+1)%32==0 or start+block>=len(a)):
            print(label,min(start+block,len(a)),'/',len(a),'rows ranked',flush=True)
    return {s:tuple(np.concatenate(x) for x in v) for s,v in acc.items()}
def mutual(forward,backward,n_target,sign,rules,symmetric=False):
    a,b,ra,score=forward;c,d,rb,back_score=backward
    fk=a.astype(np.int64)*n_target+b;bk=d.astype(np.int64)*n_target+c
    order=np.argsort(bk);keys=bk[order]
    require(len(np.unique(fk))==len(fk) and len(np.unique(bk))==len(bk),'Duplicate directional edge')
    pos=np.searchsorted(keys,fk)
    keep=pos<len(keys);ix=np.flatnonzero(keep)
    ix=ix[keys[pos[ix]]==fk[ix]]
    if symmetric:ix=ix[a[ix]<b[ix]]
    j=order[pos[ix]]
    require(np.allclose(score[ix],back_score[j],atol=1e-11,rtol=0),'Reciprocal correlation mismatch')
    a=a[ix];b=b[ix];ra=ra[ix];rb=rb[j];score=score[ix]
    order=np.lexsort((b,a));a=a[order];b=b[order];ra=ra[order];rb=rb[order];score=score[order]
    out={'src_idx':a,'dst_idx':b,'rank_source':ra,'rank_target':rb,'rho':score*(1 if sign=='positive' else -1)}
    for setting,(r,ks,kt) in rules.items():out[setting]=(score>=r)&(ra<=ks)&(rb<=kt)
    require(out['lenient'].all() and np.all(~out['strict']|out['primary']) and np.all(~out['primary']|out['lenient']),'Candidate rule nesting failure')
    return out
def graph_summary(name,kind,sign,role,n_samples,src,dst,cand,path):
    rows=[]
    for rule in ('lenient','primary','strict'):
        sel=cand[rule];a=cand['src_idx'][sel];b=cand['dst_idx'][sel];v=np.abs(cand['rho'][sel])
        rows.append(dict(graph=name,kind=kind,sign=sign,role=role,rule=rule,samples=n_samples,
            eligible_source=len(src),eligible_target=len(dst),edges=len(a),incident_source=len(np.unique(a)),incident_target=len(np.unique(b)),
            incident_total=len(np.union1d(a,b)) if kind=='mRNA' else len(np.unique(a))+len(np.unique(b)),
            min_abs_rho=float(v.min()) if len(v) else '',median_abs_rho=float(np.median(v)) if len(v) else '',
            max_abs_rho=float(v.max()) if len(v) else '',candidate_file=path.name,candidate_sha256=sha(path)))
    return rows
def construct(data,loc,block=128,verbose=True):
    rows=[]
    for disease in ('COPD','LUAD'):
        gene,gx,gs=data[disease+'_mRNA'];mir,mx,ms=data[disease+'_miRNA'];aligned(gs,ms)
        g=unit_ranks(gx);m=unit_ranks(mx)
        for kind,src,dst,a,b in [('mRNA',gene,gene,g,g),('crossmodal',mir,gene,m,g)]:
            rules=RULES[kind];threshold,ks,kt=rules['lenient'];symmetric=kind=='mRNA'
            prefix=disease+'_'+kind
            f=block_tops(a,b,ks,threshold,symmetric,block,prefix+' forward' if verbose else '')
            reverse=f if symmetric else block_tops(b,a,kt,threshold,False,block,prefix+' reverse' if verbose else '')
            for sign in ('positive','negative'):
                cand=mutual(f[sign],reverse[sign],len(dst),sign,rules,symmetric)
                name=prefix+'_'+sign;path=loc/(name+'_candidates.npz')
                np.savez_compressed(path,source_ids=src,target_ids=dst,**cand)
                with np.load(path,allow_pickle=False) as z:
                    require(np.array_equal(z['source_ids'],src) and np.array_equal(z['target_ids'],dst) and all(np.array_equal(z[k],v) for k,v in cand.items()),'Output roundtrip mismatch')
                role='primary_candidate' if (kind=='mRNA' and sign=='positive') or (kind=='crossmodal' and sign=='negative') else 'separate_sign_sensitivity'
                rows.extend(graph_summary(name,kind,sign,role,len(gs),src,dst,cand,path))
                print(name,'lenient',int(cand['lenient'].sum()),'primary-rule',int(cand['primary'].sum()),'strict',int(cand['strict'].sum()),'|',role,flush=True)
    return rows
def correspondence(data,prior,loc,overlap,ml):
    og=set(data['COPD_mRNA'][0])&set(data['LUAD_mRNA'][0])
    rec=next(r for r in overlap if r['dataset_a']=='COPD_mRNA' and r['dataset_b']=='LUAD_mRNA')
    require(len(og)==int(rec['shared_primary_eligible']),'Reviewed shared gene count mismatch')
    csvout(loc/'eligible_gene_identity_candidates.csv',[dict(hgnc_id=x) for x in sorted(og)],['hgnc_id'])
    links=read_csv(prior/'expression_eligible_mature_precursor_links.csv')
    cm=set(data['COPD_miRNA'][0]);lm=set(data['LUAD_miRNA'][0]);keys={(r['copd_mature_accession'],r['luad_precursor_accession']) for r in links}
    require(len(keys)==len(links)==ml['expression_eligible_links'] and all(a in cm and b in lm for a,b in keys),'Locus link count/eligibility mismatch')
    require(len({a for a,b in keys})==ml['expression_eligible_distinct_mature'] and len({b for a,b in keys})==ml['expression_eligible_distinct_precursor_loci'],'Locus endpoint counts mismatch')
    require(all(r['correspondence']=='stable_unique_parent_locus_not_expression_identity' for r in links),'Invalid correspondence type')
    csvout(loc/'eligible_miRNA_locus_candidates.csv',[dict(copd_mature_accession=a,luad_precursor_accession=b,relation='stable_unique_parent_locus_not_expression_identity') for a,b in sorted(keys)],['copd_mature_accession','luad_precursor_accession','relation'])
    return {'eligible_exact_HGNC_cross_disease_pairs':len(og),'eligible_mature_precursor_locus_pairs':len(keys),'coupling_applied':False}
def run(args):
    prior,reports,overlap,ml,n=verify_review(Path(args.step04f).resolve())
    print('Step05A: verified',n,'local artifacts and 7 independently pinned matrix hashes',flush=True)
    data={s:load_scope(prior,s,reports[s]) for s in DISC}
    for disease in ('COPD','LUAD'):aligned(data[disease+'_mRNA'][2],data[disease+'_miRNA'][2])
    out=ROOT/'Results'/'Step05A'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False)
    loc=out/'LOCAL_ONLY';loc.mkdir()
    co=correspondence(data,prior,loc,overlap,ml)
    rows=construct(data,loc,block=args.block)
    csvout(out/'candidate_graph_summary.csv',rows)
    jwrite(out/'correspondence_summary.json',co)
    jwrite(out/'config.json',{'script_sha256':sha(__file__),'step04f_review_sha256':PIN,'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'rules':RULES,'block_rows':args.block,'rho_round_decimals':12,'ties':'lexicographic canonical IDs','correlation':'Spearman average ranks, no pooling','rank_source_crossmodal':'miRNA','rank_target_crossmodal':'mRNA'})
    jwrite(out/'summary.json',{'status':'SIGNED_ASSOCIATION_CANDIDATES_COMPLETE_REVIEW_REQUIRED','candidate_graphs':8,'rule_sets':3,'community_detection':False,'p_values_computed':False,'external_cohort_graphs_built':False,'phase1_modified':False,'coupling_applied':False,'note':'Candidate edges, not statistically significant interactions. Primary graphs positive gene-gene and negative miRNA-gene; opposite signs are separate sensitivity graphs. No target-validation claim. Subject-resampling and null calibration required, especially COPD n=17.'})
    jwrite(loc/'source_provenance.json',{'step04f_run':str(Path(args.step04f).resolve()),'step04f_review_sha256':PIN})
    jwrite(loc/'local_artifact_sha256.json',{p.name:sha(p) for p in loc.iterdir() if p.is_file()})
    pub=sorted(p for p in out.iterdir() if p.is_file());jwrite(out/'output_sha256.json',{p.name:sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step05A_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    print('Status: SIGNED_ASSOCIATION_CANDIDATES_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step05A_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--step04f',required=True);parser.add_argument('--block',type=int,default=128)
    args=parser.parse_args();require(1<=args.block<=512,'Block size must be 1..512');run(args)
if __name__=='__main__':main()
