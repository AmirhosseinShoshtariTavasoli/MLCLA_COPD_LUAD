"""Independent-cohort mRNA edge replication, with discovery-only family selection."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('MKL_NUM_THREADS','2')
os.environ.setdefault('OMP_NUM_THREADS','2')
import argparse, csv, io, json, re, sys, zipfile
from collections import defaultdict, Counter
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath
import numpy as np
from scipy.stats import rankdata
import MLCLA_P2_Step05A as A
import MLCLA_P2_Step05B as B
ROOT=Path(__file__).resolve().parents[1]
PIN_B='975da7b6f71c1d850dc8a5a254a680e22e45d50a6870dcaa1ef8adcfc9b7f726'
B_SCRIPT='df1f619fe5ac09d565b9c066bf9faed0aa47cedb124edd5a06a7c08e3312e634'
COHORTS={'COPD':('GSE76925','GSE57148'),'LUAD':('GSE32863',)}
N_PERM=19999; N_PILOT=499; PILOT_GATE=.02; MIN_RHO=.30; MIN_STABILITY=12; HIGH_STABILITY=16; ALPHA=.05; SEED=20261218
D=A.require
def verify_b(run):
    bundle=ROOT/'Data'/'Step05B_local_review.zip'
    D(A.sha(bundle)==PIN_B and A.sha(run/'Step05B_review_bundle.zip')==PIN_B,'Step05B archive differs from reviewed bytes')
    D(A.sha(Path(B.__file__))==B_SCRIPT,'Step05B script bytes changed')
    with zipfile.ZipFile(bundle) as z:
        manifest=json.loads(z.read('output_sha256.json'))
        D(len(manifest)==4,'Invalid Step05B manifest')
        for n,h in manifest.items():D(Path(n).name==n and A.digest(z.read(n))==h and A.sha(run/n)==h,'Step05B report digest mismatch: '+n)
        cfg=json.loads(z.read('config.json'));summary=json.loads(z.read('summary.json'))
        D(cfg['script_sha256']==B_SCRIPT and cfg['step05a_review_sha256']==B.PIN and cfg['step04f_review_sha256']==A.PIN,'Step05B provenance mismatch')
        D(cfg['subsamples']==20 and cfg['null_draws']==19 and cfg['equal_n_luad_draws']==5 and cfg['rules']==json.loads(json.dumps(A.RULES)),'Unexpected Step05B configuration')
        D(summary['status']=='ASSOCIATION_STABILITY_NULL_PILOT_COMPLETE_REVIEW_REQUIRED' and summary['draws']==83,'Incomplete Step05B result')
        rows=list(csv.DictReader(io.StringIO(z.read('stability_null_summary.csv').decode('utf-8-sig'))))
        draws=list(csv.DictReader(io.StringIO(z.read('draw_summary.csv').decode('utf-8-sig'))))
    grouped=defaultdict(dict)
    for r in rows:
        D(r['rule'] not in grouped[r['graph']],'Duplicate graph-rule row')
        grouped[r['graph']][r['rule']]=r
    D(len(rows)==24 and len(grouped)==8 and all(set(v)==set(B.RULE_ORDER) for v in grouped.values()),'Step05B report inventory mismatch')
    inventory=Counter((r['disease'],r['mode'],r['draw']) for r in draws)
    expected={(d,m,str(i)) for d in COHORTS for m,n in [('subsample',20),('null',19),('equal_n',5 if d=='LUAD' else 0)] for i in range(n)}
    D(len(draws)==996 and set(inventory)==expected and all(v==12 for v in inventory.values()),'Step05B draw inventory incomplete')
    loc=run/'LOCAL_ONLY';local=A.jread(loc/'local_artifact_sha256.json')
    actual={p.relative_to(loc).as_posix() for p in loc.rglob('*') if p.is_file() and p.relative_to(loc).as_posix()!='local_artifact_sha256.json'}
    D(set(local)==actual,'Step05B local file inventory mismatch')
    for n,h in local.items():
        p=PurePosixPath(n)
        D(not p.is_absolute() and '..' not in p.parts and '\\' not in n and A.sha(loc/n)==h,'Step05B local artifact hash mismatch: '+n)
    for r in rows:D(local.get(r['stability_file'])==r['stability_sha256'],'Stability file not anchored to reviewed report')
    return loc,grouped,len(local)
def load_external(path,r,scope):
    with np.load(path,allow_pickle=False) as dat:
        ids=dat['ids'].astype(str);samples=dat['sample_aliases'];groups=dat['groups'];x=dat['expression'];prime=dat['primary_samples'];elig=dat['primary_eligible']
        D(ids.ndim==1 and samples.ndim==1 and groups.shape==samples.shape and x.shape==(len(ids),len(samples)) and prime.shape==samples.shape and elig.shape==ids.shape,'Invalid external matrix shapes: '+scope)
        D(prime.dtype==bool and elig.dtype==bool and np.array_equal(prime,groups==r['primary_group']),'External group masks differ')
        D(len(set(ids))==len(ids) and len(set(samples))==len(samples),'Duplicate canonical ID or subject alias')
        D((len(ids),len(samples),int(prime.sum()),int(elig.sum()))==tuple(int(r[k]) for k in ('canonical_rows','samples_total','primary_samples','primary_eligible')),'External matrix differs from reviewed counts')
        D(all(re.fullmatch(r'HGNC:\d+',s) for s in ids),'Invalid external HGNC IDs')
        eligible=ids[elig];order=np.argsort(eligible,kind='stable')
        x=x[elig][:,prime][order].astype(np.float64);eligible=eligible[order]
        D(np.isfinite(x).all(),'Nonfinite external eligible expression')
        return ids,eligible,x
def stability_counts(path,base,rows,expected_hash):
    with np.load(path,allow_pickle=False) as z:
        D(str(z['candidate_sha256'].item())==expected_hash and int(z['n_subsamples'].item())==20,'Stability NPZ parent or draws differ')
        D(all(np.array_equal(z[k],base[k]) for k in ('src_idx','dst_idx','rho',*B.RULE_ORDER)),'Stability arrays not aligned to parent candidate')
        for rule in B.RULE_ORDER:
            c=z['count_'+rule]
            D(c.shape==base[rule].shape and c.dtype.kind in 'iu' and np.all((c>=0)&(c<=20)) and np.all(c[~base[rule]]==0),'Invalid reselection counts')
            r=rows[rule]
            D(int(base[rule].sum())==int(r['observed_edges']) and int((c>=MIN_STABILITY).sum())==int(r['stable_ge_06']) and int((c>=HIGH_STABILITY).sum())==int(r['stable_ge_08']),'Stability counts differ from summary')
        return z['count_primary']
def assemble_family(disease,gene,loc_a,rep_a,loc_b,rep_b):
    blocks=[]
    for sign,sgn in [('positive',1),('negative',-1)]:
        name=disease+'_mRNA_'+sign;r=rep_a[name]['primary']
        c=B.load_graph(loc_a/r['candidate_file'],rep_a[name],gene,gene,True,'mRNA',sign)
        counts=stability_counts(loc_b/rep_b[name]['primary']['stability_file'],c,rep_b[name],r['candidate_sha256'])
        mask=c['primary']&(counts>=MIN_STABILITY);ix=np.flatnonzero(mask)
        blocks.append(dict(gene_a=gene[c['src_idx'][ix]],gene_b=gene[c['dst_idx'][ix]],discovery_rho=c['rho'][ix],stability_count=counts[ix],
            sign=np.full(len(ix),sgn,np.int8),source_index=ix,source_graph=np.full(len(ix),name),parent_sha256=np.full(len(ix),r['candidate_sha256'])))
    fam={k:np.concatenate([v[k] for v in blocks]) for k in blocks[0]}
    D(len(fam['sign'])>0 and len(set(zip(fam['gene_a'],fam['gene_b'])))==len(fam['sign']),'Family empty or duplicate unordered pairs')
    return fam
def index(ids,queries):
    pos=np.searchsorted(ids,queries)
    valid=np.flatnonzero(pos<len(ids));result=np.full(len(queries),-1,np.int32)
    found=valid[ids[pos[valid]]==queries[valid]]
    result[found]=pos[found]
    return result
def ranks_patterns(x):
    ranks=rankdata(x,axis=1,method='average').astype(np.float64)
    ranks-=ranks.mean(axis=1,keepdims=True)
    pat,inv=np.unique(np.sort(ranks,axis=1),axis=0,return_inverse=True)
    inv=inv.reshape(-1)
    norms=np.linalg.norm(pat,axis=1)
    D(np.all(norms>0),'Constant rank vector in eligible external universe')
    return ranks/norms[inv,None],pat/norms[:,None],inv
def paired_rho(z,a,b,block=4096):
    out=np.empty(len(a),float)
    for i in range(0,len(a),block):
        j=min(i+block,len(a));out[i:j]=np.einsum('ij,ij->i',z[a[i:j]],z[b[i:j]])
    return np.clip(np.round(out,12),-1,1)
def tail_counts(null,score,sign):
    pos=np.sort(null)
    out=np.empty(len(score),np.int64)
    p=sign==1;n=~p
    # Positive tail: >= observed rho; negative tail: <= observed rho.
    out[p]=len(pos)-np.searchsorted(pos,score[p],side='left')
    out[n]=np.searchsorted(pos,-score[n],side='right')
    return out
def permutations(n,scope):
    key={'GSE76925':1,'GSE57148':2,'GSE32863':3}[scope]
    rng=np.random.default_rng(np.random.SeedSequence([SEED,key]))
    p=rng.permuted(np.broadcast_to(np.arange(n,dtype=np.int16),(N_PERM,n)),axis=1)
    return p
def null_values(a,b,perms,block=4096):
    out=np.empty(len(perms),float)
    for i in range(0,len(perms),block):
        j=min(i+block,len(perms))
        out[i:j]=np.einsum('ij,j->i',b[perms[i:j]],a)
    return np.clip(np.round(out,12),-1,1)
def test_external(fam,all_ids,ids,x,scope,verbose=True):
    n=len(fam['sign']);sign=fam['sign'];a=index(ids,fam['gene_a']);b=index(ids,fam['gene_b'])
    measured=np.isin(fam['gene_a'],all_ids)&np.isin(fam['gene_b'],all_ids)
    covered=(a>=0)&(b>=0)
    D(np.all(~covered|measured),'Eligible IDs not present in external universe')
    z,patterns,inv=ranks_patterns(x)
    rho=np.full(n,np.nan);rho[covered]=paired_rho(z,a[covered],b[covered])
    score=rho*sign;effect=covered&(score>=MIN_RHO)
    # P=1 for all unmeasured, ineligible, direction/effect failures or screened-out pairs.
    # This never reduces a hypothetical fixed-B Monte Carlo p-value.
    p=np.ones(n,float);pilot_p=np.full(n,np.nan);full=np.zeros(n,bool);exceed=np.full(n,-1,np.int32)
    selected=np.flatnonzero(effect)
    u=inv[a[selected]];v=inv[b[selected]]
    pat_count=len(patterns)
    key=np.minimum(u,v).astype(np.int64)*pat_count+np.maximum(u,v)
    order=np.argsort(key,kind='stable');key=key[order];selected=selected[order]
    cuts=np.r_[0,np.flatnonzero(np.diff(key))+1,len(key)] if len(key) else np.array([0])
    perms=permutations(x.shape[1],scope)
    if verbose:print(scope,'family',n,'covered',int(covered.sum()),'direction+effect',len(selected),'rank-pattern pairs',len(cuts)-1,flush=True)
    group_full=0
    for group in range(len(cuts)-1):
        left,right=cuts[group:group+2];ix=selected[left:right]
        u,v=divmod(int(key[left]),pat_count);first=null_values(patterns[u],patterns[v],perms[:N_PILOT])
        count=tail_counts(first,score[ix],sign[ix]);pp=(count+1)/(N_PILOT+1)
        pilot_p[ix]=pp;keep=ix[pp<=PILOT_GATE]
        if len(keep):
            group_full+=1
            rest=null_values(patterns[u],patterns[v],perms[N_PILOT:])
            counts=tail_counts(first,score[keep],sign[keep])+tail_counts(rest,score[keep],sign[keep])
            exceed[keep]=counts;p[keep]=(counts+1)/(N_PERM+1);full[keep]=True
        if verbose and ((group+1)%500==0 or group+1==len(cuts)-1):
            print(scope,group+1,'/',len(cuts)-1,'pattern pairs | full',group_full,flush=True)
    D(np.isfinite(p).all() and np.all((0<p)&(p<=1)) and np.all(p[~full]==1),'Invalid permutation p-values')
    return dict(measured=measured,covered=covered,rho=rho,effect=effect,pilot_p=pilot_p,full=full,p=p,exceed=exceed)
def fdr(p):
    p=np.asarray(p,float);m=len(p)
    D(m>0 and np.all(np.isfinite(p)) and np.all((p>=0)&(p<=1)),'Invalid p family')
    idx=np.argsort(p,kind='stable');rr=np.arange(1,m+1,dtype=float)
    x=p[idx]*m/rr
    bh=np.empty(m,float);bh[idx]=np.minimum(1,np.minimum.accumulate(x[::-1])[::-1])
    by=np.minimum(1,bh*np.sum(1/rr))
    return bh,by
def combine(fam,res):
    # Intersection-union (COPD) rejects only when each cohort supports the edge;
    # p=max is valid for a union null provided its marginal p-values are valid.
    p=np.max(np.stack([v['p'] for v in res.values()]),axis=0)
    covered=np.logical_and.reduce([v['covered'] for v in res.values()])
    effect=np.logical_and.reduce([v['effect'] for v in res.values()])
    full=np.logical_and.reduce([v['full'] for v in res.values()])
    bh,by=fdr(p);bh_hit=effect&full&(bh<=ALPHA);by_hit=effect&full&(by<=ALPHA)
    return dict(joint_covered=covered,joint_effect=effect,joint_full=full,joint_p=p,q_bh=bh,q_by=by,bh_hit=bh_hit,by_hit=by_hit)
def median_or_none(v):
    v=np.asarray(v);v=v[np.isfinite(v)];return float(np.median(v)) if len(v) else None
def summarize(disease,fam,res,overall,path):
    rows=[]
    for sign,sgn in [('positive',1),('negative',-1),('both',0)]:
        for st,cutoff in [('discovery_stable_60',MIN_STABILITY),('nested_stable_80',HIGH_STABILITY)]:
            mask=(fam['stability_count']>=cutoff)&((fam['sign']==sgn) if sgn else np.ones(len(fam['sign']),bool))
            for cohort,v in res.items():
                rows.append(dict(disease=disease,scope=cohort,sign=sign,stability_subset=st,family_size=len(fam['sign']),subset_edges=int(mask.sum()),
                    both_measured=int((mask&v['measured']).sum()),both_eligible=int((mask&v['covered']).sum()),
                    same_sign=int((mask&v['covered']&(v['rho']*fam['sign']>0)).sum()),effect_ge_03=int((mask&v['effect']).sum()),
                    full_permutation_test=int((mask&v['full']).sum()),median_signed_rho=median_or_none(v['rho'][mask]*fam['sign'][mask]),
                    nominal_p_le_005=int((mask&(v['p']<=.05)).sum()),BH_supported=None,BY_supported=None,
                    evidence_file=path.name,evidence_sha256=A.sha(path)))
            signed=np.stack([v['rho']*fam['sign'] for v in res.values()])
            rows.append(dict(disease=disease,scope='joint_required_cohorts',sign=sign,stability_subset=st,family_size=len(fam['sign']),subset_edges=int(mask.sum()),
                both_measured=int((mask&np.logical_and.reduce([v['measured'] for v in res.values()])).sum()),both_eligible=int((mask&overall['joint_covered']).sum()),
                same_sign=int((mask&overall['joint_covered']&np.all(signed>0,axis=0)).sum()),effect_ge_03=int((mask&overall['joint_effect']).sum()),
                full_permutation_test=int((mask&overall['joint_full']).sum()),median_signed_rho=median_or_none(np.min(signed[:,mask],axis=0)),
                nominal_p_le_005=int((mask&(overall['joint_p']<=.05)).sum()),BH_supported=int((mask&overall['bh_hit']).sum()),BY_supported=int((mask&overall['by_hit']).sum()),
                evidence_file=path.name,evidence_sha256=A.sha(path)))
    return rows
def run(args):
    a=Path(args.step05a).resolve();b=Path(args.step05b).resolve();f=Path(args.step04f).resolve()
    loc_a,rep_a,n_a=B.verify_a(a);loc_b,rep_b,n_b=verify_b(b);loc_f,rep_f,_,_,n_f=A.verify_review(f)
    print('Step05C: verified',n_a,'Step05A,',n_b,'Step05B and',n_f,'Step04F local artifacts',flush=True)
    out=ROOT/'Results'/'Step05C'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False)
    loc=out/'LOCAL_ONLY';loc.mkdir();summ=[]
    for disease,cohorts in COHORTS.items():
        gene,_,_=A.load_scope(loc_f,disease+'_mRNA',rep_f[disease+'_mRNA'])
        fam=assemble_family(disease,gene,loc_a,rep_a,loc_b,rep_b)
        print(disease,'fixed discovery family',len(fam['sign']),'positive',int((fam['sign']==1).sum()),'negative',int((fam['sign']==-1).sum()),flush=True)
        res={}
        for cohort in cohorts:
            all_ids,ids,x=load_external(loc_f/(cohort+'_processed.npz'),rep_f[cohort],cohort)
            res[cohort]=test_external(fam,all_ids,ids,x,cohort)
            print(cohort,'eligible',int(res[cohort]['covered'].sum()),'direction/effect',int(res[cohort]['effect'].sum()),'full permutation',int(res[cohort]['full'].sum()),flush=True)
        overall=combine(fam,res)
        path=loc/(disease+'_external_edge_evidence.npz')
        payload={**fam,**overall}
        for cohort,v in res.items():
            for field,values in v.items():payload[cohort+'__'+field]=values
        np.savez_compressed(path,**payload)
        with np.load(path,allow_pickle=False) as z:D(all(np.array_equal(z[k],v,equal_nan=True) if v.dtype.kind=='f' else np.array_equal(z[k],v) for k,v in payload.items()),'Evidence NPZ roundtrip mismatch')
        rr=summarize(disease,fam,res,overall,path);summ.extend(rr)
        for r in rr:
            if r['scope']=='joint_required_cohorts' and r['stability_subset']=='discovery_stable_60' and r['sign']!='both':
                print(disease,r['sign'],'covered',r['both_eligible'],'effect',r['effect_ge_03'],'BH',r['BH_supported'],'BY',r['BY_supported'],flush=True)
    A.csvout(out/'external_replication_summary.csv',summ)
    A.jwrite(out/'config.json',dict(script_sha256=A.sha(__file__),step05a_review_sha256=B.PIN,step05b_review_sha256=PIN_B,step04f_review_sha256=A.PIN,
        python=sys.version,numpy=np.__version__,scipy=A.scipy.__version__,seed=SEED,cohorts=COHORTS,minimum_stability_count=MIN_STABILITY,n_subsamples=20,
        nested_high_stability_count=HIGH_STABILITY,minimum_directional_rho=MIN_RHO,permutations=N_PERM,pilot_permutations=N_PILOT,pilot_gate=PILOT_GATE,alpha=ALPHA,
        family='both signs of primary-rule mRNA discovery edges with stability >= 12 of 20; separate families by disease; all missing/screened p=1; COPD joint max p; LUAD single cohort',
        null='conditional random subject pairing given both marginal rank vectors; shared draws within cohort; tie-pattern exact grouping; BY primary, BH exploratory',
        screen='observed signed rho >= .30 then pilot p <= .02; all omitted full p values replaced by 1; full p based on prefix and remainder of fixed draw sequence'))
    A.jwrite(out/'summary.json',dict(status='EXTERNAL_MRNA_EDGE_REPLICATION_COMPLETE_REVIEW_REQUIRED',cohorts=3,families=2,mirna_external_validation=False,community_detection=False,
        final_network_selected=False,phase1_modified=False,limitations=['Independent-cohort mRNA evidence only, not direct regulation or causal inference.',
        'Permutation tests assume exchangeable subjects under within-cohort independence; unmodeled clinical and technical covariates, repeated subjects or sample overlap could affect inference.',
        'Cases/tumors only, and conservative p=1 for inaccessible or screened edges; nonvalidation is not evidence of absence.',
        'Monte Carlo p-value resolution and FDR procedure may limit power; BH is exploratory under dependencies; BY is primary conditional on valid p-values.',
        'No independent paired miRNA-mRNA cohort is available; miRNA layers are not externally replicated.']))
    A.jwrite(loc/'source_provenance.json',{'step05a_run':str(a),'step05b_run':str(b),'step04f_run':str(f)})
    A.jwrite(loc/'local_artifact_sha256.json',{p.name:A.sha(p) for p in sorted(loc.iterdir()) if p.is_file()})
    pub=sorted(p for p in out.iterdir() if p.is_file())
    A.jwrite(out/'output_sha256.json',{p.name:A.sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step05C_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    print('Status: EXTERNAL_MRNA_EDGE_REPLICATION_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step05C_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    p=argparse.ArgumentParser();p.add_argument('--step05a',required=True);p.add_argument('--step05b',required=True);p.add_argument('--step04f',required=True)
    run(p.parse_args())
if __name__=='__main__':main()
