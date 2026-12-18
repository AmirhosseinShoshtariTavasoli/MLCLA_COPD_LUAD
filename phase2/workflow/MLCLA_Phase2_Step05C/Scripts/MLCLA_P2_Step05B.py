"""Reselect signed networks under subject subsampling and structured nulls."""
import os
# Favor small BLAS thread pools for many small inner dimensions.
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('MKL_NUM_THREADS','2')
os.environ.setdefault('OMP_NUM_THREADS','2')
import argparse, csv, io, json, math, sys, zipfile
from pathlib import Path
from datetime import datetime, timezone
from collections import defaultdict
import numpy as np
from scipy.stats import rankdata
import MLCLA_P2_Step05A as A

ROOT=Path(__file__).resolve().parents[1]
PIN='4140a6192713880b342c1ff6d2939919531b7bf54073611f1a35ba8b9a74dc6e'
PIN_SCRIPT='6ca3aeafcaa3607e337153a5468abc1145b803b9abccea249194db07d300c10c'
N_SUB=20; N_NULL=19; N_EQUAL=5; SUB_FRAC=.8; RNG_SEED=20261217
RULE_ORDER=('lenient','primary','strict')
SIGNS=('positive','negative')
D=A.require
def verify_a(run):
    bundle=ROOT/'Data'/'Step05A_local_review.zip'
    D(A.sha(bundle)==PIN and A.sha(run/'Step05A_review_bundle.zip')==PIN,'Step05A archive does not match reviewed bytes')
    D(A.sha(Path(A.__file__))==PIN_SCRIPT,'Original Step05A implementation changed')
    with zipfile.ZipFile(bundle) as z:
        manifest=json.loads(z.read('output_sha256.json'))
        D(len(manifest)==4,'Invalid Step05A manifest')
        for n,h in manifest.items():
            D(Path(n).name==n and A.digest(z.read(n))==h and A.sha(run/n)==h,'Step05A report digest mismatch: '+n)
        cfg=json.loads(z.read('config.json'))
        D(cfg['script_sha256']==PIN_SCRIPT and cfg['step04f_review_sha256']==A.PIN,'Unexpected Step05A configuration')
        D(cfg['rules']==json.loads(json.dumps(A.RULES)),'Frozen ranking rules changed')
        D(json.loads(z.read('summary.json'))['status']=='SIGNED_ASSOCIATION_CANDIDATES_COMPLETE_REVIEW_REQUIRED','Step05A not complete')
        rows=list(csv.DictReader(io.StringIO(z.read('candidate_graph_summary.csv').decode('utf-8-sig'))))
    loc=run/'LOCAL_ONLY';local=A.jread(loc/'local_artifact_sha256.json')
    D(set(local)=={p.name for p in loc.iterdir() if p.is_file() and p.name!='local_artifact_sha256.json'},'Step05A local manifest inventory differs')
    for n,h in local.items():
        D(Path(n).name==n and A.sha(loc/n)==h,'Step05A local file digest mismatch: '+n)
    grouped=defaultdict(dict)
    for r in rows:
        D(r['rule'] not in grouped[r['graph']],'Duplicate graph-rule report')
        grouped[r['graph']][r['rule']]=r
        D(local.get(r['candidate_file'])==r['candidate_sha256'],'Candidate graph file not anchored to report: '+r['graph'])
    D(len(grouped)==8 and len(rows)==24 and all(set(v)==set(RULE_ORDER) for v in grouped.values()),'Graph report incomplete')
    return loc,grouped,len(local)
def keys(c,n):
    return c['src_idx'].astype(np.int64)*n+c['dst_idx']
def load_graph(path,rows,src,dst,symmetric,kind,sign):
    with np.load(path,allow_pickle=False) as z:
        D(np.array_equal(z['source_ids'],src) and np.array_equal(z['target_ids'],dst),'Candidate universe IDs differ: '+path.name)
        c={k:z[k] for k in ('src_idx','dst_idx','rho','rank_source','rank_target',*RULE_ORDER)}
    n=len(c['rho'])
    D(all(v.shape==(n,) for v in c.values()),'Invalid candidate vector shapes')
    x,y=c['src_idx'],c['dst_idx'];r=c['rho']
    D(x.dtype.kind in 'iu' and y.dtype.kind in 'iu' and np.all((0<=x)&(x<len(src))) and np.all((0<=y)&(y<len(dst))),'Invalid endpoint indices')
    D(not symmetric or np.all(x<y),'Self loops or noncanonical undirected endpoint order')
    k=keys(c,len(dst));D(np.all(k[1:]>k[:-1]),'Duplicate or unsorted edges')
    D(np.all(np.isfinite(r)) and np.all(np.abs(r)<=1) and np.all(r>0 if sign=='positive' else r<0),'Wrong sign or invalid correlation')
    D(np.all(c['rank_source']>=1) and np.all(c['rank_target']>=1),'Invalid rank')
    for rule in RULE_ORDER:
        thresh,ks,kt=A.RULES[kind][rule]
        expected=(np.abs(r)>=thresh)&(c['rank_source']<=ks)&(c['rank_target']<=kt)
        D(c[rule].dtype==bool and np.array_equal(c[rule],expected),'Candidate rule mismatch: '+path.name)
        D(int(c[rule].sum())==int(rows[rule]['edges']),'Candidate count differs from reviewed report')
    D(c['lenient'].all(),'Unexpected edge outside lenient universe')
    return c
def safe_ranks(x):
    """Subset-constant rows stay in universe but have zero correlation and cannot pass any threshold."""
    D(x.ndim==2 and x.shape[1]>=3 and np.isfinite(x).all(),'Invalid expression subset')
    z=rankdata(x,axis=1,method='average').astype(np.float64)
    z-=z.mean(axis=1,keepdims=True)
    norm=np.linalg.norm(z,axis=1)
    valid=norm>0
    z[valid]/=norm[valid,None];z[~valid]=0.
    return z,int((~valid).sum())
def reselect(g,m,block):
    results={}
    for kind,a,b in [('mRNA',g,g),('crossmodal',m,g)]:
        rule=A.RULES[kind]
        r,ks,kt=rule['lenient'];sym=kind=='mRNA'
        f=A.block_tops(a,b,ks,r,sym,block)
        rev=f if sym else A.block_tops(b,a,kt,r,False,block)
        for sign in SIGNS:
            results[kind+'_'+sign]=A.mutual(f[sign],rev[sign],len(b),sign,rule,sym)
    return results
def reselect_null(g,m,rng,block):
    """mRNA independence null; crossmodal block-preserving subject-alignment null."""
    # The shuffled rank values are exactly the ranks of independently shuffled expression rows.
    p=rng.permuted(np.broadcast_to(np.arange(g.shape[1]),g.shape),axis=1)
    gp=np.take_along_axis(g,p,axis=1)
    # Independent random draw, permuting all miRNAs as a block.
    mp=m[:,rng.permutation(m.shape[1])]
    results={}
    for kind,a,b in [('mRNA',gp,gp),('crossmodal',mp,g)]:
        r,ks,kt=A.RULES[kind]['lenient'];sym=kind=='mRNA'
        f=A.block_tops(a,b,ks,r,sym,block)
        rev=f if sym else A.block_tops(b,a,kt,r,False,block)
        for sign in SIGNS:
            results[kind+'_'+sign]=A.mutual(f[sign],rev[sign],len(b),sign,A.RULES[kind],sym)
    return results
def compare(base,other,n_target,rule):
    bk=keys(base,n_target);ok=keys(other,n_target)[other[rule]]
    D(np.all(ok[1:]>ok[:-1]),'Reconstructed edges unsorted')
    k=np.flatnonzero(base[rule]);p=np.searchsorted(ok,bk[k]);valid=np.flatnonzero(p<len(ok))
    matched=k[valid[ok[p[valid]]==bk[k[valid]]]]
    mask=np.zeros(len(bk),bool);mask[matched]=True
    return mask
def stats(c,rule,sym):
    mask=c[rule];v=np.abs(c['rho'][mask]);a=c['src_idx'][mask];b=c['dst_idx'][mask]
    return dict(edges=len(v),weight_sum=float(v.sum()),median_abs_rho=float(np.median(v)) if len(v) else None,
                incident_nodes=len(np.union1d(a,b)) if sym else len(np.unique(a))+len(np.unique(b)))
def rng_for(disease,mode,index):
    return np.random.default_rng(np.random.SeedSequence([RNG_SEED,{'COPD':1,'LUAD':2}[disease],{'subsample':1,'null':2,'equal_n':3}[mode],index]))
def make_draw(disease,mode,index,gx,mx,g_full,m_full,base,block):
    rng=rng_for(disease,mode,index)
    if mode=='null':
        graphs=reselect_null(g_full,m_full,rng,block);n=gx.shape[1];gc=mc=0
    else:
        n=math.ceil(SUB_FRAC*gx.shape[1]) if mode=='subsample' else 17
        cols=np.sort(rng.choice(gx.shape[1],size=n,replace=False))
        g,gc=safe_ranks(gx[:,cols]);m,mc=safe_ranks(mx[:,cols])
        graphs=reselect(g,m,block)
    rows=[];packed={}
    for suffix,c in sorted(graphs.items()):
        sym=suffix.startswith('mRNA_')
        for rule in RULE_ORDER:
            row=dict(disease=disease,mode=mode,draw=index,graph=disease+'_'+suffix,rule=rule,samples=n,
                     constant_mRNA=gc,constant_miRNA=mc,**stats(c,rule,sym))
            if mode=='subsample':
                mask=compare(base[suffix],c,len(gx),rule)
                inter=int(mask.sum());old=int(base[suffix][rule].sum());union=old+row['edges']-inter
                row.update(observed_edges_reselected=inter,observed_edge_recovery=inter/old if old else None,edge_jaccard=inter/union if union else None)
                packed[suffix+'__'+rule]=np.packbits(mask)
            else:row.update(observed_edges_reselected=None,observed_edge_recovery=None,edge_jaccard=None)
            rows.append(row)
    return rows,packed
def checkpoint(path,identity,rows,packed):
    temp=path.with_suffix('.tmp')
    with temp.open('wb') as f:np.savez_compressed(f,record=np.array(json.dumps({'identity':identity,'rows':rows},allow_nan=False)),**packed)
    os.replace(temp,path)
def read_checkpoint(path,identity,base):
    with np.load(path,allow_pickle=False) as z:
        meta=json.loads(str(z['record'].item()))
        D(meta['identity']==identity,'Checkpoint identity mismatch: '+path.name)
        rows=meta['rows']
        expected={(identity['disease']+'_'+s,r) for s in base for r in RULE_ORDER}
        D(len(rows)==len(expected) and {(r['graph'],r['rule']) for r in rows}==expected,'Invalid checkpoint summary rows')
        pack={}
        for row in rows:
            D(row['disease']==identity['disease'] and row['mode']==identity['mode'] and row['draw']==identity['draw'],'Checkpoint row identity mismatch')
        if identity['mode']=='subsample':
            for suffix,c in base.items():
                for rule in RULE_ORDER:
                    k=suffix+'__'+rule;p=z[k]
                    D(p.dtype==np.uint8 and p.size==math.ceil(len(c['rho'])/8),'Checkpoint recovery mask mismatch')
                    mask=np.unpackbits(p,count=len(c['rho'])).astype(bool)
                    D(not np.any(mask&~c[rule]),'Checkpoint contains recovery outside observed rule')
                    row=next(r for r in rows if r['graph']==identity['disease']+'_'+suffix and r['rule']==rule)
                    D(int(mask.sum())==row['observed_edges_reselected'],'Checkpoint recovery count mismatch')
                    pack[k]=mask
        return rows,pack
def qsummary(values):
    w=np.array([v for v in values if v is not None],float)
    if not len(w):return (None,None,None)
    return tuple(float(x) for x in np.quantile(w,[.1,.5,.9]))
def finish_graph(disease,suffix,c,counts,rows,loc,reference_hash):
    name=disease+'_'+suffix;sym=suffix.startswith('mRNA_')
    path=loc/(name+'_stability.npz')
    np.savez_compressed(path,candidate_sha256=np.array(reference_hash),src_idx=c['src_idx'],dst_idx=c['dst_idx'],rho=c['rho'],
        **{r:c[r] for r in RULE_ORDER},**{'count_'+r:counts[r] for r in RULE_ORDER},n_subsamples=np.array(N_SUB))
    metrics=[]
    for rule in RULE_ORDER:
        observed=stats(c,rule,sym);freq=counts[rule][c[rule]]/N_SUB
        sub=[r for r in rows if r['graph']==name and r['rule']==rule and r['mode']=='subsample']
        null=[r for r in rows if r['graph']==name and r['rule']==rule and r['mode']=='null']
        equal=[r for r in rows if r['graph']==name and r['rule']==rule and r['mode']=='equal_n']
        D(len(sub)==N_SUB and len(null)==N_NULL and len(equal)==(N_EQUAL if disease=='LUAD' else 0),'Draw inventory incomplete')
        _,rec,_=qsummary([r['observed_edge_recovery'] for r in sub]);_,jac,_=qsummary([r['edge_jaccard'] for r in sub])
        n10,n50,n90=qsummary([r['weight_sum'] for r in null]);_,nm,_=qsummary([r['edges'] for r in null]);_,nr,_=qsummary([r['median_abs_rho'] for r in null])
        exceed=sum(r['weight_sum']>=observed['weight_sum']-1e-10 for r in null)
        _,eqe,_=qsummary([r['edges'] for r in equal]);_,eqr,_=qsummary([r['median_abs_rho'] for r in equal])
        metrics.append(dict(graph=name,rule=rule,observed_edges=observed['edges'],observed_median_abs_rho=observed['median_abs_rho'],
            median_reselection_frequency=float(np.median(freq)) if len(freq) else None,stable_ge_06=int((freq>=.6).sum()),stable_ge_08=int((freq>=.8).sum()),
            median_observed_edge_recovery=rec,median_jaccard=jac,observed_weight_sum=observed['weight_sum'],null_weight_sum_p10=n10,null_weight_sum_median=n50,null_weight_sum_p90=n90,
            null_median_edges=nm,null_median_abs_rho=nr,null_exceedances=exceed,null_draws=N_NULL,pilot_graph_p=(exceed+1)/(N_NULL+1),
            equal_n_median_edges=eqe,equal_n_median_abs_rho=eqr,stability_file=path.name,stability_sha256=A.sha(path)))
    return metrics
def run(args):
    a=Path(args.step05a).resolve();f=Path(args.step04f).resolve()
    loc_a,reports_a,n_a=verify_a(a);loc_f,reports_f,_,_,n_f=A.verify_review(f)
    data={s:A.load_scope(loc_f,s,reports_f[s]) for s in A.DISC}
    for disease in ('COPD','LUAD'):A.aligned(data[disease+'_mRNA'][2],data[disease+'_miRNA'][2])
    config=dict(script_sha256=A.sha(__file__),step05a_review_sha256=PIN,step04f_review_sha256=A.PIN,
        step05a_run=str(a),step04f_run=str(f),subsamples=N_SUB,null_draws=N_NULL,equal_n_luad_draws=N_EQUAL,subsample_fraction=SUB_FRAC,
        seed=RNG_SEED,block=args.block,python=sys.version,numpy=np.__version__,scipy=A.scipy.__version__,rules=A.RULES,
        rank_tie_rule='Step05A lexicographic canonical IDs after rounding to 12 decimals',null_statistic='sum abs rho after full reselection; selection-aware graph-level pilot',
        null_mRNA='independent within-feature subject permutations',null_crossmodal='joint permutation of miRNA columns relative to unchanged mRNA',
        stability='same subset of paired subjects for both modalities; no replacement; full reranking; constant rows fail thresholds')
    fingerprint=A.digest(json.dumps(config,sort_keys=True).encode())
    if args.resume:
        out=Path(args.resume).resolve()
        D(A.jread(out/'config.json')==json.loads(json.dumps(config)),'Resume configuration or input path changed')
        D(not (out/'Step05B_review_bundle.zip').exists(),'Run is already complete')
    else:
        out=ROOT/'Results'/'Step05B'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False)
        A.jwrite(out/'config.json',config)
    loc=out/'LOCAL_ONLY';loc.mkdir(exist_ok=True);draw_dir=loc/'draws';draw_dir.mkdir(exist_ok=True)
    print('Step05B: verified Step05A',n_a,'local artifacts and Step04F',n_f,'local artifacts; all pinned input graphs/matrices match',flush=True)
    print('Run/checkpoint directory:',out,flush=True)
    print('Full reselection: 20 subsamples + 19 nulls per disease + 5 matched-size LUAD draws',flush=True)
    total=2*(N_SUB+N_NULL)+N_EQUAL;completed=0;allrows=[];summary=[]
    for disease in ('COPD','LUAD'):
        gene,gx,gs=data[disease+'_mRNA'];mir,mx,ms=data[disease+'_miRNA']
        g_full=A.unit_ranks(gx);m_full=A.unit_ranks(mx);base={};hashes={}
        for kind,src,dst in [('mRNA',gene,gene),('crossmodal',mir,gene)]:
            for sign in SIGNS:
                suffix=kind+'_'+sign;rows=reports_a[disease+'_'+suffix];r=rows['primary']
                base[suffix]=load_graph(loc_a/r['candidate_file'],rows,src,dst,kind=='mRNA',kind,sign)
                hashes[suffix]=r['candidate_sha256']
        counts={s:{r:np.zeros(len(c['rho']),dtype=np.uint8) for r in RULE_ORDER} for s,c in base.items()}
        drows=[]
        for mode,size in [('subsample',N_SUB),('null',N_NULL),('equal_n',N_EQUAL if disease=='LUAD' else 0)]:
            for index in range(size):
                ident=dict(config_sha256=fingerprint,disease=disease,mode=mode,draw=index)
                path=draw_dir/(disease+'_'+mode+'_%03d.npz'%index)
                if not path.exists():
                    rows,packed=make_draw(disease,mode,index,gx,mx,g_full,m_full,base,args.block)
                    checkpoint(path,ident,rows,packed)
                rows,masks=read_checkpoint(path,ident,base)
                if mode=='subsample':
                    for suffix in base:
                        for rule in RULE_ORDER:counts[suffix][rule]+=masks[suffix+'__'+rule].astype(np.uint8)
                drows.extend(rows);completed+=1
                print(disease,mode,index+1,'/',size,'|',completed,'/',total,'draws complete',flush=True)
        for suffix,c in sorted(base.items()):
            summary.extend(finish_graph(disease,suffix,c,counts[suffix],drows,loc,hashes[suffix]))
        allrows.extend(drows)
    A.csvout(out/'draw_summary.csv',allrows)
    A.csvout(out/'stability_null_summary.csv',summary)
    A.jwrite(out/'summary.json',dict(status='ASSOCIATION_STABILITY_NULL_PILOT_COMPLETE_REVIEW_REQUIRED',draws=total,graphs=8,rule_sets=3,
        final_edge_filter_applied=False,community_detection=False,phase1_modified=False,pilot_p_values=True,individual_edge_p_values=False,
        note='Full selector re-run on all draws. Frequencies are descriptive; no formal stability-selection error-control guarantee. Null p-values are coarse graph-level exploratory diagnostics (minimum 0.05), not multiplicity-corrected evidence or edge-level tests. No causal inference or external validation.'))
    A.jwrite(loc/'source_provenance.json',{'step05a_run':str(a),'step04f_run':str(f),'step05a_review_sha256':PIN,'config_sha256':fingerprint})
    A.jwrite(loc/'local_artifact_sha256.json',{p.relative_to(loc).as_posix():A.sha(p) for p in sorted(loc.rglob('*')) if p.is_file() and p.name!='local_artifact_sha256.json'})
    pub=[p for p in sorted(out.iterdir()) if p.is_file() and p.name not in ('output_sha256.json','Step05B_review_bundle.zip')]
    A.jwrite(out/'output_sha256.json',{p.name:A.sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step05B_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    for row in summary:
        if row['rule']=='primary' and row['graph'].endswith(('mRNA_positive','crossmodal_negative')):
            print(row['graph'],'observed',row['observed_edges'],'stable >= 0.60',row['stable_ge_06'],'stable >= 0.80',row['stable_ge_08'],
                '| null median edges',row['null_median_edges'],'pilot graph p',row['pilot_graph_p'],flush=True)
    print('Status: ASSOCIATION_STABILITY_NULL_PILOT_COMPLETE_REVIEW_REQUIRED',flush=True)
    print('Review:',out/'Step05B_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    p=argparse.ArgumentParser();p.add_argument('--step05a',required=True);p.add_argument('--step04f',required=True)
    p.add_argument('--block',type=int,default=128);p.add_argument('--resume')
    args=p.parse_args();D(1<=args.block<=512,'Block size must be 1..512');run(args)
if __name__=='__main__':main()
