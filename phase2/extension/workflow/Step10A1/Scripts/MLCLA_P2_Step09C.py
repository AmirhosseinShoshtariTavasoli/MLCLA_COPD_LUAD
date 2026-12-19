"""Fixed-module disease/control differential coherence; no module refitting."""
import argparse, json, math, re, sys, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import scipy
from scipy.stats import rankdata
import MLCLA_P2_Step09B_Fix1 as F

B=F.B; H=F.H; require=B.require; ROOT=Path(__file__).resolve().parents[1]
PIN='2767ec0a0f698ba49a5d1fdab902ecacde4936f1586ed8229f71835baf1a094c'
SCRIPT_PIN='f4137058d47770c97245d0dc2b075b6465cf8f508c3803d161cfffb6977997c5'
CORE={12:50,28:66,34:39,64:39}
PRIMARY={'GSE47460_GPL14550':(144,91,False,429),'GSE43458_GPL6244':(30,30,True,110)}
DRAWS=9999; SENS_DRAWS=4999; SEED=2026121901
SUFFIXES=('background_expression.npz','candidate_analysis_samples.csv','gene_coverage.csv','metadata_long.csv','pairs.csv','probe_mapping.csv','sample_candidates.csv')

def verify(run,ref):
    rec=F.verified_review(run,'Step09B_Fix1',PIN)
    cfg=rec['frozen_config.json']; s=rec['summary.json']
    require(cfg['script_sha256']==SCRIPT_PIN==B.sha(F.__file__),'Step09B Fix1 script mismatch')
    require(cfg['step07a_sha256']==H.PIN and cfg['core_sizes']=={str(k):v for k,v in CORE.items()} and cfg['minimum_per_group']==25 and cfg['minimum_common_coverage']==0.8 and cfg['no_effects_computed'],'Unexpected audit configuration')
    require(s['status']=='DISEASE_CONTROL_SOURCE_AUDIT_COMPLETE_REVIEW_REQUIRED' and s['cohorts_completed']==4 and s['source_errors']==0 and s['size_coverage_gates']==2 and s['frozen_core_unchanged'] and not s['gene_or_module_effects_computed'] and not s['independence_confirmed'] and s['original_all_array_coverage_replayed']==8,'Unexpected audit status')
    loc=run/'LOCAL_ONLY'
    lm=rec['local_artifact_sha256.json']
    require(set(lm)=={a+'_'+p+'_'+f for a,p,_ in F.COHORTS for f in SUFFIXES},'Unexpected local manifest')
    for n,h in lm.items():require(B.sha(loc/n)==h,'Local source changed: '+n)
    refs=rec['reference_manifest.json']
    require(len(refs)==len({r['filename'] for r in refs})==8,'Unexpected reference inventory')
    for r in refs:
        p=ref/r['filename']
        require(p.is_file() and p.stat().st_size==r['bytes'] and B.sha(p)==r['sha256'] and r['acquisition']=='official_https_download','Reference mismatch: '+p.name)
    inv={r['cohort']:r for r in B.csvread(run/'cohort_inventory.csv')}
    require({k for k,r in inv.items() if r['metadata_size_coverage_gate']=='True'}==set(PRIMARY),'Candidate gates differ')
    cv={(r['cohort'],int(r['community'])):r for r in B.csvread(run/'module_coverage.csv')}
    print('Step09B Fix1 verified 16 public reports, 28 local artifacts and 8 source references',flush=True)
    return loc,inv,cv

def load_cohort(loc,key,bg,core,inv,cv):
    nc,nn,paired,n0=PRIMARY[key]
    p=lambda suffix:loc/(key+'_'+suffix)
    with np.load(p('background_expression.npz'),allow_pickle=False) as z:
        require(set(z.files)=={'genes','samples','expression'},'Unexpected matrix keys')
        genes=z['genes'].astype(str).tolist(); ids=z['samples'].astype(str).tolist(); x=np.asarray(z['expression'],dtype=np.float64)
    require(x.shape==(len(genes),n0) and len(ids)==len(set(ids))==n0 and len(set(genes))==len(genes) and set(genes)<=set(bg) and np.isfinite(x).all(),'Invalid pinned expression')
    require(all(re.fullmatch(r'GSM\d+',i) for i in ids),'Invalid sample key')
    rows=B.csvread(p('sample_candidates.csv'))
    require([r['gsm'] for r in rows]==ids,'Sample candidates differ from matrix')
    counts,selected,pairs,ambiguous,conflicts=F.pairs_and_groups(key.split('_')[0],rows)
    require([len(selected[g]) for g in ('case','control')]==[nc,nn] and ambiguous==conflicts==0,'Group replay differs')
    require(B.csvread(p('candidate_analysis_samples.csv'))==selected['case']+selected['control'],'Selected samples differ')
    pp=B.csvread(p('pairs.csv'))
    require(pp==[{k:str(v) for k,v in r.items()} for r in pairs],'Pair replay differs')
    by={r['gsm']:r for r in rows}; ix={s:i for i,s in enumerate(ids)}
    if paired:
        require(len(pairs)==nc==nn and len({r['pair_code'] for r in pairs})==nc,'Incomplete matched pairs')
        pairs.sort(key=lambda r:r['pair_code'])
        samples=[[by[r[k]] for r in pairs] for k in ('case_gsm','control_gsm')]
        require(all(F.clean(r['smoking'])=='never_smoker' for group in samples for r in group),'Never-smoker gate differs')
    else:
        require(not pairs,'Unexpected pairs')
        samples=[selected[g] for g in ('case','control')]
        require(len({r['code'] for group in samples for r in group})==nc+nn,'Duplicate candidate tissue codes')
    groups=[[ix[r['gsm']] for r in rr] for rr in samples]
    require(not set(groups[0])&set(groups[1]),'Group sample overlap')
    gs,common=F.coverage(genes,x,ids,selected,core)
    truth=B.csvread(p('gene_coverage.csv'))
    require(len(truth)==len(bg) and {r['hgnc_id'] for r in truth}==set(bg),'Gene coverage inventory differs')
    for r in truth:
        g=r['hgnc_id']
        for k,ss in (('all_arrays',set(genes)),('case',gs['case']),('control',gs['control']),('common',common)):
            require(r[k]==str(g in ss),'Coverage mismatch: '+key)
    require(len(common)==int(inv[key]['background_common']),'Background coverage mismatch')
    gi={g:i for i,g in enumerate(genes)}
    modules={k:sorted(v&common) for k,v in core.items()}
    for k,gg in modules.items():
        r=cv[key,k]
        require(len(gg)==int(r['common']) and int(r['core_size'])==len(core[k]) and r['coverage_gate']=='True' and len(gg)/len(core[k])>=0.8,'Module coverage mismatch')
    # One common gene axis across all modules; no observed/test-dependent selection.
    allgenes=sorted(set.union(*(set(g) for g in modules.values())))
    mats=[x[np.ix_([gi[g] for g in allgenes],ii)] for ii in groups]
    mi={g:i for i,g in enumerate(allgenes)}
    idxs=[np.array([mi[g] for g in modules[k]]) for k in CORE]
    return mats,samples,modules,idxs

def scores_ranked(ranks,idxs):
    # Input B x genes x n; rows centered and normalized. Mean off-diagonal
    # correlation via squared norm of sum of unit vectors, avoiding gene-pair
    # pseudoreplication and calculating all four modules on shared draws.
    rr=ranks-ranks.mean(axis=-1,keepdims=True)
    norms=np.linalg.norm(rr,axis=-1,keepdims=True)
    ok=np.isfinite(norms[...,0])&(norms[...,0]>1e-10)
    u=np.divide(rr,norms,out=np.zeros_like(rr),where=ok[...,None])
    result=[]
    for ix in idxs:
        k=len(ix); v=u[:,ix,:].sum(axis=1)
        s=(np.einsum('bi,bi->b',v,v)-k)/(k*(k-1))
        result.append(np.where(ok[:,ix].all(axis=1),s,np.nan))
    return np.stack(result,axis=1)

def observed(x,idxs):
    return scores_ranked(rankdata(x[None,:,:],axis=-1,method='average'),idxs)[0]

def batch_scores(x,inds,idxs):
    v=np.take(x,inds,axis=1).transpose(1,0,2)
    return scores_ranked(rankdata(v,axis=-1,method='average'),idxs)

def boot_primary(x,y,idxs,paired,draws,seed,batch=32,progress=False):
    rng=np.random.default_rng(seed); a=rng.integers(x.shape[1],size=(draws,x.shape[1]))
    b=a if paired else rng.integers(y.shape[1],size=(draws,y.shape[1]))
    if paired:require(x.shape[1]==y.shape[1],'Paired dimensions differ')
    allout=np.empty((draws,len(idxs)))
    for i in range(0,draws,batch):
        j=min(i+batch,draws)
        allout[i:j]=batch_scores(x,a[i:j],idxs)-batch_scores(y,b[i:j],idxs)
        if progress and (i//batch%50==0 or j==draws):print('  primary bootstrap',j,'/',draws,flush=True)
    return allout

def clean_float(v):
    return float(v) if np.isfinite(v) else None

def inference(obs,draws,need_p=True):
    good=draws[np.isfinite(draws)]; n=len(good)
    out=dict(estimate=clean_float(obs),valid_draws=n,requested_draws=len(draws),bootstrap_bias=None,basic_ci_low=None,basic_ci_high=None,percentile_ci_low=None,percentile_ci_high=None,p_centered=None,status='INSUFFICIENT_VALID_DRAWS_OR_OBSERVED_CONSTANT')
    if not np.isfinite(obs) or n<math.ceil(.99*len(draws)):return out
    a,b=np.quantile(good,[.025,.975])
    out.update(bootstrap_bias=float(good.mean()-obs),basic_ci_low=float(2*obs-b),basic_ci_high=float(2*obs-a),percentile_ci_low=float(a),percentile_ci_high=float(b),p_centered=float((1+np.count_nonzero(np.abs(good-obs)>=abs(obs)))/(n+1)) if need_p else None,status='ESTIMATED')
    return out

def holm(ps):
    p=np.asarray([1. if x is None else x for x in ps]); n=len(p); ix=np.argsort(p,kind='stable')
    result=np.empty(n);result[ix]=np.minimum(1,np.maximum.accumulate((n-np.arange(n))*p[ix]))
    return result

def covariates(r):
    # Strictly parse numeric age (optionally with years suffix), and previously
    # audited sex/smoking categories. Do not infer missing values.
    m=re.fullmatch(r'\s*(\d+(?:\.\d+)?)\s*(?:years?|yrs?)?\s*',r['age'],re.I)
    age=float(m[1]) if m else np.nan
    if not 18<=age<=110:age=np.nan
    s=F.clean(r['sex'])
    sex=0. if re.fullmatch(r'(?:\d+_)?female',s) else 1. if re.fullmatch(r'(?:\d+_)?male',s) else np.nan
    q=F.clean(r['smoking'])
    smoke=0. if 'never' in q else 1. if any(w in q for w in ('former','ex_smoker','current','ever')) else np.nan
    return [age,sex,smoke]

def design(c):
    if len(c)<24 or not np.isfinite(c).all() or np.std(c[:,0])<=1e-10:return None
    d=np.column_stack([np.ones(len(c)),(c[:,0]-c[:,0].mean())/c[:,0].std(),c[:,1:]])
    if np.linalg.matrix_rank(d)!=4 or len(c)-4<20:return None
    return d

def sensitivity_gate(samples):
    cc=[np.asarray([covariates(r) for r in rr],float) for rr in samples]
    ids=[np.flatnonzero(np.isfinite(c).all(axis=1)) for c in cc]
    complete=[len(i) for i in ids]
    if min(complete)==0:return None,None,dict(status='NO_COMPLETE_COVARIATE_GROUP',complete_case=complete[0],complete_control=complete[1],restricted_case=0,restricted_control=0)
    lo=max(c[i,0].min() for c,i in zip(cc,ids)); hi=min(c[i,0].max() for c,i in zip(cc,ids))
    ids=[i[(c[i,0]>=lo)&(c[i,0]<=hi)] for c,i in zip(cc,ids)]
    cs=[c[i] for c,i in zip(cc,ids)]
    info=dict(status='ELIGIBLE',complete_case=complete[0],complete_control=complete[1],restricted_case=len(ids[0]),restricted_control=len(ids[1]))
    if min(map(len,cs))<25 or any(design(c) is None for c in cs) or any(np.sum(c[:,j]==l)<5 for c in cs for j in (1,2) for l in (0,1)):
        info['status']='COVARIATE_SUPPORT_GATE_NOT_MET';return None,None,info
    return ids,cs,info

def sensitivity_scores(x,c,idxs):
    ranks=rankdata(x,axis=-1,method='average')
    raw=scores_ranked(ranks[None,:,:],idxs)[0]
    d=design(c)
    if d is None:return raw,np.full_like(raw,np.nan)
    q=np.linalg.qr(d,mode='reduced')[0]
    res=ranks-(ranks@q)@q.T
    return raw,scores_ranked(res[None,:,:],idxs)[0]

def sensitivity(x,y,c,d,idxs,draws,seed,progress=False):
    ao,ar=sensitivity_scores(x,c,idxs);bo,br=sensitivity_scores(y,d,idxs)
    obs=np.stack([ao-bo,ar-br])
    rng=np.random.default_rng(seed); a=rng.integers(x.shape[1],size=(draws,x.shape[1])); b=rng.integers(y.shape[1],size=(draws,y.shape[1]))
    result=np.empty((draws,2,len(idxs)))
    for i in range(draws):
        v,w=sensitivity_scores(x[:,a[i]],c[a[i]],idxs);u,t=sensitivity_scores(y[:,b[i]],d[b[i]],idxs)
        result[i]=[v-u,w-t]
        if progress and ((i+1)%1000==0 or i+1==draws):print('  covariate sensitivity',i+1,'/',draws,flush=True)
    return obs,result

def run(args):
    p=Path(args.step09b).resolve();ref=Path(args.reference_dir).resolve()
    bg,core=H.verify_a(Path(args.step07a).resolve())
    loc,inv,cv=verify(p,ref)
    # Reconciliation and full observed eligibility for both cohorts before inference.
    data={key:load_cohort(loc,key,bg,core,inv,cv) for key in PRIMARY}
    print('Both primary group designs, pair keys and all 8 frozen module coverages reproduced',flush=True)
    out=ROOT/'Results'/'Step09C'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'); local=out/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    rows=[];sens=[];gene_rows=[];draw_columns={};sinfo=None
    for order,(key,(nc,nn,paired,n0)) in enumerate(PRIMARY.items()):
        (x,y),samples,modules,idxs=data[key]
        for k,gg in modules.items():
            gene_rows.extend(dict(cohort=key,community=k,hgnc_id=g) for g in gg)
        a,b=observed(x,idxs),observed(y,idxs)
        print(key,'case',nc,'control',nn,'paired',paired,flush=True)
        boot=boot_primary(x,y,idxs,paired,DRAWS,SEED+order,progress=True)
        for j,k in enumerate(CORE):
            est=inference(a[j]-b[j],boot[:,j])
            rows.append(dict(cohort=key,community=k,n_case=nc,n_control=nn,paired=paired,original_core_size=CORE[k],covered_genes=len(modules[k]),case_coherence=clean_float(a[j]),control_coherence=clean_float(b[j]),**est))
            draw_columns[key+'_M'+str(k)]=boot[:,j]
        if not paired:
            ii,cs,sinfo=sensitivity_gate(samples)
            if ii is not None:
                so,sb=sensitivity(x[:,ii[0]],y[:,ii[1]],*cs,idxs,SENS_DRAWS,SEED+100,progress=True)
                for typ,name in enumerate(('same_subset_unadjusted','age_sex_ever_smoking_adjusted')):
                    for j,k in enumerate(CORE):
                        sens.append(dict(cohort=key,community=k,analysis=name,n_case=len(ii[0]),n_control=len(ii[1]),covered_genes=len(modules[k]),**inference(so[typ,j],sb[:,typ,j],False)))
                np.savez_compressed(local/'covariate_aggregate_draws.npz',draws=sb,community=np.array(list(CORE)))
            else:
                print('  Covariate sensitivity unavailable:',sinfo['status'],flush=True)
    require(len(rows)==8,'Primary family differs')
    for r,q in zip(rows,holm([r['p_centered'] for r in rows])):
        r.update(holm_p=float(q),passes_holm=bool(r['status']=='ESTIMATED' and q<=.05))
        print(r['cohort'],'M'+str(r['community']),'delta',r['estimate'],'p',r['p_centered'],'Holm',r['holm_p'],flush=True)
    B.csvwrite(out/'primary_differential_coherence.csv',rows)
    B.csvwrite(out/'covariate_sensitivity.csv',sens,['cohort','community','analysis','n_case','n_control','covered_genes',*list(inference(0.,np.zeros(1),False))])
    B.jwrite(out/'covariate_gate.json',sinfo)
    B.csvwrite(out/'tested_gene_coverage.csv',gene_rows)
    B.csvwrite(out/'cross_cohort_gene_intersection.csv',[dict(community=k,original_size=CORE[k],common_tested_genes=len(set(data[list(PRIMARY)[0]][2][k])&set(data[list(PRIMARY)[1]][2][k]))) for k in CORE])
    # Aggregate bootstrap values contain no individual-level expression, sample membership, or IDs.
    np.savez_compressed(local/'primary_aggregate_draws.npz',**draw_columns)
    B.jwrite(out/'local_artifact_sha256.json',{f.name:B.sha(f) for f in sorted(local.iterdir()) if f.is_file()})
    config=dict(script_sha256=B.sha(__file__),step09b_fix1_sha256=PIN,step07a_sha256=H.PIN,core_sizes=CORE,cohort_designs={k:list(v) for k,v in PRIMARY.items()},primary_draws=DRAWS,sensitivity_draws=SENS_DRAWS,seed=SEED,coverage=0.8,valid_draw_fraction=.99,alpha=.05,family=8,statistic='mean signed within-module Spearman correlation, disease minus control, fixed cohort-specific common genes',test='centered nonparametric subject bootstrap, approximate two-sided; Holm all eight',interval='95% basic bootstrap pointwise; percentile diagnostic',sensitivity='same complete-covariate overlap-age subset, separate group rank residualization; descriptive only',numpy=np.__version__,scipy=scipy.__version__,python=sys.version.split()[0])
    B.jwrite(out/'frozen_config.json',config)
    status='DIFFERENTIAL_COHERENCE_COMPLETE_REVIEW_REQUIRED' if all(r['status']=='ESTIMATED' for r in rows) else 'DIFFERENTIAL_COHERENCE_PARTIAL_REVIEW_REQUIRED'
    B.jwrite(out/'summary.json',dict(status=status,primary_tests=8,primary_estimated=sum(r['status']=='ESTIMATED' for r in rows),holm_supported=sum(r['passes_holm'] for r in rows),frozen_core_unchanged=True,cohorts=list(PRIMARY),covariate_sensitivity_status=sinfo['status'],covariate_sensitivity_estimated=sum(r['status']=='ESTIMATED' for r in sens),raw_expression_exported=False,donor_independence_verified=False,causal_claims=False,clinical_claims=False,algorithm_superiority_claimed=False,limitations=['COPD distinct tissue codes are candidate independent units, not verified donor identifiers; bootstrap inference is conditional on that assumption.','LUAD title-number matching agrees with series design but lacks independent donor crosswalk. Matched normal is from cancer patients, not population controls.','GEO accession disjointness does not prove donor independence.','Unadjusted effects may reflect cell composition, smoking, technical effects or other confounding. Covariate sensitivity is restricted, descriptive, and cannot establish causality.','Approximate bootstrap inference; small paired cohort and finite-sample rank bias possible. CIs are pointwise.','Different assayed gene subsets and comparison designs prevent direct COPD/LUAD effect-size equality claims.']))
    public=sorted(f for f in out.iterdir() if f.is_file())
    B.jwrite(out/'output_sha256.json',{f.name:B.sha(f) for f in public})
    with zipfile.ZipFile(out/'Step09C_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for f in public+[out/'output_sha256.json']:z.write(f,f.name)
    print('Status:',status); print('Review:',out/'Step09C_review_bundle.zip'); print('Keep LOCAL_ONLY and References locally; do not upload them.')
def main():
    p=argparse.ArgumentParser()
    for arg in ('step09b','step07a','reference-dir'):p.add_argument('--'+arg,required=True)
    run(p.parse_args())
if __name__=='__main__':main()
