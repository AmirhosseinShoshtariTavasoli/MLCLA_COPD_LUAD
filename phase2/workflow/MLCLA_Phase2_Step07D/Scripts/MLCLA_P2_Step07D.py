"""Prespecified-for-this-stage sensitivity: covariate-adjusted coherence and descriptive normal comparator."""
import MLCLA_P2_Step07C as C
import argparse, csv, json, zipfile, re, platform
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

B=C.B; H=C.H; require=B.require; ROOT=Path(__file__).resolve().parents[1]
PIN_C='8b941f1db9c626ed41f11611cd842c5b6bc9d954eb6741ea885ed0572e5570fa'
PIN_C_SCRIPT='ba008fb46a35b71d761c90c0ae37169304646101ab01e10a2f99dfe8391632d6'
ADJ_SEED=20261318
CONTROL_SEED=20262318
SUBSAMPLE_SEED=20263318
SUBSAMPLES=999
N_DRAWS=9999
MIN_VALID_SUBSAMPLES=900
MIN_RESID_DF=20
TOL=C.TOL

def verify_c(run):
    p=ROOT/'Data'/'Step07C_review_bundle.zip'
    require(B.sha(p)==PIN_C==B.sha(run/'Step07C_review_bundle.zip'),'Step07C archive SHA mismatch')
    with zipfile.ZipFile(p) as z:
        mm=json.loads(z.read('output_sha256.json'))
        require(len(mm)==8 and B.sha(run/'output_sha256.json')==B.digest(z.read('output_sha256.json')),'Step07C report manifest differs')
        for n,h in mm.items(): require(B.sha(run/n)==h==B.digest(z.read(n)),'Step07C report bytes differ: '+n)
        cfg=json.loads(z.read('frozen_config.json'));summ=json.loads(z.read('summary.json'))
        local=json.loads(z.read('local_artifact_sha256.json'))
        orig=B.csvraw(z.read('module_coherence.csv'));draws=B.csvraw(z.read('null_draws.csv'));joint=B.csvraw(z.read('cross_cohort_conjunction.csv'))
    require(B.sha(C.__file__)==PIN_C_SCRIPT==cfg['script_sha256'] and cfg['Step07A_review_sha256']==H.PIN and cfg['Step07B_review_sha256']==C.PIN_B and cfg['draws_per_test']==N_DRAWS,'Step07C config differs')
    require(summ['status']=='HELDOUT_MODULE_COHERENCE_COMPLETE_REVIEW_REQUIRED' and summ['supported_modules']==list(C.MODULES) and summ['tests_with_draws']==8,'Step07C status differs')
    require(set(local)=={'disease_gene_coverage.csv','sample_membership.csv'},'Step07C local artifact set differs')
    for n,h in local.items():require(B.sha(run/'LOCAL_ONLY'/n)==h,'Step07C local file differs: '+n)
    grouped=defaultdict(list)
    for r in draws:grouped[(r['cohort'],int(r['community']))].append((int(r['draw']),float(r['mean_signed_spearman'])))
    require(len(orig)==8 and len(grouped)==8 and len(draws)==8*N_DRAWS,'Step07C draw counts differ')
    index={(r['cohort'],int(r['community'])):r for r in orig}
    require(set(index)=={(a,k) for a in C.COHORTS for k in C.MODULES},'Step07C test keys differ')
    for key,r in index.items():
        d=grouped[key];require(len(d)==N_DRAWS and [i for i,v in d]==list(range(1,N_DRAWS+1)),'Step07C draw numbering differs')
        v=np.asarray([s for i,s in d]);obs=float(r['observed'])
        require(np.isfinite(v).all() and np.count_nonzero(v>=obs-TOL)==0 and float(r['empirical_p'])==.0001 and abs(np.median(v)-float(r['null_median']))<=TOL and abs(np.quantile(v,.95)-float(r['null_q95']))<=TOL,'Step07C numerical summary differs')
    require(len(joint)==4 and all(float(r['holm_p'])==.0004 and r['supported']=='True' for r in joint),'Step07C conjunction differs')
    print('Step07C verified 8 reports, 2 local artifacts and all 79,992 null scores',flush=True)
    return index,B.csvread(run/'LOCAL_ONLY'/'sample_membership.csv'),B.csvread(run/'LOCAL_ONLY'/'disease_gene_coverage.csv')

def design_matrix(acc,samples,md):
    # No label or covariate imputation. All decisions based exclusively on metadata.
    by=defaultdict(list)
    for r in md:by[(r['gsm'],r['metadata_field'].strip().casefold())].append(r['value'].strip())
    def vals(key):
        v=[by[(gsm,key)] for gsm in samples]
        require(all(len(x)==1 and x[0]!='' for x in v),'Incomplete or ambiguous '+key)
        return [x[0].casefold() for x in v]
    if acc=='GSE103174':
        fields=[('sex',{'male','female'}),('smoking',{'yes','no'})]
    else:
        fields=[('gender',{'male','female'}),('smoking status',{'ever-smoker','never-smoker'}),('pathological stage',{'ia','ib','ii'})]
    cols=[np.ones(len(samples))];names=['intercept'];counts={}
    for key,allowed in fields:
        v=vals(key);require(set(v)<=allowed,'Unexpected category in '+key)
        levels=sorted(set(v));counts[key]=dict(Counter(v))
        # Constants contribute no predictor; the fact is explicit in the audit.
        for lev in levels[1:]:
            cols.append(np.array([x==lev for x in v],dtype=float));names.append(key+'='+lev)
    age_status='no_supported_age_field'
    aliases=('age','age (years)','age (year)','age at diagnosis','age at surgery','age at sampling')
    age_fields=[key for key in aliases if any((gsm,key) in by for gsm in samples)]
    if len(age_fields)==1:
        key=age_fields[0]
        try:
            v=vals(key)
            require(all(re.fullmatch(r'\d+(?:\.\d+)?(?:\s*(?:years?|yrs?))?',x) for x in v),'Age not in simple year format')
            ages=np.array([float(re.match(r'\d+(?:\.\d+)?',x).group()) for x in v])
            require(np.all((ages>=18)&(ages<=110)) and np.ptp(ages)>0,'Age not variable or plausible adult years')
            a=rankdata(ages);a=(a-a.mean())/a.std();cols.append(a);names.append('ranked_'+key);age_status='included_'+key
        except ValueError:
            age_status='not_included_incomplete_invalid_or_constant'
    elif len(age_fields)>1:age_status='not_included_ambiguous_age_fields'
    X=np.column_stack(cols)
    u,s,_=np.linalg.svd(X,full_matrices=False)
    rank=int(np.count_nonzero(s>s[0]*max(X.shape)*np.finfo(float).eps))
    require(rank>=1 and len(samples)-rank>=MIN_RESID_DF,'Too few residual degrees of freedom')
    return u[:,:rank],dict(design_columns=names,design_rank=rank,residual_df=len(samples)-rank,category_counts=counts,age_status=age_status)

def residual_ranks(x,U):
    r=rankdata(x,axis=1,method='average').astype(float)
    rr=r-(r@U)@U.T
    norm=np.linalg.norm(rr,axis=1)
    centered=r-r.mean(axis=1,keepdims=True)
    # Numerical degeneracy relative to total rank variation; no gene-wise outcome threshold.
    keep=norm>1e-10*np.maximum(1.,np.linalg.norm(centered,axis=1))
    v=rr[keep]/norm[keep,None]
    return v,keep

def report_test(r,genes,strata,core,k,acc,seed,kind):
    n=len(set(genes)&core);base=dict(cohort=acc,community=k,core_size=len(core),covered=n,coverage=n/len(core),seed=seed,kind=kind,status='tested',effective_p=1.)
    if n/len(core)<.8:
        base['status']='coverage_gate_failed';return base,[],[]
    met,ns,ol,st=C.validate_core(r,genes,strata,core,seed,draws=N_DRAWS)
    base.update(met)
    if met['movable_slots']==0:base['status']='null_immobile'
    null=[dict(cohort=acc,community=k,kind=kind,draw=j+1,mean_signed_correlation=float(v),core_overlap=int(ol[j])) for j,v in enumerate(ns)]
    srows=[dict(cohort=acc,community=k,kind=kind,**v) for v in st]
    return base,null,srows

def joint_table(res,kind):
    index={(r['cohort'],r['community']):r for r in res}
    require(len(index)==8,'Missing fixed comparison')
    p={k:max(index[(a,k)]['effective_p'] for a in C.COHORTS) for k in C.MODULES}
    q=C.holm(p)
    return [dict(kind=kind,community=k,COPD_effective_p=index[(C.COHORTS[0],k)]['effective_p'],LUAD_effective_p=index[(C.COHORTS[1],k)]['effective_p'],conjunction_p=p[k],holm_p=q[k],passes=q[k]<=.05) for k in C.MODULES]

def downsample_scores(x,draw_indices):
    scores=[]
    for ix in draw_indices:
        y=x[:,ix]
        # Fixed genes; no substitution. A draw with any constant gene is undefined.
        if np.any(np.ptp(y,axis=1)==0):scores.append(None);continue
        r=C.normalize_ranks(y);scores.append(C.score(r,np.arange(len(y))))
    return scores

def run(args):
    a=Path(args.step07a).resolve();b=Path(args.step07b).resolve();c=Path(args.step07c).resolve()
    ref=Path(args.reference_dir).resolve() if args.reference_dir else b.parents[2]/'References'
    bg,core=H.verify_a(a);loc,coverage=C.verify_b(b,ref)
    index,old_membership,old_gene_cov=verify_c(c)
    require(len({v['stratum'] for v in bg.values()})==77,'Frozen stratum count differs')
    out=ROOT/'Results'/'Step07D'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    local=out/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    adj=[];cn=[];null=[];strata_rows=[];designs={};comparisons=[];subrows=[];local_cov=[];replay=[]
    all_strata={h:r['stratum'] for h,r in bg.items()}
    for ci,acc in enumerate(C.COHORTS):
        g,s,x,md=C.read_cohort(loc,acc,bg,core,coverage)
        case,membership,_,_=C.select_disease(acc,s,md)
        prev=[r for r in old_membership if r['cohort']==acc]
        require(len(prev)==len(membership) and prev==[{k:str(v) for k,v in m.items()} for m in membership],'Step07C membership replay differs')
        disease=x[:,case];control=x[:,~case];kd=np.ptp(disease,axis=1)>0;kc=np.ptp(control,axis=1)>0
        gg=list(g[kd]);r=C.normalize_ranks(disease[kd])
        prevg=[v for v in old_gene_cov if v['cohort']==acc]
        require(len(prevg)==len(bg) and {v['hgnc_id'] for v in prevg if v['eligible_disease']=='True'}==set(gg),'Step07C disease-eligible genes differ')
        for k in C.MODULES:
            ix=np.array([i for i,h in enumerate(gg) if h in core[k]],dtype=int)
            obs=C.score(r,ix);original=float(index[(acc,k)]['observed'])
            require(len(ix)==int(index[(acc,k)]['covered']) and abs(obs-original)<1e-10,'Step07C observed coherence replay failed')
            replay.append(dict(cohort=acc,community=k,observed_previous=original,replayed=obs,difference=obs-original))
        print(acc,'all four unadjusted observed scores reproduced',flush=True)
        try:
            U,design=design_matrix(acc,s[case],md)
        except ValueError as exc:
            designs[acc]={'status':'metadata_gate_failed','reason':str(exc)}
            for k in C.MODULES:
                adj.append(dict(cohort=acc,community=k,core_size=len(core[k]),covered=None,coverage=None,kind='adjusted_disease',status='metadata_gate_failed',effective_p=1.))
        else:
            rr,keep=residual_ranks(disease[kd],U);genes=list(g[kd][keep]);design.update(status='tested',disease_samples=int(case.sum()),eligible_background=len(genes))
            designs[acc]=design
            print(acc,'adjusted design rank',design['design_rank'],'residual df',design['residual_df'],'age',design['age_status'],'eligible',len(genes),flush=True)
            for k in C.MODULES:
                row,ns,st=report_test(rr,genes,all_strata,core[k],k,acc,ADJ_SEED+1000*ci+k,'adjusted_disease')
                adj.append(row);null.extend(ns);strata_rows.extend(st)
                print(' adjusted',k,'rho',row.get('observed'),'p',row['effective_p'],flush=True)
            elig=set(genes)
            local_cov.extend(dict(cohort=acc,hgnc_id=h,adjusted_eligible=(h in elig)) for h in sorted(bg))
        # Common measurable background, identical genes for disease and non-disease comparison.
        common=kd&kc;cg=list(g[common]);rd=C.normalize_ranks(disease[common]);rc=C.normalize_ranks(control[common])
        print(acc,'common case/non-disease background',len(cg),'non-disease arrays',int((~case).sum()),flush=True)
        require(disease.shape[1]>=control.shape[1]>=2,'Unexpected comparison sample sizes')
        rng=np.random.default_rng(SUBSAMPLE_SEED+ci)
        draws=[np.sort(rng.choice(disease.shape[1],control.shape[1],replace=False)) for _ in range(SUBSAMPLES)]
        for k in C.MODULES:
            row,ns,st=report_test(rc,cg,all_strata,core[k],k,acc,CONTROL_SEED+1000*ci+k,'non_disease_comparator')
            cn.append(row);null.extend(ns);strata_rows.extend(st)
            base=dict(cohort=acc,community=k,core_size=len(core[k]),common_covered=row['covered'],common_coverage=row['coverage'],disease_n=disease.shape[1],non_disease_n=control.shape[1],status=row['status'])
            if row['status'] in ('tested','null_immobile'):
                ix=np.array([j for j,h in enumerate(cg) if h in core[k]],dtype=int)
                d_obs=C.score(rd,ix);n_obs=row['observed']
                ds=downsample_scores(disease[common][ix],draws);valid=[v for v in ds if v is not None]
                base.update(disease_full_rho=d_obs,non_disease_rho=n_obs,disease_minus_non_disease=d_obs-n_obs,subsample_draws=SUBSAMPLES,valid_subsamples=len(valid))
                if len(valid)>=MIN_VALID_SUBSAMPLES:
                    base.update(equal_n_disease_median=float(np.median(valid)),equal_n_disease_q025=float(np.quantile(valid,.025)),equal_n_disease_q975=float(np.quantile(valid,.975)),equal_n_median_minus_non_disease=float(np.median(valid))-n_obs)
                else:base['status']='insufficient_nonconstant_subsamples'
                subrows.extend(dict(cohort=acc,community=k,draw=j+1,rho=v) for j,v in enumerate(ds))
            comparisons.append(base)
            print(' comparator',k,'non-disease rho',base.get('non_disease_rho'),'equal-n disease median',base.get('equal_n_disease_median'),flush=True)
    ja=joint_table(adj,'adjusted_disease');jc=joint_table(cn,'non_disease_comparator')
    for row in ja:print('Adjusted module',row['community'],'Holm',row['holm_p'],'passes',row['passes'],flush=True)
    for row in jc:print('Non-disease comparator module',row['community'],'descriptive Holm',row['holm_p'],'passes',row['passes'],flush=True)
    fields=['cohort','community','core_size','covered','coverage','seed','kind','status','observed','positive_pair_fraction','null_median','null_q95','delta_vs_null_median','empirical_p','effective_p','draws','matched_strata','fixed_slots','movable_slots','expected_core_overlap','mean_null_core_overlap','distinct_from_observed_fraction','null_ge_observed']
    B.csvwrite(out/'adjusted_module_coherence.csv',adj,fields)
    B.csvwrite(out/'non_disease_module_coherence.csv',cn,fields)
    B.csvwrite(out/'adjusted_conjunction.csv',ja)
    B.csvwrite(out/'non_disease_descriptive_conjunction.csv',jc)
    B.csvwrite(out/'common_coverage_comparison.csv',comparisons,['cohort','community','core_size','common_covered','common_coverage','disease_n','non_disease_n','status','disease_full_rho','non_disease_rho','disease_minus_non_disease','subsample_draws','valid_subsamples','equal_n_disease_median','equal_n_disease_q025','equal_n_disease_q975','equal_n_median_minus_non_disease'])
    B.csvwrite(out/'unadjusted_replay.csv',replay)
    B.csvwrite(out/'null_draws.csv',null,['cohort','community','kind','draw','mean_signed_correlation','core_overlap'])
    B.csvwrite(out/'matched_null_strata.csv',strata_rows,['cohort','community','kind','stratum','required','pool_size','fixed'])
    B.csvwrite(out/'equal_n_disease_draws.csv',subrows,['cohort','community','draw','rho'])
    B.jwrite(out/'covariate_design_audit.json',designs)
    B.csvwrite(local/'adjusted_gene_coverage.csv',local_cov,['cohort','hgnc_id','adjusted_eligible'])
    B.jwrite(out/'local_artifact_sha256.json',{p.name:B.sha(p) for p in sorted(local.iterdir())})
    B.jwrite(out/'frozen_config.json',dict(script_sha256=B.sha(__file__),Step07C_review_sha256=PIN_C,Step07A_review_sha256=H.PIN,Step07B_review_sha256=C.PIN_B,modules=C.SIZES,cohorts=list(C.COHORTS),analysis_after_primary_results=True,clinical_adjustment='average gene ranks residualized on intercept, reported sex, smoking; LUAD plus stage; ranked age if one recognized complete valid variable age field; SVD column-space projection',minimum_residual_df=MIN_RESID_DF,non_disease_comparison='common nonconstant covered genes; control/normal alone vs matched background; 999 disease subsamples equal to non-disease n; descriptive not group-difference inference',draws_per_test=N_DRAWS,adjusted_seed=ADJ_SEED,control_seed=CONTROL_SEED,subsample_seed=SUBSAMPLE_SEED,subsamples=SUBSAMPLES,minimum_valid_subsamples=MIN_VALID_SUBSAMPLES,upper_tail_tolerance=TOL,correction='separate Holm across four conjunctions per analysis',alpha=.05,python=platform.python_version(),numpy=np.__version__))
    status='HELDOUT_COVARIATE_AND_NONDISEASE_SENSITIVITY_COMPLETE_REVIEW_REQUIRED'
    B.jwrite(out/'summary.json',dict(status=status,primary_replays=len(replay),adjusted_supported=[r['community'] for r in ja if r['passes']],non_disease_descriptively_supported=[r['community'] for r in jc if r['passes']],disease_specificity_established=False,cross_study_donor_overlap_verified=False,control_tissue_is_not_necessarily_healthy=True))
    pub=sorted(p for p in out.iterdir() if p.is_file());B.jwrite(out/'output_sha256.json',{p.name:B.sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step07D_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    print('Status:',status);print('Review:',out/'Step07D_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    p=argparse.ArgumentParser();p.add_argument('--step07a',required=True);p.add_argument('--step07b',required=True);p.add_argument('--step07c',required=True);p.add_argument('--reference-dir');run(p.parse_args())
if __name__=='__main__':main()
