"""Frozen disease-only held-out validation of the four Step06E strict cores."""
import MLCLA_P2_Step07B_Fix1 as H
import argparse, csv, json, zipfile, re, platform
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import scipy
from scipy.stats import rankdata

B=H.B
require=B.require
ROOT=Path(__file__).resolve().parents[1]
PIN_B='2d2b9bd9cda625311afa305d4a2b17eba31bbe2d725a44d8e058bcf712f74dca'
PIN_B_SCRIPT='ec69f87c5b32b4993da0e932d744efa510572ece289c9e92d5511b142de5204b'
MODULES=(12,28,34,64)
SIZES={12:50,28:66,34:39,64:39}
COHORTS=('GSE103174','GSE31210')
DRAWS=9999
BASE_SEED=20261218
TOL=1e-12
EXPECTED={'GSE103174':(53,37,1427),'GSE31210':(246,226,1552)}

def verify_b(run,refs):
    p=ROOT/'Data'/'Step07B_review_bundle.zip'
    require(B.sha(p)==PIN_B==B.sha(run/'Step07B_review_bundle.zip'),'Step07B reviewed archive SHA mismatch')
    with zipfile.ZipFile(p) as z:
        mm=json.loads(z.read('output_sha256.json'))
        require(len(mm)==9 and B.sha(run/'output_sha256.json')==B.digest(z.read('output_sha256.json')),'Step07B report manifest differs')
        for n,h in mm.items():require(B.digest(z.read(n))==h==B.sha(run/n),'Step07B report differs: '+n)
        cfg=json.loads(z.read('frozen_config.json'));summ=json.loads(z.read('summary.json'))
        local=json.loads(z.read('local_artifact_sha256.json'));sources=json.loads(z.read('reference_manifest.json'))
        inv=B.csvraw(z.read('cohort_inventory.csv'));coverage=B.csvraw(z.read('module_coverage.csv'))
    require(B.sha(H.__file__)==PIN_B_SCRIPT==cfg['script_sha256'] and cfg['step07a_review_sha256']==H.PIN and cfg['cohorts']==H.COHORTS and cfg['minimum_disease_subjects']==25 and cfg['minimum_module_coverage']==0.8 and cfg['no_expression_effects_computed'] and cfg['selection_after_prior_enrichment'],'Step07B protocol differs')
    require(summ['status']=='HELDOUT_COHORT_SOURCE_COVERAGE_AUDIT_COMPLETE_REVIEW_REQUIRED' and summ['modules_meeting_array_level_coverage']==8 and not summ['validation_performed'] and not summ['group_selection_performed'] and not summ['participant_independence_confirmed'],'Step07B status differs')
    require({r['cohort']:(int(r['arrays']),int(r['shared_background_covered'])) for r in inv}=={a:(v[0],v[2]) for a,v in EXPECTED.items()},'Step07B cohort counts differ')
    require(len(coverage)==8 and all(r['coverage_gate']=='True' for r in coverage),'Step07B coverage differs')
    expect={a+s for a in COHORTS for s in ('_metadata_long.csv','_shared_expression.npz','_gene_coverage.csv','_probe_gene_mapping.csv')}
    require(set(local)==expect,'Step07B local artifact set differs')
    for n,h in local.items():require(B.sha(run/'LOCAL_ONLY'/n)==h,'Step07B local artifact differs: '+n)
    require(len(sources)==4 and {r['filename'] for r in sources}=={'GSE103174_series_matrix.txt.gz','GPL13667_platform_only.soft','GSE31210_series_matrix.txt.gz','GPL570.annot.gz'},'Reference source set differs')
    for r in sources:
        q=refs/r['filename']
        require(r['acquisition']=='official_https_download' and q.stat().st_size==r['bytes'] and B.sha(q)==r['sha256'],'Step07B source differs: '+q.name)
    print('Step07B verified 9 reports, 8 local artifacts and 4 original GEO references',flush=True)
    return run/'LOCAL_ONLY',coverage

def read_cohort(loc,acc,bg,core,coverage):
    with np.load(loc/(acc+'_shared_expression.npz'),allow_pickle=False) as z:
        require(set(z.files)=={'genes','samples','expression'},'Unexpected expression fields')
        g=z['genes'].astype(str);s=z['samples'].astype(str);x=z['expression'].astype(np.float64)
    require(g.ndim==s.ndim==1 and x.shape==(len(g),len(s)) and np.isfinite(x).all(),'Invalid expression matrix')
    require(len(s)==EXPECTED[acc][0] and len(set(s))==len(s) and all(re.fullmatch(r'GSM\d+',v) for v in s),'Unexpected sample header')
    require(len(g)==EXPECTED[acc][2] and len(set(g))==len(g) and set(g)<=set(bg) and list(g)==sorted(g) and np.all(np.ptp(x,axis=1)>0),'Unexpected gene matrix')
    gc=B.csvread(loc/(acc+'_gene_coverage.csv'))
    require(len(gc)==len(bg) and {r['hgnc_id'] for r in gc}==set(bg) and {r['hgnc_id'] for r in gc if r['eligible']=='True'}==set(g),'Local gene-coverage mismatch')
    for k in MODULES:
        c=[r for r in coverage if r['cohort']==acc and int(r['community'])==k]
        require(len(c)==1 and int(c[0]['covered'])==len(core[k]&set(g)) and int(c[0]['core_size'])==SIZES[k],'Pinned core coverage mismatch')
    metadata=B.csvread(loc/(acc+'_metadata_long.csv'))
    require(all(r['cohort']==acc for r in metadata) and set(r['gsm'] for r in metadata)==set(s),'Metadata membership mismatch')
    return g,s,x,metadata

def select_disease(acc,s,metadata):
    # Explicit per-array fields only, never expression-based labels.
    md=defaultdict(list)
    for r in metadata:
        md[(r['gsm'],r['metadata_field'].strip().casefold())].append(r['value'].strip())
    def one(gsm,key):
        vals=md[(gsm,key.casefold())]
        require(len(vals)==1,'Required single '+key+' field unavailable or ambiguous')
        return vals[0]
    def eqfield(gsm,key,expected):
        require(one(gsm,key).casefold()==expected.casefold(),key+' inconsistent')
    rows=[];stages=Counter();groups=Counter()
    for gsm in s:
        eqfield(gsm,'!Sample_geo_accession',gsm)
        eqfield(gsm,'!Sample_platform_id',H.COHORTS[acc]['platform'])
        eqfield(gsm,'!Sample_organism_ch1','Homo sapiens')
        title=one(gsm,'!Sample_title')
        source=one(gsm,'!Sample_source_name_ch1').casefold()
        if acc=='GSE103174':
            require(re.fullmatch(r'REPOC-\d+',title,re.I) is not None,'Unexpected REPOC sample code format')
            donor='REPOC-'+str(int(title.split('-')[-1]))
            require(source=='fresh lung tissue','Unexpected COPD tissue source')
            d=one(gsm,'copd').casefold();group=one(gsm,'group').upper()
            require(d in ('yes','no') and group in ('CS','FS','NS','S'),'Unrecognized COPD labels')
            case=d=='yes';require(case==(group in ('CS','FS')),'COPD case and study group disagree')
            groups[group]+=1;stage=''
        else:
            require(re.fullmatch(r'KH\d+',title,re.I) is not None,'Unexpected KH sample code format')
            donor='KH'+str(int(title[2:]))
            tissue=one(gsm,'tissue').casefold()
            require(tissue in ('primary lung tumor','normal lung'),'Unknown LUAD tissue')
            case=tissue=='primary lung tumor';group='primary_tumor' if case else 'normal'
            if case:
                require(source=='frozen tissue of primary lung tumors','LUAD tumor source disagrees')
                stage=one(gsm,'pathological stage').upper();require(stage in ('IA','IB','II'),'Unexpected primary tumor stage')
                eqfield(gsm,'pstage iorii','I' if stage in ('IA','IB') else 'II');stages[stage]+=1
            else:
                require(re.fullmatch(r'frozen normal lung tissue(?: for kh\d+)?',source) is not None,'LUAD normal source disagrees')
                stage=''
            groups[group]+=1
        rows.append(dict(cohort=acc,gsm=gsm,study_sample_code=title,normalized_code=donor,group=group,stage=stage,disease_subject=case))
    selected=[r for r in rows if r['disease_subject']]
    require(len(selected)==EXPECTED[acc][1] and len({r['normalized_code'] for r in selected})==len(selected),'Unexpected case count or repeated disease study code')
    require(len(selected)>=25,'Too few disease subjects')
    if acc=='GSE103174':require(groups==Counter({'CS':23,'FS':14,'NS':10,'S':6}),'COPD study-group counts differ')
    else:require(stages==Counter({'IA':114,'IB':54,'II':58}),'LUAD stage counts differ')
    return np.array([r['disease_subject'] for r in rows],dtype=bool),rows,dict(groups),dict(stages)

def normalize_ranks(x):
    require(x.ndim==2 and x.shape[1]>=2 and np.isfinite(x).all(),'Invalid rank input')
    r=rankdata(x,axis=1,method='average').astype(np.float64)
    r-=r.mean(axis=1,keepdims=True)
    denom=np.linalg.norm(r,axis=1)
    require(np.all(denom>0),'Constant ranked gene')
    return r/denom[:,None]

def score(r,ids):
    # Sum all off-diagonal entries of the Spearman matrix divided by n(n-1).
    n=len(ids);require(n>=2,'Two genes required')
    v=r[ids].sum(axis=0)
    return float((v@v-n)/(n*(n-1)))

def validate_core(r,genes,strata,core,seed,draws=DRAWS):
    idx={g:i for i,g in enumerate(genes)}
    ids=np.array(sorted(idx[g] for g in core if g in idx),dtype=int)
    pools=defaultdict(list)
    for i,g in enumerate(genes):pools[strata[g]].append(i)
    need=Counter(strata[genes[i]] for i in ids)
    ordered=[(k,np.array(pools[k],dtype=int),n) for k,n in sorted(need.items())]
    require(all(len(pool)>=n for k,pool,n in ordered),'Null pool smaller than core stratum')
    fixed=sum(n for k,pool,n in ordered if len(pool)==n)
    expect=sum(n*n/len(pool) for k,pool,n in ordered)
    obs=score(r,ids);corr=r[ids]@r[ids].T
    pos=float(np.mean(corr[np.triu_indices(len(ids),k=1)]>TOL))
    rng=np.random.default_rng(seed)
    scores=np.empty(draws);overlaps=np.empty(draws,dtype=int)
    flags=np.zeros(len(genes),dtype=bool);flags[ids]=True
    for j in range(draws):
        v=np.concatenate([pool if len(pool)==n else rng.choice(pool,size=n,replace=False) for k,pool,n in ordered])
        scores[j]=score(r,v);overlaps[j]=np.count_nonzero(flags[v])
    p=(1+np.count_nonzero(scores>=obs-TOL))/(draws+1)
    median=float(np.median(scores));upper=float(np.quantile(scores,.95))
    return dict(observed=obs,positive_pair_fraction=pos,null_median=median,null_q95=upper,delta_vs_null_median=obs-median,empirical_p=float(p),effective_p=float(p if obs>0 and fixed<len(ids) else 1.),draws=draws,matched_strata=len(ordered),fixed_slots=fixed,movable_slots=len(ids)-fixed,expected_core_overlap=expect,mean_null_core_overlap=float(overlaps.mean()),distinct_from_observed_fraction=float(np.mean(overlaps<len(ids))),null_ge_observed=int(np.count_nonzero(scores>=obs-TOL))),scores,overlaps,[dict(stratum=k,required=n,pool_size=len(pool),fixed=(len(pool)==n)) for k,pool,n in ordered]

def holm(pvalues):
    keys=sorted(pvalues,key=lambda k:(pvalues[k],k));m=len(keys);running=0.;out={}
    for i,k in enumerate(keys):
        running=max(running,min(1.,(m-i)*pvalues[k]));out[k]=running
    return out

def run(args):
    a=Path(args.step07a).resolve();b=Path(args.step07b).resolve()
    ref=Path(args.reference_dir).resolve() if args.reference_dir else b.parents[2]/'References'
    bg,core=H.verify_a(a)
    loc,coverage=verify_b(b,ref)
    require(len({v['stratum'] for v in bg.values()})==77,'Frozen stratum count differs')
    out=ROOT/'Results'/'Step07C'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    local=out/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    cohort_rows=[];results=[];null_rows=[];stratum_rows=[];membership=[];gene_rows=[]
    for ci,acc in enumerate(COHORTS):
        g,s,x,md=read_cohort(loc,acc,bg,core,coverage)
        try:
            case,rows,groups,stages=select_disease(acc,s,md)
        except ValueError as exc:
            # No substitute cohorts or expression-based label inference.
            status='metadata_gate_failed: '+str(exc);print(acc,status,flush=True)
            cohort_rows.append(dict(cohort=acc,status=status,arrays=len(s),disease_subjects=0,eligible_background=0,unique_disease_codes_verified=False,group_counts='',stage_counts='',cross_study_donor_overlap_verified=False))
            for k in MODULES:
                results.append(dict(cohort=acc,community=k,core_size=SIZES[k],covered=None,coverage=None,disease_subjects=None,status=status,effective_p=1.))
            continue
        membership.extend(rows);y=x[:,case];keep=np.ptp(y,axis=1)>0
        gg=list(g[keep]);r=normalize_ranks(y[keep]);strata={i:bg[i]['stratum'] for i in gg}
        cohort_rows.append(dict(cohort=acc,status='metadata_and_variance_audited',arrays=len(s),disease_subjects=int(case.sum()),eligible_background=len(gg),unique_disease_codes_verified=True,group_counts=json.dumps(groups,sort_keys=True),stage_counts=json.dumps(stages,sort_keys=True),cross_study_donor_overlap_verified=False))
        array_genes=set(g)
        for h in sorted(bg):gene_rows.append(dict(cohort=acc,hgnc_id=h,eligible_disease=h in strata,eligible_all_arrays=h in array_genes,stratum=bg[h]['stratum']))
        print(acc,'disease subjects',int(case.sum()),'eligible shared background',len(gg),'/',len(bg),flush=True)
        for k in MODULES:
            n=len(core[k]&set(gg));cov=n/SIZES[k];seed=BASE_SEED+1000*ci+k
            row=dict(cohort=acc,community=k,core_size=SIZES[k],covered=n,coverage=cov,disease_subjects=int(case.sum()),status='tested' if cov>=.8 else 'coverage_gate_failed',effective_p=1.,seed=seed)
            if cov>=.8:
                met,ns,ol,st=validate_core(r,gg,strata,core[k],seed)
                row.update(met)
                if met['movable_slots']==0:row['status']='null_immobile'
                null_rows.extend(dict(cohort=acc,community=k,draw=j+1,mean_signed_spearman=float(v),core_overlap=int(ol[j])) for j,v in enumerate(ns))
                stratum_rows.extend(dict(cohort=acc,community=k,**v) for v in st)
                print(' ',k,'coverage',n,'/',SIZES[k],'rho',round(met['observed'],6),'p',met['empirical_p'],'movable',met['movable_slots'],flush=True)
            else:print(' ',k,'coverage gate failed',n,'/',SIZES[k],flush=True)
            results.append(row)
    index={(r['cohort'],r['community']):r for r in results}
    raw={k:max(index[(a,k)]['effective_p'] for a in COHORTS) for k in MODULES}
    corrected=holm(raw);joint=[]
    for k in MODULES:
        c,l=[index[(a,k)] for a in COHORTS]
        joint.append(dict(community=k,core_size=SIZES[k],COPD_status=c['status'],LUAD_status=l['status'],COPD_effective_p=c['effective_p'],LUAD_effective_p=l['effective_p'],conjunction_p=raw[k],holm_p=corrected[k],supported=corrected[k]<=.05))
        print('Module',k,'joint p',raw[k],'Holm',corrected[k],'supported',corrected[k]<=.05,flush=True)
    fields=['cohort','community','core_size','covered','coverage','disease_subjects','status','seed','observed','positive_pair_fraction','null_median','null_q95','delta_vs_null_median','empirical_p','effective_p','draws','matched_strata','fixed_slots','movable_slots','expected_core_overlap','mean_null_core_overlap','distinct_from_observed_fraction','null_ge_observed']
    B.csvwrite(out/'cohort_qc.csv',cohort_rows)
    B.csvwrite(out/'module_coherence.csv',results,fields)
    B.csvwrite(out/'cross_cohort_conjunction.csv',joint)
    B.csvwrite(out/'matched_null_strata.csv',stratum_rows,['cohort','community','stratum','required','pool_size','fixed'])
    B.csvwrite(out/'null_draws.csv',null_rows,['cohort','community','draw','mean_signed_spearman','core_overlap'])
    B.csvwrite(local/'sample_membership.csv',membership,['cohort','gsm','study_sample_code','normalized_code','group','stage','disease_subject'])
    B.csvwrite(local/'disease_gene_coverage.csv',gene_rows,['cohort','hgnc_id','eligible_disease','eligible_all_arrays','stratum'])
    B.jwrite(out/'local_artifact_sha256.json',{p.name:B.sha(p) for p in sorted(local.iterdir())})
    B.jwrite(out/'frozen_config.json',dict(script_sha256=B.sha(__file__),Step07A_review_sha256=H.PIN,Step07B_review_sha256=PIN_B,modules=SIZES,cohorts=list(COHORTS),base_seed=BASE_SEED,seed_rule='base+1000*cohort_index+community',rng='NumPy PCG64',draws_per_test=DRAWS,minimum_disease_subjects=25,minimum_coverage=.8,statistic='mean signed Spearman across all unique covered-core pairs, average ranks',null='uniform sampling without replacement within joint degree/component size strata, original core eligible',upper_tail_tolerance=TOL,conjunction='max effective p; p=1 for untestable or nonpositive observed coherence',correction='Holm across fixed four cores',alpha=.05,cohort_choice_post_enrichment=True,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__))
    status='HELDOUT_MODULE_COHERENCE_COMPLETE_REVIEW_REQUIRED'
    B.jwrite(out/'summary.json',dict(status=status,modules=4,cohort_tests=8,tests_with_draws=sum('draws' in r for r in results),supported_modules=[r['community'] for r in joint if r['supported']],cross_study_donor_overlap_verified=False,causal_or_disease_specific_claim_supported=False))
    pub=sorted(p for p in out.iterdir() if p.is_file())
    B.jwrite(out/'output_sha256.json',{p.name:B.sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step07C_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    print('Status:',status);print('Review:',out/'Step07C_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')

def main():
    p=argparse.ArgumentParser();p.add_argument('--step07a',required=True);p.add_argument('--step07b',required=True);p.add_argument('--reference-dir',help='If moved, exact original Step07B References directory');run(p.parse_args())
if __name__=='__main__':main()
