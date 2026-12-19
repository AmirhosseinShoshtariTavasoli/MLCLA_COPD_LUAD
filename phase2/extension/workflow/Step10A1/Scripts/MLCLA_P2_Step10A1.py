"""Fixed-module COPD donor-mapped subset sensitivity; no module refitting or new cohort."""
import argparse, csv, hashlib, json, math, sys, zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import scipy
import MLCLA_P2_Step10A as A
import MLCLA_P2_Step09C as C
import MLCLA_P2_Step09D as D

ROOT=Path(__file__).resolve().parents[1]
PIN10A='78d779c2f6fc76ff7ab3f076e2748526213e7a97510dd95967bd373e16c0f27b'
PIN10A_SCRIPT='4bec13048f0fc14a9e89a8018013dbe5a3474ada3d00d5760540e5b134e43202'
PIN09D_SCRIPT='3ed7c731c35c3453ed963ce802e2a80cff6819565cb9cf7b213a9cc285fc945a'
PKG_HASH='528b786d3a8324a3e4911caed92a61d63fd9167433d8275fd5de181f43d9a212'
KEY=A.CO; CORE=C.CORE
COUNTS={12:41,28:56,34:32,64:36}
MAPPED=(111,56); FULL=(144,91)
DRAWS=9999; SENS_DRAWS=4999; SEED=2026121910; SENS_SEED=2026121911
require=A.require; B=C.B

def check_review(run):
    bundle=ROOT/'Data'/'Step10A_review_bundle.zip'
    require(A.sha(bundle)==PIN10A==A.sha(run/bundle.name),'Step10A review archive differs')
    require(A.sha(A.__file__)==PIN10A_SCRIPT,'Original Step10A source changed')
    with zipfile.ZipFile(bundle) as z:
        mm=json.loads(z.read('output_sha256.json'))
        require(len(mm)==4 and A.sha(run/'output_sha256.json')==A.digest(z.read('output_sha256.json')),'Step10A manifest differs')
        require(all(A.digest(z.read(n))==h==A.sha(run/n) for n,h in mm.items()),'Step10A report differs')
        r={n:json.loads(z.read(n)) for n in mm}
    cfg=r['frozen_config.json'];s=r['summary.json'];src=r['source_manifest.json']
    require(cfg['script_sha256']==PIN10A_SCRIPT and cfg['baseline_reviews']==A.PINS and cfg['core_sizes']=={str(k):n for k,n in CORE.items()},'Step10A configuration changed')
    require(s['status']=='IDENTITY_AUDIT_COMPLETE_AUTHOR_REVIEW_REQUIRED' and s['no_expression_read'] and not s['biological_effects_computed'] and not s['frozen_cores_changed'],'Step10A outcome-blind gate differs')
    co=s['primary_COPD']
    require(co['status_counts']=={'matched':167,'missing_tissue':68} and (co['matched_case'],co['matched_control'])==MAPPED and (co['distinct_case_donors'],co['distinct_control_donors'])==MAPPED and not co['full_mapping'] and co['repeated_mapped_donors']==co['cross_group_mapped_donors']==0,'Primary COPD identity result differs')
    require(s['LUAD']['provided_crosswalk'] is False and s['LUAD']['candidate_pairs']==30 and s['LUAD']['status']=='TITLE_PAIRING_ONLY_NO_INDEPENDENT_CROSSWALK','LUAD status changed')
    require(src['status']=='PARSED_PUBLIC_LGRC_METADATA_AUTHOR_REVIEW_REQUIRED' and src['acquisition'] in A.URLS and src['version']==A.VERSION and src['archive_sha256']==PKG_HASH and src['row_counts']=={'meta':254,'expr.meta':229},'Public source provenance differs')
    local=run/'LOCAL_ONLY'
    lm=r['local_artifact_sha256.json']
    require(len(lm)==6 and all(A.sha(local/n)==h for n,h in lm.items()),'Step10A private artifacts changed')
    return r,local

def recheck_description(pairs,metadata):
    # Step07B metadata_table stores noncharacteristic headers with leading !.
    # Preserve the original parser bytes; normalize only the documented
    # description-field alias in this explicitly labeled amendment.
    corrected=[];changed=0
    for r in metadata:
        x=dict(r)
        if x['metadata_field'].strip().casefold()=='!sample_description':
            x['metadata_field']='sample_description';changed+=1
        corrected.append(x)
    before=A.summarize_luad(A.audit_luad(pairs,metadata),False)
    rows=A.audit_luad(pairs,corrected)
    after=A.summarize_luad(rows,False)
    return rows,dict(amendment='normalize exact !Sample_description to sample_description; no pairing or membership change',
                     renamed_description_field_rows=changed,original=before,corrected=after,
                     independent_crosswalk_verified=False)

def replay_source(args,record,oldloc,local):
    archive=args.lgrc_archive
    if archive is None:archive=args.step10a.parents[2]/'References'/A.ARCHIVE
    src=record['source_manifest.json']
    require(archive.is_file() and A.sha(archive)==PKG_HASH==src['archive_sha256'] and archive.stat().st_size==src['archive_bytes'],'Pinned public LGRC source archive missing/changed')
    source=local/'source_reparse';source.mkdir()
    records,info=A.extract_source(archive,source)
    require(all(info[k]==src[k] for k in ('archive_sha256','archive_bytes','version','row_counts','metadata_sha256')),'LGRC source metadata replay differs')
    require(records==A.readcsv(oldloc/'lgrc_metadata_identity_only.csv'),'LGRC subject crosswalk replay differs')
    cohorts,metadata_hashes=A.pinned_inputs(args.step09b)
    require(metadata_hashes==record['frozen_config.json']['private_metadata_input_sha256'],'Step10A metadata inputs differ')
    idx=A.index_lgrc(records);details={}
    for key,summary_key in ((A.CO,'primary_COPD'),(A.SEC,'secondary_COPD')):
        details[key]=A.audit_copd(cohorts[key][1],idx)
        require(details[key]==A.readcsv(oldloc/f'{key}_identity_audit.csv'),'Pinned specimen crosswalk replay differs')
        require(A.summarize_copd(details[key])==record['summary.json'][summary_key],'Pinned mapped donor aggregate differs')
    cross={r['donor'] for r in details[A.CO] if r['donor']}&{r['donor'] for r in details[A.SEC] if r['donor']}
    require(len(cross)==record['summary.json']['matched_donor_overlap_between_platforms']==0,'Mapped cross-platform overlap differs')
    _,_,p,md=cohorts[A.LU]
    rows,corr=recheck_description(p,md)
    require(corr['original']==record['summary.json']['LUAD'],'Original LUAD parser replay differs')
    A.writecsv(local/'GSE43458_pair_audit_corrected.csv',rows,['pair_code','case_gsm','control_gsm','case_description','control_description','case_donor','control_donor','pair_status'])
    return details[A.CO],corr,info

def restrict_groups(mats,samples,details,expected=MAPPED):
    keyed={r['gsm']:r for r in details}
    require(len(keyed)==len(details)==sum(len(rr) for rr in samples) and set(keyed)=={r['gsm'] for rr in samples for r in rr},'Donor-map membership differs from frozen analysis')
    take=[];all_donors=[];selected=[];omitted=[]
    for group,rr in zip(('case','control'),samples):
        keep=[];skip=[]
        for i,r in enumerate(rr):
            d=keyed[r['gsm']]
            require(d['group']==group==r['group'] and d['specimen']==r['specimen'],'Mapped specimen/group differs')
            if d['status']=='matched':
                require(bool(d['donor']),'Matched row lacks source donor')
                keep.append(i);all_donors.append(d['donor'])
            else:
                require(d['status']=='missing_tissue','Unexpected crosswalk conflict requires stop')
                skip.append(i)
        take.append(np.array(keep,dtype=int));selected.append([rr[i] for i in keep]);omitted.append([rr[i] for i in skip])
    require(tuple(map(len,take))==tuple(expected) and min(expected)>=25 and len(all_donors)==len(set(all_donors)),'Unique donor or frozen group gate failed')
    return [x[:,i] for x,i in zip(mats,take)],selected,omitted

def covariate_selection(selected,omitted):
    # Descriptive, not a significance test for missingness or causal adjustment.
    # The source cohort's original Step09C covariate parser is retained exactly.
    out=[]
    for group,yes,no in zip(('case','control'),selected,omitted):
        for label,rr in [('donor_mapped',yes),('unmapped',no)]:
            v=np.asarray([C.covariates(r) for r in rr],float).reshape(-1,3)
            age=v[:,0][np.isfinite(v[:,0])]
            out.append(dict(group=group,mapping=label,n=len(rr),
                 age_available=len(age),age_mean=float(age.mean()) if len(age) else None,
                 age_sd=float(age.std(ddof=1)) if len(age)>1 else None,
                 sex_available=int(np.isfinite(v[:,1]).sum()),female=int((v[:,1]==0).sum()),male=int((v[:,1]==1).sum()),
                 smoking_available=int(np.isfinite(v[:,2]).sum()),never_smoking=int((v[:,2]==0).sum()),ever_smoking=int((v[:,2]==1).sum())))
    return out

def verify_membership(run09c,modules):
    prior=B.csvread(run09c/'tested_gene_coverage.csv')
    old={(int(r['community']),r['hgnc_id']) for r in prior if r['cohort']==KEY}
    require(old=={(k,g) for k,gg in modules.items() for g in gg} and len(old)==sum(COUNTS.values()),'Prior tested gene identities changed')
    require({k:len(v) for k,v in modules.items()}==COUNTS,'Frozen cohort gene counts changed')

def coverage_rows(x,y,modules,idxs):
    out=[]
    for k,ix in zip(CORE,idxs):
        okx=np.ptp(x[ix],axis=1)>0;oky=np.ptp(y[ix],axis=1)>0
        out.append(dict(community=k,original_core_size=CORE[k],fixed_tested_genes=len(modules[k]),case_variable_genes=int(okx.sum()),control_variable_genes=int(oky.sum()),
                  common_variable_genes=int((okx&oky).sum()),fixed_panel_eligible=bool(okx.all() and oky.all()),gene_membership_sha256=A.digest(('\n'.join(sorted(modules[k]))+'\n').encode())))
    return out

def effect_rows(x,y,idxs,modules,pm,boot):
    a,b=C.observed(x,idxs),C.observed(y,idxs);rows=[]
    for j,k in enumerate(CORE):
        old=pm[KEY,k];est=C.inference(a[j]-b[j],boot[:,j])
        rows.append(dict(cohort=KEY,community=k,analysis='donor_mapped_subset_exploratory_sensitivity',n_case=x.shape[1],n_control=y.shape[1],
                        original_core_size=CORE[k],covered_genes=len(modules[k]),case_coherence=C.clean_float(a[j]),control_coherence=C.clean_float(b[j]),
                        original_full_delta=float(old['estimate']),original_full_holm_p=float(old['holm_p']),
                        same_direction=bool(np.isfinite(a[j]-b[j]) and np.sign(a[j]-b[j])==np.sign(float(old['estimate']))),
                        difference_from_original_full_delta=C.clean_float(a[j]-b[j]-float(old['estimate'])),**est))
    for r,q in zip(rows,C.holm([r['p_centered'] for r in rows])):
        r.update(exploratory_holm_p=float(q),passes_exploratory_holm=bool(r['status']=='ESTIMATED' and q<=.05))
    return rows

def save_public(out,local,summary,config):
    A.jwrite(out/'summary.json',summary);A.jwrite(out/'frozen_config.json',config)
    A.jwrite(out/'local_artifact_sha256.json',{p.relative_to(local).as_posix():A.sha(p) for p in sorted(local.rglob('*')) if p.is_file()})
    A.jwrite(out/'output_sha256.json',{p.name:A.sha(p) for p in sorted(out.iterdir()) if p.is_file()})
    bundle=out/'Step10A1_review_bundle.zip'
    with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.is_file() and p!=bundle:z.write(p,p.name)
    print('STATUS:',summary['status']);print('Review:',bundle);print('Send review ZIP and aggregate terminal output only. Keep LOCAL_ONLY private.')

def run(args):
    record,oldloc=check_review(args.step10a)
    # Pin all prior executable files that supply estimation logic.
    require(A.sha(C.__file__)==D.SCRIPT_PIN and A.sha(D.__file__)==PIN09D_SCRIPT,'Estimator source mismatch')
    out=ROOT/'Results'/'Step10A1'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    local=out/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    details,corr,source=replay_source(args,record,oldloc,local)
    A.jwrite(out/'luad_description_amendment.json',corr)
    print('Step10A source and selected donor mappings replayed; 111 + 56 unique mapped COPD/control donors.',flush=True)
    print('LUAD corrected description counts:',corr['corrected']['case_description_counts'],corr['corrected']['control_description_counts'],flush=True)
    config=dict(script_sha256=A.sha(__file__),step10a_review_sha256=PIN10A,step10a_script_sha256=PIN10A_SCRIPT,step09c_review_sha256=D.PIN,step09c_script_sha256=D.SCRIPT_PIN,
        step09d_script_sha256=PIN09D_SCRIPT,step09b_review_sha256=C.PIN,step07a_review_sha256=C.H.PIN,source_archive_sha256=PKG_HASH,
        fixed_core_sizes=CORE,fixed_tested_genes=COUNTS,group_sizes=MAPPED,full_group_sizes=FULL,
        bootstrap_draws=DRAWS,covariate_draws=SENS_DRAWS,seed=SEED,covariate_seed=SENS_SEED,valid_draw_fraction=.99,
        multiplicity='exploratory distinct 4-test Holm family; unestimable p=1; original eight-test family preserved',
        analysis_scope='retrospective donor-mapped subset sensitivity; same original 09C genes; no independent replication',
        python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__)
    summary=dict(status='IDENTITY_AMENDMENT_CONFLICT_STOP_AND_REVIEW',original_full_inference_replaced=False,
        frozen_cores_changed=False,original_tested_genes_changed=False,independent_replication=False,raw_expression_exported=False,
        luad_independence_verified=False,technical_replicates_verified=False,cross_study_independence_verified=False,
        matched_case=MAPPED[0],matched_control=MAPPED[1],mapped_donor_identity_source='Public versioned LGRC tissue-to-subject mapping; unresolved specimens excluded')
    if corr['corrected']['description_conflicting_pairs']:
        save_public(out,local,summary,config);return
    bg,core=C.H.verify_a(args.step07a)
    loc,inv,cv=C.verify(args.step09b,args.reference_dir)
    pm,_,_=D.verify(args.step09c)
    mats,samples,modules,idxs=C.load_cohort(loc,KEY,bg,core,inv,cv)
    require(tuple(x.shape[1] for x in mats)==FULL,'Frozen full sample count differs')
    verify_membership(args.step09c,modules)
    a,b=[C.observed(x,idxs) for x in mats]
    for j,k in enumerate(CORE):
        p=pm[KEY,k];D.close(a[j],p['case_coherence'],'Full-cohort case replay differs');D.close(b[j],p['control_coherence'],'Full-cohort control replay differs');D.close(a[j]-b[j],p['estimate'],'Full-cohort effect replay differs')
    print('Full COPD effects and original eight-test bootstrap summaries replayed; all four fixed gene panels verified.',flush=True)
    (x,y),selected,omitted=restrict_groups(mats,samples,details)
    covrows=covariate_selection(selected,omitted);B.csvwrite(out/'mapping_selection_covariates.csv',covrows)
    coverage=coverage_rows(x,y,modules,idxs);B.csvwrite(out/'fixed_panel_coverage.csv',coverage)
    print('Fixed gene panel eligibility:',[r['fixed_panel_eligible'] for r in coverage],flush=True)
    # Original panels retained even if a subset gene becomes constant. Such
    # modules remain in family as unestimable; no selective gene deletion.
    boot=C.boot_primary(x,y,idxs,False,DRAWS,SEED,progress=True)
    rows=effect_rows(x,y,idxs,modules,pm,boot)
    for r,gate in zip(rows,coverage):
        require(gate['fixed_panel_eligible'] or r['status']!='ESTIMATED','Invalid constant panel promoted')
    B.csvwrite(out/'donor_mapped_differential_coherence.csv',rows)
    np.savez_compressed(local/'donor_subset_aggregate_draws.npz',draws=boot,community=np.array(list(CORE)))
    covgate,cs,info=C.sensitivity_gate(selected)
    covout=[]
    if covgate is not None:
        obs,sb=C.sensitivity(x[:,covgate[0]],y[:,covgate[1]],*cs,idxs,SENS_DRAWS,SENS_SEED,progress=True)
        for i,typ in enumerate(('same_mapped_complete_covariate_subset_unadjusted','age_sex_ever_smoking_adjusted')):
            for j,k in enumerate(CORE):
                covout.append(dict(community=k,analysis=typ,n_case=len(covgate[0]),n_control=len(covgate[1]),covered_genes=len(modules[k]),**C.inference(obs[i,j],sb[:,i,j],False)))
        np.savez_compressed(local/'mapped_covariate_aggregate_draws.npz',draws=sb,community=np.array(list(CORE)))
    B.csvwrite(out/'mapped_covariate_sensitivity.csv',covout,['community','analysis','n_case','n_control','covered_genes',*list(C.inference(0.,np.zeros(1),False))])
    A.jwrite(out/'mapped_covariate_gate.json',info)
    summary.update(status='DONOR_MAPPED_SENSITIVITY_COMPLETE_REVIEW_REQUIRED' if all(r['status']=='ESTIMATED' for r in rows) else 'DONOR_MAPPED_SENSITIVITY_PARTIAL_REVIEW_REQUIRED',
        estimated=sum(r['status']=='ESTIMATED' for r in rows),family=4,exploratory_holm_supported=sum(r['passes_exploratory_holm'] for r in rows),
        original_primary_family=8,covariate_sensitivity_status=info['status'],covariate_sensitivity_estimated=sum(r['status']=='ESTIMATED' for r in covout),
        source_reparse_verified=True,missing_case=FULL[0]-MAPPED[0],missing_control=FULL[1]-MAPPED[1],
        limitations=['Same COPD cohort after source-based donor mapping; not independent replication.', 'Unequal mapping coverage and nonrandom missingness may change the represented population; mapped/unmapped covariate summaries are descriptive.', 'Original four gene panels held fixed; constant panels not repaired by dropping genes.', 'Approximate centered bootstrap, pointwise intervals; four-test exploratory family not a replacement for original eight-test primary family.', 'Technical replicate processing, confounding and between-study donor overlap remain unverified. LUAD still title-linked only; description amendment does not validate donor links.'])
    for r in rows:print('M'+str(r['community']),'full delta',r['original_full_delta'],'mapped delta',r['estimate'],'Holm (exploratory)',r['exploratory_holm_p'],'same direction',r['same_direction'],flush=True)
    print('Covariate sensitivity:',info['status'],flush=True)
    save_public(out,local,summary,config)

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('step10a','step09b','step09c','step07a','reference-dir'):p.add_argument('--'+n,required=True,type=lambda s:Path(s).resolve())
    p.add_argument('--lgrc-archive',type=lambda s:Path(s).resolve(),help='Optional exact pinned archive path; defaults to Step10A References')
    run(p.parse_args(argv))
if __name__=='__main__':main()
