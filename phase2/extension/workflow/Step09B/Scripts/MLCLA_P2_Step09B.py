"""Audit new disease/control sources; no differential coherence or module selection."""
import argparse, csv, gzip, json, os, re, urllib.request, zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlparse
import numpy as np
import MLCLA_P2_Step07B_Fix1 as H

B=H.B; A=H.A; require=B.require; ROOT=Path(__file__).resolve().parents[1]
PIN09A='84038f4c9c821d41b3d0ce75f79bc9a28a528e713ff0a73b78248c2ab9a9f5c6'
PIN04C='9c9e8e189c024a2094bf18d4ab186333fb1732d9ce10da58f3ced1618dc33655'
PIN07B='2d2b9bd9cda625311afa305d4a2b17eba31bbe2d725a44d8e058bcf712f74dca'
COHORTS=[('GSE47460','GPL14550',429),('GSE47460','GPL6480',153),('GSE10072','GPL96',107)]
MIN_N=25; MIN_COVER=.8
MISSING=H.MISSING|{'unknown','not reported','not recorded','--','n.a.','missing','undetermined'}
def verified_review(run,stem,pin):
    pack=ROOT/'Data'/(stem+'_review_bundle.zip')
    require(B.sha(pack)==pin==B.sha(run/pack.name),stem+' review ZIP mismatch')
    with zipfile.ZipFile(pack) as z:
        mm=json.loads(z.read('output_sha256.json'))
        require(B.sha(run/'output_sha256.json')==B.digest(z.read('output_sha256.json')),stem+' manifest mismatch')
        for n,h in mm.items(): require(B.sha(run/n)==h==B.digest(z.read(n)),stem+' report differs: '+n)
        return {n:json.loads(z.read(n)) for n in mm if n.endswith('.json')}

def previous_accessions(p04c,p07b):
    verified_review(p04c,'Step04C',PIN04C)
    old=verified_review(p07b,'Step07B',PIN07B)['local_artifact_sha256.json']
    # Step04C local manifest is not anchored by the public review. Verify local consistency,
    # label scope explicitly. This check is not independent proof of donor disjointness.
    loc=p04c/'LOCAL_ONLY'; lm=B.jread(loc/'local_artifact_sha256.json')
    result={}
    files={'GSE38974':'copd_subject_map.csv',**{a:a+'_sample_metadata.csv' for a in ('GSE32863','GSE19804','GSE76925','GSE57148')}}
    for a,n in files.items():
        p=loc/n; require(B.sha(p)==lm[n],'Step04C local metadata differs: '+n)
        rr=B.csvread(p); keys=('mrna','mirna') if a=='GSE38974' else ('accession',)
        result[a]={r[k].upper() for r in rr for k in keys if re.fullmatch(r'GSM\d+',r[k],re.I)}
        require(bool(result[a]),'Empty prior accession set: '+a)
    for a in ('GSE103174','GSE31210'):
        n=a+'_metadata_long.csv';p=p07b/'LOCAL_ONLY'/n
        require(B.sha(p)==old[n],'Step07B metadata mismatch: '+n)
        result[a]={r['gsm'] for r in B.csvread(p)}; require(bool(result[a]),'Empty prior holdout')
    return result

def matrix_url(acc,platform):
    name=f'{acc}-{platform}_series_matrix.txt.gz' if acc=='GSE47460' else f'{acc}_series_matrix.txt.gz'
    return H.BASE+f'series/{H.bucket(acc)}/{acc}/matrix/{name}'

def download_matrix(ref,acc,platform):
    url=matrix_url(acc,platform);p=ref/url.rsplit('/',1)[1];record=ref/(p.name+'.provenance.json')
    if record.exists():
        r=B.jread(record); require(p.exists() and B.sha(p)==r['sha256'] and r['url']==url,'Cached matrix mismatch')
        return p,r
    final=None
    if not p.exists():
        tmp=p.with_name(p.name+'.partial')
        try:
            print('Downloading',p.name,flush=True)
            req=urllib.request.Request(url,headers={'User-Agent':'MLCLA-Net reproducibility analysis/2'})
            with urllib.request.urlopen(req,timeout=120) as res,tmp.open('wb') as f:
                final=res.geturl(); u=urlparse(final)
                require(u.scheme=='https' and u.hostname=='ftp.ncbi.nlm.nih.gov','Unexpected matrix redirect')
                total=0
                while data:=res.read(1024*1024):
                    total+=len(data);require(total<=550*1024*1024,'Unexpected matrix compressed size');f.write(data)
            with gzip.open(tmp,'rb') as f:require(bool(f.read(256)),'Empty matrix')
            os.replace(tmp,p)
        except Exception:
            tmp.unlink(missing_ok=True);raise
    with gzip.open(p,'rb') as f:require(bool(f.read(256)),'Empty matrix')
    r=dict(filename=p.name,url=url,final_url=final,acquisition='official_https_download' if final else 'manual_file_not_server_verified',sha256=B.sha(p),bytes=p.stat().st_size,acquired_utc=datetime.now(timezone.utc).isoformat())
    B.jwrite(record,r);return p,r

def matrix_n(p):
    with gzip.open(p,'rt',encoding='utf-8-sig',errors='strict',newline='') as f:
        for line in f:
            if line.strip().lower()=='!series_matrix_table_begin':
                hdr=next(csv.reader([next(f)],delimiter='\t')); n=len(hdr)-1
                require(hdr[0]=='ID_REF' and 1<=n<=1000,'Invalid array header')
                return n
    raise ValueError('Missing matrix header')

def clean(x):return H.norm(x.strip())
def useful(x):return x.strip().casefold() not in MISSING
def one(d,keys):
    vals={x.strip() for k in keys for x in d.get(k,[]) if useful(x)}
    return next(iter(vals)) if len(vals)==1 else ''
def field_map(metadata):
    md=defaultdict(lambda:defaultdict(list))
    for r in metadata:md[r['gsm']][clean(r['metadata_field'])].append(r['value'])
    return md

COPD_DIAG={'chronic_obstructive_lung_disease':'case','chronic_obstructive_pulmonary_disease':'case','copd':'case','control':'control','interstitial_lung_disease':'other','ild':'other'}
COVARS={'age':('age','age_at_diagnosis','age_years'),'sex':('sex','gender'),'smoking':('smoker','smoking_status','cigarette_smoking_status','smoking'),'batch':('batch','array_batch','processing_batch','scan_batch','batch_id'),'stage':('gold_stage','stage','tumor_stage','pathologic_stage')}
DONOR_KEYS=('donor_id','subject_id','patient_id','participant_id','donor','subject','patient','ltrc_subject_id')
def label_sample(acc,gsm,d):
    t=one(d,('sample_title',));source=clean(one(d,('sample_source_name_ch1',)))
    cov={k:one(d,v) for k,v in COVARS.items()}
    explicit=one(d,DONOR_KEYS)
    group='unresolved';specimen='';code='';reason='unrecognized_or_conflicting_labels';basis=''
    if acc=='GSE47460':
        diagnosis=clean(one(d,('disease_state',)))
        # GEO documents title: LT, six-digit tissue label, lobe, disease suffix.
        m=re.fullmatch(r'LT(\d{6})([A-Z]{1,4})_(COPD|CTRL|ILD)',t,re.I)
        if m:
            specimen='LT'+m[1]+m[2].upper();code='LT'+m[1]
            expect={'COPD':'case','CTRL':'control','ILD':'other'}[m[3].upper()]
            if COPD_DIAG.get(diagnosis)==expect and source=='flash_frozen_whole_lung':
                group=expect;reason='concordant_disease_state_title_source'
        basis='explicit_donor' if explicit else 'LTRC_tissue_label_candidate_not_verified_donor'
    else:
        # Exact tumor/non-involved title and tissue field must agree.
        m=re.fullmatch(r'(Lung Tumor|Normal Lung)[_ ]+(GT\d+)',t,re.I)
        if m:
            code=m[2].upper();specimen=t
            case=m[1].casefold()=='lung tumor'
            sources={'lung_tumor_tissue','lung_tumor','tumor_lung_tissue','tumor_tissue'} if case else {'normal_lung_tissue','normal_lung','non_involved_lung_tissue','noninvolved_lung_tissue'}
            if source in sources:
                group='case' if case else 'control';reason='concordant_title_tissue_source'
        basis='GT_title_pair_candidate_not_independent_crosswalk'
    return dict(gsm=gsm,group=group,reason=reason,title=t,specimen=specimen,code=code,explicit_donor=explicit,key_basis=basis,**cov)

def pairs_and_groups(acc,rows):
    # Repeated tissue code is not independent donor evidence. For COPD flag, do not collapse.
    by=defaultdict(list)
    for r in rows:
        key=(r['explicit_donor'] or r['code']) if acc=='GSE47460' else r['code']
        if key:by[key].append(r)
    counts=Counter(r['group'] for r in rows); pairs=[]; ambiguous=0; conflicts=0
    selected={'case':[],'control':[]}
    for key,rs in by.items():
        groups={r['group'] for r in rs}
        if acc=='GSE47460':
            if len(rs)>1:ambiguous+=1
            if len(groups)>1:conflicts+=1
            if len(rs)==1 and rs[0]['group'] in selected:selected[rs[0]['group']].append(rs[0])
        else:
            c=[r for r in rs if r['group']=='case'];n=[r for r in rs if r['group']=='control']
            if len(rs)!=2 or len(c)!=1 or len(n)!=1:
                if len(rs)>1:ambiguous+=1
                continue
            c,n=c[0],n[0]
            cv=[k for k in ('age','sex','smoking') if c[k] and n[k] and clean(c[k])!=clean(n[k])]
            if c['explicit_donor'] and n['explicit_donor'] and c['explicit_donor']!=n['explicit_donor']:cv.append('explicit_donor')
            if cv:conflicts+=1;continue
            pairs.append({'pair_code':key,'case_gsm':c['gsm'],'control_gsm':n['gsm'],'covariates_compared':sum(bool(c[k] and n[k]) for k in ('age','sex','smoking'))})
            selected['case'].append(c);selected['control'].append(n)
    return counts,selected,pairs,ambiguous,conflicts

def coverage(genes,x,ids,selected,core):
    index={s:i for i,s in enumerate(ids)}
    common=set(genes); group_sets={}
    for label,rs in selected.items():
        idx=[index[r['gsm']] for r in rs]
        group_sets[label]={g for i,g in enumerate(genes) if len(idx)>=2 and np.ptp(x[i,idx])>0}
        common &= group_sets[label]
    return group_sets,common

def covar_report(key,selected):
    result=[];cats=[]
    for group,rows in selected.items():
        for cov in COVARS:
            vals=[r[cov] for r in rows if r[cov]]
            result.append(dict(cohort=key,group=group,field=cov,arrays=len(rows),available=len(vals),distinct_values=len(set(vals))))
            # Only broad categorical smoking/sex categories; suppress raw clinical values.
            if cov in ('sex','smoking'):
                def category(v):
                    q=clean(v)
                    if cov=='sex':return 'female' if re.fullmatch(r'(?:\d+_)?female',q) else 'male' if re.fullmatch(r'(?:\d+_)?male',q) else 'other_or_unrecognized'
                    if 'never' in q:return 'never'
                    if 'former' in q or 'ex_smoker' in q:return 'former'
                    if 'current' in q:return 'current'
                    if 'ever' in q:return 'ever_unspecified'
                    return 'other_or_unrecognized'
                for cat,c in sorted(Counter(map(category,vals)).items()):cats.append(dict(cohort=key,group=group,field=cov,category=cat,count=c))
    return result,cats

def metadata_inventory(key,rows):
    cc=defaultdict(set)
    for r in rows:
        if useful(r['value']):cc[clean(r['metadata_field'])].add(r['gsm'])
    # Field name may be e.g. a free text characteristic. Only export field names, never values.
    return [dict(cohort=key,field=k,arrays_with_value=len(v)) for k,v in sorted(cc.items()) if re.fullmatch(r'[a-z0-9_]{1,80}',k) and not re.search(r'\d{4,}',k)]

def run(args):
    p09a=Path(args.step09a).resolve();s=verified_review(p09a,'Step09A',PIN09A)['summary.json']
    require(s['frozen_primary_unchanged'] and s['original_joint_coherence_replayed'] and s['frozen_joint_conjunction_pass']==4 and not s['algorithmic_superiority_claimed'],'Step09A summary mismatch')
    bg,core=H.verify_a(Path(args.step07a).resolve())
    hr,hm,_=A.hgnc_mapping(Path(args.hgnc).resolve());reverse={e:h for h,e in hm.items()};symbols={r[0]:h for h,r in hr.items()}
    require(all(hm.get(h)==r['entrez_id'] and hr[h][0]==r['approved_symbol'] for h,r in bg.items()),'Background reference differs')
    previous=previous_accessions(Path(args.step04c).resolve(),Path(args.step07b).resolve())
    print('Step09A, Step07A, HGNC and prior GEO metadata checks passed',flush=True)
    ref=Path(args.reference_dir).resolve() if args.reference_dir else ROOT/'References';ref.mkdir(parents=True,exist_ok=True)
    out=ROOT/'Results'/'Step09B'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');loc=out/'LOCAL_ONLY';loc.mkdir(parents=True,exist_ok=False)
    reviews=[]; cover=[]; metas=[]; cov=[]; cats=[]; mapqc=[]; schemas=[]; refs=[]; overlaps=[]; sets={}; errors=[]
    for acc,platform,n0 in COHORTS:
        key=acc+'_'+platform
        try:
            mat,rm=download_matrix(ref,acc,platform);refs.append(rm)
            n=matrix_n(mat)
            try:
                ann,ra=H.acquire(ref,platform,'annotation');probes,desc=H.read_platform(ann,platform)
            except Exception as exc:
                print(platform,'annotation unavailable; platform-only SOFT fallback:',str(exc)[:180],flush=True)
                ann,ra=H.acquire(ref,platform,'soft');probes,desc=H.read_platform(ann,platform,True)
            refs.append(ra)
            mapped,mc=H.map_probes(probes,reverse,symbols,bg)
            ids,meta,expr,pc,qc=H.read_matrix(mat,acc,platform,n,mapped)
            lm,_=H.metadata_table(key,ids,meta);md=field_map(lm);rows=[label_sample(acc,g,md[g]) for g in ids]
            count,selected,pairs,ambiguous,conflicts=pairs_and_groups(acc,rows)
            genes=sorted(expr);require(bool(genes),'No covered frozen-background genes');x=np.stack([expr[g] for g in genes])
            group_sets,common=coverage(genes,x,ids,selected,core)
            B.csvwrite(loc/(key+'_metadata_long.csv'),lm)
            B.csvwrite(loc/(key+'_sample_candidates.csv'),rows)
            B.csvwrite(loc/(key+'_candidate_analysis_samples.csv'),[r for rs in selected.values() for r in rs],list(rows[0]))
            B.csvwrite(loc/(key+'_pairs.csv'),pairs,['pair_code','case_gsm','control_gsm','covariates_compared'])
            np.savez_compressed(loc/(key+'_background_expression.npz'),genes=np.array(genes),samples=np.array(ids),expression=x)
            B.csvwrite(loc/(key+'_probe_mapping.csv'),[dict(probe=p,hgnc_id=h) for p,h in sorted(mapped.items())],['probe','hgnc_id'])
            B.csvwrite(loc/(key+'_gene_coverage.csv'),[dict(hgnc_id=g,complete_probes=pc.get(g,0),all_arrays=g in expr,case=g in group_sets['case'],control=g in group_sets['control'],common=g in common) for g in sorted(bg)])
            ov=sum(len(set(ids)&v) for v in previous.values())
            for a,v in sorted(previous.items()):overlaps.append(dict(cohort=key,comparison=a,comparison_arrays=len(v),exact_GSM_overlap=len(set(ids)&v),scope='prior matched/local metadata; not donor-level disjointness'))
            sets[key]=(set(ids),{r['code'] for r in rows if r['code']},{r['explicit_donor'] for r in rows if r['explicit_donor']})
            gates=[]
            for k,gs in sorted(core.items()):
                c=len(gs&common);gate=c/len(gs)>=MIN_COVER;gates.append(gate)
                cover.append(dict(cohort=key,community=k,core_size=len(gs),all_arrays=len(gs&set(genes)),case=len(gs&group_sets['case']),control=len(gs&group_sets['control']),common=c,common_fraction=c/len(gs),coverage_gate=gate))
            cc,ct=covar_report(key,selected);cov.extend(cc);cats.extend(ct);metas.extend(metadata_inventory(key,lm))
            # Aggregate safe diagnosis/title discrepancies via controlled statuses; no raw identifiers.
            for k,v in sorted(Counter(r['reason'] for r in rows).items()):mapqc.append(dict(cohort=key,scope='sample_label',status=k,count=v))
            for k,v in sorted(mc.items()):mapqc.append(dict(cohort=key,scope='annotation',status=k,count=v))
            for k,v in sorted(qc.items()):mapqc.append(dict(cohort=key,scope='matrix_qc',status=k,count=v))
            schemas.append(dict(cohort=key,annotation_file=ann.name,**desc))
            gates_only=(min(map(len,selected.values()))>=MIN_N and all(gates) and ov==0 and n==n0 and rm['acquisition']==ra['acquisition']=='official_https_download')
            reviews.append(dict(cohort=key,arrays=n,expected_arrays=n0,case=count['case'],control=count['control'],other=count['other'],unresolved=count['unresolved'],codes_present=sum(bool(r['code']) for r in rows),explicit_donor_present=sum(bool(r['explicit_donor']) for r in rows),repeated_or_ambiguous_code_groups=ambiguous,conflicting_code_groups=conflicts,complete_candidate_pairs=len(pairs),case_candidates=len(selected['case']),control_candidates=len(selected['control']),background_all=len(genes),background_common=len(common),modules_passing_coverage=sum(gates),prior_GSM_overlap_sum=ov,metadata_size_coverage_gate=gates_only,donor_independence_verified=False,selected_for_inference=False))
            print(key,'arrays',n,'case/control',count['case'],count['control'],'other/unresolved',count['other'],count['unresolved'],'candidate case/control',len(selected['case']),len(selected['control']),'pairs',len(pairs),'modules passing',sum(gates),'/4',flush=True)
        except Exception as exc:
            # Do not silently drop a cohort. Save exception only locally (can contain sample IDs).
            B.jwrite(loc/(key+'_error.json'),dict(error_type=type(exc).__name__,message=str(exc)))
            errors.append(dict(cohort=key,error_type=type(exc).__name__,status='SOURCE_OR_SCHEMA_REVIEW_REQUIRED'))
            print(key,'blocked:',type(exc).__name__,'(details LOCAL_ONLY; share only sanitized diagnostic if requested)',flush=True)
    if all(k in sets for k in ('GSE47460_GPL14550','GSE47460_GPL6480')):
        i,j=(sets[k] for k in ('GSE47460_GPL14550','GSE47460_GPL6480'))
        cross=dict(exact_GSM_overlap=len(i[0]&j[0]),LTRC_tissue_code_overlap=len(i[1]&j[1]),explicit_donor_code_overlap=len(i[2]&j[2]),pooling_permitted=False)
    else:cross=dict(status='one_or_both_platforms_unavailable',pooling_permitted=False)
    tables={'cohort_inventory':(reviews,['cohort','arrays','expected_arrays','case','control','other','unresolved','codes_present','explicit_donor_present','repeated_or_ambiguous_code_groups','conflicting_code_groups','complete_candidate_pairs','case_candidates','control_candidates','background_all','background_common','modules_passing_coverage','prior_GSM_overlap_sum','metadata_size_coverage_gate','donor_independence_verified','selected_for_inference']),
            'module_coverage':(cover,['cohort','community','core_size','all_arrays','case','control','common','common_fraction','coverage_gate']),
            'metadata_field_inventory':(metas,['cohort','field','arrays_with_value']),
            'covariate_availability':(cov,['cohort','group','field','arrays','available','distinct_values']),
            'covariate_category_counts':(cats,['cohort','group','field','category','count']),
            'mapping_and_label_qc':(mapqc,['cohort','scope','status','count']),
            'annotation_schema':(schemas,['cohort','annotation_file','probe_header','entrez_header','symbol_header','annotation_rows','duplicate_probe_ids']),
            'prior_accession_overlap':(overlaps,['cohort','comparison','comparison_arrays','exact_GSM_overlap','scope']),
            'source_errors':(errors,['cohort','error_type','status'])}
    for k,(rows,fields) in tables.items():B.csvwrite(out/(k+'.csv'),rows,fields)
    B.jwrite(out/'cross_platform_overlap.json',cross)
    B.jwrite(out/'reference_manifest.json',refs)
    B.jwrite(out/'local_artifact_sha256.json',{p.name:B.sha(p) for p in sorted(loc.iterdir()) if p.is_file()})
    B.jwrite(out/'frozen_config.json',dict(script_sha256=B.sha(__file__),step09a_sha256=PIN09A,step07a_sha256=H.PIN,step04c_sha256=PIN04C,step07b_sha256=PIN07B,hgnc_sha256=A.PIN_HGNC,cohorts=COHORTS,minimum_per_group=MIN_N,minimum_common_coverage=MIN_COVER,core_sizes=A.CORE,group_selection='metadata only, candidate unique LTRC tissue labels or exact GT titles, no donor crosswalk assumed',cohort_preference='GSE47460 GPL14550 primary candidate, GPL6480 separate descriptive, no pooling; GSE10072 verified metadata pair candidates; author review first',no_effects_computed=True))
    status='DISEASE_CONTROL_SOURCE_AUDIT_COMPLETE_REVIEW_REQUIRED' if not errors else 'DISEASE_CONTROL_SOURCE_AUDIT_PARTIAL_REVIEW_REQUIRED'
    B.jwrite(out/'summary.json',dict(status=status,cohorts_completed=len(reviews),cohorts_expected=len(COHORTS),source_errors=len(errors),size_coverage_gates=sum(r['metadata_size_coverage_gate'] for r in reviews),frozen_core_unchanged=True,cohorts_selected_for_inference=False,gene_or_module_effects_computed=False,independence_confirmed=False,raw_sample_data_exported=False,limitations=['Exact GSM checks are limited to previous local metadata/matched samples; distinct accessions do not prove donor independence.','Step04C local metadata checked against its local manifest, not an externally pinned local-file digest.','LTRC tissue identifiers are not validated donor IDs; replication and group conflicts require review.','GT title pairing is metadata-based, not independently verified.','No disease/control association or differential-coherence statistic has been computed.']))
    public=sorted(p for p in out.iterdir() if p.is_file())
    B.jwrite(out/'output_sha256.json',{p.name:B.sha(p) for p in public})
    with zipfile.ZipFile(out/'Step09B_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in public+[out/'output_sha256.json']:z.write(p,p.name)
    print('Status:',status);print('Review:',out/'Step09B_review_bundle.zip');print('Keep LOCAL_ONLY and References locally; do not upload.')
def main():
    p=argparse.ArgumentParser()
    for name in ('step09a','step07a','step04c','step07b','hgnc'):p.add_argument('--'+name,required=True)
    p.add_argument('--reference-dir');run(p.parse_args())
if __name__=='__main__':main()
