"""Reproducible discovery and external mRNA expression preparation, with frozen eligibility masks."""
import argparse,csv,hashlib,io,json,math,sys,zipfile
from collections import Counter,defaultdict
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
import MLCLA_P2_Step04B as B
import MLCLA_P2_Step04C as C
import MLCLA_P2_Step04D as A
import MLCLA_P2_Step04E as E
ROOT=Path(__file__).resolve().parents[1]
PIN_E='365a0030ef706772c37b26b0001fe4d766c39f280e086626bd92903f49fdaf9f'
D=B.demand
PRIMARY_SCOPE={'COPD_mRNA':'case','COPD_miRNA':'case','LUAD_mRNA':'tumor','LUAD_miRNA':'tumor','GSE32863':'tumor','GSE76925':'case','GSE57148':'case'}
MIN_FRAC=.20
MIN_CPM=1.
MIN_READS=5
MIN_FPKM=1.
VAR_TOL=1e-12
PROBE_CONCORDANCE=.30
def verify_e(run):
 D(B.sha(run/'Step04E_review_bundle.zip')==PIN_E,'Wrong Step04E run: reviewed ZIP digest differs')
 with zipfile.ZipFile(run/'Step04E_review_bundle.zip') as z:
  hs=json.loads(z.read('output_sha256.json'));D(all(hashlib.sha256(z.read(n)).hexdigest()==v for n,v in hs.items()),'Step04E internal review digest failure')
  rows=B.rows_csv(z.read('mapping_summary.csv'));refs=json.loads(z.read('reference_manifest.json'));links=json.loads(z.read('miRNA_locus_correspondence_summary.json'))
 local=run/'LOCAL_ONLY';h=A.read_json(local/'local_artifact_sha256.json')
 D(h and all(Path(n).name==n for n in h),'Invalid Step04E local manifest')
 D(all((local/n).is_file() and B.sha(local/n)==v for n,v in h.items()),'Step04E local source missing or changed')
 p=A.read_json(local/'source_provenance.json');refdir=Path(p['reference_dir'])
 D(all((refdir/r['filename']).is_file() and B.sha(refdir/r['filename'])==r['sha256'] for r in refs),'Reference file missing or modified')
 return local,p,{r['dataset']:r for r in rows},links,len(h)
def matrix_read(t,geo=False):
 if geo:
  for line in t:
   if line.strip().lower()=='!series_matrix_table_begin':break
  else:raise ValueError('Missing GEO table')
  h=next(csv.reader([next(t)],delimiter='\t'));d='\t'
 else:h,d=C.tab_header(t)
 cols=h[1:];D(cols and len(cols)==len(set(cols)),'Duplicate/empty sample columns')
 ids=[];values=[];bad=0;end=not geo
 # Parse all original rows, including unmapped features. No silent malformed-width handling.
 for r in csv.reader(t,delimiter=d):
  if geo and r and r[0].strip().lower()=='!series_matrix_table_end':end=True;break
  if not r or len(r)==1 and not r[0].strip():continue
  D(len(r)==len(h),'Expression row width mismatch');x=r[0].strip();D(B.valid(x),'Blank feature identifier')
  v=[]
  for a in r[1:]:
   if a.strip().lower() in B.NA:v.append(float('nan'))
   else:
    try:v.append(float(a))
    except ValueError:raise ValueError('Nonnumeric source expression value') from None
  ids.append(x);values.append(v)
 D(end and ids and len(set(ids))==len(ids),'Expression table duplicate feature or missing terminator')
 return ids,cols,np.asarray(values,dtype=np.float64)
def verify_map(scope,ids,mapfile,reported):
 rows=A.csv_read(mapfile);D(len(rows)==len(ids)==int(reported['features']),'Mapping row count differs: '+scope)
 m={r['feature_id']:r for r in rows};D(len(m)==len(rows) and set(m)==set(ids),'Mapping feature identity mismatch: '+scope)
 mapped=[r for r in rows if r['status']=='mapped'];cnt=Counter(r['canonical_id'] for r in mapped)
 D(len(mapped)==int(reported['mapped_features']) and len(cnt)==int(reported['unique_canonical_ids']) and sum(n>1 for n in cnt.values())==int(reported['canonical_ids_with_multiple_features']),'Mapping aggregate differs: '+scope)
 D(all(re.fullmatch(r'HGNC:\d+',k) for k in cnt) if scope.endswith('mRNA') or scope.startswith('GSE') else all(re.fullmatch(r'MIMAT\d+' if scope=='COPD_miRNA' else r'MI\d+',k) for k in cnt),'Unexpected canonical namespace')
 if scope.endswith('mRNA') or scope.startswith('GSE'):
  D(len({r['canonical_id'] for r in mapped if r['locus_group']=='protein-coding gene'})==int(reported['protein_coding_unique_ids']),'Protein coding coverage differs')
 return m
import re
def array_aggregate(x,ids,m,primary):
 groups=defaultdict(list);missing=0
 for i,f in enumerate(ids):
  r=m[f]
  if r['status']!='mapped':continue
  if not np.all(np.isfinite(x[i])):missing+=1;continue
  groups[r['canonical_id']].append(i)
 out=[];meta=[]
 for g,ii in sorted(groups.items()):
  a=x[ii];z=np.median(a,axis=0);out.append(z)
  r=m[ids[ii[0]]];typ=r.get('locus_group','');label=r.get('approved_symbol') or r.get('reference_name') or g
  D(all((m[ids[j]].get('locus_group','')==typ) for j in ii),'Canonical locus group conflict')
  # Probe concordance is diagnostic; no primary probe selection by disease effect.
  med=None
  if len(ii)>1:
   k=a[:,primary];center=k-k.mean(axis=1,keepdims=True);norm=np.linalg.norm(center,axis=1);valid=norm>VAR_TOL
   if valid.sum()>=2:
    u=center[valid]/norm[valid,None];corr=u@u.T;med=float(np.median(corr[np.triu_indices(len(corr),1)]))
  meta.append(dict(canonical_id=g,symbol=label,locus_group=typ,source_feature_count=len(ii),source_features=';'.join(ids[j] for j in ii),probe_pair_median_pearson=med if med is not None else '',probe_concordance_pass=int(len(ii)==1 or (med is not None and med>=PROBE_CONCORDANCE))))
 D(out,'No canonical expression rows after finite QC')
 return np.asarray(out),meta,missing
def count_scale(x):
 D(np.all(np.isfinite(x)) and np.all(x>=0) and np.all(x==np.floor(x)),'Raw count matrix contains invalid values')
 libs=x.sum(axis=0,dtype=np.float64);D(np.all(libs>0),'Zero total count for sample')
 return x*(1e6/libs[None,:]),libs
def composition_scale(x,libs):
 # Separate sensitivity only: positive-count geometric means over genes expressed
 # in at least half of samples, then sample-specific median ratios of positive counts.
 positive=x>0;npos=positive.sum(axis=1);sel=npos>=math.ceil(.5*x.shape[1])
 if np.sum(sel)<50:return None,None,int(np.sum(sel))
 a=x[sel];pos=a>0
 logs=np.zeros_like(a);np.log(a,out=logs,where=pos);gm=np.exp(logs.sum(axis=1)/pos.sum(axis=1))
 ratios=a/gm[:,None];factors=[]
 for j in range(a.shape[1]):
  r=ratios[:,j];r=r[r>0]
  if len(r)<50:return None,None,int(np.sum(sel))
  factors.append(np.median(r))
 f=np.asarray(factors);D(np.all(np.isfinite(f)) and np.all(f>0),'Composition-scale factors invalid')
 f=f/np.exp(np.mean(np.log(f)));effective=f*np.exp(np.mean(np.log(libs)))
 return x*(1e6/effective[None,:]),effective,int(np.sum(sel))
def count_aggregate(x,ids,m):
 groups=defaultdict(list)
 for i,f in enumerate(ids):
  r=m[f]
  if r['status']=='mapped':groups[r['canonical_id']].append(i)
 # Unresolved duplicate count identities would imply possible double counting.
 out=[];meta=[];excluded=0
 for g,ii in sorted(groups.items()):
  if len(ii)!=1:excluded+=len(ii);continue
  i=ii[0];r=m[ids[i]];out.append(x[i]);meta.append(dict(canonical_id=g,symbol=r.get('approved_symbol') or r.get('reference_name') or g,locus_group=r.get('locus_group',''),source_feature_count=1,source_features=ids[i],probe_pair_median_pearson='',probe_concordance_pass=1))
 D(out,'No unique canonical count rows')
 return np.asarray(out),meta,excluded
def eligible_masks(z,meta,prime,expr_pass,gene):
 D(z.ndim==2 and z.shape[1]==len(prime) and len(meta)==len(z) and np.sum(prime)>=2,'Invalid matrix dimensions')
 v=np.var(z[:,prime],axis=1,ddof=1);finite=np.all(np.isfinite(z),axis=1)
 variability=finite&(v>VAR_TOL);eligible=variability&expr_pass
 protein=np.asarray([r['locus_group']=='protein-coding gene' for r in meta],dtype=bool) if gene else np.ones(len(meta),dtype=bool)
 primary=eligible&protein
 concord=np.asarray([bool(r['probe_concordance_pass']) for r in meta],dtype=bool)
 return primary,eligible,primary&concord,v
def prep(scope,ids,cols,x,m,groups,outlocal):
 D(len(cols)==len(groups) and len(set(cols))==len(cols),'Sample manifest mismatch')
 group=np.asarray(groups,dtype=str);prime=group==PRIMARY_SCOPE[scope];n=int(prime.sum());D(n>=2,'Insufficient disease-group samples')
 gene=scope.endswith('mRNA') or scope.startswith('GSE');missing=0;excluded=0;alt=None;libs=None;altlibs=None;scale_rows=None
 if scope.startswith('LUAD'):
  cpm,libs=count_scale(x);altcpm,altlibs,scale_rows=composition_scale(x,libs)
  raw,meta,excluded=count_aggregate(x,ids,m);norm,_,_=count_aggregate(cpm,ids,m)
  z=np.log2(norm+1)
  expr_pass=np.sum((norm[:,prime]>=MIN_CPM)&(raw[:,prime]>=MIN_READS),axis=1)>=math.ceil(MIN_FRAC*n)
  if altcpm is not None:
   az,_,_=count_aggregate(altcpm,ids,m);alt=np.log2(az+1)
  method='log2_count_sum_CPM_plus_1'
 elif scope=='GSE57148':
  D(not np.any(np.isfinite(x)&(x<0)),'Negative FPKM values')
  raw,meta,missing=array_aggregate(x,ids,m,prime);z=np.log2(raw+1)
  expr_pass=np.sum(raw[:,prime]>=MIN_FPKM,axis=1)>=math.ceil(MIN_FRAC*n);method='log2_deposited_FPKM_plus_1'
 else:
  z,meta,missing=array_aggregate(x,ids,m,prime);expr_pass=np.ones(len(z),dtype=bool);method='deposited_log2_median_probe'
 primary,broad,concord,v=eligible_masks(z,meta,prime,expr_pass,gene)
 eligibility=[]
 for i,r in enumerate(meta):
  eligibility.append({**r,'primary_group_variance':float(v[i]),'expression_filter_pass':int(expr_pass[i]),'primary_eligible':int(primary[i]),'all_mapped_locus_eligible':int(broad[i]),'concordance_sensitivity_eligible':int(concord[i])})
 canon=np.asarray([r['canonical_id'] for r in meta],dtype=str);D(len(set(canon))==len(canon),'Duplicate canonical matrix row')
 matpath=outlocal/(scope+'_processed.npz')
 payload=dict(ids=canon,sample_aliases=np.asarray(cols,dtype=str),groups=group,primary_samples=prime,expression=z,primary_eligible=primary,broad_eligible=broad,probe_concordance_eligible=concord)
 if libs is not None:payload['original_count_sums']=libs
 if alt is not None:payload['composition_sensitivity_expression']=alt;payload['composition_effective_totals']=altlibs
 np.savez_compressed(matpath,**payload)
 # Readback checks, without permitting serialized Python objects.
 with np.load(matpath,allow_pickle=False) as dat:
  D(np.array_equal(dat['ids'],canon) and np.array_equal(dat['sample_aliases'],np.asarray(cols)) and np.array_equal(dat['expression'],z) and np.array_equal(dat['primary_eligible'],primary),'NPZ round-trip mismatch')
 A.emit(outlocal/(scope+'_feature_eligibility.csv'),eligibility,list(eligibility[0]))
 # Lightweight statistical QC: aggregate ranges, not a subject-level report.
 w=z[:,prime];q=np.percentile(w,[0,1,25,50,75,99,100]);r=dict(dataset=scope,method=method,source_features=len(ids),samples_total=len(cols),primary_group=PRIMARY_SCOPE[scope],primary_samples=n,other_samples=len(cols)-n,canonical_rows=len(meta),mapped_nonfinite_source_rows_excluded=missing,duplicate_canonical_count_rows_excluded=excluded,expression_filter_pass=int(expr_pass.sum()),nonvariable_or_nonfinite_rows=int(np.sum(~np.isfinite(v)|(v<=VAR_TOL))),primary_eligible=int(primary.sum()),broad_eligible=int(broad.sum()),probe_concordance_sensitivity_eligible=int(concord.sum()),composition_sensitivity_available=bool(alt is not None),original_count_sum_min=float(libs.min()) if libs is not None else '',original_count_sum_max=float(libs.max()) if libs is not None else '',composition_scale_basis_features=scale_rows if scale_rows is not None else '',expr_min=float(q[0]),expr_p01=float(q[1]),expr_q25=float(q[2]),expr_median=float(q[3]),expr_q75=float(q[4]),expr_p99=float(q[5]),expr_max=float(q[6]),matrix_sha256=B.sha(matpath))
 return r,set(canon[primary]),set(canon[broad]),matpath
def select_external(scope,root,index,plan):
 role=A.EXT[scope];rec=plan[role]
 with B.bytes_open(root,index[rec['candidate_id']]) as f:D(B.sha_stream(f)==rec['sha256'],'External matrix source bytes changed')
 with C.open_source(root,index,plan,role) as t:ids,header,x=matrix_read(t,scope!='GSE57148')
 links=[]
 # Recompute previously reviewed metadata links; preserve paired tumor/normal sample ordering.
 if scope=='GSE32863':
  with C.open_source(root,index,plan,role) as t:rows,_=C.geo_metadata(t)
  _,pairs,_=C.paired_external(rows,scope);D(len(pairs)==57,'GSE32863 confirmed pairs differ')
  pos={a:i for i,a in enumerate(header)}
  for i,r in enumerate(pairs,1):
   for g in ['tumor','normal']:
    a=r[g];links.append(dict(position=pos[a],analysis_sample=f'{scope}_{i:03d}_{g}',group=g,accession=a,pair_id=f'{scope}_{i:03d}'))
 elif scope=='GSE76925':
  with C.open_source(root,index,plan,role) as t:rows,_=C.geo_metadata(t)
  rs=A.gse76925(rows);D(Counter(r['group'] for r in rs)=={'case':111,'control':40},'GSE76925 group counts differ')
  pos={a:i for i,a in enumerate(header)}
  for i,r in enumerate(sorted(rs,key=lambda r:r['accession']),1):links.append(dict(position=pos[r['accession']],analysis_sample=f'{scope}_{i:03d}',group=r['group'],accession=r['accession'],pair_id=''))
 else:
  rmeta=plan['gse57148_meta']
  with B.bytes_open(root,index[rmeta['candidate_id']]) as f:D(B.sha_stream(f)==rmeta['sha256'],'GSE57148 metadata source bytes changed')
  with C.open_source(root,index,plan,'gse57148_meta') as t:rows,_=C.geo_metadata(t)
  classified,_,_=C.paired_external(rows,scope)
  rs,unmatched,amb=C.fpkm_links(['feature_id']+header,classified)
  D(unmatched==3 and amb==0 and Counter(r['group'] for r in rs)=={'case':95,'control':91},'GSE57148 FPKM links differ')
  for i,r in enumerate(rs,1):links.append(dict(position=int(r['column_index'])-1,analysis_sample=f'{scope}_{i:03d}',group=r['group'],accession=r['accession'],pair_id=''))
 pos=[r['position'] for r in links];D(len(pos)==len(set(pos)) and all(0<=i<len(header) for i in pos),'External duplicate/unresolved selected columns')
 return ids,[r['analysis_sample'] for r in links],x[:,pos],[r['group'] for r in links],links
def run(args):
 er=Path(args.step04e).resolve();D(B.sha(ROOT/'Data'/'Step04E_local_review.zip')==PIN_E,'Packaged reviewed ZIP changed')
 elocal,prov,report,linkstats,n=verify_e(er);a=Path(prov['step04a']);c=Path(prov['step04c']);dr=Path(prov['step04d']);_,_,nd=E.reviewed(dr);local0,nc=A.verify_stage(c);root,index=B.load_index(a);plan=C.read_plan()
 print('Step04F: verified prior local files',n+nd+nc,'and 3 reference digests',flush=True)
 out=ROOT/'Results'/'Step04F'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False);loc=out/'LOCAL_ONLY';loc.mkdir()
 pr=[];broadsets={};primarysets={};maphash=[]
 # Use exact alias maps emitted during Step04C. Both modalities must share alias order.
 copd=A.csv_read(local0/'copd_subject_map.csv');luad=A.csv_read(local0/'luad_historical_tumor_subject_map.csv')
 D(Counter(r['group'] for r in copd)=={'case':17,'control':8} and len(luad)==117 and all(r['group']=='tumor' for r in luad),'Discovery alias group counts mismatch')
 for scope,name in A.STAGED.items():
  with (local0/name).open(encoding='utf-8-sig',newline='') as t:ids,cols,x=matrix_read(t)
  sm=copd if scope.startswith('COPD') else luad
  D(cols==[r['analysis_subject'] for r in sm],'Aligned discovery sample order changed: '+scope)
  groups=[r['group'] for r in sm]
  mfile=elocal/(scope+'_canonical_map.csv');m=verify_map(scope,ids,mfile,report[scope]);maphash.append({'dataset':scope,'canonical_map_sha256':B.sha(mfile)})
  r,s,b,p=prep(scope,ids,cols,x,m,groups,loc);pr.append(r);primarysets[scope]=s;broadsets[scope]=b
  A.emit(loc/(scope+'_sample_groups.csv'),[dict(analysis_sample=a,group=g) for a,g in zip(cols,groups)],['analysis_sample','group'])
  print(scope,'primary samples',r['primary_samples'],'canonical rows',r['canonical_rows'],'eligible',r['primary_eligible'],'broad',r['broad_eligible'],flush=True)
 for scope in ['GSE32863','GSE76925','GSE57148']:
  ids,cols,x,groups,links=select_external(scope,root,index,plan);mfile=elocal/(scope+'_canonical_map.csv');m=verify_map(scope,ids,mfile,report[scope]);maphash.append({'dataset':scope,'canonical_map_sha256':B.sha(mfile)})
  r,s,b,p=prep(scope,ids,cols,x,m,groups,loc);pr.append(r);primarysets[scope]=s;broadsets[scope]=b
  A.emit(loc/(scope+'_sample_groups.csv'),links,['position','analysis_sample','group','accession','pair_id'])
  print(scope,'primary samples',r['primary_samples'],'canonical rows',r['canonical_rows'],'eligible',r['primary_eligible'],'broad',r['broad_eligible'],flush=True)
 overlap=[]
 for a,b in [('COPD_mRNA','LUAD_mRNA'),('COPD_mRNA','GSE76925'),('COPD_mRNA','GSE57148'),('LUAD_mRNA','GSE32863')]:
  overlap.append(dict(dataset_a=a,dataset_b=b,shared_primary_eligible=len(primarysets[a]&primarysets[b]),shared_broad_eligible=len(broadsets[a]&broadsets[b])))
 links=A.csv_read(elocal/'mature_precursor_locus_correspondence.csv')
 D(len(links)==linkstats['candidate_links'] and len({r['copd_mature_accession'] for r in links})==linkstats['distinct_mature_accessions'] and len({r['luad_precursor_accession'] for r in links})==linkstats['distinct_precursor_loci'],'Step04E locus link count mismatch')
 filtered=[r for r in links if r['copd_mature_accession'] in primarysets['COPD_miRNA'] and r['luad_precursor_accession'] in primarysets['LUAD_miRNA']]
 A.emit(loc/'expression_eligible_mature_precursor_links.csv',filtered,['copd_mature_accession','luad_precursor_accession','copd_probe','luad_feature','correspondence'])
 ml={'prior_candidate_links':len(links),'expression_eligible_links':len(filtered),'expression_eligible_distinct_mature':len({r['copd_mature_accession'] for r in filtered}),'expression_eligible_distinct_precursor_loci':len({r['luad_precursor_accession'] for r in filtered})}
 B.jsonout(out/'miRNA_locus_link_eligibility.json',ml);A.emit(out/'expression_preprocessing_summary.csv',pr,list(pr[0]));A.emit(out/'expression_eligible_overlaps.csv',overlap,list(overlap[0]));A.emit(out/'canonical_map_hashes.csv',maphash,['dataset','canonical_map_sha256'])
 B.jsonout(out/'summary.json',{'status':'EXPRESSION_PREPARATION_COMPLETE_REVIEW_REQUIRED','prepared_datasets':len(pr),'primary_protein_coding_genes':True,'primary_COPD_cases_only':True,'primary_LUAD_tumor_only':True,'GSE19804':'excluded_LUAD_histology_unverified','miRNA_locus_link_eligibility':ml,'network_rebuilt':False,'differential_expression_performed':False,'phase1_modified':False,'limitations':['COPD primary case group n=17; high-dimensional association inference needs stability and multiplicity controls.','Deposited log2 arrays retained without re-normalization; probe detection p-values not available in selected matrices.','Count-sum CPM is not exact per-million-mapped reads RPM; cross-mapping/composition can affect normalization. Positive-count median-ratio sensitivity considered separately.','Primary mRNA universe is protein-coding, broad eligible HGNC loci retained for sensitivity. Primary feature eligibility is expression/variance based, not DE.','Cohorts are normalized separately, no batch correction or pooling across diseases. GSE19804 excluded.']})
 B.jsonout(out/'config.json',{'script_sha256':B.sha(Path(__file__)),'step04e_review_sha256':PIN_E,'python':sys.version,'numpy':np.__version__,'min_fraction':MIN_FRAC,'min_CPM':MIN_CPM,'min_reads':MIN_READS,'min_FPKM':MIN_FPKM,'variance_tolerance':VAR_TOL,'probe_concordance_threshold':PROBE_CONCORDANCE})
 B.jsonout(loc/'source_provenance.json',{'step04e_run':str(er),'step04c_run':str(c),'step04d_run':str(dr),'step04a_run':str(a)})
 B.jsonout(loc/'local_artifact_sha256.json',{p.name:B.sha(p) for p in loc.iterdir() if p.is_file()})
 pub=sorted(p for p in out.iterdir() if p.is_file());B.jsonout(out/'output_sha256.json',{p.name:B.sha(p) for p in pub})
 with zipfile.ZipFile(out/'Step04F_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
  for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
 print('Expression-eligible miRNA locus correspondence',ml)
 print('Status: EXPRESSION_PREPARATION_COMPLETE_REVIEW_REQUIRED');print('Review:',out/'Step04F_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--step04e',required=True);run(ap.parse_args())
if __name__=='__main__':main()
