"""Resolve subject links from original metadata and stage read-only, non-normalized matrices."""
from collections import Counter,defaultdict
from contextlib import contextmanager
from datetime import datetime,timezone
from pathlib import Path
import argparse,csv,hashlib,io,json,math,re,sys,zipfile
import MLCLA_P2_Step04B as prev
ROOT=Path(__file__).resolve().parents[1]
PLAN=ROOT/'Data'/'source_plan.json'; REVIEW=ROOT/'Data'/'Step04B_local_review.zip'
PINS={PLAN:'4dfb8d410bd5355a6964d131dd91a382525d956ae3c5945fccbc6126c59895a5',REVIEW:'18713afd1df9b842403d27dc54d34f842df35f3d625adcb559b0bf9f463a56e2'}
NA=prev.NA
D=prev.demand
UUID=re.compile(r'(?i)\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b')

def read_plan():
 for p,h in PINS.items():D(prev.sha(p)==h,'Pinned file changed: '+p.name)
 with zipfile.ZipFile(REVIEW) as z:
  hs=json.loads(z.read('output_sha256.json'));D(all(hashlib.sha256(z.read(n)).hexdigest()==h for n,h in hs.items()),'Step04B review integrity failure');catalog={r['candidate_id']:r for r in prev.rows_csv(z.read('candidate_hashes.csv'))}
 plan=json.loads(PLAN.read_text());D(len(plan)==18,'Source plan size mismatch')
 for name,r in plan.items():
  row=catalog[r['candidate_id']];D(all(str(r[k])==str(row[k]) for k in ['candidate_id','filename','dataset','modality','generation','sha256','expected_bytes']) and row['status']=='audited','Source plan mismatch: '+name)
 return plan

def open_source(root,index,plan,role):
 r=plan[role];return prev.text_open(root,index[r['candidate_id']],r['filename'])
def verify_source(root,index,plan):
 out=[]
 for role,r in plan.items():
  rec=index[r['candidate_id']]
  with prev.bytes_open(root,rec) as f:h=prev.sha_stream(f)
  D(h==r['sha256'],'Source bytes changed: '+role+' / '+r['candidate_id']);out.append({'role':role,**r,'integrity':'PASS'})
 return out

def geo_metadata(t):
 raw=defaultdict(list);header=[];has_table=False
 for line in t:
  if line.strip().lower()=='!series_matrix_table_begin':
   header=next(csv.reader([next(t)],delimiter='\t'));has_table=True;break
  if line.startswith('!Sample_'):
   a=next(csv.reader([line],delimiter='\t'));raw[prev.key(a[0].removeprefix('!Sample_'))].append(a[1:])
 access=raw.get('geo_accession',[[]])[0];title=raw.get('title',[[]])[0];D(access and len(title)==len(access),'GEO accession/title metadata mismatch');D(len(set(access))==len(access),'Duplicate GEO accession')
 attrs=[defaultdict(set) for a in access]
 for name,vectors in raw.items():
  if not name.startswith('characteristics') and name not in {'source_name_ch1','description'}:continue
  for v in vectors:
   D(len(v)==len(access),'GEO metadata field width mismatch')
   for i,x in enumerate(v):
    if name.startswith('characteristics'):
     k,sep,val=x.partition(':')
     if sep and prev.valid(val):attrs[i][prev.key(k)].add(prev.clean(val))
    elif prev.valid(x):attrs[i][name].add(prev.clean(x))
 if has_table:D(set(header[1:])==set(access) and len(header)==len(access)+1,'GEO expression header/accession mismatch')
 return [{'accession':a,'title':title[i],'attrs':dict(attrs[i])} for i,a in enumerate(access)],header

def any_group(attrs,keys,ds):
 return {g for k in keys for v in attrs.get(k,set()) if (g:=prev.group(v,ds))!='unknown'}

def copd_subject(row,mod):
 # GEO titles documented as Normal/Smoker [<subject>_mRNA] or COPD [<subject>_miRNA].
 m=re.fullmatch(r'\s*(Normal/Smoker|COPD)\s*\[\s*([0-9]+)_(mRNA|miRNA)\s*\]\s*',row['title'],re.I)
 if not m or m[3].casefold()!=mod.casefold():return None,'title_unrecognized'
 grp='case' if m[1].casefold()=='copd' else 'control';g=any_group(row['attrs'],['diagnosis','disease_state','disease','status'],'GSE38974')
 if g!={grp}:return None,'diagnosis_unconfirmed_or_conflict'
 return (m[2],grp),'ok'

def resolve_copd(mr,mi):
 tables=[];reasons=Counter()
 for mod,rows in [('mRNA',mr),('miRNA',mi)]:
  by=defaultdict(list)
  for r in rows:
   match,status=copd_subject(r,mod);reasons[mod+'_'+status]+=1
   if match:by[match[0]].append((r,match[1]))
  tables.append(by)
 a,b=tables;paired=[]
 for sub in sorted(set(a)|set(b)):
  aa,bb=a.get(sub,[]),b.get(sub,[])
  if len(aa)!=1 or len(bb)!=1:
   reasons['unmatched_subject' if not aa or not bb else 'ambiguous_subject']+=1;continue
  (x,g),(y,h)=aa[0],bb[0]
  if g!=h:reasons['discordant_group']+=1;continue
  paired.append({'subject':sub,'group':g,'mrna':x['accession'],'mirna':y['accession']})
 return paired,reasons

def parse_external(row,ds):
 title=row['title'].strip();attrs=row['attrs'];sub='';g='';status='ok'
 if ds=='GSE32863':
  m=re.fullmatch(r'(Adjacent non-tumor lung tissue|Lung adenocarcinoma)\s+([A-Za-z0-9]+)_([NT])\s*\(expression\)',title,re.I)
  if m:
   sub=m[2].upper();g='normal' if m[3].upper()=='N' else 'tumor';D((m[1].lower().startswith('adjacent'))==(g=='normal'),'GSE32863 title prefix/suffix contradiction')
 elif ds=='GSE19804':
  m=re.fullmatch(r'Lung\s+(Cancer|Normal)\s+([0-9]+)([NT])',title,re.I)
  if m:
   sub=m[2];g='normal' if m[3].upper()=='N' else 'tumor';D((m[1].lower()=='normal')==(g=='normal'),'GSE19804 title prefix/suffix contradiction')
 elif ds=='GSE76925':
  m=re.fullmatch(r'(case|control)\s*[0-9]+',title,re.I)
  explicit={prev.clean(v) for v in attrs.get('copd',set())}
  if m and explicit=={m[1].lower()}:g=m[1].lower();sub=next(iter(attrs.get('id',set())),title) if len(attrs.get('id',set()))<=1 else ''
 elif ds=='GSE57148':
  gg=any_group(attrs,['disease_state','diagnosis','status'],ds)
  if len(gg)==1:g=next(iter(gg));sub=title
 if not g:return dict(accession=row['accession'],title=title,subject='',group='unknown',status='unresolved',explicit_subject='')
 # Check simple explicit group fields only; unrelated mutation/smoking status not interpreted.
 gg=any_group(attrs,['diagnosis','disease_state','disease','group','condition','status'],ds)
 if gg and gg!={g}:status='conflict'
 s=attrs.get('subject',set());explicit=next(iter(s)) if len(s)==1 else ''
 return dict(accession=row['accession'],title=title,subject=sub,group=g,status=status,explicit_subject=explicit)

def paired_external(rows,ds):
 classified=[parse_external(r,ds) for r in rows];groups=Counter(x['group'] for x in classified if x['status']=='ok');by=defaultdict(list)
 for r in classified:
  if r['status']=='ok' and r['subject']:by[r['subject']].append(r)
 pairs=[];ambig=0;discordant=0
 if ds in {'GSE32863','GSE19804'}:
  for sub,rr in sorted(by.items()):
   if len(rr)!=2 or {x['group'] for x in rr}!={'normal','tumor'}:ambig+=1;continue
   if rr[0]['explicit_subject'] and rr[1]['explicit_subject'] and rr[0]['explicit_subject']!=rr[1]['explicit_subject']:discordant+=1;continue
   a=next(x for x in rr if x['group']=='tumor');b=next(x for x in rr if x['group']=='normal');pairs.append({'subject':sub,'tumor':a['accession'],'normal':b['accession']})
 return classified,pairs,dict(case=groups['case'],control=groups['control'],tumor=groups['tumor'],normal=groups['normal'],unresolved_or_conflicting=sum(x['status']!='ok' for x in classified),unique_subject_candidates=len(by),paired_tumor_normal=len(pairs),unpaired_or_ambiguous_subjects=ambig,inconsistent_explicit_subject_pairs=discordant)

def fpkm_code(x):
 # Public GEO titles contain the deposited specimen code as their final token.
 # Permit only case and R-style syntactic conversion for digit-leading specimen codes.
 s=x.strip().strip('"').split()[-1].upper() if x.strip() else ''
 s=re.sub(r'^X(?=\d)','',s).replace('.','-');return s if re.fullmatch(r'[0-9]+[-_][A-Z][A-Z0-9]*',s) else ''
def fpkm_links(header,classified):
 g=defaultdict(list)
 for r in classified:
  code=fpkm_code(r['title'])
  if code and r['status']=='ok':g[code].append(r)
 out=[];unmatched=0;ambig=0
 for i,h in enumerate(header[1:],1):
  code=fpkm_code(h);rr=g.get(code,[])
  if len(rr)!=1:unmatched+=not rr;ambig+=len(rr)>1;continue
  out.append({'column_index':i,'column':h,'accession':rr[0]['accession'],'group':rr[0]['group']})
 if len({r['accession'] for r in out})!=len(out):return [],len(header)-1,1
 return out,unmatched,ambig

def tab_header(t):
 line=t.readline();D(line,'Empty source table');d=prev.delimiter(line);h=next(csv.reader([line],delimiter=d));return h,d

def table(t):
 h,d=tab_header(t);rows=[];keys=[prev.key(s) for s in h];D(len(set(keys))==len(keys),'Duplicate normalized metadata column names')
 for r in csv.reader(t,delimiter=d):
  if not r:continue
  D(len(r)==len(h),'Metadata row width mismatch');rows.append(dict(zip(keys,r)))
 return h,rows

def pheno_map(t):
 h,d=tab_header(t);keys=[prev.key(x) for x in h];k=keys.index('group');D(len(h)>=2 and k!=0,'Unexpected phenotype schema');g=defaultdict(set)
 for r in csv.reader(t,delimiter=d):
  if not r:continue
  D(len(r)==len(h),'Phenotype width mismatch');v=prev.group(r[k],'TCGA-LUAD')
  if v!='unknown':g[prev.id_norm(r[0])].add(v)
 return g

def tcga_columns(header,g):
 by=defaultdict(list);stats=Counter();groups=Counter()
 for i,h in enumerate(header[1:],1):
  p=prev.tcga(h);n=prev.id_norm(h)
  if not p or p[1] not in {'01','11'}:stats['unrecognized_or_other_type']+=1;continue
  grp='tumor' if p[1]=='01' else 'normal';gs=g.get(n,set())
  if gs!={grp}:stats['phenotype_missing_or_conflicting']+=1;continue
  by[(p[0],grp)].append((i,n));groups[grp]+=1
 unique={k:v[0] for k,v in by.items() if len(v)==1};stats['ambiguous_patient_type_groups']=sum(len(v)>1 for v in by.values());stats['duplicate_or_multiple_columns_excluded']=sum(len(v) for v in by.values() if len(v)>1);stats['tumor_columns']=groups['tumor'];stats['normal_columns']=groups['normal'];stats['unique_tumor_patients']=sum(g=='tumor' for p,g in unique);stats['unique_normal_patients']=sum(g=='normal' for p,g in unique);stats['unique_paired_tumor_normal']=len({p for p,g in unique if g=='tumor'}&{p for p,g in unique if g=='normal'});return unique,stats

def resolve_tcga(mh,ih,mg,ig):
 a,as_=tcga_columns(mh,mg);b,bs=tcga_columns(ih,ig);pairs=[];discord=0
 for k in sorted(set(a)&set(b)):
  i,x=a[k];j,y=b[k]
  # Strict identical normalized barcode, one type-specific column per patient in both modalities.
  if x!=y:discord+=1;continue
  pairs.append({'patient':k[0],'group':k[1],'mrna_index':i,'mirna_index':j,'mrna_column':mh[i],'mirna_column':ih[j]})
 return pairs,a,b,as_,bs,discord

def firstval(row,keys):
 v={str(row[k]).strip() for k in keys if k in row and prev.valid(row[k])};return next(iter(v)) if len(v)==1 else ''
def patient_value(row):
 s=firstval(row,['patient_id','case_submitter_id','cases_0_submitter_id']);t=prev.tcga(s);return t[0] if t else ''
def uuids(row,keys):
 return {m.group().lower() for k in keys if k in row for m in UUID.finditer(str(row[k]))}
def lineage(man,gdc,header):
 # Evidence from file UUID joins; no guessing using patient ID alone.
 gmap=defaultdict(list)
 for row in gdc:
  for u in uuids(row,['id','file_id']):gmap[u].append(row)
 manby=defaultdict(list);stat=Counter()
 for r in man:
  p=patient_value(r)
  if not p:stat['manifest_rows_without_patient']+=1;continue
  manby[p].append(r)
 eligible=set();covered=set();all_primary=set()
 for patient,rr in manby.items():
  passed=[];duids=[]
  for r in rr:
   us=uuids(r,list(r));hits={u for u in us if u in gmap}
   if len(hits)!=1:stat['manifest_rows_without_unique_gdc_file_link']+=1;passed.append(False);continue
   u=next(iter(hits));gr=gmap[u];
   if len(gr)!=1:stat['manifest_rows_with_ambiguous_gdc_file']+=1;passed.append(False);continue
   q=gr[0];p=patient_value(q);g=prev.group(firstval(q,['cases_0_samples_0_sample_type','sample_type']),'TCGA-LUAD');bc=firstval(q,['cases_0_samples_0_submitter_id','sample_barcode']);bt=prev.tcga(bc)
   manifest_bc=firstval(r,['sample_barcode','sample_submitter_id']);mbt=prev.tcga(manifest_bc)
   if not p or p!=patient:stat['manifest_rows_patient_mismatch']+=1;passed.append(False);continue
   if bt and bt[0]!=patient or mbt and mbt[0]!=patient:stat['manifest_rows_barcode_patient_mismatch']+=1;passed.append(False);continue
   if bt and bt[1] and bt[1]!='01' or mbt and mbt[1] and mbt[1]!='01':stat['manifest_rows_not_primary']+=1;passed.append(False);continue
   manifest_group=prev.group(firstval(r,['sample_type','group']),'TCGA-LUAD')
   if g=='normal' or manifest_group=='normal':stat['manifest_rows_nonprimary_or_conflicting_type']+=1;passed.append(False);continue
   if g=='tumor' or (bt and bt[1]=='01'):
    passed.append(True);duids.append(u);stat['manifest_rows_primary_verified']+=1
   else:passed.append(False);stat['manifest_rows_type_unresolved_or_nonprimary']+=1
  if len(passed)==len(rr) and all(passed):all_primary.add(patient)
  if len(rr)==1 and passed==[True] and len(duids)==1:eligible.add(patient)
 hp=[prev.tcga(x) for x in header[1:]];hp={p[0] for p in hp if p and not p[1]};covered=hp&set(manby)
 stat.update({'manifest_rows':len(man),'manifest_patients':len(manby),'manifest_patient_multiple_rows':sum(len(v)>1 for v in manby.values()),'matrix_patient_headers':len(hp),'matrix_patients_in_manifest':len(covered),'matrix_patients_all_manifest_rows_primary':len(hp&all_primary),'matrix_patients_unique_manifest_file_verified_primary':len(hp&eligible)})
 return stat,hp&eligible

def qc_write(reader,header,selected,outpath,kind,geo=False):
 """All matrix values checked; output preserves original value strings, no transform."""
 st=Counter();seen=set();libs=[0.0]*(len(header)-1);end=not geo;idx=[i for i,name in selected];names=[name for i,name in selected];D(len(idx)==len(set(idx)) and len(names)==len(set(names)),'Repeated selected column');D(all(1<=i<len(header) for i in idx),'Selection out of bounds')
 with outpath.open('w',encoding='utf-8',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['feature_id']+names)
  for r in reader:
   if geo and r and r[0].strip().lower()=='!series_matrix_table_end':end=True;break
   if not r or len(r)==1 and not r[0].strip():continue
   st['rows']+=1
   if len(r)!=len(header):st['bad_width']+=1;continue
   feat=r[0].strip()
   if not prev.valid(feat):st['blank_feature_id']+=1
   elif feat in seen:st['duplicate_feature_id']+=1
   else:seen.add(feat)
   for j,x in enumerate(r[1:]):
    if not prev.valid(x):st['missing_values']+=1;continue
    try:v=float(x)
    except ValueError:st['nonnumeric_values']+=1;continue
    if not math.isfinite(v):st['nonfinite_values']+=1;continue
    st['numeric_values']+=1;libs[j]+=v
    if v<0:st['negative_values']+=1
    if not v.is_integer():st['noninteger_values']+=1
   w.writerow([r[0]]+[r[i] for i in idx])
 st['table_end_present']=int(end);st['source_columns']=len(header)-1;st['selected_columns']=len(idx);st['zero_sum_source_columns']=sum(x==0 for x in libs);st['zero_sum_selected_columns']=sum(libs[i-1]==0 for i in idx)
 fatal=st['bad_width']+st['blank_feature_id']+st['duplicate_feature_id']+st['nonnumeric_values']+st['nonfinite_values']+int(not end)
 if kind=='counts':fatal+=st['missing_values']+st['negative_values']+st['noninteger_values']+st['zero_sum_selected_columns']
 if kind=='fpkm':fatal+=st['negative_values']
 st['full_numeric_qc_pass']=int(fatal==0 and st['rows']>0 and len(idx)>0);return dict(st)

def audit_source(root,index,plan,role,selected,outpath,kind,geo):
 with open_source(root,index,plan,role) as t:
  if geo:
   for line in t:
    if line.strip().lower()=='!series_matrix_table_begin':break
   else:raise ValueError('Missing GEO table')
   header=next(csv.reader([next(t)],delimiter='\t'));d='\t'
  else:header,d=tab_header(t)
  stats=qc_write(csv.reader(t,delimiter=d),header,selected,outpath,kind,geo)
 return {'role':role,'value_type':kind,**stats,'output_sha256':prev.sha(outpath)}

def emit(path,rows,default):prev.csvout(path,rows,list(dict.fromkeys(k for r in rows for k in r)) if rows else default)

def run(args):
 plan=read_plan();root,index=prev.load_index(Path(args.step04a).resolve());out=ROOT/'Results'/'Step04C'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False);local=out/'LOCAL_ONLY';local.mkdir();source=verify_source(root,index,plan);print('Step04C: all',len(source),'source byte hashes verified',flush=True)
 geos={}
 for role in ['copd_mrna','copd_mirna','gse32863','gse19804','gse76925','gse57148_meta']:
  with open_source(root,index,plan,role) as t:geos[role]=geo_metadata(t)
 mr,mh=geos['copd_mrna'];mi,ih=geos['copd_mirna'];cp,reasons=resolve_copd(mr,mi);correct={(x['mrna'].lower(),x['mirna'].lower()) for x in cp};old=set()
 with open_source(root,index,plan,'old_copd_map') as t:
  hh,d=tab_header(t)
  for row in csv.reader(t,delimiter=d):
   if len(row)>1 and prev.GSM.fullmatch(row[0].strip()) and prev.GSM.fullmatch(row[1].strip()):old.add((row[1].strip().lower(),row[0].strip().lower()))
 copds={'mrna_samples':len(mr),'mirna_samples':len(mi),'matched_subjects':len(cp),'matched_copd':sum(r['group']=='case' for r in cp),'matched_controls':sum(r['group']=='control' for r in cp),'historical_suggested_pairs':len(old),'historical_pairs_confirmed_by_title':len(old&correct),'historical_pairs_not_supported_by_title':len(old-correct),'corrected_pairs_missing_from_historical_map':len(correct-old),**reasons};print('COPD confirmed title-code matches',copds['matched_subjects'],'case',copds['matched_copd'],'control',copds['matched_controls'],'old map unsupported',copds['historical_pairs_not_supported_by_title'],flush=True)
 localcp=[]
 for i,r in enumerate(cp,1):localcp.append({'analysis_subject':f'COPD_{i:03d}',**r})
 emit(local/'copd_subject_map.csv',localcp,['analysis_subject','group','mrna','mirna']);prev.jsonout(out/'copd_matching_summary.json',copds)
 hm={};g={}
 for mod in ['mrna','mirna']:
  with open_source(root,index,plan,'luad_'+mod+'_counts') as t:hm[mod]=tab_header(t)[0]
  with open_source(root,index,plan,'luad_'+mod+'_pheno') as t:g[mod]=pheno_map(t)
 tp,ma,ia,ms,mis,discord=resolve_tcga(hm['mrna'],hm['mirna'],g['mrna'],g['mirna']);tum=[r for r in tp if r['group']=='tumor'];nor=[r for r in tp if r['group']=='normal'];localtp=[{'analysis_subject':f'LUAD_{i:03d}',**r} for i,r in enumerate(tum,1)];
 emit(local/'luad_historical_tumor_subject_map.csv',localtp,['analysis_subject','patient','group']);emit(local/'luad_historical_all_shared_codes.csv',tp,['patient','group']);
 for tag,x in [('mrna',ma),('mirna',ia)]:emit(local/f'luad_{tag}_unique_phenotype_confirmed_columns.csv',[{'patient':p,'group':g,'column_index':i,'column_id':s} for (p,g),(i,s) in sorted(x.items())],['patient','group','column_index','column_id'])
 tcgas={'historical_unique_exact_primary_tumor_matches':len(tum),'historical_unique_exact_normal_matches':len(nor),'patient_type_matches_rejected_different_barcodes':discord,'mrna':dict(ms),'mirna':dict(mis)};prev.jsonout(out/'historical_luad_matching.json',tcgas);print('Historical TCGA strict primary-tumor subjects',len(tum),'normal matches',len(nor),flush=True)
 lineages=[];eligible={}
 for mod in ['mrna','mirna']:
  with open_source(root,index,plan,'expanded_'+mod) as t:hdr=tab_header(t)[0]
  with open_source(root,index,plan,'expanded_'+mod+'_manifest') as t:_,man=table(t)
  with open_source(root,index,plan,'gdc_'+mod) as t:_,gdc=table(t)
  stats,eligible[mod]=lineage(man,gdc,hdr);lineages.append({'modality':mod,**stats});print('Expanded',mod,'unique manifest file linked to primary GDC evidence',stats['matrix_patients_unique_manifest_file_verified_primary'],flush=True)
 emit(out/'expanded_luad_lineage.csv',lineages,['modality']);prev.jsonout(out/'expanded_luad_summary.json',{'patients_with_unique_primary_file_evidence_in_both_modalities':len(eligible['mrna']&eligible['mirna']),'matrix_construction_lineage_verified':False,'expanded_matrix_selected':False})
 ext=[];extsel={}
 for ds in ['gse32863','gse19804','gse76925','gse57148_meta']:
  dataset='GSE57148' if ds=='gse57148_meta' else ds.upper();r,h=geos[ds];classif,pairs,stats=paired_external(r,dataset);ext.append({'dataset':dataset,**stats});emit(local/f'{dataset}_sample_metadata.csv',classif,['accession','subject','group']);emit(local/f'{dataset}_paired_subjects.csv',pairs,['subject','tumor','normal']);extsel[ds]=(classif,pairs,h);print(dataset,'groups',stats['case'],stats['control'],stats['tumor'],stats['normal'],'pairs',stats['paired_tumor_normal'],'unresolved',stats['unresolved_or_conflicting'],flush=True)
 emit(out/'external_cohort_design.csv',ext,['dataset']);
 with open_source(root,index,plan,'gse57148_fpkm') as t:fh=tab_header(t)[0]
 fl,fu,fa=fpkm_links(fh,extsel['gse57148_meta'][0]);emit(local/'GSE57148_FPKM_column_links.csv',fl,['column_index','accession','group']);fpkm={'matrix_columns':len(fh)-1,'unique_links':len(fl),'case':sum(r['group']=='case' for r in fl),'control':sum(r['group']=='control' for r in fl),'unmatched':fu,'ambiguous':fa,'all_columns_linked':len(fl)==len(fh)-1 and not fa};prev.jsonout(out/'gse57148_fpkm_matching.json',fpkm)
 # Cohort-ready discovery matrices: retain original values, no annotation, no normalization, no filtering.
 # Only confirmed cross-modality cohorts are exported for subsequent feature mapping.
 qc=[]
 for mod,header in [('mrna',mh),('mirna',ih)]:
  pos={a:i for i,a in enumerate(header)};select=[(pos[r[mod]],r['analysis_subject']) for r in localcp];qc.append(audit_source(root,index,plan,'copd_'+mod,select,local/f'COPD_{mod}_source_log2_aligned.tsv','geo_processed_log2',True));print('COPD',mod,'full numeric QC',qc[-1]['full_numeric_qc_pass'],flush=True)
 for mod in ['mrna','mirna']:
  select=[(r[mod+'_index'],r['analysis_subject']) for r in localtp];qc.append(audit_source(root,index,plan,'luad_'+mod+'_counts',select,local/f'LUAD_{mod}_historical_counts_aligned.tsv','counts',False));print('LUAD',mod,'full numeric QC',qc[-1]['full_numeric_qc_pass'],flush=True)
 emit(out/'discovery_matrix_full_qc.csv',qc,['role']);emit(out/'source_verification.csv',source,['role']);
 summary={'status':'BIOLOGICAL_COHORT_RECONCILIATION_COMPLETE_REVIEW_REQUIRED','sources_verified':len(source),'copd_subject_matches':len(cp),'copd_case_matches':copds['matched_copd'],'copd_control_matches':copds['matched_controls'],'historical_luad_primary_matches':len(tum),'historical_luad_normal_matches':len(nor),'full_discovery_matrix_qc_pass':sum(r['full_numeric_qc_pass'] for r in qc),'full_discovery_matrix_qc_expected':4,'expanded_luad_selected':False,'external_fpkm_all_columns_linked':fpkm['all_columns_linked'],'feature_mapping_performed':False,'normalization_performed':False,'network_rebuilt':False,'phase1_modified':False,'limitations':['COPD subject links rely on source-deposited repeated numeric specimen/subject codes and matched diagnosis, not an independent hospital crosswalk.','TCGA strict matching requires one primary tumor column per patient and matching full normalized barcode; it does not claim matching aliquot.','Expanded lineage evidence concerns manifests, not actual matrix-generation replay.','GSE19804 is a female never-smoker lung cancer cohort; adenocarcinoma-only eligibility remains to be verified.','Local aligned matrices retain source probe/gene/miRNA identifiers and original deposited values; biological feature annotation and normalization not performed.']}
 prev.jsonout(out/'summary.json',summary);prev.jsonout(out/'config.json',{'script_sha256':prev.sha(Path(__file__)), 'audit_kernel_sha256':prev.sha(Path(prev.__file__)), 'pinned_inputs':{p.name:h for p,h in PINS.items()},'python':sys.version});prev.jsonout(local/'source_provenance.json',{'phase1_root':str(root),'selected':{role:{**plan[role],**index[plan[role]['candidate_id']]} for role in plan}});prev.jsonout(local/'local_artifact_sha256.json',{f.name:prev.sha(f) for f in sorted(local.iterdir()) if f.is_file()})
 pub=sorted(f for f in out.iterdir() if f.is_file());prev.jsonout(out/'output_sha256.json',{f.name:prev.sha(f) for f in pub});
 with zipfile.ZipFile(out/'Step04C_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
  for f in pub+[out/'output_sha256.json']:z.write(f,f.name)
 print('Status:',summary['status']);print('Review:',out/'Step04C_review_bundle.zip');print('Keep LOCAL_ONLY folder for subsequent annotation and normalization; do not upload it.')

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--step04a',required=True,help='Exact local Step04A result directory including local source index');run(p.parse_args())
if __name__=='__main__':main()
