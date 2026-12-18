"""Audit original feature identifiers and annotation evidence. No canonical mappings chosen."""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import argparse,csv,hashlib,io,json,re,sys,zipfile
import MLCLA_P2_Step04B as B
import MLCLA_P2_Step04C as C
ROOT=Path(__file__).resolve().parents[1]
PIN_C='9c9e8e189c024a2094bf18d4ab186333fb1732d9ce10da58f3ced1618dc33655'
D=B.demand
GENE=re.compile(r'^[A-Za-z][A-Za-z0-9._-]*$')
ENSG=re.compile(r'^(ENSG\d+)(?:\.\d+)?$')
MATURE=re.compile(r'^MIMAT\d+$',re.I)
HAIRPIN=re.compile(r'^MI\d+$',re.I)
HUMAN_MIR=re.compile(r'^hsa-(?:mir|let)-[A-Za-z0-9-]+(?:\*)?$',re.I)
ID_COLS={'id','id_ref','probe','probe_id','probeid','id_probe','gene_id','ensembl_gene_id','ensembl_id','ensembl','mirna_id','mirna','feature_id','probeset_id','probe_set_id'}
SYMBOL_COLS={'gene_symbol','gene_symbols','genesymbol','symbol','symbols'}
MIR_COLS={'mirna_id_list','mirna_name','mirna_symbol','mirna_gene_symbol','mirna_gene_symbols','mirna_symbol_list','mirna','mirna_id'}
ACC_COLS={'accession','accession_number','mirbase_accession','mirna_accession','mirbase_id'}
ENTREZ_COLS={'gene_id','entrez_gene_id','entrez_gene','entrez_id','entrez_geneid','entrezgene_id','entrezgene'}
ROLES={
 'GPL4133-tbl-1.txt':('COPD_mRNA','platform_gene'),
 'GPL4133_probe_to_symbol_fromGPL.csv':('COPD_mRNA','historical_gene'),
 'GPL7723-tbl-1.txt':('COPD_miRNA','platform_mirna'),
 'GPL7723_family.soft':('COPD_miRNA','platform_mirna'),
 'GPL7723_family.txt':('COPD_miRNA','platform_mirna'),
 'human_and_multi_miRNA_gene_symbols.csv':('COPD_miRNA','historical_mirna'),
 'human_and_multi_miRNA_gene_symbols_miRNA_filtered.csv':('COPD_miRNA','historical_mirna'),
 'human_and_multi_miRNA_gene_symbols_02.csv':('COPD_miRNA','historical_mirna'),
 'converted_miRNA_gene_symbols.csv':('COPD_miRNA','historical_mirna'),
 'converted_miRNA_gene_symbols_unfiltered.csv':('COPD_miRNA','historical_mirna'),
 'COPD_miRNA_mapping_qc.tsv':('COPD_miRNA','historical_mirna'),
 'luad_gene_id_mapping.csv':('LUAD_mRNA','historical_gene'),
 'GPL6884.annot.gz':('GSE32863','platform_gene'),
 'GPL570.annot.gz':('GSE19804','platform_gene'),
 'GPL10558.annot.gz':('GSE76925','platform_gene'),
}
STAGED={
 'COPD_mRNA':'COPD_mrna_source_log2_aligned.tsv','COPD_miRNA':'COPD_mirna_source_log2_aligned.tsv',
 'LUAD_mRNA':'LUAD_mrna_historical_counts_aligned.tsv','LUAD_miRNA':'LUAD_mirna_historical_counts_aligned.tsv'}
EXT={'GSE32863':'gse32863','GSE19804':'gse19804','GSE76925':'gse76925','GSE57148':'gse57148_fpkm'}
def read_json(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def csv_read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def emit(p,rs,fields):B.csvout(p,rs,fields)
def verified_bundle(p,expected):
 D(B.sha(p)==expected,'Wrong reviewed ZIP: '+p.name)
 with zipfile.ZipFile(p) as z:
  hs=json.loads(z.read('output_sha256.json'))
  D(all(hashlib.sha256(z.read(n)).hexdigest()==v for n,v in hs.items()),'Internal report digest mismatch')
  return json.loads(z.read('summary.json')),B.rows_csv(z.read('discovery_matrix_full_qc.csv'))
def verify_stage(run):
 s,qc=verified_bundle(run/'Step04C_review_bundle.zip',PIN_C)
 D(s['full_discovery_matrix_qc_pass']==4 and not s['expanded_luad_selected'],'Step04C gate failed')
 local=run/'LOCAL_ONLY';h=read_json(local/'local_artifact_sha256.json')
 D(h and all(Path(n).name==n for n in h),'Invalid local artifact names')
 D(all((local/n).is_file() and B.sha(local/n)==v for n,v in h.items()),'Step04C local artifact changed or missing')
 role_names={'copd_mrna':'COPD_mRNA','copd_mirna':'COPD_miRNA','luad_mrna_counts':'LUAD_mRNA','luad_mirna_counts':'LUAD_miRNA'}
 for r in qc:
  f=STAGED[role_names[r['role']]];D(h.get(f)==r['output_sha256'],'Staged matrix digest not anchored to reviewed QC')
 return local,len(h)
def feature_kind(x):
 if ENSG.fullmatch(x):return 'ensembl_gene'
 if MATURE.fullmatch(x):return 'mature_accession'
 if HAIRPIN.fullmatch(x):return 'hairpin_accession'
 if HUMAN_MIR.fullmatch(x):return 'human_mirna_label'
 if re.fullmatch(r'ILMN_\d+|A_\d+_P\d+|\d+_at|\d+_[asx]_at',x,re.I):return 'platform_probe_pattern'
 if x.isdigit():return 'numeric'
 if GENE.fullmatch(x):return 'symbol_like_not_validated'
 return 'other'
def matrix_features(t,geo=False):
 if geo:
  for line in t:
   if line.strip().lower()=='!series_matrix_table_begin':break
  else:raise ValueError('Missing series table')
  h=next(csv.reader([next(t)],delimiter='\t'));d='\t'
 else:h,d=C.tab_header(t)
 ids=[];end=not geo;bad=0;blank=0
 for r in csv.reader(t,delimiter=d):
  if geo and r and r[0].strip().lower()=='!series_matrix_table_end':end=True;break
  if not r or len(r)==1 and not r[0].strip():continue
  if len(r)!=len(h):bad+=1;continue
  x=r[0].strip()
  if not B.valid(x):blank+=1;continue
  ids.append(x)
 D(end,'Missing series table end')
 return ids,{'rows_valid_nonblank':len(ids),'unique_features':len(set(ids)),'duplicate_rows':len(ids)-len(set(ids)),'missing_feature_rows':blank,'bad_width_rows':bad,'sample_columns':len(h)-1}
def split_tokens(x):
 if not B.valid(x):return []
 return [v.strip() for v in re.split(r'\s*(?:///|//|/|;|\||,)\s*',x) if B.valid(v)]
def unique_field(keys,options):
 found=[i for i,k in enumerate(keys) if k in options]
 return found[0] if len(found)==1 else None
def annotation_table(t,kind,soft_expected=False):
 """Only resolve explicitly named columns. No fallback to arbitrary data columns."""
 line='';start=False
 for raw in t:
  s=raw.strip()
  if not s:continue
  if s.lower()=='!platform_table_begin':start=True;continue
  if s.startswith(('#','!','^')) and not re.match(r'^#?ID\t',s,re.I):continue
  line=raw;break
 D(line,'No annotation header')
 if soft_expected:D(start,'Missing SOFT platform table begin')
 d=B.delimiter(line);h=next(csv.reader([line],delimiter=d));keys=[B.key(x) for x in h]
 # Prefer platform probe ID or explicit gene ID; do not confuse Entrez Gene ID with probe ID.
 primary={'id','id_ref','probe','probe_id','probeid','id_probe','probeset_id','probe_set_id','feature_id'}
 idx=unique_field(keys,primary)
 if idx is None and not any(k in primary for k in keys):idx=unique_field(keys,{'gene_id','ensembl_gene_id','ensembl_id','ensembl'})
 if kind.endswith('mirna'):
  targets=unique_field(keys,MIR_COLS);acc=unique_field(keys,ACC_COLS);ent=None
 else:
  targets=unique_field(keys,SYMBOL_COLS);acc=None
  ent=unique_field(keys,ENTREZ_COLS)
  if ent==idx:ent=None
 D(idx is not None and targets is not None and idx!=targets,'Recognized unique feature/target fields unavailable')
 profile=Counter();mapping=defaultdict(set);accessions=defaultdict(set);entrez=defaultdict(set);seen=set();end=False
 for r in csv.reader(t,delimiter=d):
  if not r or len(r)==1 and not r[0].strip():continue
  if r[0].strip().lower()=='!platform_table_end':end=True;break
  if len(r)!=len(h):profile['bad_width']+=1;continue
  x=r[idx].strip()
  if not B.valid(x):profile['blank_id']+=1;continue
  if x in seen:profile['duplicate_id_rows']+=1
  seen.add(x);mapping[x].update(split_tokens(r[targets]))
  if acc is not None:accessions[x].update(split_tokens(r[acc]))
  if ent is not None:entrez[x].update(split_tokens(r[ent]))
 D(not start or end,'Missing SOFT platform table end')
 return mapping,accessions,entrez,dict(profile),{'id_header':keys[idx],'target_header':keys[targets],'accession_header':keys[acc] if acc is not None else '', 'entrez_header':keys[ent] if ent is not None else ''}
def normalized_id(x,scope):
 if scope=='LUAD_mRNA' and (m:=ENSG.fullmatch(x)):return m[1]
 return x
def evaluate(ids,mapping,acs,ent,scope,kind):
 norm=defaultdict(set)
 for x in mapping:norm[normalized_id(x,scope)].add(x)
 rows=[];cnt=Counter();target_sources=defaultdict(set)
 for x in sorted(set(ids)):
  exact=x in mapping;related=norm.get(normalized_id(x,scope),set())
  # Version-stripped match reported separately; collisions remain excluded.
  if exact:lookup=x;mode='exact'
  elif len(related)==1:lookup=next(iter(related));mode='version_stripped'
  else:lookup='';mode='ambiguous_source_id' if related else 'unmapped'
  targets=mapping.get(lookup,set());a=acs.get(lookup,set());e=ent.get(lookup,set());cnt[mode]+=1
  if not lookup:status=mode
  elif len(targets)==0:status='missing_target'
  elif len(targets)>1:status='multiple_targets'
  elif kind.endswith('mirna'):
   v=next(iter(targets))
   if not HUMAN_MIR.fullmatch(v):status='nonhuman_or_non_mirna_target'
   elif len(a)==1 and MATURE.fullmatch(next(iter(a))):status='single_human_label_mature_accession'
   else:status='human_label_accession_unverified'
  elif not GENE.fullmatch(next(iter(targets))):status='nonstandard_symbol'
  elif len(e)>1:status='multiple_entrez_targets'
  else:status='single_symbol_candidate'
  if status!=mode:cnt[status]+=1
  if status in {'single_symbol_candidate','single_human_label_mature_accession'}:
   target_sources[next(iter(targets))].add(x)
  rows.append(dict(feature_id=x,annotation_id=lookup,match_mode=mode,targets=';'.join(sorted(targets)),accessions=';'.join(sorted(a)),entrez=';'.join(sorted(e)),status=status))
 cnt['distinct_single_candidate_targets']=len(target_sources);cnt['targets_with_multiple_features']=sum(len(s)>1 for s in target_sources.values())
 return rows,cnt
def gse76925(rows):
 out=[]
 for r in rows:
  t=re.fullmatch(r'(case|cont|control)\s*\d+',r['title'].strip(),re.I)
  explicit={v for v in r['attrs'].get('copd',set())}
  cv={'case':'case','cont':'control','control':'control'}
  labels={cv.get(v,'unknown') for v in explicit}
  g=cv[t[1].lower()] if t else ''
  status='ok' if g and labels=={g} else 'unresolved'
  other=C.any_group(r['attrs'],['diagnosis','disease_state','disease','group','condition','status'],'GSE76925')
  if other and other!={g}:status='conflict'
  ids=r['attrs'].get('id',set());subject=next(iter(ids)) if len(ids)==1 else ''
  if not subject and status=='ok':status='no_unique_subject'
  out.append(dict(accession=r['accession'],subject=subject,group=g if status=='ok' else 'unknown',status=status))
 by=Counter(r['subject'] for r in out if r['status']=='ok')
 for r in out:
  if r['status']=='ok' and by[r['subject']]>1:r['status']='duplicate_subject';r['group']='unknown'
 return out
def histology19804(rows,pairs):
 """Only explicit histology-like fields, never infer from sex/smoking or tumor label."""
 lookup={r['accession']:r for r in rows};out=[]
 for p in pairs:
  a=lookup[p['tumor']]['attrs'];vals={v for k,vs in a.items() if k in {'histology','histologic_type','histological_type','tumor_histology','histologic_diagnosis','pathology','histopathology','diagnosis','cancer_type','tumor_type','cell_type'} for v in vs}
  cats=set()
  for v in vals:
   if re.fullmatch(r'(?:lung )?adenocarcinoma|luad|adeno(?:carcinoma)?',v,re.I):cats.add('adenocarcinoma')
   elif re.fullmatch(r'(?:lung )?(?:squamous(?: cell)? carcinoma|lusc|scc|large cell carcinoma|small cell carcinoma)',v,re.I):cats.add('other_explicit_histology')
  tag=next(iter(cats)) if len(cats)==1 else 'conflict' if cats else 'unverified'
  out.append({**p,'histology_status':tag})
 return out
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--step04a',required=True);ap.add_argument('--step04c',required=True);args=ap.parse_args()
 a=Path(args.step04a).resolve();c=Path(args.step04c).resolve()
 D(B.sha(ROOT/'Data'/'Step04C_local_review.zip')==PIN_C,'Packaged Step04C review modified')
 local0,n=verify_stage(c);root,index=B.load_index(a);plan=C.read_plan()
 with zipfile.ZipFile(B.INVENTORY) as z:catalog=B.rows_csv(z.read('candidates.csv'))
 out=ROOT/'Results'/'Step04D'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False);local=out/'LOCAL_ONLY';local.mkdir()
 print('Step04D: verified Step04C local artifacts',n,flush=True)
 sets={};profiles=[];kp=[]
 for scope,filename in STAGED.items():
  with (local0/filename).open(encoding='utf-8-sig',newline='') as t:ids,stats=matrix_features(t)
  D(not stats['duplicate_rows'] and not stats['missing_feature_rows'] and not stats['bad_width_rows'],'Staged matrix structure unexpected')
  sets[scope]=ids;profiles.append(dict(dataset=scope,**stats))
 for scope,role in EXT.items():
  r=plan[role]
  with B.bytes_open(root,index[r['candidate_id']]) as f:D(B.sha_stream(f)==r['sha256'],'External original source modified: '+role)
  with C.open_source(root,index,plan,role) as t:ids,stats=matrix_features(t,scope!='GSE57148')
  sets[scope]=ids;profiles.append(dict(dataset=scope,**stats))
 for scope,ids in sets.items():
  for k,v in sorted(Counter(feature_kind(x) for x in set(ids)).items()):kp.append(dict(dataset=scope,identifier_pattern=k,unique_features=v))
  emit(local/(scope+'_feature_ids.csv'),[dict(feature_id=x,identifier_pattern=feature_kind(x)) for x in sorted(set(ids))],['feature_id','identifier_pattern'])
  print(scope,'features',len(set(ids)),flush=True)
 emit(out/'feature_profiles.csv',profiles,['dataset','rows_valid_nonblank','unique_features','duplicate_rows','missing_feature_rows','bad_width_rows','sample_columns'])
 emit(out/'identifier_patterns.csv',kp,['dataset','identifier_pattern','unique_features'])
 annotated=[];occ=[];seen={};mapresults={}
 for r in catalog:
  if r['filename'] not in ROLES:continue
  scope,kind=ROLES[r['filename']]
  rec=index[r['candidate_id']];row=dict(candidate_id=r['candidate_id'],filename=r['filename'],dataset=scope,annotation_kind=kind)
  try:
   with B.bytes_open(root,rec) as f:digest=B.sha_stream(f)
   row['sha256']=digest;key=(scope,kind,digest)
   if key in seen:row.update(status='duplicate_bytes',representative=seen[key]);occ.append(row);continue
   aid=r['candidate_id'];seen[key]=aid;row.update(status='distinct',representative=aid);occ.append(row)
   with B.text_open(root,rec,r['filename']) as t:
    m,ac,e,p,headers=annotation_table(t,kind,'family.' in r['filename'])
   mapping,cnt=evaluate(sets[scope],m,ac,e,scope,kind)
   emit(local/(aid+'_candidate_feature_map.csv'),mapping,['feature_id','annotation_id','match_mode','targets','accessions','entrez','status'])
   mapresults[aid]=(scope,kind,{x['feature_id']:(x['targets'],x['accessions']) for x in mapping if x['status'] in {'single_symbol_candidate','single_human_label_mature_accession'}})
   annotated.append({**row,'audit_status':'audited','annotation_ids':len(m),**headers,**p,**cnt})
   print(scope,r['filename'],'exact',cnt['exact'],'single symbol',cnt['single_symbol_candidate'],'single mature',cnt['single_human_label_mature_accession'],flush=True)
  except (ValueError,OSError,UnicodeError,csv.Error,zipfile.BadZipFile) as ex:
   if 'status' not in row:row['status']='read_error';occ.append(row)
   annotated.append({**row,'audit_status':'review_required','reason':str(ex) if str(ex) in {'No annotation header','Missing SOFT platform table begin','Recognized unique feature/target fields unavailable','Missing SOFT platform table end'} else type(ex).__name__})
   print(scope,r['filename'],'REVIEW_REQUIRED',flush=True)
 fields=list(dict.fromkeys(k for r in annotated for k in r));emit(out/'annotation_audit.csv',annotated,fields)
 emit(out/'annotation_occurrences.csv',occ,list(dict.fromkeys(k for r in occ for k in r)))
 compare=[]
 from itertools import combinations
 for (a,(sc,ka,ma)),(b,(sc2,kb,mb)) in combinations(mapresults.items(),2):
  if sc!=sc2:continue
  common=ma.keys()&mb.keys()
  compare.append(dict(dataset=sc,source_a=a,source_b=b,shared_single_target_features=len(common),agreement=sum(ma[x]==mb[x] for x in common),different=sum(ma[x]!=mb[x] for x in common)))
 emit(out/'annotation_agreement.csv',compare,['dataset','source_a','source_b','shared_single_target_features','agreement','different'])
 extstats={}
 # Correct GEO 'cont' category using explicit original title and characteristic.
 with C.open_source(root,index,plan,'gse76925') as t:rows,_=C.geo_metadata(t)
 corrected=gse76925(rows);emit(local/'GSE76925_corrected_groups.csv',corrected,['accession','subject','group','status'])
 extstats['GSE76925']=dict(Counter(r['group'] for r in corrected));extstats['GSE76925']['all_resolved']=all(r['status']=='ok' for r in corrected)
 # Audit histological eligibility of GSE19804 without extrapolating from cohort name.
 with C.open_source(root,index,plan,'gse19804') as t:rows,_=C.geo_metadata(t)
 _,pairs,_=C.paired_external(rows,'GSE19804');D(len(pairs)==60,'GSE19804 pair recount differs from reviewed result');histo=histology19804(rows,pairs)
 emit(local/'GSE19804_histology_audit.csv',histo,['subject','tumor','normal','histology_status'])
 extstats['GSE19804']=dict(Counter(r['histology_status'] for r in histo))
 extstats['GSE57148']={'matched_fpkm_columns_retained':len(csv_read(local0/'GSE57148_FPKM_column_links.csv')),'unmatched_columns_not_imputed':3}
 B.jsonout(out/'external_eligibility.json',extstats)
 summary={'status':'FEATURE_ANNOTATION_AUDIT_COMPLETE_REVIEW_REQUIRED','step04c_local_artifacts_verified':n,'feature_sets_audited':len(sets),'annotation_occurrences':len(occ),'distinct_annotation_audits':len(annotated),'annotation_tables_audited':sum(r['audit_status']=='audited' for r in annotated),'annotation_tables_review_required':sum(r['audit_status']!='audited' for r in annotated),'canonical_feature_mapping_performed':False,'normalization_performed':False,'network_rebuilt':False,'phase1_modified':False,'external_eligibility':extstats,'limitations':['Annotation sources discovered by frozen filename plan; all duplicate copies compared by bytes. Annotation digest established now, not a proof of original download provenance.','Source labels are candidates only; modern approved HGNC identifiers and miRBase accession lineage are required before final cross-disease mapping.','TCGA miRNA labels are not assumed mature or equated to array mature microRNAs.','No probes collapsed, expression changed or networks rebuilt.']}
 B.jsonout(out/'summary.json',summary);B.jsonout(out/'config.json',{'step04c_review_sha256':PIN_C,'step04d_sha256':B.sha(Path(__file__)),'step04a_review_sha256':B.PINS[B.INVENTORY],'python':sys.version})
 B.jsonout(local/'provenance.json',{'step04a_run':str(a),'step04c_run':str(c),'phase1_root':str(root),'candidate_paths':{r['candidate_id']:index[r['candidate_id']] for r in occ}})
 B.jsonout(local/'local_artifact_sha256.json',{p.name:B.sha(p) for p in local.iterdir() if p.is_file()})
 pub=sorted(p for p in out.iterdir() if p.is_file());B.jsonout(out/'output_sha256.json',{p.name:B.sha(p) for p in pub})
 with zipfile.ZipFile(out/'Step04D_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
  for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
 print('GSE76925:',extstats['GSE76925']);print('GSE19804 histology:',extstats['GSE19804'])
 print('Status:',summary['status']);print('Review:',out/'Step04D_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
if __name__=='__main__':main()
