"""Read-only source/metadata reconciliation. No scientific source is selected automatically."""
from collections import Counter, defaultdict
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
import argparse,csv,gzip,hashlib,io,json,math,os,re,sys,zipfile

ROOT=Path(__file__).resolve().parents[1]
INVENTORY=ROOT/'Data'/'Step04A_local_review.zip'
SHORTLIST=ROOT/'Data'/'shortlist.json'
PINS={INVENTORY:'766992802ae952823b579ea2ba2bd863516e519e07a0f247259a496fcb49442f',SHORTLIST:'a73ba191a353496791491a09d1cedc09e91c0d76d6515b774a857640db409539'}
NA={'','na','nan','n/a','null','none','--','not available','not applicable','unknown','not reported','missing','[not available]'}
ANNOT={'gene_id','gene_symbol','gene_name','gene_type','gene_biotype','symbol','ensembl_id','ensembl','gene','mirna','mirna_id','id_ref','probe','probe_id','id','feature','feature_id','description','chromosome','chr','start','end','length','entrez_id','entrez','unmapped','name','transcript_id','accession','ensembl_gene_id'}
IDKEY=re.compile(r'(^|_)(sample|patient|subject|donor|case|participant|individual|aliquot|specimen|barcode|gsm|geo_accession|submitter_id)($|_)')
SUBJECTKEY=re.compile(r'(^|_)(patient|subject|donor|participant|individual|case)(?:_?(?:id|identifier|number|no|code|submitter_id))?$')
GROUPKEY=re.compile(r'(^|_)(group|diagnosis|disease|disease_state|condition|status|phenotype|sample_type|tissue_type|tumor_normal|tumour_normal)$')
TCGA=re.compile(r'^TCGA[-.]([A-Z0-9]{2})[-.]([A-Z0-9]{4})(?:[-.]([0-9]{2})([A-Z])?(?:[-.][A-Z0-9]+)*)?$',re.I)
GSM=re.compile(r'^GSM\d+$',re.I)

def demand(cond,msg):
 if not cond:raise ValueError(msg)
def key(x):return re.sub(r'[^a-z0-9]+','_',str(x).strip().lower()).strip('_')
def clean(x):return str(x).strip().strip('"').strip().casefold()
def valid(x):return clean(x) not in NA
def group(x,dataset):
 """Conservative explicit category classifier; never infers COPD from smoker alone."""
 s=clean(x);s=re.sub(r'[_-]+',' ',s);s=re.sub(r'\s+',' ',s).strip()
 if not valid(s):return 'unknown'
 if dataset in {'GSE38974','GSE57148','GSE76925'}:
  if re.fullmatch(r'(?:non copd|no copd|without copd|control(?:s| subjects?| smokers?)?|healthy(?: controls?| subjects?)?|normal(?: lung)?|smoker controls?|smoking controls?)',s):return 'control'
  if re.fullmatch(r'(?:copd(?: patients?| cases?| subjects?| smokers?| gold\s*[1-4iv]+)?|chronic obstructive pulmonary disease)',s):return 'case'
 else:
  if re.fullmatch(r'(?:normal(?: tissue| lung| sample)?|solid tissue normal|adjacent normal(?: tissue| lung)?|non tumou?r(?: tissue)?|non cancer(?:ous)?(?: tissue)?|control(?:s| tissue)?)',s):return 'normal'
  if re.fullmatch(r'(?:primary (?:solid )?tumou?r|tumou?r(?: tissue| sample)?|lung adenocarcinoma|adenocarcinoma|cancer(?: tissue)?|luad)',s):return 'tumor'
 return 'unknown'

def tcga(x):
 m=TCGA.fullmatch(str(x).strip().strip('"'))
 if not m:return None
 patient='TCGA-'+m[1].upper()+'-'+m[2].upper();typ=m[3] or '';vial=m[4] or ''
 return patient,typ,vial.upper()
def id_norm(x):
 s=str(x).strip().strip('"'); t=tcga(s)
 if t:return s.upper().replace('.','-')
 return clean(s)
def id_class(x):
 s=str(x).strip().strip('"');t=tcga(s)
 if t:return 'tcga_sample' if t[1] else 'tcga_patient'
 if GSM.fullmatch(s):return 'geo_gsm'
 return 'other'
def fingerprint(values):
 return hashlib.sha256('\n'.join(sorted(values)).encode()).hexdigest()
def sha_stream(f):
 h=hashlib.sha256()
 for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def sha(p):
 with p.open('rb') as f:return sha_stream(f)
def jsonout(p,a):p.write_text(json.dumps(a,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def csvout(path,rows,fields):
 with path.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
def rows_csv(s):return list(csv.DictReader(io.StringIO(s.decode('utf-8-sig'))))

def pin_inputs():
 for p,d in PINS.items():demand(sha(p)==d,'Pinned input changed: '+p.name)
 with zipfile.ZipFile(INVENTORY) as z:
  hashes=json.loads(z.read('output_sha256.json'));demand(all(hashlib.sha256(z.read(n)).hexdigest()==v for n,v in hashes.items()),'Step04A upload integrity mismatch')
  source=rows_csv(z.read('candidates.csv'));catalog={r['candidate_id']:r for r in source};demand(len(catalog)==len(source)==8909,'Unexpected catalog size')
 selected=json.loads(SHORTLIST.read_text());demand(len(selected)==132,'Unexpected shortlist size')
 for r in selected:
  orig=catalog[r['candidate_id']];demand(r['filename']==orig['filename'] and r['bytes']==int(orig['bytes']) and r['expected_sha256']==orig['sha256'],'Shortlist mismatch')
 return selected

def load_index(run):
 review=run/'Step04A_review_bundle.zip';demand(review.is_file() and sha(review)==PINS[INVENTORY],'Select the exact Step04A run that was uploaded (review ZIP digest differs)')
 src=Path(json.loads((run/'LOCAL_ONLY_source_root.json').read_text(encoding='utf-8'))['phase1_root']).resolve();demand(src.is_dir(),'Original Phase 1 path unavailable')
 with (run/'LOCAL_ONLY_candidate_paths.csv').open(encoding='utf-8-sig',newline='') as f:raw=list(csv.DictReader(f))
 index={a['candidate_id']:a for a in raw};demand(len(index)==len(raw)==8909,'Invalid local path index')
 for a in raw:
  context=a['relative_path']+'/'+a['zip_member'];demand(a['candidate_id']=='C'+hashlib.sha256(context.encode()).hexdigest()[:16],'Candidate ID/index mismatch')
 return src,index

def local_file(root,rec):
 p=root/rec['relative_path'];p=p.resolve();demand(p.is_relative_to(root) and p.is_file(),'Indexed path unavailable or outside Phase 1')
 return p
@contextmanager
def bytes_open(root,rec):
 p=local_file(root,rec)
 if rec['zip_member']:
  with zipfile.ZipFile(p) as z:
   with z.open(rec['zip_member']) as f:yield f
 else:
  with p.open('rb') as f:yield f
@contextmanager
def text_open(root,rec,filename):
 with bytes_open(root,rec) as raw:
  if filename.casefold().endswith('.gz'):
   with gzip.GzipFile(fileobj=raw) as gz:
    with io.TextIOWrapper(gz,encoding='utf-8-sig',errors='strict',newline='') as t:yield t
  else:
   with io.TextIOWrapper(raw,encoding='utf-8-sig',errors='strict',newline='') as t:yield t

def delimiter(line):return '\t' if line.count('\t')>line.count(',') else ','
def public_field(s):
 # Only expose generic recognized keys and safe tokens, never actual sample labels.
 k=key(s)
 if len(k)>80 or GSM.fullmatch(str(s)) or tcga(str(s)):return 'other_field'
 if k in ANNOT or k in {'id','title','age','sex','gender','smoking','smoking_status','batch','platform','tissue','histology','disease','diagnosis','condition','status','group'} or IDKEY.search(k) or GROUPKEY.search(k):return k
 return 'other_field'
def numeric_stats(vals):
 n=0;bad=0;miss=0;neg=0;ints=0;mn=None;mx=None
 for x in vals:
  if not valid(x):miss+=1;continue
  try:v=float(x)
  except (ValueError,TypeError):bad+=1;continue
  if not math.isfinite(v):bad+=1;continue
  n+=1;neg+=v<0;ints+=v.is_integer();mn=v if mn is None else min(mn,v);mx=v if mx is None else max(mx,v)
 return {'numeric_preview_n':n,'missing_preview_n':miss,'nonnumeric_preview_n':bad,'negative_preview_n':neg,'integer_preview_n':ints,'min_preview':mn,'max_preview':mx}

def matrix_audit(reader,header,stop_geo=False):
 # Explicit ID columns preferred. Other columns remain candidate sample columns, not asserted samples.
 gid=[i for i,x in enumerate(header) if key(x) in {'gene_id','gene_symbol','gene','id_ref','mirna_id','mirna','symbol','probe_id','feature_id','id','ensembl_id'}]
 feat=gid[0] if gid else 0
 ix=[i for i,x in enumerate(header) if i!=feat and key(x) not in ANNOT]
 recognized=[i for i in ix if id_class(header[i])!='other']
 # If all/most columns are recognized, include other columns in the diagnostic without treating them as definite samples.
 names=[id_norm(header[i]) for i in ix if valid(header[i])];ids=set(names);cl=Counter(id_class(v) for v in names)
 n=0;bad_width=0;blank_feat=0;dup=0;seen=set();preview=[];end=False
 for row in reader:
  if stop_geo and row and row[0].strip().lower()=='!series_matrix_table_end':end=True;break
  if not row or (len(row)==1 and not row[0].strip()):continue
  if stop_geo and row[0].startswith('!'):continue
  n+=1
  if len(row)!=len(header):bad_width+=1;continue
  value=row[feat].strip()
  if not valid(value):blank_feat+=1
  elif value in seen:dup+=1
  else:seen.add(value)
  if n<=64:preview.extend(row[i] for i in ix)
 patients=defaultdict(set)
 for x in ids:
  t=tcga(x)
  if t:patients[t[0]].add(t[1])
 out={'features':n,'header_columns':len(header),'candidate_sample_columns':len(ix),'unique_nonblank_candidate_ids':len(ids),'duplicate_candidate_headers':len(names)-len(ids),'missing_candidate_headers':len(ix)-len(names),'geo_accession_headers':cl['geo_gsm'],'tcga_sample_headers':cl['tcga_sample'],'tcga_patient_headers':cl['tcga_patient'],'other_headers':cl['other'],'unique_tcga_patients':len(patients),'tcga_patients_with_both_01_11':sum({'01','11'}<=v for v in patients.values()),'tcga_patients_with_primary_code_01':sum('01' in v for v in patients.values()),'tcga_patients_with_normal_code_11':sum('11' in v for v in patients.values()),'bad_width_rows':bad_width,'blank_feature_ids':blank_feat,'duplicate_feature_ids':dup,'geo_table_end_present':end if stop_geo else '',**numeric_stats(preview)}
 return out,ids,patients

def read_matrix(t):
 while True:
  line=t.readline()
  if not line:raise ValueError('No matrix header')
  if line.strip() and not line.startswith(('#','!','^')):break
 d=delimiter(line);header=next(csv.reader([line],delimiter=d));demand(len(header)>1,'No tabular matrix header')
 return matrix_audit(csv.reader(t,delimiter=d),header)

def summarize_ids(values,group_vectors,dataset):
 ids=[id_norm(v) for v in values if valid(v)];counts=Counter(ids);unique=set(ids);gmap=defaultdict(set)
 # Multiple fields may provide conflicting evidence; count unknown and conflicts explicitly.
 for i,v in enumerate(values):
  if not valid(v):continue
  for vec in group_vectors:
   if i<len(vec):
    g=group(vec[i],dataset)
    if g!='unknown':gmap[id_norm(v)].add(g)
 gc=Counter(next(iter(gmap[x])) if len(gmap[x])==1 else 'conflict' if len(gmap[x])>1 else 'unknown' for x in unique)
 pats=defaultdict(set)
 for x in unique:
  t=tcga(x)
  if t:
   for g in gmap[x]:pats[t[0]].add(g)
   if t[1]=='01':pats[t[0]].add('tumor')
   if t[1]=='11':pats[t[0]].add('normal')
 return {'unique_ids':len(unique),'duplicate_ids':sum(v-1 for v in counts.values()),'missing_ids':len(values)-len(ids),'geo_ids':sum(id_class(x)=='geo_gsm' for x in unique),'tcga_patient_ids':sum(id_class(x)=='tcga_patient' for x in unique),'tcga_sample_ids':sum(id_class(x)=='tcga_sample' for x in unique),'identified_case':gc['case'],'identified_control':gc['control'],'identified_tumor':gc['tumor'],'identified_normal':gc['normal'],'unknown_group':gc['unknown'],'conflicting_group':gc['conflict'],'tcga_unique_patients':len(pats),'tcga_patient_both_groups_or_types':sum({'tumor','normal'}<=g for g in pats.values())},unique,gmap

def geo_audit(t,dataset):
 fields=defaultdict(list);header=None;m=None;ids=set();patients={}
 for line in t:
  if line.startswith('!series_matrix_table_begin'):
   for headerline in t:
    if headerline.strip():break
   else:break
   delim=delimiter(headerline);header=next(csv.reader([headerline],delimiter=delim))
   m,ids,patients=matrix_audit(csv.reader(t,delimiter=delim),header,True);break
  if line.startswith('!Sample_'):
   parts=next(csv.reader([line],delimiter='\t'));k=key(parts[0].removeprefix('!Sample_'));fields[k].append(parts[1:])
 access=fields.get('geo_accession',[[]])[0];titles=fields.get('title',[[]])[0];n=len(access)
 attrs=defaultdict(lambda:['']*n);all_keys=set();inconsistent=0
 for k,vectors in fields.items():
  if k in {'geo_accession','title'}:continue
  for vec in vectors:
   if len(vec)!=n:inconsistent+=1;continue
   if k.startswith('characteristics'):
    for i,raw in enumerate(vec):
     label,sep,value=raw.partition(':')
     if sep:
      akey=key(label);all_keys.add(akey)
      if attrs[akey][i] and attrs[akey][i]!=value.strip():attrs[akey][i]='';continue
      attrs[akey][i]=value.strip()
   elif GROUPKEY.search(k) or SUBJECTKEY.search(k):
    attrs[k]=vec;all_keys.add(k)
 # Explicit fields only. Title matches are exploratory, never used to assign group or subject.
 gvec=[v for k,v in attrs.items() if GROUPKEY.search(k)]
 gs,aset,gmap=summarize_ids(access,gvec,dataset)
 subj={k:v for k,v in attrs.items() if SUBJECTKEY.search(k)}
 obs={'matrix_present':m is not None,'series_metadata_accessions':n,'series_titles':len(titles),'series_metadata_width_mismatches':inconsistent,'matrix_headers_matching_GSM':len(aset&ids),'matrix_header_not_in_series_accessions':len(ids-aset),'series_accessions_not_in_matrix':len(aset-ids) if m else '', 'subject_fields':';'.join(sorted(subj)),'group_fields':';'.join(sorted(k for k in attrs if GROUPKEY.search(k))),**gs}
 return m,ids,patients,obs,aset,gmap,{k:v for k,v in subj.items()},access,titles,gvec

def metadata_audit(t,dataset,suggest=False):
 line=t.readline()
 if not line:return [],[],[]
 delim=delimiter(line);header=next(csv.reader([line],delimiter=delim));demand(len(header)<=1000,'Metadata candidate too wide')
 data=[];bad=0
 for row in csv.reader(t,delimiter=delim):
  if not row or not any(x.strip() for x in row):continue
  if len(row)!=len(header):bad+=1;continue
  data.append(row)
  demand(len(data)<=100000,'Metadata candidate unexpectedly exceeds 100,000 rows')
 keys=[key(x) for x in header];cols=list(zip(*data)) if data else [() for _ in header]
 gf=[i for i,k in enumerate(keys) if GROUPKEY.search(k)];gv=[cols[i] for i in gf]
 index=[];col_records=[];pairs=[]
 for i,v in enumerate(cols):
  cls=Counter(id_class(x) for x in v if valid(x));typical=cls['geo_gsm']+cls['tcga_sample']+cls['tcga_patient'];
  if typical or IDKEY.search(keys[i]) or keys[i] in {'id','title'}:
   stats,ids,gmap=summarize_ids(v,gv,dataset)
   rec={'column_index':i,'field_hint':public_field(header[i]),'rows':len(data),'bad_width_rows':bad,'recognized_group_fields':';'.join(public_field(header[j]) for j in gf),**stats}
   col_records.append(rec);index.append((i,ids,gmap,keys[i],list(v)))
 if suggest:
  for i in range(len(cols)):
   for j in range(i+1,len(cols)):
    pp={(id_norm(a),id_norm(b)) for a,b in zip(cols[i],cols[j]) if valid(a) and valid(b)}
    if pp:pairs.append((i,j,pp))
 return col_records,index,pairs

def match_stats(a,b):
 return dict(overlap=len(a&b),left_only=len(a-b),right_only=len(b-a))
def unique_link(values,access):
 d=defaultdict(set)
 for v,x in zip(values,access):
  if valid(v) and valid(x):d[clean(v)].add(id_norm(x))
 return {v:next(iter(ids)) for v,ids in d.items() if len(ids)==1},sum(len(ids)>1 for ids in d.values())

def run(args):
 shortlist=pin_inputs();phase1,index=load_index(Path(args.step04a).resolve());out=ROOT/'Results'/'Step04B'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False)
 files=[];matrows=[];metarows=[];georows=[];geo_subject_rows=[];matrix_data=[];meta_data=[];geo_data=[];suggested=[];errors=[];seen={}
 print('Step04B: auditing',len(shortlist),'candidate occurrences | no source selection',flush=True)
 for at,r in enumerate(shortlist,1):
  cid=r['candidate_id'];rec=index[cid];base={k:r[k] for k in ['candidate_id','filename','dataset','modality','kind','generation']};digest='';rep='';status='';detail=''
  try:
   p=local_file(phase1,rec)
   if rec['zip_member']:
    with zipfile.ZipFile(p) as z:size=z.getinfo(rec['zip_member']).file_size
   else:size=p.stat().st_size
   demand(size==r['bytes'],'Size differs from Step04A')
   with bytes_open(phase1,rec) as f:digest=sha_stream(f)
   demand(not r['expected_sha256'] or digest==r['expected_sha256'],'Historical pinned file digest mismatch')
   ident=(digest,r['dataset'],r['modality'],r['kind'],r['generation'])
   if ident in seen:rep=seen[ident];status='duplicate_bytes'
   else:
    rep=cid
    with text_open(phase1,rec,r['filename']) as t:
     if r['kind']=='matrix':
      stats,ids,patients=read_matrix(t);matrows.append({**base,'sha256':digest,**stats});matrix_data.append((base,ids,patients))
     elif r['kind']=='geo_series':
      stats,ids,patients,obs,aset,gmap,subj,acc,titles,gvec=geo_audit(t,r['dataset']);georows.append({**base,'sha256':digest,**obs});geo_data.append((base,aset,gmap,subj,acc,titles,gvec));meta_data.append((base,'geo_accession',aset,gmap));
      if titles:
       _,title_ids,title_groups=summarize_ids(titles,gvec,r['dataset']);meta_data.append((base,'geo_title_exploratory',title_ids,title_groups))
      for field,values in subj.items():
       by_subject=defaultdict(set);ns=Counter()
       for value,accession in zip(values,acc):
        if valid(value) and valid(accession):
         ns[clean(value)]+=1;by_subject[clean(value)].update(gmap.get(id_norm(accession),set()))
       geo_subject_rows.append({**base,'subject_field':field,'unique_nonblank_values':len(ns),'values_with_multiple_samples':sum(n>1 for n in ns.values()),'values_with_both_tumor_normal':sum({'tumor','normal'}<=g for g in by_subject.values()),'values_with_both_case_control':sum({'case','control'}<=g for g in by_subject.values()),'confirmed_pairing':False})
      if stats is not None:matrows.append({**base,'sha256':digest,**stats});matrix_data.append((base,ids,patients))
     else:
      cols,md,pp=metadata_audit(t,r['dataset'],r['kind']=='suggested_pairs');metarows.extend({**base,'sha256':digest,**a} for a in cols);meta_data.extend((base,f'column_{i}:{public_field(name)}',ids,gmap) for i,ids,gmap,name,v in md);suggested.extend((base,i,j,pairs) for i,j,pairs in pp)
    seen[ident]=rep;status='audited'
  except (OSError,ValueError,EOFError,UnicodeError,zipfile.BadZipFile,RuntimeError,KeyError,csv.Error) as e:
   status='review_error';detail=type(e).__name__;errors.append(dict(candidate_id=cid,error=detail))
  files.append({**base,'expected_bytes':r['bytes'],'sha256':digest,'representative_candidate_id':rep,'status':status,'error_type':detail})
  if at%10==0 or at==len(shortlist):print(at,'/',len(shortlist),'occurrences | distinct audited',len(seen),'| errors',len(errors),flush=True)
 matches=[]
 for a,aid,ap in matrix_data:
  for b,bfield,bid,gmap in meta_data:
   if a['dataset']!=b['dataset'] or b['modality'] not in {a['modality'],'both'}:continue
   st=match_stats(aid,bid)
   if not st['overlap']:continue
   matched=aid&bid;gc=Counter(next(iter(gmap[x])) if len(gmap[x])==1 else 'conflict' if len(gmap[x])>1 else 'unknown' for x in matched)
   matches.append(dict(dataset=a['dataset'],modality=a['modality'],matrix_id=a['candidate_id'],matrix_generation=a['generation'],metadata_id=b['candidate_id'],metadata_generation=b['generation'],metadata_field=bfield,**st,matched_case=gc['case'],matched_control=gc['control'],matched_tumor=gc['tumor'],matched_normal=gc['normal'],matched_unknown=gc['unknown'],matched_conflict=gc['conflict']))
 pairs=[]
 for a,aid,ap in matrix_data:
  if a['dataset'] not in {'GSE38974','TCGA-LUAD'} or a['modality']!='mRNA':continue
  for b,bid,bp in matrix_data:
   if b['dataset']!=a['dataset'] or b['modality']!='miRNA':continue
   shared=set(ap)&set(bp)
   pairs.append(dict(dataset=a['dataset'],mrna_id=a['candidate_id'],mirna_id=b['candidate_id'],mrna_generation=a['generation'],mirna_generation=b['generation'],generation_matches=a['generation']==b['generation'],exact_column_id_overlap=len(aid&bid),tcga_patient_overlap=len(shared),tcga_patients_both_primary_01=sum('01' in ap[x] and '01' in bp[x] for x in shared),tcga_patients_both_normal_11=sum('11' in ap[x] and '11' in bp[x] for x in shared),tcga_patients_with_unknown_type_either=sum('' in ap[x] or '' in bp[x] for x in shared)))
 geolinks=[]
 for a,aset,ag,asub,aa,atitle,_ in geo_data:
  if a['dataset']!='GSE38974' or a['modality']!='mRNA':continue
  for b,bset,bg,bsub,ba,btitle,_ in geo_data:
   if b['dataset']!='GSE38974' or b['modality']!='miRNA':continue
   variants=[('title_exact_exploratory',atitle,btitle)]+[(f'{ak}__{bk}',av,bv) for ak,av in asub.items() for bk,bv in bsub.items()]
   for field,left,right in variants:
    al,ad=unique_link(left,aa);bl,bd=unique_link(right,ba);shared=set(al)&set(bl);cg=Counter()
    for k in shared:
     x,y=ag.get(al[k],set()),bg.get(bl[k],set())
     cg['consistent' if len(x)==len(y)==1 and x==y else 'discordant' if len(x)==len(y)==1 and x!=y else 'unknown']+=1
    geolinks.append(dict(mrna_series=a['candidate_id'],mirna_series=b['candidate_id'],link_field=field,matching_unique_values=len(shared),mrna_ambiguous_values=ad,mirna_ambiguous_values=bd,group_consistent=cg['consistent'],group_discordant=cg['discordant'],group_unknown=cg['unknown'],confirmed_patient_pairing=False))
 suggrows=[]
 for a,i,j,pp in suggested:
  for l,ls,*_ in geo_data:
   if l['dataset']!='GSE38974' or l['modality']!='mRNA':continue
   for r,rs,*_ in geo_data:
    if r['dataset']!='GSE38974' or r['modality']!='miRNA':continue
    for direction in ('forward','reverse'):
     p={(x,y) if direction=='forward' else (y,x) for x,y in pp};validpairs={(x,y) for x,y in p if x in ls and y in rs};
     if not validpairs:continue
     suggrows.append(dict(candidate_id=a['candidate_id'],column_i=i,column_j=j,direction=direction,mrna_series=l['candidate_id'],mirna_series=r['candidate_id'],pairs_total=len(p),pairs_with_accessions_in_both_series=len(validpairs),unique_mrna=len({x for x,y in validpairs}),unique_mirna=len({y for x,y in validpairs}),confirmed_patient_pairing=False))
 # No raw sample identifiers, metadata values, expression data, or paths in review.
 def emit(name,rr,fields):csvout(out/name,rr,fields if not rr else list(dict.fromkeys(k for row in rr for k in row)))
 emit('candidate_hashes.csv',files,['candidate_id','status']);emit('matrix_audit.csv',matrows,['candidate_id','features']);emit('geo_series_audit.csv',georows,['candidate_id','series_metadata_accessions']);emit('geo_subject_design.csv',geo_subject_rows,['candidate_id','subject_field']);emit('metadata_column_audit.csv',metarows,['candidate_id','column_index']);emit('matrix_metadata_matches.csv',matches,['matrix_id','metadata_id','overlap']);emit('cross_modality_overlap.csv',pairs,['dataset','mrna_id','mirna_id']);emit('copd_subject_link_candidates.csv',geolinks,['mrna_series','mirna_series','link_field','matching_unique_values']);emit('copd_suggested_mapping_checks.csv',suggrows,['candidate_id','pairs_total']);emit('review_errors.csv',errors,['candidate_id','error']);
 counter=Counter((r['dataset'],r['modality'],r['generation']) for r in matrows);summary={'status':'SOURCE_SCHEMA_AND_MATCHING_AUDIT_COMPLETE_REVIEW_REQUIRED','candidate_occurrences':len(files),'distinct_audited_role_hashes':len(seen),'duplicate_occurrences':sum(f['status']=='duplicate_bytes' for f in files),'review_errors':len(errors),'matrix_audits':len(matrows),'geo_metadata_audits':len(georows),'geo_subject_design_candidates':len(geo_subject_rows),'metadata_id_column_audits':len(metarows),'matrix_metadata_matches':len(matches),'cross_modality_comparisons':len(pairs),'copd_subject_link_candidates':len(geolinks),'copd_suggested_mapping_checks':len(suggrows),'matrices_by_context':[{'dataset':a,'modality':b,'generation':c,'count':n} for (a,b,c),n in sorted(counter.items())],'authoritative_source_selected':False,'patient_pairing_confirmed':False,'network_rebuilt':False,'source_modified':False,'numeric_range_is_first_64_rows_only':True,'note':'Matching identifier strings is not proof of same physical aliquot or same individual. Rebuilt patient-level matrices may have lost sample-type distinctions. Explicit phenotypes, specimen context and source lineage require review.'}
 jsonout(out/'summary.json',summary);jsonout(out/'config.json',{'script_sha256':sha(Path(__file__)), 'input_pins':{p.name:h for p,h in PINS.items()},'python':sys.version,'numeric_preview_rows':64});public=sorted(f for f in out.iterdir() if f.is_file());jsonout(out/'output_sha256.json',{f.name:sha(f) for f in public})
 with zipfile.ZipFile(out/'Step04B_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
  for f in public+[out/'output_sha256.json']:z.write(f,f.name)
 for (ds,mod,gen),n in sorted(counter.items()):print(ds,mod,gen,'matrix variants',n)
 print('Audited distinct role/hash groups:',len(seen),'| duplicates',summary['duplicate_occurrences'],'| errors',len(errors));print('Matrix audits:',len(matrows),'GEO metadata:',len(georows),'metadata matches:',len(matches));print('Status:',summary['status']);print('Review:',out/'Step04B_review_bundle.zip')

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--step04a',required=True,help='Exact local Step04A Results/Step04A/timestamp folder');args=p.parse_args();run(args)
if __name__=='__main__':main()
