"""Read-only Phase 1 source-discovery and graph-provenance audit (Python 3.12)."""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath
import argparse, csv, gzip, hashlib, io, json, math, os, re, sys, zipfile
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]
CON=ROOT/'Data'/'Phase1_construction_reference.zip'
PREV=ROOT/'Data'/'Step03C_local_review.zip'
PINS={CON:'42bde57d925d461f0c0b57b926bba2e7c8c4d8d66b44680a5f228d42cb482e05', PREV:'e165d0adc87180ad2768bcb6c69d921f318bddd4e81177627553e1a166238ea2'}
EXACT={'COPD_LUAD_multilayer_network.xlsx':'9c8567d5db5a6a332e1083b2210233fd452dbe54a42ba9bcf5d6befb3d748bda','TCGA-LUAD_mRNA_expression_CPM_log2_with_symbols.csv':'49346296e32e3ccfe29f6a2654527db57b26edcb85b739353444d1a93d2889ed'}
LAYERS=('COPD_mRNA','miRNA','LUAD_mRNA')
DATASETS=['GSE38974','TCGA-LUAD','GSE32863','GSE19804','GSE57148','GSE76925']
DATA_EXT={'.csv','.tsv','.txt','.xlsx','.xls','.parquet','.rds','.rdata','.soft','.mat','.h5','.h5ad','.gct','.json','.gz','.npy','.npz'}
CODE_EXT={'.py','.r','.rmd','.ipynb','.ps1','.sh'}
KEYWORDS=re.compile(r'copd|luad|gse\d+|gpl\d+|tcga|mirna|mir[-_ ]?rna|mrna|co.?express|correlat|supra|multilayer|phenotyp|sample|metadata|clinical|barcode|expression|limma|deseq|dge|enrich|target|mapping|hgnc|mirbase|platform|series.?matrix|probe|count.?matrix|normaliz|differential|case.?control|patient|association|regulatory|edgelist|edge.?list|gene.?symbol|transcript|gdc|manifest',re.I)
SKIP={'__pycache__','.git','.venv','venv','node_modules','.idea','.vscode','$recycle.bin','__macosx'}
SENSITIVE=re.compile(r'password|credential|secret|private.?key|access.?token|login|\.env',re.I)
HEADER_ALIASES={'gene','genes','geneid','gene_id','gene_symbol','symbol','ensembl','ensembl_id','mirna','mirna_id','mirnaid','mrna','mrna_id','source','target','node1','node2','weight','pearson','spearman','correlation','rho','r','p','pvalue','p_value','pval','fdr','padj','qvalue','q_value','log2fc','logfc','log2foldchange','sample','sample_id','sampleid','subject','subject_id','patient','patient_id','condition','group','phenotype','status','diagnosis','tissue','smoking','age','sex','batch','platform','probe','probe_id','id_ref','id','feature','feature_id','counts','expression','value','gene_name','mirna_name','mrna_name','barcode','aliquot','case_id','sample_type','gender'}

def sha_stream(f):
 h=hashlib.sha256()
 for part in iter(lambda:f.read(1024*1024),b''):h.update(part)
 return h.hexdigest()
def sha_file(p):
 with p.open('rb') as f:return sha_stream(f)
def demand(ok,msg):
 if not ok:raise ValueError(msg)
def read_rows(z,n):
 with z.open(n) as f,io.TextIOWrapper(f,encoding='utf-8-sig',newline='') as t:yield from csv.DictReader(t)
def jsonfile(path,obj):path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def csvfile(path,rows,fields):
 with path.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def normedge(a,b):return tuple(sorted((a,b)))
def kind(s):
 s=s.casefold()
 if s.startswith('hsa-'):
  if '/' in s:return 'hsa_composite'
  if s.endswith('*'):return 'hsa_legacy_star'
  if re.match(r'^hsa-(?:mir|let)-',s):return 'hsa_mir_or_let'
  return 'hsa_other'
 if re.fullmatch(r'\d{1,2}[-/](?:jan|feb|mar|apr|may|jun|jul|aug|sep|oct|nov|dec)',s):return 'date_like'
 if '/' in s or '///' in s or ';' in s:return 'other_composite'
 return 'other_identifier'
def weight_type(raw):
 if not str(raw).strip():return 'missing',None
 try:v=float(raw)
 except ValueError:return 'invalid',None
 if not math.isfinite(v):return 'invalid',None
 return ('positive' if v>0 else 'negative' if v<0 else 'zero'),v

def verify_archives():
 for p,h in PINS.items():demand(sha_file(p)==h,'Pinned archive checksum changed: '+p.name)
 with zipfile.ZipFile(PREV) as z:
  hs=json.loads(z.read('output_sha256.json'));demand(all(hashlib.sha256(z.read(n)).hexdigest()==h for n,h in hs.items()),'Step03C review checksum mismatch')
  s=json.loads(z.read('summary.json'));demand(s['fits']==204 and s['primary_p_joint']==.57,'Unexpected Step03C reference')
 with zipfile.ZipFile(CON) as z:
  hs=json.loads(z.read('SHA256_MANIFEST.json'))
  for n,a in hs.items():
   with z.open(n) as f:demand(sha_stream(f)==a['sha256'],'Construction manifest mismatch: '+n)
 return s

def graph_audit():
 bylayer={k:{'nodes':set(),'edges':{},'weights':Counter(),'rows':0,'raw_ids':set()} for k in LAYERS}
 with zipfile.ZipFile(CON) as z:
  for a in read_rows(z,'Historical_Row_to_Corrected_Edge_Provenance.csv'):
   info=bylayer[a['LayerID']];s,t=a['CanonicalSource'],a['CanonicalTarget'];demand(s!=t,'Self loop in provenance');info['nodes'].update((s,t));info['raw_ids'].update((a['OriginalSource'],a['OriginalTarget']));info['rows']+=1
   typ,v=weight_type(a['OriginalWeight']);info['weights'][typ]+=1
   e=normedge(a['CorrectedSourceNode'],a['CorrectedTargetNode']);rec=info['edges'].setdefault(e,[0,set(),set()]);rec[0]+=1;rec[1].add(typ)
   if v is not None:rec[2].add(v)
  actual={k:set() for k in LAYERS};identity=set()
  for a in read_rows(z,'Corrected_Harmonized_Supra_Network_Detailed.csv'):
   e=normedge(a['Source'],a['Target']);demand(float(a['Weight'])==1,'Unexpected corrected weight')
   if a['EdgeType']=='INTRALAYER':
    demand(a['SourceLayer']==a['TargetLayer'],'Intralayer mismatch');k='miRNA' if a['SourceLayer']=='miRNA_cross_edges_to_mRNA' else a['SourceLayer'];demand(e not in actual[k],'Duplicated corrected intralayer edge');actual[k].add(e)
    demand(e in bylayer[k]['edges'] and int(a['HistoricalRowCount'])==bylayer[k]['edges'][e][0],'Missing or discordant historical row mapping')
   else:identity.add(e)
  demand(len(identity)==2319,'Identity edge count mismatch');
  input_edges=set()
  for a in read_rows(z,'Corrected_Harmonized_Supra_Network_MLCLA_Input.csv'):
   e=normedge(a['Source'],a['Target']);demand(e not in input_edges and float(a['Weight'])==1,'Invalid executable input edge');input_edges.add(e)
  demand(input_edges==set().union(*actual.values(),identity),'Detailed vs executable graph mismatch')
  layer_rows=[];type_rows=[];edge_rows=[]
  for k in LAYERS:
   inf=bylayer[k];demand(actual[k]==set(inf['edges']),'Provenance topology differs: '+k)
   w=inf['weights'];rec=Counter();nk=Counter(map(kind,inf['nodes']));edgekind=Counter()
   for e,(n,signs,vals) in inf['edges'].items():
    if vals:rec['with_numeric_weight']+=1
    else:rec['without_numeric_weight']+=1
    if len(vals)>1:rec['multiple_distinct_numeric_weights']+=1
    if 'positive' in signs and 'negative' in signs:rec['conflicting_sign']+=1
   for a in read_rows(z,'Corrected_Harmonized_Supra_Network_Detailed.csv'):
    if a['EdgeType']=='INTRALAYER' and a['SourceLayer']==('miRNA_cross_edges_to_mRNA' if k=='miRNA' else k):
     aa,bb=kind(a['BaseSource']),kind(a['BaseTarget']);ma,mb=aa.startswith('hsa_'),bb.startswith('hsa_');edgekind['two_hsa_prefix' if ma and mb else 'one_hsa_prefix' if ma or mb else 'no_hsa_prefix']+=1
   layer_rows.append(dict(layer=k,active_nodes=len(inf['nodes']),raw_identifiers=len(inf['raw_ids']),historical_rows=inf['rows'],unique_edges=len(actual[k]),duplicate_rows=inf['rows']-len(actual[k]),missing_weight_rows=w['missing'],positive_weight_rows=w['positive'],negative_weight_rows=w['negative'],zero_weight_rows=w['zero'],invalid_weight_rows=w['invalid'],edges_with_numeric_weight=rec['with_numeric_weight'],edges_without_numeric_weight=rec['without_numeric_weight'],edges_multiple_numeric_values=rec['multiple_distinct_numeric_weights'],edges_conflicting_sign=rec['conflicting_sign']))
   type_rows.extend(dict(layer=k,identifier_pattern=name,count=count) for name,count in sorted(nk.items()))
   edge_rows.extend(dict(layer=k,endpoint_pattern=name,count=count) for name,count in sorted(edgekind.items()))
 demand(sum(r['unique_edges'] for r in layer_rows)==185353 and sum(r['active_nodes'] for r in layer_rows)==9546,'Reference graph count mismatch')
 return layer_rows,type_rows,edge_rows

def guess_datasets(path):
 s=path.casefold();hits=[d for d in DATASETS if d.lower() in s or (d=='TCGA-LUAD' and ('tcga' in s or 'luad' in s)) or (d=='GSE38974' and 'copd' in s)]
 return ';'.join(hits) or 'unassigned'
def infer_role(path,ext):
 s=path.casefold();roles=[]
 if ext in CODE_EXT:return 'source_script'
 if 'multilayer' in s or 'supra' in s:roles.append('multilayer_graph')
 if re.search(r'phenotyp|metadata|clinical|barcode|sample.?info|sample.?map|patient|manifest|series.?matrix|soft',s):roles.append('sample_metadata_or_series')
 if re.search(r'correlat|co.?express|association|edge.?list|network|cross.?regul',s):roles.append('association_or_network')
 if re.search(r'expr|count|cpm|fpkm|tpm|rpm|normaliz|matrix|series.?matrix|htseq|star.?gene',s):roles.append('expression_or_matrix')
 if re.search(r'differential|deseq|limma|log2fc|volcano|de[_ -]?result|deg|demirna',s):roles.append('differential_expression')
 if re.search(r'gpl\d+|platform|symbol|mapping|annot|hgnc|mirbase|probe',s):roles.append('identifier_mapping')
 if re.search(r'enrich|pathway|gmt',s):roles.append('enrichment')
 return ';'.join(dict.fromkeys(roles)) or 'possible_data'
def safe_name(s):
 s=re.sub(r'(?i)TCGA[-_.][A-Z0-9]{2}[-_.][A-Z0-9]{4}(?:[-_.][A-Z0-9]+)*','[TCGA_SAMPLE]',s)
 s=re.sub(r'(?i)GSM\d+','[GEO_SAMPLE]',s)
 s=re.sub(r'(?i)[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}','[UUID]',s)
 s=re.sub(r'[\r\n\t]',' ',s)[:160]
 return "'"+s if s[:1] in '=+-@' else s

def header_info(stream,ext):
 """Export only recognized generic field names and counts; never export sample headers or rows."""
 if ext=='.gz':
  with gzip.GzipFile(fileobj=stream) as f:b=f.read(131072)
 else:b=stream.read(131072)
 if b'\x00' in b[:512]:return 'binary_or_unsupported','',''
 t=b.decode('utf-8-sig',errors='replace')
 lines=[l for l in t.splitlines() if l.strip() and not l.startswith(('!','#','^'))]
 if not lines:return 'header_unavailable','',''
 first=lines[0];delim='\t' if first.count('\t')>first.count(',') else ',' if ',' in first else ';' if ';' in first else None
 if not delim:return 'no_delimited_header','',''
 try:fields=next(csv.reader([first],delimiter=delim))
 except csv.Error:return 'header_parse_error','',''
 hits=sorted({x.strip().casefold().replace(' ','_') for x in fields}&HEADER_ALIASES)
 return 'preview_only',len(fields),';'.join(hits)

def is_link(p):return p.is_symlink() or getattr(p,'is_junction',lambda:False)()
def classify(name,context,ext):
 if SENSITIVE.search(name):return False
 if ext in CODE_EXT:return True
 if ext not in DATA_EXT:return False
 return bool(KEYWORDS.search(context)) and not re.search(r'(?i)synthetic|planted|multiseed|review_bundle|checkpoint|seed[_ -]?\d+|\.lock$',context)

def scan(root):
 results=[];private=[];issues=Counter();counts=Counter();exact=defaultdict(list)
 def add(rel,member,size,opener,ext):
  name=PurePosixPath((member or rel).replace('\\','/')).name;context=rel+'/'+member
  if not classify(name,context,ext):return
  cid='C'+hashlib.sha256(context.encode()).hexdigest()[:16];role=infer_role(context,ext);status='not_previewed';cols='';fields='';sha='';match=''
  target=next((k for k in EXACT if re.sub(r'\s*\(\d+\)(?=\.[^.]+$)','',name).casefold()==k.casefold()),None)
  try:
   if target:
    with opener() as f:sha=sha_stream(f)
    match='MATCH' if sha==EXACT[target] else 'DIFFERENT_BYTES';exact[target].append((cid,match))
   if ext in {'.csv','.tsv','.txt','.soft','.gct','.gz'} and size>0:
    with opener() as f:status,cols,fields=header_info(f,ext)
   elif ext in CODE_EXT:status='code_located_not_executed'
   elif ext in {'.xlsx','.xls'}:status='workbook_located_not_opened'
  except (OSError,ValueError,RuntimeError,zipfile.BadZipFile,EOFError) as e:issues[type(e).__name__]+=1;status='read_error'
  row=dict(candidate_id=cid,dataset_hint=guess_datasets(context),role_hint=role,filename=safe_name(name),storage='zip_member' if member else 'file',extension=ext,bytes=size,preview_status=status,preview_columns=cols,recognized_header_fields=fields,exact_source_match=match,sha256=sha)
  results.append(row);private.append(dict(candidate_id=cid,relative_path=rel,zip_member=member));counts['candidates']+=1
 def error(e):issues[type(e).__name__]+=1
 for d,dirs,files in os.walk(root,followlinks=False,onerror=error):
  dirs[:]=sorted(x for x in dirs if x.casefold() not in SKIP and not SENSITIVE.search(x) and not is_link(Path(d)/x))
  for n in sorted(files):
   p=Path(d)/n
   if is_link(p) or SENSITIVE.search(n):continue
   counts['files_seen']+=1;rel=p.relative_to(root).as_posix();ext=p.suffix.casefold()
   try:
    if ext=='.zip':
     counts['archives_seen']+=1
     with zipfile.ZipFile(p) as z:
      counts['archives_read']+=1
      for info in z.infolist():
       if info.is_dir():continue
       counts['archive_members_seen']+=1;me=PurePosixPath(info.filename).suffix.casefold()
       if me=='.zip':counts['nested_archives_not_scanned']+=1;continue
       if info.flag_bits&1:counts['encrypted_members_skipped']+=1;continue
       if info.file_size>50_000_000_000:counts['oversize_members_skipped']+=1;continue
       add(rel,info.filename,info.file_size,lambda:z.open(info),me)
    elif classify(n,rel,ext):add(rel,'',p.stat().st_size,lambda:p.open('rb'),ext)
   except (OSError,ValueError,RuntimeError,zipfile.BadZipFile,EOFError) as e:error(e)
 # Inventory is a discovery aid. Filename hints do not confirm dataset, design, or data suitability.
 return results,private,counts,issues,exact

CAND_FIELDS=['candidate_id','dataset_hint','role_hint','filename','storage','extension','bytes','preview_status','preview_columns','recognized_header_fields','exact_source_match','sha256']

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--phase1',required=True,help='Read-only path to Phase 1');args=ap.parse_args();p=Path(args.phase1).expanduser().resolve()
 demand(p.is_dir(),'Phase 1 folder not found. Supply --phase1 with the correct directory.')
 # Avoid accidentally scanning whole drive or this package (including its outputs).
 demand(p!=Path(p.anchor) and p!=ROOT and p not in ROOT.parents and ROOT not in p.parents,'Choose the actual Phase 1 folder, not project parent, drive root or Phase 2.')
 prev=verify_archives();layer,types,edges=graph_audit()
 stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out=ROOT/'Results'/'Step04A'/stamp;out.mkdir(parents=True,exist_ok=False)
 print('MLCLA Step04A: read-only historical source discovery',flush=True)
 for r in layer:print(r['layer'],'edges',r['unique_edges'],'with original numeric value',r['edges_with_numeric_weight'],flush=True)
 candidates,local,counts,issues,exact=scan(p)
 csvfile(out/'candidates.csv',candidates,CAND_FIELDS);csvfile(out/'LOCAL_ONLY_candidate_paths.csv',local,['candidate_id','relative_path','zip_member']);jsonfile(out/'LOCAL_ONLY_source_root.json',{'phase1_root':str(p)})
 csvfile(out/'archive_layer_audit.csv',layer,list(layer[0]));csvfile(out/'archive_identifier_patterns.csv',types,list(types[0]));csvfile(out/'archive_endpoint_patterns.csv',edges,list(edges[0]))
 exactrows=[dict(expected_file=name,expected_sha256=h,exact_matches=sum(m=='MATCH' for _,m in exact[name]),different_bytes=sum(m=='DIFFERENT_BYTES' for _,m in exact[name]),candidate_ids=';'.join(c for c,m in exact[name])) for name,h in EXACT.items()];csvfile(out/'known_source_reconciliation.csv',exactrows,list(exactrows[0]))
 role_rows=[]
 for d in DATASETS:
  subset=[r for r in candidates if d in r['dataset_hint'].split(';')];cr=Counter(x for r in subset for x in r['role_hint'].split(';'))
  role_rows.append(dict(dataset=d,candidates=len(subset),expression_or_matrix=cr['expression_or_matrix'],sample_metadata_or_series=cr['sample_metadata_or_series'],association_or_network=cr['association_or_network'],differential_expression=cr['differential_expression'],identifier_mapping=cr['identifier_mapping'],source_script=cr['source_script']))
 csvfile(out/'dataset_candidate_summary.csv',role_rows,list(role_rows[0]))
 summary={'status':'BIOLOGICAL_SOURCE_INVENTORY_COMPLETE_REVIEW_REQUIRED','phase1_scan_counts':dict(counts),'scan_warnings':dict(issues),'step03c_verified_p':prev['primary_p_joint'],'archive_graph_verified':True,'exact_source_files_recovered':sum(r['exact_matches']>0 for r in exactrows),'exact_source_files_expected':2,'file_candidates':len(candidates),'dataset_hints':role_rows,'raw_matrices_validated':False,'sample_matching_performed':False,'network_rebuilt':False,'phase1_modified':False,'limitations':['Filename and header hints only; no source-selection decisions or sample metadata validated.','Archive endpoint categories are identifier patterns, not validated molecular types. Original numeric values do not establish original association measure or disease provenance.','ZIP members one level only; nested archives need separate review.','Review bundle contains candidate filenames and generic header fields, not source contents or local path index.']}
 jsonfile(out/'summary.json',summary);jsonfile(out/'config.json',{'script_sha256':sha_file(Path(__file__)), 'archive_sha256':{k.name:v for k,v in PINS.items()},'python':sys.version,'known_exact_sources':EXACT})
 public=sorted(f for f in out.iterdir() if f.is_file() and not f.name.startswith('LOCAL_ONLY'))
 jsonfile(out/'output_sha256.json',{f.name:sha_file(f) for f in public})
 with zipfile.ZipFile(out/'Step04A_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
  for f in public+[out/'output_sha256.json']:z.write(f,f.name)
 for r in role_rows:print(r['dataset'], 'expression candidates',r['expression_or_matrix'],'metadata candidates',r['sample_metadata_or_series'])
 print('Exact historical sources:',summary['exact_source_files_recovered'],'/ 2 | candidates:',len(candidates),'| scan warnings',sum(issues.values()))
 print('Status:',summary['status']);print('Review:',out/'Step04A_review_bundle.zip');print('Keep LOCAL_ONLY files locally. They are required for later source selection.')

if __name__=='__main__':main()
