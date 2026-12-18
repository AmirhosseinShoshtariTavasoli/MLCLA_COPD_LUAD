"""Canonical HGNC gene mapping, miRBase accession mapping, and cross-assay locus links."""
import argparse,csv,hashlib,io,json,re,sys,zipfile,urllib.request,urllib.error,shutil
from collections import Counter,defaultdict
from datetime import datetime,timezone
from pathlib import Path
import MLCLA_P2_Step04B as B
import MLCLA_P2_Step04C as C
import MLCLA_P2_Step04D as A
ROOT=Path(__file__).resolve().parents[1]
PIN_D='e6fcc99bf236ec589ad02b1dcf73ee5676a21ce67bc7307c0955bbff8342b8d1'
REFS={
 'hgnc_complete_set.txt':'https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt',
 'miRBase_v21_hsa.gff3':'https://www.mirbase.org/download_version_genome_files/21/hsa.gff3',
 'miRBase_v22_hsa.gff3':'https://www.mirbase.org/download_version_genome_files/22/hsa.gff3',
}
D=B.demand
GENESET=['COPD_mRNA','LUAD_mRNA','GSE32863','GSE19804','GSE76925','GSE57148']
PLATFORMS={'COPD_mRNA':'C48df67dbd45b5fb8','COPD_miRNA':'C70fe0a26f32078d5','GSE32863':'C9646d5a5e051d0e7','GSE19804':'Cb2244b89b3dfdac6','GSE76925':'C308416189400c378'}
GPL4133_HEADER='ID COL ROW NAME SPOT_ID CONTROL_TYPE REFSEQ GB_ACC GENE GENE_SYMBOL GENE_NAME UNIGENE_ID ENSEMBL_ID TIGR_ID ACCESSION_STRING CHROMOSOMAL_LOCATION CYTOBAND DESCRIPTION GO_ID SEQUENCE SPOT_ID ORDER'.split()
GENE_FIELDS=['feature_id','canonical_id','approved_symbol','locus_group','locus_type','status','mapping_evidence','source_symbol','source_entrez']
MIR_FIELDS=['feature_id','canonical_id','reference_name','measurement_type','status','source_label','source_accession','parent_v21','parent_v22','stable_unique_parent']
def utc():return datetime.now(timezone.utc).isoformat()
def reviewed(run):
 zpath=run/'Step04D_review_bundle.zip';D(B.sha(zpath)==PIN_D,'Wrong Step04D run: review differs')
 with zipfile.ZipFile(zpath) as z:
  hs=json.loads(z.read('output_sha256.json'));D(all(hashlib.sha256(z.read(n)).hexdigest()==v for n,v in hs.items()),'Step04D internal hash error')
  summary=json.loads(z.read('summary.json'));audit=B.rows_csv(z.read('annotation_audit.csv'));profiles=B.rows_csv(z.read('feature_profiles.csv'))
 D(summary['feature_sets_audited']==8 and summary['external_eligibility']['GSE76925']['all_resolved'],'Reviewed source gate failed')
 local=run/'LOCAL_ONLY';h=A.read_json(local/'local_artifact_sha256.json')
 D(h and all(Path(n).name==n for n in h),'Invalid Step04D local hash manifest')
 D(all((local/n).is_file() and B.sha(local/n)==v for n,v in h.items()),'Step04D local artifact missing/changed')
 return {r['candidate_id']:r for r in audit},{r['dataset']:r for r in profiles},len(h)
def fetch_references(folder,offline=False):
 folder.mkdir(parents=True,exist_ok=True);records=[];manifest=folder/'reference_manifest.json';old=A.read_json(manifest) if manifest.is_file() else {}
 for n,url in REFS.items():
  p=folder/n
  if p.is_file():
   digest=B.sha(p)
   if n in old:D(old[n]['sha256']==digest,'Cached reference changed: '+n)
   records.append(old[n] if n in old else dict(filename=n,url=url,acquisition='user_supplied_or_existing',acquired_utc=utc(),sha256=digest,bytes=p.stat().st_size))
   continue
  D(not offline,'Reference missing in offline mode: '+n)
  print('Downloading',n,flush=True)
  tmp=folder/(n+'.part')
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'MLCLA-Net-reproducibility/2.0'}),timeout=45) as resp,tmp.open('wb') as f:
    final_url=resp.geturl()
    D(final_url.startswith('https://'),'Non-HTTPS redirect')
    size=0
    while True:
     b=resp.read(1024*1024)
     if not b:break
     size+=len(b);D(size<=70*1024*1024,'Reference larger than 70 MiB');f.write(b)
    D(size>0,'Empty reference')
   # Validate structure before committing the file.
   if n.startswith('hgnc'):parse_hgnc(tmp,minimum=30000)
   else:parse_gff(tmp,21 if 'v21' in n else 22,minimum=1000)
   tmp.replace(p)
   records.append(dict(filename=n,url=url,final_url=final_url,acquisition='official_https_download',acquired_utc=utc(),sha256=B.sha(p),bytes=p.stat().st_size))
  except Exception as exc:
   if tmp.exists():tmp.unlink()
   raise RuntimeError(f'Reference acquisition failed: {n} | {type(exc).__name__}. Download the exact file manually using START_HERE.txt, save it in References, and rerun.') from exc
  B.jsonout(manifest,{r['filename']:r for r in records})
 B.jsonout(manifest,{r['filename']:r for r in records});return records
def split_reference(x):
 return {a.strip() for a in x.split('|') if a.strip()}
def parse_hgnc(path,minimum=30000):
 idx={k:defaultdict(set) for k in ['symbol','alias','previous','entrez','ensembl']};genes={}
 with path.open(encoding='utf-8-sig',newline='') as f:
  rd=csv.DictReader(f,delimiter='\t')
  needed={'hgnc_id','symbol','status','alias_symbol','prev_symbol','entrez_id','ensembl_gene_id','locus_group','locus_type'}
  D(needed.issubset(rd.fieldnames or []),'HGNC TSV schema mismatch')
  for r in rd:
   D(None not in r and all(r[k] is not None for k in needed),'Malformed HGNC record')
   if r['status']!='Approved':continue
   g=r['hgnc_id'];symbol=r['symbol'];D(re.fullmatch(r'HGNC:\d+',g) and symbol and g not in genes,'Invalid/duplicate HGNC record')
   genes[g]={'approved_symbol':symbol,'locus_group':r['locus_group'],'locus_type':r['locus_type']}
   idx['symbol'][symbol].add(g)
   for field,field2 in [('alias_symbol','alias'),('prev_symbol','previous'),('entrez_id','entrez'),('ensembl_gene_id','ensembl')]:
    for v in split_reference(r[field]):idx[field2][v].add(g)
 D(len(genes)>=minimum,'Incomplete HGNC reference')
 D(all(len(x)==1 for x in idx['symbol'].values()),'HGNC approved symbol collision')
 return genes,idx
def parse_gff(path,version,minimum=1000):
 hair=defaultdict(set);mat=defaultdict(set);parents=defaultdict(set);ids=defaultdict(set);raw=[];ver=False
 with path.open(encoding='utf-8-sig') as f:
  for line in f:
   if line.startswith('#'):
    if re.search(r'miRBase v'+str(version)+r'(?:\s|$)',line):ver=True
    continue
   if not line.strip():continue
   r=line.rstrip('\r\n').split('\t');D(len(r)==9,'GFF record width invalid')
   if r[2] not in {'miRNA_primary_transcript','miRNA'}:continue
   a=dict(x.split('=',1) for x in r[8].split(';') if '=' in x)
   acc=a.get('Alias','');name=a.get('Name','');ident=a.get('ID','')
   D(name.startswith('hsa-') and ident and acc,'Unexpected nonhuman or incomplete GFF record')
   if r[2]=='miRNA_primary_transcript':
    D(re.fullmatch(r'MI\d+',acc),'Invalid precursor accession');hair[acc].add(name);ids[ident].add(acc)
   else:
    D(re.fullmatch(r'MIMAT\d+',acc),'Invalid mature accession');mat[acc].add(name);raw.append((acc,a.get('Derives_from','')))
 # Use explicit Alias stable accession, not GFF record ID which can carry copy suffixes.
 unresolved=set()
 for acc,links in raw:
  for x in links.split(','):
   if x in ids:parents[acc].update(ids[x])
   elif x in hair:parents[acc].add(x)
   else:unresolved.add(acc)
 D(ver and len(hair)>=minimum and len(mat)>=minimum,'miRBase GFF release/species/coverage check failed')
 names=defaultdict(set)
 for accession,values in hair.items():
  for n in values:names[n].add(accession)
 return {'hair':hair,'mature':mat,'parents':parents,'hairnames':names,'unresolved_parent_accessions':unresolved}
def empty_gene(x,sym='',ent=''):
 return dict(feature_id=x,canonical_id='',approved_symbol='',locus_group='',locus_type='',status='',mapping_evidence='',source_symbol=sym,source_entrez=ent)
def candidate_gene(x,symbols,entrez,genes,idx,ensembl=None,control=False,allow_alias=True):
 symbols=set(symbols);entrez=set(entrez);row=empty_gene(x,';'.join(sorted(symbols)),';'.join(sorted(entrez)))
 def stop(status):row['status']=status;return row
 if control:return stop('control_or_unverified_probe')
 if len(symbols)>1 or len(entrez)>1:return stop('multiple_source_targets')
 if ensembl is not None:
  m=A.ENSG.fullmatch(ensembl)
  if not m:return stop('ensembl_format_unrecognized')
  found=idx['ensembl'].get(m[1],set())
  if len(found)!=1:return stop('ensembl_unmapped' if not found else 'ensembl_ambiguous')
  evidence='ensembl_exact_stable_id'
 else:
  sym=next(iter(symbols),'');ent=next(iter(entrez),'')
  approved=idx['symbol'].get(sym,set());legacy=(idx['alias'].get(sym,set())|idx['previous'].get(sym,set())) if allow_alias else set()
  # Exact approved symbol takes precedence for source symbol, but historical collision
  # must have concordant Entrez evidence if any legacy mapping points elsewhere.
  entset=idx['entrez'].get(ent,set())
  if len(entset)>1:return stop('entrez_ambiguous')
  if approved:
   syms=approved
   if allow_alias and legacy-approved and entset!=approved:return stop('historical_symbol_collision')
   ev='approved_symbol'
  elif len(legacy)==1:syms=legacy;ev='unique_legacy_symbol'
  elif len(legacy)>1:return stop('legacy_symbol_ambiguous')
  else:syms=set();ev=''
  if syms and entset and syms!=entset:return stop('symbol_entrez_conflict')
  found=syms or entset
  if not found:return stop('no_approved_reference_match')
  if len(found)!=1:return stop('ambiguous_reference_match')
  if syms and entset:evidence=ev+'_and_entrez'
  elif syms:evidence=ev+('_source_entrez_unresolved' if ent else '')
  else:evidence='entrez_only'+('_symbol_unresolved' if sym else '')
 gid=next(iter(found));row.update(canonical_id=gid,**genes[gid],status='mapped',mapping_evidence=evidence);return row
def gpl4133_parse(t,feature_ids,fixture=False):
 # This export has 22 documented fields. The presence of duplicate SPOT_ID
 # and headerless browser export variants requires an explicit platform schema.
 rows=csv.reader(t,delimiter='\t');first=None
 for r in rows:
  if not r or (len(r)==1 and not r[0].strip()):continue
  if r[0].lstrip().startswith(('#','!','^')) and not (len(r)==22 and B.key(r[0])=='id'):continue
  first=r;break
 D(first is not None,'Empty GPL4133 source')
 keys=[B.key(x) for x in first];expected=[B.key(x) for x in GPL4133_HEADER]
 if keys==expected:mode='documented_header'
 elif len(first)==22 and first[0].strip().isdigit():mode='documented_headerless_layout';rows=iter_chain(first,rows)
 else:raise ValueError('GPL4133 documented 22-column layout not established')
 result={}
 for r in rows:
  if not r or len(r)==1 and not r[0].strip():continue
  if r[0].strip().lower()=='!platform_table_end':break
  D(len(r)==22 and all(r[i].strip().isdigit() for i in [0,1,2]),'GPL4133 row layout failed')
  x=r[0].strip();D(x not in result,'GPL4133 repeated feature ID')
  ctl=r[5].strip().casefold()
  result[x]=(set(A.split_tokens(r[9])),set(A.split_tokens(r[8])),ctl not in {'false','0'})
 if not fixture:D(len(result)==45220 and set(result)=={str(i) for i in range(1,45221)},'GPL4133 complete sequential feature ID audit failed')
 D(set(feature_ids)==set(result),'GPL4133 matrix/platform ID coverage mismatch')
 return result,mode
def iter_chain(first,rows):
 yield first
 yield from rows
def parse_annotation(root,index,record,kind):
 with B.bytes_open(root,index[record['candidate_id']]) as f:D(B.sha_stream(f)==record['sha256'],'Annotation bytes changed: '+record['filename'])
 return B.text_open(root,index[record['candidate_id']],record['filename'])
def mir_empty(x,typ,label='',acc=''):
 return dict(feature_id=x,canonical_id='',reference_name='',measurement_type=typ,status='',source_label=label,source_accession=acc,parent_v21='',parent_v22='',stable_unique_parent='')
def map_copd_mir(x,targets,acs,v21,v22):
 row=mir_empty(x,'mature_array',';'.join(sorted(targets)),';'.join(sorted(acs)))
 if len(targets)!=1 or len(acs)!=1:row['status']='ambiguous_or_missing_annotation';return row
 label=next(iter(targets));acc=next(iter(acs))
 if not A.HUMAN_MIR.fullmatch(label) or not re.fullmatch(r'MIMAT\d+',acc):row['status']='not_single_human_mature';return row
 names=v22['mature'].get(acc,set())
 if len(names)!=1:row['status']='mature_accession_absent_or_ambiguous_v22';return row
 # If the historical label is a known v21/v22 name for another accession, reject conflicting accession.
 other={a for ref in (v21,v22) for a,ns in ref['mature'].items() if label in ns}
 if other and acc not in other:row['status']='label_accession_conflict';return row
 p21=v21['parents'].get(acc,set());p22=v22['parents'].get(acc,set())
 row.update(canonical_id=acc,reference_name=next(iter(names)),status='mapped',parent_v21=';'.join(sorted(p21)),parent_v22=';'.join(sorted(p22)))
 if len(p21)==1 and p21==p22 and acc not in v21.get('unresolved_parent_accessions',set()) and acc not in v22.get('unresolved_parent_accessions',set()):row['stable_unique_parent']=next(iter(p21))
 return row
def map_luad_mir(x,v21,v22):
 row=mir_empty(x,'precursor_counts',x)
 ids=v21['hairnames'].get(x,set())
 if len(ids)!=1:row['status']='v21_precursor_name_absent_or_ambiguous';return row
 acc=next(iter(ids));names=v22['hair'].get(acc,set())
 if len(names)!=1:row['status']='precursor_accession_absent_or_ambiguous_v22';return row
 row.update(canonical_id=acc,reference_name=next(iter(names)),status='mapped',source_accession=acc,parent_v21=acc,parent_v22=acc,stable_unique_parent=acc);return row
def links_between(a,b):
 by=defaultdict(list)
 for r in b:
  if r['status']=='mapped':by[r['canonical_id']].append(r)
 links=[]
 for r in a:
  if r['status']!='mapped' or not r['stable_unique_parent']:continue
  par=r['stable_unique_parent'];matches=by.get(par,[])
  if len(matches)==1:
   u=matches[0];links.append(dict(copd_mature_accession=r['canonical_id'],luad_precursor_accession=par,copd_probe=r['feature_id'],luad_feature=u['feature_id'],correspondence='stable_unique_parent_locus_not_expression_identity'))
 return links
def counts(rows,typ):
 c=Counter(r['status'] for r in rows);mapped=[r for r in rows if r['status']=='mapped'];m=Counter(r['canonical_id'] for r in mapped)
 out={'features':len(rows),'mapped_features':len(mapped),'unique_canonical_ids':len(m),'canonical_ids_with_multiple_features':sum(v>1 for v in m.values())}
 if typ=='gene':
  out['protein_coding_mapped_features']=sum(r['locus_group']=='protein-coding gene' for r in mapped)
  out['protein_coding_unique_ids']=len({r['canonical_id'] for r in mapped if r['locus_group']=='protein-coding gene'})
 return out,c
def run(args):
 a=Path(args.step04a).resolve();c=Path(args.step04c).resolve();dr=Path(args.step04d).resolve()
 D(B.sha(ROOT/'Data'/'Step04D_local_review.zip')==PIN_D,'Packaged Step04D review modified')
 audit,profiles,verified=reviewed(dr);local0,n=A.verify_stage(c);root,index=B.load_index(a);plan=C.read_plan()
 print('Step04E: prior local artifacts verified',n+verified,flush=True)
 refdir=Path(args.reference_dir).resolve() if args.reference_dir else ROOT/'References'
 refs=fetch_references(refdir,args.offline)
 genes,idx=parse_hgnc(refdir/'hgnc_complete_set.txt');v21=parse_gff(refdir/'miRBase_v21_hsa.gff3',21);v22=parse_gff(refdir/'miRBase_v22_hsa.gff3',22)
 print('References: HGNC approved',len(genes),'miRBase v21 precursors',len(v21['hair']),'v22 mature',len(v22['mature']),flush=True)
 out=ROOT/'Results'/'Step04E'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False);local=out/'LOCAL_ONLY';local.mkdir()
 sets={}
 for scope,name in A.STAGED.items():
  with (local0/name).open(encoding='utf-8-sig',newline='') as t:sets[scope],st=A.matrix_features(t)
 for scope,role in A.EXT.items():
  rec=plan[role]
  with B.bytes_open(root,index[rec['candidate_id']]) as f:D(B.sha_stream(f)==rec['sha256'],'External matrix changed: '+scope)
  with C.open_source(root,index,plan,role) as t:sets[scope],st=A.matrix_features(t,scope!='GSE57148')
 for scope,ids in sets.items():D(len(ids)==len(set(ids))==int(profiles[scope]['unique_features']),'Feature denominator changed: '+scope)
 allrows={};source_evidence=[];gene_stats=[];status_rows=[]
 # Raw GPL4133 mapping with documented fixed layout, compared to historical derived map.
 rec=audit[PLATFORMS['COPD_mRNA']]
 with parse_annotation(root,index,rec,'platform_gene') as t:raw,mode=gpl4133_parse(t,sets['COPD_mRNA'])
 hist=audit['C41971d56a83d3b2a']
 with parse_annotation(root,index,hist,'historical_gene') as t:historical,_,_,_,_=A.annotation_table(t,'historical_gene')
 comp=Counter()
 for x,(symbols,entrez,ctrl) in raw.items():
  if x in historical:
   comp['shared_ids']+=1
   comp['symbol_set_equal' if symbols==historical[x] else 'symbol_set_different']+=1
 source_evidence.append(dict(dataset='COPD_mRNA',annotation_candidate=rec['candidate_id'],raw_sha256=rec['sha256'],layout=mode,**comp))
 allrows['COPD_mRNA']=[candidate_gene(x,*raw[x][:2],genes,idx,control=raw[x][2]) for x in sets['COPD_mRNA']]
 allrows['LUAD_mRNA']=[candidate_gene(x,set(),set(),genes,idx,ensembl=x) for x in sets['LUAD_mRNA']]
 for scope in ['GSE32863','GSE19804','GSE76925']:
  rec=audit[PLATFORMS[scope]]
  with parse_annotation(root,index,rec,'platform_gene') as t:m,_,ent,prof,header=A.annotation_table(t,'platform_gene')
  D(not prof.get('bad_width',0),'Malformed external annotation source: '+scope)
  allrows[scope]=[candidate_gene(x,m.get(x,set()),ent.get(x,set()),genes,idx) for x in sets[scope]]
  source_evidence.append(dict(dataset=scope,annotation_candidate=rec['candidate_id'],raw_sha256=rec['sha256'],layout='explicit_named_columns'))
 # GSE57148 symbols: use exact approved symbol only; ambiguous aliases not forced.
 allrows['GSE57148']=[candidate_gene(x,{x},set(),genes,idx,allow_alias=False) for x in sets['GSE57148']]
 rec=audit[PLATFORMS['COPD_miRNA']]
 with parse_annotation(root,index,rec,'platform_mirna') as t:m,acs,_,prof,_=A.annotation_table(t,'platform_mirna',True)
 D(not prof.get('bad_width',0),'Malformed GPL7723 SOFT file')
 source_evidence.append(dict(dataset='COPD_miRNA',annotation_candidate=rec['candidate_id'],raw_sha256=rec['sha256'],layout='explicit_named_columns'))
 allrows['COPD_miRNA']=[map_copd_mir(x,m.get(x,set()),acs.get(x,set()),v21,v22) for x in sets['COPD_miRNA']]
 allrows['LUAD_miRNA']=[map_luad_mir(x,v21,v22) for x in sets['LUAD_miRNA']]
 for scope in allrows:
  typ='gene' if scope in GENESET else 'mirna';rows=allrows[scope];stats,cs=counts(rows,typ)
  A.emit(local/(scope+'_canonical_map.csv'),rows,GENE_FIELDS if typ=='gene' else MIR_FIELDS)
  gene_stats.append(dict(dataset=scope,representation=typ,**stats))
  status_rows.extend(dict(dataset=scope,status=k,features=v) for k,v in sorted(cs.items()))
  print(scope,'mapped features',stats['mapped_features'],'unique canonical IDs',stats['unique_canonical_ids'],flush=True)
 def gs(scope,protein=False):return {r['canonical_id'] for r in allrows[scope] if r['status']=='mapped' and (not protein or r['locus_group']=='protein-coding gene')}
 overlaps=[]
 for scope in GENESET:
  if scope=='COPD_mRNA':continue
  for base in ['COPD_mRNA','LUAD_mRNA']:
   if scope==base:continue
   aa=gs(base);bb=gs(scope);overlaps.append(dict(discovery=base,other=scope,shared_HGNC=len(aa&bb),shared_protein_coding_HGNC=len(gs(base,True)&gs(scope,True))))
 link=links_between(allrows['COPD_miRNA'],allrows['LUAD_miRNA'])
 A.emit(local/'mature_precursor_locus_correspondence.csv',link,['copd_mature_accession','luad_precursor_accession','copd_probe','luad_feature','correspondence'])
 linkstats={'candidate_links':len(link),'distinct_mature_accessions':len({r['copd_mature_accession'] for r in link}),'distinct_precursor_loci':len({r['luad_precursor_accession'] for r in link}),'equivalent_expression_claim':False,'mature_and_precursor_ids_merged':False}
 A.emit(out/'mapping_summary.csv',gene_stats,list(dict.fromkeys(k for r in gene_stats for k in r)))
 A.emit(out/'mapping_status_counts.csv',status_rows,['dataset','status','features'])
 A.emit(out/'source_mapping_evidence.csv',source_evidence,list(dict.fromkeys(k for r in source_evidence for k in r)))
 A.emit(out/'gene_identifier_overlaps.csv',overlaps,['discovery','other','shared_HGNC','shared_protein_coding_HGNC'])
 B.jsonout(out/'miRNA_locus_correspondence_summary.json',linkstats)
 B.jsonout(out/'reference_manifest.json',refs)
 B.jsonout(out/'reference_counts.json',{'HGNC_approved':len(genes),'miRBase_v21_hairpins':len(v21['hair']),'miRBase_v21_mature':len(v21['mature']),'miRBase_v22_hairpins':len(v22['hair']),'miRBase_v22_mature':len(v22['mature']),'miRBase_v21_unresolved_parent_accessions':len(v21['unresolved_parent_accessions']),'miRBase_v22_unresolved_parent_accessions':len(v22['unresolved_parent_accessions'])})
 summary={'status':'REFERENCE_BASED_HARMONIZATION_COMPLETE_REVIEW_REQUIRED','feature_sets_mapped':len(allrows),'miRNA_locus_correspondence':linkstats,'GSE19804_status':'histology_unverified_not_LUAD_specific_validation','normalization_performed':False,'network_rebuilt':False,'phase1_modified':False,'limitations':['HGNC release is frozen by exact retrieved SHA256; manual references have user-supplied provenance.','GFF covers genome-localized miRNAs, not necessarily every miRBase entry.','LUAD miRNA hairpin counts refer to precursor annotations, not measured precursor molecular abundance; mature and precursor assays remain distinct.','No expression filtering, aggregation, normalization, DE or network inference. Identifier overlap is coverage, not differential expression or shared regulatory evidence.']}
 B.jsonout(out/'summary.json',summary);B.jsonout(out/'config.json',{'script_sha256':B.sha(Path(__file__)),'step04d_review_sha256':PIN_D,'python':sys.version})
 B.jsonout(local/'source_provenance.json',{'step04a':str(a),'step04c':str(c),'step04d':str(dr),'reference_dir':str(refdir)})
 B.jsonout(local/'local_artifact_sha256.json',{p.name:B.sha(p) for p in local.iterdir() if p.is_file()})
 pub=sorted(p for p in out.iterdir() if p.is_file());B.jsonout(out/'output_sha256.json',{p.name:B.sha(p) for p in pub})
 with zipfile.ZipFile(out/'Step04E_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
  for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
 print('Distinct stable mature-to-precursor locus links',linkstats['distinct_mature_accessions'],linkstats['distinct_precursor_loci'])
 print('Status:',summary['status']);print('Review:',out/'Step04E_review_bundle.zip');print('Keep LOCAL_ONLY and References locally; do not upload.')
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--step04a',required=True);ap.add_argument('--step04c',required=True);ap.add_argument('--step04d',required=True);ap.add_argument('--reference-dir');ap.add_argument('--offline',action='store_true');run(ap.parse_args())
if __name__=='__main__':main()
