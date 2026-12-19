"""Audit two held-out GEO cohorts before any module-coherence tests."""
import MLCLA_P2_Step07A as A
import argparse, csv, gzip, hashlib, json, os, re, sys, urllib.request, zipfile
from urllib.parse import urlparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
B=A.B;require=B.require;ROOT=Path(__file__).resolve().parents[1]
PIN='f711353c02db78695a3e7ecf2e13219d9fbf2119a299601e3af7f00e853a379f'
PIN_SCRIPT='2165b03a17a9ca38d8c53ee7f5cb9ce27e92823baf5bd232f8fa34d00946d21f'
COHORTS={'GSE103174':{'disease':'COPD','platform':'GPL13667','expected_arrays':53},'GSE31210':{'disease':'LUAD','platform':'GPL570','expected_arrays':246}}
BASE='https://ftp.ncbi.nlm.nih.gov/geo/'
MIN_CASES=25; MIN_COVERAGE=.8
MISSING={'','---','na','n/a','null','nan','none','not available','not applicable'}
def verify_a(run):
    p=ROOT/'Data'/'Step07A_review_bundle.zip'
    require(B.sha(p)==PIN==B.sha(run/'Step07A_review_bundle.zip'),'Step07A review archive differs')
    with zipfile.ZipFile(p) as z:
        mm=json.loads(z.read('output_sha256.json'))
        require(len(mm)==8 and B.sha(run/'output_sha256.json')==B.digest(z.read('output_sha256.json')),'Step07A report manifest differs')
        for n,h in mm.items(): require(B.digest(z.read(n))==h==B.sha(run/n),'Step07A report differs: '+n)
        cfg=json.loads(z.read('frozen_config.json'));summ=json.loads(z.read('summary.json'));manifest=json.loads(z.read('local_artifact_sha256.json'))
    require(B.sha(A.__file__)==PIN_SCRIPT==cfg['script_sha256'] and cfg['step06e_review_sha256']==A.PIN_E and cfg['hgnc_sha256']==A.PIN_HGNC and summ['all_tests']==1212 and summ['BY_significant']==18 and summ['mapped_background']==1596,'Unexpected Step07A provenance')
    loc=run/'LOCAL_ONLY'
    require(set(manifest)=={'frozen_core_gene_annotation.csv','shared_background_mapping.csv','pathway_overlap_genes.csv'},'Unexpected Step07A local artifacts')
    for n,h in manifest.items(): require(B.sha(loc/n)==h,'Step07A local artifact differs: '+n)
    back=B.csvread(loc/'shared_background_mapping.csv');core_rows=B.csvread(loc/'frozen_core_gene_annotation.csv')
    require(len(back)==1596 and all(r['mapping_status']=='mapped' for r in back) and len({r['entrez_id'] for r in back})==len({r['hgnc_id'] for r in back})==1596,'Unexpected background mapping')
    bg={r['hgnc_id']:r for r in back};core={k:set() for k in A.CORE}
    for r in core_rows:
        k=int(r['community']);g=r['hgnc_id']
        require(k in core and g in bg and all(r[f]==bg[g][f] for f in ('approved_symbol','entrez_id','mapping_status','stratum')),'Core annotation differs')
        core[k].add(g)
    require(len(core_rows)==len(set.union(*core.values()))==194 and {k:len(v) for k,v in core.items()}==A.CORE,'Frozen module membership differs')
    print('Step07A verified 8 reports and 3 pinned local artifacts',flush=True)
    return bg,core
def bucket(acc):return acc[:-3]+'nnn'
def source_url(acc,kind):
    if kind=='matrix':return BASE+f'series/{bucket(acc)}/{acc}/matrix/{acc}_series_matrix.txt.gz'
    if kind=='annotation':return BASE+f'platforms/{bucket(acc)}/{acc}/annot/{acc}.annot.gz'
    if kind=='soft':return f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=full'
    raise ValueError(kind)
def acquire(ref,acc,kind):
    url=source_url(acc,kind);p=ref/(f'{acc}_platform_only.soft' if kind=='soft' else url.rsplit('/',1)[1]);record=ref/(p.name+'.provenance.json')
    if record.exists():
        r=B.jread(record);require(p.is_file() and B.sha(p)==r['sha256'] and r['url']==url,'Cached reference differs: '+p.name)
        return p,r
    final=None
    if not p.exists():
        temp=p.with_name(p.name+'.partial')
        try:
            print('Downloading',p.name,flush=True)
            req=urllib.request.Request(url,headers={'User-Agent':'MLCLA-Net reproducibility analysis/2'})
            with urllib.request.urlopen(req,timeout=120) as response,temp.open('wb') as f:
                final=response.geturl();parsed=urlparse(final)
                require(parsed.scheme=='https' and parsed.hostname in ('ftp.ncbi.nlm.nih.gov','www.ncbi.nlm.nih.gov'),'Unexpected GEO download redirect')
                if kind=='soft':require(parsed.hostname=='www.ncbi.nlm.nih.gov' and parsed.path=='/geo/query/acc.cgi','Unexpected platform-only endpoint redirect')
                total=0
                while data:=response.read(1024*1024):
                    total+=len(data);require(total<=550*1024*1024,'Unexpected download size');f.write(data)
            if kind=='soft':
                # Validate the actual accession, table boundaries and schema before caching.
                read_platform(temp,acc,True)
            else:
                with gzip.open(temp,'rb') as f:require(bool(f.read(256)),'Empty GEO gzip')
            os.replace(temp,p)
        except Exception:
            temp.unlink(missing_ok=True);raise
    if kind=='soft':read_platform(p,acc,True)
    else:
        with gzip.open(p,'rb') as f:require(bool(f.read(256)),'Empty GEO gzip')
    r=dict(filename=p.name,url=url,final_url=final,acquisition='official_https_download' if final else 'manual_file_not_server_verified',sha256=B.sha(p),bytes=p.stat().st_size,acquired_utc=datetime.now(timezone.utc).isoformat())
    B.jwrite(record,r)
    return p,r
def norm(s):return re.sub(r'[^a-z0-9]+','_',s.lower()).strip('_')
def split_values(s):
    return {v.strip() for v in re.split(r'\s*(?:///|//|;|\||,)\s*',s) if v.strip().lower() not in MISSING}
def read_platform(path,platform,is_soft=False):
    """Use explicitly labelled Entrez / Gene ID; no inference from arbitrary columns."""
    with path.open('rb') as raw:is_gzip=raw.read(2)==b'\x1f\x8b'
    opener=gzip.open if is_gzip else open
    with opener(path,'rt',encoding='utf-8-sig',errors='strict',newline='') as f:
        start=False;accessions=[]
        for line in f:
            s=line.strip()
            if s.startswith('^PLATFORM'):accessions.append(s.split('=',1)[-1].strip())
            if s.lower()=='!platform_table_begin':start=True;continue
            if line.startswith(('!','#','^')) or not s:continue
            h=next(csv.reader([line],delimiter='\t'));break
        else:raise ValueError('Missing platform annotation table')
        if is_soft:require(start and accessions==[platform],'SOFT platform accession differs')
        keys=[norm(x) for x in h]
        ii=[i for i,k in enumerate(keys) if k in ('id','id_ref','probe_id','probeset_id','probe_set_id')]
        ee=[i for i,k in enumerate(keys) if k in ('entrez_gene','entrez_gene_id','entrez_id','gene_id','entrezgene_id','entrezgene')]
        ss=[i for i,k in enumerate(keys) if k in ('gene_symbol','gene_symbols','genesymbol','symbol')]
        require(len(ii)==len(ee)==1,'Required unique probe and Entrez/Gene ID fields unavailable: '+str(h))
        si=ss[0] if len(ss)==1 else None
        probes={};dup=set();end=False
        for r in csv.reader(f,delimiter='\t'):
            if not r or not r[0].strip():continue
            if r[0].lower()=='!platform_table_end':end=True;break
            require(len(r)==len(h),'Malformed platform annotation row')
            p=r[ii[0]].strip();require(bool(p),'Blank probe identifier')
            if p in probes:dup.add(p)
            else:probes[p]=(split_values(r[ee[0]]),split_values(r[si]) if si is not None else set())
        require(not start or end,'Platform table incomplete')
        for p in dup:probes[p]=(set(),set())
        require(len(probes)>10000,'Platform annotation too small')
    return probes,dict(probe_header=h[ii[0]],entrez_header=h[ee[0]],symbol_header=h[si] if si is not None else None,annotation_rows=len(probes),duplicate_probe_ids=len(dup))
def map_probes(probes,reverse,symbol_map,background):
    mapped={};counts=Counter()
    for p,(ents,symbols) in probes.items():
        if len(ents)!=1 or not re.fullmatch(r'[1-9]\d*',next(iter(ents))):state='missing_or_ambiguous_entrez'
        elif (h:=reverse.get(next(iter(ents)))) is None:state='entrez_not_unique_approved_HGNC'
        elif any(s in symbol_map and symbol_map[s]!=h for s in symbols):state='conflicting_approved_symbol'
        elif h not in background:state='outside_frozen_background'
        else:state='mapped_background';mapped[p]=h
        counts[state]+=1
    return mapped,counts
def read_matrix(path,acc,platform,n_expected,probes):
    meta=defaultdict(list);expr=defaultdict(list);probe_seen=set();coverage=Counter()
    with gzip.open(path,'rt',encoding='utf-8-sig',errors='strict',newline='') as f:
        for line in f:
            if line.strip().lower()=='!series_matrix_table_begin':break
            if line.startswith('!Sample_') or line.startswith('!Series_geo_accession'):
                r=next(csv.reader([line],delimiter='\t'));meta[r[0]].append(r[1:])
        else:raise ValueError('Missing matrix start')
        hdr=next(csv.reader([next(f)],delimiter='\t'));samples=hdr[1:];n=len(samples)
        require(hdr[0]=='ID_REF' and n==n_expected and len(set(samples))==n and all(re.fullmatch(r'GSM\d+',v) for v in samples),'Unexpected matrix sample header')
        require(meta['!Series_geo_accession']==[[acc]],'Series accession mismatch')
        require(meta['!Sample_geo_accession']==[samples],'Sample metadata order mismatch')
        require(meta['!Sample_platform_id']==[[platform]*n],'Unexpected or mixed platform')
        require(meta['!Sample_organism_ch1']==[['Homo sapiens']*n],'Unexpected organism')
        for k,r in meta.items():
            if k.startswith('!Sample_'):require(all(len(x)==n for x in r),'Sample metadata width mismatch: '+k)
        end=False
        for r in csv.reader(f,delimiter='\t'):
            if r and r[0].lower()=='!series_matrix_table_end':end=True;break
            if not r or not r[0]:continue
            require(len(r)==n+1,'Matrix row width mismatch');p=r[0];require(p not in probe_seen,'Repeated matrix probe identifier');probe_seen.add(p)
            if p not in probes:continue
            try:x=np.array([float(v) for v in r[1:]],dtype=float)
            except ValueError:coverage['mapped_probes_non_numeric_or_missing']+=1;continue
            if not np.all(np.isfinite(x)):coverage['mapped_probes_nonfinite']+=1;continue
            expr[probes[p]].append(x);coverage['mapped_probes_complete']+=1
        require(end and len(probe_seen)>10000,'Matrix missing end or incomplete')
    final={};pc={}
    for h,arr in expr.items():
        x=np.median(np.asarray(arr),axis=0)
        if np.ptp(x)==0:coverage['constant_gene_all_arrays']+=1;continue
        final[h]=x;pc[h]=len(arr)
    coverage['features']=len(probe_seen);coverage['mapped_probes_present']=len(probe_seen&set(probes));coverage['canonical_genes_nonconstant']=len(final)
    return samples,meta,final,pc,coverage
def metadata_table(acc,samples,meta):
    local=[];categories=[]
    eligible=re.compile(r'disease|diagnos|status|group|phenotype|condition|histolog|tumou?r|cancer|copd|tissue|source|smok|stage|type|gender|sex',re.I)
    for k,rows in meta.items():
        if not k.startswith('!Sample_'):continue
        for j,r in enumerate(rows):
            col=defaultdict(list)
            for gsm,v in zip(samples,r):
                if k.startswith('!Sample_characteristics') and ':' in v:
                    key,val=map(str.strip,v.split(':',1))
                else:key,val=k,v
                local.append(dict(cohort=acc,gsm=gsm,metadata_field=key,source_row=k,occurrence=j,value=val))
                col[key].append(val)
            for key,vals in col.items():
                # No participant-level IDs or full numeric/continuous clinical values in public review.
                if key=='!Sample_title':vals=[re.sub(r'\d+','#',v) for v in vals]
                elif not eligible.search(key) or re.search(r'donor|patient|sample.*id|subject|record|index',key,re.I):continue
                vc=Counter(vals)
                if len(vc)>25:continue
                for v,c in sorted(vc.items()):
                    if len(v)>150:continue
                    categories.append(dict(cohort=acc,field=key,source_row=k,occurrence=j,value=v,arrays=c))
    return local,categories
def run(args):
    bg,core=verify_a(Path(args.step07a).resolve())
    hr,hm,st=A.hgnc_mapping(Path(args.hgnc).resolve());reverse={e:h for h,e in hm.items()};symbols={r[0]:h for h,r in hr.items()}
    require(all(hm.get(h)==r['entrez_id'] and hr[h][0]==r['approved_symbol'] for h,r in bg.items()),'Background reference differs')
    ref=Path(args.reference_dir).resolve() if args.reference_dir else ROOT/'References'
    ref.mkdir(parents=True,exist_ok=True)
    out=ROOT/'Results'/'Step07B'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');loc=out/'LOCAL_ONLY';loc.mkdir(parents=True,exist_ok=False)
    reviews=[];refs=[];metadata_counts=[];module_counts=[];mapping_counts=[];schema=[]
    for acc,cfg in COHORTS.items():
        platform=cfg['platform']
        mat,rm=acquire(ref,acc,'matrix');refs.append(rm)
        try:
            ann,ra=acquire(ref,platform,'annotation');probes,desc=read_platform(ann,platform)
        except Exception as exc:
            print('GEO annotation unavailable/unusable; attempting platform-only SOFT (no family download):',str(exc),flush=True)
            ann,ra=acquire(ref,platform,'soft');probes,desc=read_platform(ann,platform,True)
        refs.append(ra);schema.append(dict(cohort=acc,platform=platform,annotation_file=ann.name,**desc))
        mapped,mc=map_probes(probes,reverse,symbols,bg)
        ids,meta,x,pc,qc=read_matrix(mat,acc,platform,cfg['expected_arrays'],mapped)
        lm,cm=metadata_table(acc,ids,meta);metadata_counts.extend(cm)
        B.csvwrite(loc/(acc+'_metadata_long.csv'),lm)
        # Ordered frozen background only; no testing and no case labels yet.
        genes=sorted(x);require(bool(genes),'No covered background genes')
        np.savez_compressed(loc/(acc+'_shared_expression.npz'),genes=np.array(genes),samples=np.array(ids),expression=np.stack([x[h] for h in genes]))
        B.csvwrite(loc/(acc+'_probe_gene_mapping.csv'),[dict(probe=p,hgnc_id=h) for p,h in sorted(mapped.items())],['probe','hgnc_id'])
        B.csvwrite(loc/(acc+'_gene_coverage.csv'),[dict(hgnc_id=h,complete_probes=pc.get(h,0),eligible=h in x) for h in sorted(bg)])
        reviews.append(dict(cohort=acc,disease=cfg['disease'],platform=platform,arrays=len(ids),shared_background_covered=len(x),matrix_features=qc['features'],mapped_probes_present=qc['mapped_probes_present'],complete_mapped_probes=qc['mapped_probes_complete'],constant_genes=qc['constant_gene_all_arrays'],sample_group_selection_performed=False))
        for k,gs in sorted(core.items()):
            v=len(gs&set(x));module_counts.append(dict(cohort=acc,community=k,core_size=len(gs),covered=v,coverage=v/len(gs),coverage_gate=v/len(gs)>=MIN_COVERAGE))
        for k,v in sorted(mc.items()):mapping_counts.append(dict(cohort=acc,scope='platform_annotation',status=k,count=v))
        for k,v in sorted(qc.items()):mapping_counts.append(dict(cohort=acc,scope='matrix_qc',status=k,count=v))
        print(acc,'arrays',len(ids),'covered shared genes',len(x),'/',len(bg),flush=True)
        for r in module_counts[-4:]:print(' ',r['community'],r['covered'],'/',r['core_size'],'coverage gate',r['coverage_gate'],flush=True)
    B.csvwrite(out/'cohort_inventory.csv',reviews)
    B.csvwrite(out/'module_coverage.csv',module_counts)
    B.csvwrite(out/'mapping_counts.csv',mapping_counts)
    B.csvwrite(out/'annotation_schema.csv',schema)
    B.csvwrite(out/'metadata_category_counts.csv',metadata_counts,['cohort','field','source_row','occurrence','value','arrays'])
    B.jwrite(out/'reference_manifest.json',refs)
    B.jwrite(out/'local_artifact_sha256.json',{p.name:B.sha(p) for p in sorted(loc.iterdir()) if p.is_file()})
    B.jwrite(out/'frozen_config.json',dict(script_sha256=B.sha(__file__),step07a_review_sha256=PIN,step07a_script_sha256=PIN_SCRIPT,hgnc_sha256=A.PIN_HGNC,cohorts=COHORTS,source_fix='platform-only GEO SOFT with accession/schema checks, no family archive',minimum_disease_subjects=MIN_CASES,minimum_module_coverage=MIN_COVERAGE,preprocessing='complete finite mapped probes, median per gene, nonconstant across all arrays; no label-dependent filter',future_test='mean signed within-core pairwise Spearman in disease subjects; joint-stratum matched random gene sets; cross-disease conjunction max p, Holm across four frozen modules',no_expression_effects_computed=True,selection_after_prior_enrichment=True))
    B.jwrite(out/'summary.json',dict(status='HELDOUT_COHORT_SOURCE_COVERAGE_AUDIT_COMPLETE_REVIEW_REQUIRED',cohorts=list(COHORTS),source_audit_complete=True,group_selection_performed=False,participant_independence_confirmed=False,validation_performed=False,modules_meeting_array_level_coverage=sum(r['coverage_gate'] for r in module_counts)))
    pub=sorted(p for p in out.iterdir() if p.is_file());B.jwrite(out/'output_sha256.json',{p.name:B.sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step07B_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    print('Status: HELDOUT_COHORT_SOURCE_COVERAGE_AUDIT_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step07B_review_bundle.zip');print('Keep LOCAL_ONLY and References locally; do not upload.')
def main():
    p=argparse.ArgumentParser();p.add_argument('--step07a',required=True);p.add_argument('--hgnc',required=True);p.add_argument('--reference-dir');run(p.parse_args())
if __name__=='__main__':main()
