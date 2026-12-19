"""Outcome-blind identity audit of frozen Step09C sampling units; no expressions read."""
import argparse, csv, hashlib, io, json, re, sys, tarfile, urllib.request, zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
PINS = {
 'Step09B_Fix1': '2767ec0a0f698ba49a5d1fdab902ecacde4936f1586ed8229f71835baf1a094c',
 'Step09C': 'a35e53d075a1a20c29ab3f46ed7601a41f77bbe2165ad5980c7d141939b653d0',
 'Step09D': 'ad6f0a456dc53a8c8ee723219f94d05d5d995e3caea4c6df5957d57570e68ecf'}
PKG='COPDSexualDimorphism.data'; VERSION='1.48.0'
ARCHIVE=f'{PKG}_{VERSION}.tar.gz'
URLS=[f'https://bioconductor.org/packages/3.23/data/experiment/src/contrib/{ARCHIVE}',
      f'https://bioconductor.posit.co/packages/3.23/data/experiment/src/contrib/{ARCHIVE}']
CO='GSE47460_GPL14550'; SEC='GSE47460_GPL6480'; LU='GSE43458_GPL6244'
def require(ok, message):
    if not ok: raise ValueError(message)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()
def digest(b):return hashlib.sha256(b).hexdigest()
def readcsv(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def writecsv(p, rows, fields):
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='raise');w.writeheader();w.writerows(rows)
def jwrite(p, x):Path(p).write_text(json.dumps(x,indent=2,sort_keys=True)+'\n',encoding='utf-8')
def now():return datetime.now(timezone.utc).isoformat()
def checked_review(name):
    p=ROOT/'Data'/f'{name}_review_bundle.zip'
    require(sha(p)==PINS[name],'Bundled pinned review digest differs: '+name)
    with zipfile.ZipFile(p) as z:
        m=json.loads(z.read('output_sha256.json'))
        require(all(digest(z.read(n))==h for n,h in m.items()),'Internal manifest mismatch: '+name)
        # Do not parse biological outcome data; verify each stored file's bytes only.
        return {n:json.loads(z.read(n)) for n in ('frozen_config.json','local_artifact_sha256.json') if n in z.namelist()}
def pinned_inputs(run):
    records={n:checked_review(n) for n in PINS}
    b=records['Step09B_Fix1']; c=records['Step09C']['frozen_config.json']
    require(c['step09b_fix1_sha256']==PINS['Step09B_Fix1'],'Step09C not linked to baseline')
    require(c['cohort_designs']=={CO:[144,91,False,429],LU:[30,30,True,110]},'Unexpected Step09C design')
    require(c['core_sizes']=={'12':50,'28':66,'34':39,'64':39},'Frozen core sizes changed')
    loc=Path(run)/'LOCAL_ONLY'
    used={}
    def read(key,suffix):
        n=key+'_'+suffix;p=loc/n
        require(p.is_file() and sha(p)==b['local_artifact_sha256.json'][n],'Missing or changed pinned metadata: '+n)
        used[n]=sha(p)
        return readcsv(p)
    cohorts={}
    for key,n,counts in ((CO,429,(144,91)),(SEC,153,(75,17)),(LU,110,(30,30))):
        allrows=read(key,'sample_candidates.csv')
        selected=read(key,'candidate_analysis_samples.csv')
        pairs=read(key,'pairs.csv')
        md=read(key,'metadata_long.csv') if key==LU else []
        ids=[r['gsm'] for r in allrows];lookup={r['gsm']:r for r in allrows}
        require(len(ids)==len(set(ids))==n and all(re.fullmatch(r'GSM\d+',v) for v in ids),'Invalid frozen GSM inventory')
        require(len({r['gsm'] for r in selected})==len(selected) and all(lookup.get(r['gsm'])==r for r in selected),'Selected rows differ')
        require(Counter(r['group'] for r in selected)==Counter({'case':counts[0],'control':counts[1]}),'Frozen group size changed')
        if key!=LU:
            require(not pairs and len({r['code'] for r in selected})==len(selected),'Frozen COPD selection invalid')
            require(all(re.fullmatch(r'LT\d{6}[A-Z]{1,4}',r['specimen']) and r['specimen'].startswith(r['code']) for r in selected),'Unexpected tissue key')
        else:
            require(len(pairs)==30 and len({r['pair_code'] for r in pairs})==30,'Frozen pair family invalid')
            require({r[k] for r in pairs for k in ('case_gsm','control_gsm')}=={r['gsm'] for r in selected},'Paired membership differs')
            for r in pairs:
                require(lookup[r['case_gsm']]['group']=='case' and lookup[r['control_gsm']]['group']=='control','Paired group differs')
                require(lookup[r['case_gsm']]['code']==lookup[r['control_gsm']]['code']==r['pair_code'],'Frozen pair key differs')
        cohorts[key]=(allrows,selected,pairs,md)
    return cohorts,used
def textval(v):
    if v is None:return ''
    s=str(v).strip()
    if s.casefold() in ('','na','nan','none','<na>','null','n/a'):return ''
    if re.fullmatch(r'\d+\.0+',s):s=s.split('.')[0]
    return s
def diagnosis(s):
    # Actual documented labels, not guessed from tissue names.
    return {'2-copd/emphysema':'case','3-control':'control'}.get(textval(s).casefold(),'unclassified')
def archive_download(ref):
    p=ref/ARCHIVE
    if p.is_file():return p,'cached_archive_author_review_required'
    for url in URLS:
        temp=p.with_suffix('.partial')
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'MLCLA-Step10A/1.0'}),timeout=120) as response,temp.open('wb') as out:
                require(response.geturl().startswith('https://'),'Non-HTTPS redirect')
                count=0
                while chunk:=response.read(1024*1024):
                    count+=len(chunk);require(count<2*1024**3,'Archive exceeds 2 GiB limit');out.write(chunk)
            temp.replace(p)
            return p,url
        except Exception:
            temp.unlink(missing_ok=True)
    raise RuntimeError('Bioconductor source archive unavailable. Download manually and pass --lgrc-archive.')
def extract_source(archive,local):
    # Read only exact metadata .rda members and DESCRIPTION; never execute R code
    # or unarchive arbitrary paths, and no expression object is loaded.
    import pyreadr
    records=[]; payloads={}; stats={}
    with tarfile.open(archive,mode='r:gz') as t:
        members=t.getmembers();nmap={m.name.lstrip('./'):m for m in members}
        def exact(path):
            found=[m for m in members if m.name.lstrip('./')==path and m.isfile()]
            require(len(found)==1 and found[0].size<20*1024**2,'Missing or excessive expected package member')
            return t.extractfile(found[0]).read()
        desc=exact(PKG+'/DESCRIPTION').decode('utf-8',errors='replace')
        require(re.search(r'^Package:\s*'+re.escape(PKG)+r'\s*$',desc,re.M) and re.search(r'^Version:\s*'+re.escape(VERSION)+r'\s*$',desc,re.M),'Unexpected package or version')
        for stem,obj in [('lgrc.meta','meta'),('lgrc.expr.meta','expr.meta')]:
            candidates=[n for n in nmap if n.lower() in {f'{PKG}/data/{stem}.rda'.lower(),f'{PKG}/data/{stem}.rdata'.lower()}]
            require(len(candidates)==1,'Expected metadata object not found')
            data=exact(candidates[0]);f=local/(stem+'.rda');f.write_bytes(data);payloads[stem]=digest(data)
            loaded=pyreadr.read_r(str(f))
            require(set(loaded)=={obj},'Unexpected metadata object')
            df=loaded[obj];require({'tissueid','newid','diagmaj'}<=set(df.columns),'LGRC metadata schema changed')
            require(len(df)==(254 if obj=='meta' else 229),'LGRC metadata row count changed; inspect version')
            stats[obj]=len(df)
            for _,r in df.iterrows():
                tid=textval(r['tissueid']).upper()
                # Exact full tissue/lobe identifier, never join six-digit prefix alone.
                if re.fullmatch(r'LT\d{6}[A-Z]{1,4}',tid):
                    donor=textval(r['newid'])
                    # Documented subject identifiers are nonempty positive numeric codes.
                    if not re.fullmatch(r'[0-9]+',donor) or int(donor)==0:donor=''
                    records.append(dict(tissue=tid,donor=donor,diagnosis=diagnosis(r['diagmaj']),source=obj))
    require(records,'No valid tissue metadata')
    return records,{'archive_sha256':sha(archive),'archive_bytes':Path(archive).stat().st_size,'version':VERSION,'row_counts':stats,'metadata_sha256':payloads}
def index_lgrc(records):
    idx=defaultdict(list)
    for r in records:idx[r['tissue']].append(r)
    return idx
def audit_copd(rows, idx):
    details=[]
    for r in rows:
        rec=idx.get(r['specimen'],[])
        donors={x['donor'] for x in rec if x['donor']}
        groups={x['diagnosis'] for x in rec}
        status='missing_tissue' if not rec else 'missing_donor'
        donor=''
        if rec:
            if len(donors)>1 or len(groups)>1:status='source_conflict'
            elif len(donors)==1 and groups=={r['group']}:
                donor=next(iter(donors));status='matched'
            elif len(donors)==1 and groups!={'unclassified'}:status='diagnosis_conflict'
            elif len(donors)==1:status='diagnosis_unverified'
        details.append(dict(gsm=r['gsm'],group=r['group'],specimen=r['specimen'],donor=donor,status=status))
    return details
def summarize_copd(details):
    matched=[r for r in details if r['status']=='matched'];by=defaultdict(list)
    for r in matched:by[r['donor']].append(r['group'])
    counts=Counter(r['status'] for r in details)
    groups=Counter(r['group'] for r in matched)
    dis={g:len({r['donor'] for r in matched if r['group']==g}) for g in ('case','control')}
    repeat=sum(len(v)>1 for v in by.values());cross=sum(len(set(v))>1 for v in by.values())
    conflicts=counts['source_conflict']+counts['diagnosis_conflict']
    if conflicts or repeat: status='CONFLICT_OR_REPEATED_DONOR_REVIEW_REQUIRED'
    elif len(matched)==len(details):status='FULL_PUBLIC_CROSSWALK_DISTINCT_DONORS_REVIEW_REQUIRED'
    elif matched:status='PARTIAL_PUBLIC_CROSSWALK_REVIEW_REQUIRED'
    else:status='NO_PUBLIC_CROSSWALK_MATCHES'
    return dict(status=status,candidate_case=sum(r['group']=='case' for r in details),candidate_control=sum(r['group']=='control' for r in details),
        matched_case=groups['case'],matched_control=groups['control'],distinct_case_donors=dis['case'],distinct_control_donors=dis['control'],status_counts=dict(counts),
        repeated_mapped_donors=repeat,cross_group_mapped_donors=cross,mapped_specimens_with_repeated_donor=sum(len(v) for v in by.values() if len(v)>1),
        full_mapping=len(matched)==len(details),mapped_subset_minimum_25_each=dis['case']>=25 and dis['control']>=25)
def audit_luad(pairs, md, verified=None):
    desc=defaultdict(list)
    for r in md:
        if r['metadata_field'].strip().lower()=='sample_description':desc[r['gsm']].append(r['value'])
    out=[]
    for p in pairs:
        num=int(p['pair_code'].split('_')[1]); st=[]
        for role,pat in [('case',r'Gene expression of lung adenocarcinoma isolated from never-smoker patient (\d+)'),('control',r'Gene expression of normal lung tissue paired to never-smoker patient(?: (\d+))?')]:
            values=desc[p[role+'_gsm']]
            ms=[re.fullmatch(pat,v.strip(),re.I) for v in values]
            nums={int(m[1]) for m in ms if m and m[1]}
            if nums and nums!={num}:st.append('description_number_conflict')
            elif nums=={num}:st.append('number_concordant')
            elif any(ms):st.append('generic_description')
            else:st.append('missing_or_unrecognized_description')
        a,b=p['case_gsm'],p['control_gsm'];da=(verified or {}).get(a,'');db=(verified or {}).get(b,'')
        pair_status='NO_INDEPENDENT_CROSSWALK' if verified is None else 'UNMAPPED_IN_PROVIDED_CROSSWALK'
        if verified is not None and da and db:pair_status='DONOR_MATCH' if da==db else 'DONOR_CONFLICT'
        out.append(dict(pair_code=p['pair_code'],case_gsm=a,control_gsm=b,case_description=st[0],control_description=st[1],case_donor=da,control_donor=db,pair_status=pair_status))
    return out
def summarize_luad(rows,provided):
    counts=Counter(r['pair_status'] for r in rows)
    repeated=sum(n>1 for n in Counter(r['case_donor'] for r in rows if r['pair_status']=='DONOR_MATCH').values())
    # Also detect reused donor symbols across pairs, including partially mapped rows.
    use=defaultdict(set)
    for r in rows:
        for k in ('case_donor','control_donor'):
            if r[k]:use[r[k]].add(r['pair_code'])
    reused=sum(len(x)>1 for x in use.values())
    dconf=sum('description_number_conflict' in (r['case_description'],r['control_description']) for r in rows)
    if dconf or counts['DONOR_CONFLICT'] or reused:status='PAIR_CONFLICT_REVIEW_REQUIRED'
    elif provided and counts['DONOR_MATCH']==len(rows):status='PROVIDED_CROSSWALK_CONSISTENT_AUTHOR_REVIEW_REQUIRED'
    elif provided:status='PARTIAL_PROVIDED_CROSSWALK_AUTHOR_REVIEW_REQUIRED'
    else:status='TITLE_PAIRING_ONLY_NO_INDEPENDENT_CROSSWALK'
    return dict(status=status,candidate_pairs=len(rows),case_description_counts=dict(Counter(r['case_description'] for r in rows)),
        control_description_counts=dict(Counter(r['control_description'] for r in rows)),description_conflicting_pairs=dconf,provided_crosswalk=provided,pair_status_counts=dict(counts),donors_reused_across_pairs=reused,matched_donors_repeated=repeated)
def provided_crosswalk(path,note,allowed):
    require(note is not None and Path(note).is_file() and Path(note).stat().st_size>0,'Independent source provenance note required')
    rows=readcsv(path);require(rows and set(rows[0])=={'gsm','donor_id'},'Expected precisely gsm,donor_id CSV columns')
    result={}
    for r in rows:
        g=r['gsm'].strip();d=textval(r['donor_id'])
        require(g in allowed and g not in result and d,'Invalid or repeated GSM in provided crosswalk')
        result[g]=d
    return result
def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--step09b',required=True,type=Path)
    ap.add_argument('--lgrc-archive',type=Path,help='Version 1.48.0 source tar archive, acquired from official source')
    ap.add_argument('--skip-lgrc-download',action='store_true',help='Only audit frozen metadata; source remains unavailable')
    ap.add_argument('--luad-crosswalk',type=Path,help='Optional independently acquired CSV (gsm,donor_id), never derive from title')
    ap.add_argument('--luad-source-note',type=Path,help='Private notes and independent provenance for supplied mapping')
    args=ap.parse_args(argv)
    cohorts,pinned=pinned_inputs(args.step09b)
    dest=ROOT/'Results'/'Step10A'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    local=dest/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    ref=ROOT/'References';ref.mkdir(exist_ok=True)
    sources={'source_package':PKG,'source_package_version':VERSION,'source_package_doi':'10.18129/B9.bioc.COPDSexualDimorphism.data','package_source_urls':URLS,'status':'UNAVAILABLE','luad_source':'GEO GSE43458 (title and description only unless external crosswalk supplied)'}
    details={};copd={};idx={};src_errors=0
    try:
        if args.lgrc_archive:archive=args.lgrc_archive;origin='manual_archive_author_review_required'
        elif args.skip_lgrc_download:raise RuntimeError('LGRC retrieval skipped')
        else:archive,origin=archive_download(ref)
        records,info=extract_source(archive,local)
        sources.update(info,acquisition=origin,status='PARSED_PUBLIC_LGRC_METADATA_AUTHOR_REVIEW_REQUIRED')
        idx=index_lgrc(records)
        writecsv(local/'lgrc_metadata_identity_only.csv',records,['tissue','donor','diagnosis','source'])
    except Exception as exc:
        # Private exception may include a workstation path or raw identifiers.
        (local/'lgrc_error.txt').write_text(repr(exc),encoding='utf-8');src_errors+=1
        print('LGRC source not parsed; review LOCAL_ONLY/lgrc_error.txt. No donor assumptions promoted.',flush=True)
    for key in (CO,SEC):
        rows=cohorts[key][1];details[key]=audit_copd(rows,idx)
        copd[key]=summarize_copd(details[key])
        writecsv(local/f'{key}_identity_audit.csv',details[key],['gsm','group','specimen','donor','status'])
    cross=set(r['donor'] for r in details[CO] if r['donor'])&set(r['donor'] for r in details[SEC] if r['donor'])
    allrows,selected,pairs,md=cohorts[LU];mapping=None
    if args.luad_crosswalk:
        mapping=provided_crosswalk(args.luad_crosswalk,args.luad_source_note,{r['gsm'] for r in allrows})
        sources['luad_crosswalk_sha256']=sha(args.luad_crosswalk);sources['luad_provenance_note_sha256']=sha(args.luad_source_note)
        sources['luad_source']='User-provided mapping; provenance must be reviewed independently'
    luad_rows=audit_luad(pairs,md,mapping)
    luad=summarize_luad(luad_rows,mapping is not None)
    writecsv(local/'GSE43458_pair_audit.csv',luad_rows,['pair_code','case_gsm','control_gsm','case_description','control_description','case_donor','control_donor','pair_status'])
    status='IDENTITY_AUDIT_COMPLETE_AUTHOR_REVIEW_REQUIRED'
    if src_errors:status='IDENTITY_AUDIT_PARTIAL_SOURCE_REVIEW_REQUIRED'
    if copd[CO]['status']=='CONFLICT_OR_REPEATED_DONOR_REVIEW_REQUIRED' or luad['status']=='PAIR_CONFLICT_REVIEW_REQUIRED':status='IDENTITY_CONFLICT_STOP_AND_REVIEW'
    summary=dict(status=status,primary_COPD=copd[CO],secondary_COPD=copd[SEC],LUAD=luad,
        matched_donor_overlap_between_platforms=len(cross),cross_platform_overlap_scope='mapped selected case/control specimens only',platform_pooling_permitted=False,
        no_expression_read=True,biological_effects_computed=False,frozen_cores_changed=False,new_inference_authorized=False,
        donor_independence_across_studies_verified=False,technical_replicate_processing_verified=False,external_source_provenance_requires_author_review=True,
        limitations=['Public LGRC mapping is finite; unmatched tissue is unresolved, not a unique donor.',
                     'A GEO description or title is not an independent crosswalk; source-note verification for optional LUAD data is manual.',
                     'LGRC donor mapping does not resolve technical replicate handling, study-to-study donor overlap, or confounding.',
                     'The secondary platform is descriptive; never pooled. No source or pair may be selected by effect.'])
    jwrite(dest/'source_manifest.json',sources)
    jwrite(dest/'frozen_config.json',dict(script_sha256=sha(__file__),python=sys.version,baseline_reviews=PINS,private_metadata_input_sha256=pinned,package_version=VERSION,scope='outcome-blind identity audit only; no expression or effects',core_sizes={'12':50,'28':66,'34':39,'64':39}))
    jwrite(dest/'summary.json',summary)
    jwrite(dest/'local_artifact_sha256.json',{x.name:sha(x) for x in sorted(local.iterdir()) if x.is_file()})
    jwrite(dest/'output_sha256.json',{p.name:sha(p) for p in sorted(dest.iterdir()) if p.is_file()})
    bundle=dest/'Step10A_review_bundle.zip'
    with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(dest.iterdir()):
            if p.is_file() and p!=bundle:z.write(p,p.name)
    print('Step09B / C / D review hashes verified. Frozen metadata replay passed.')
    for key,x in copd.items():
        print(key,'mapped case/control',x['matched_case'],x['matched_control'],'of',x['candidate_case'],x['candidate_control'],'unique mapped donors',x['distinct_case_donors'],x['distinct_control_donors'],'repeated',x['repeated_mapped_donors'],'|',x['status'])
    print('Mapped donor overlap across platforms:',len(cross))
    print('LUAD:',luad['candidate_pairs'],'pairs;',luad['status'],'; description conflicts',luad['description_conflicting_pairs'])
    print('STATUS:',status);print('Review:',bundle);print('Send only review ZIP and aggregate terminal output; keep LOCAL_ONLY and References private.')
if __name__=='__main__':main()
