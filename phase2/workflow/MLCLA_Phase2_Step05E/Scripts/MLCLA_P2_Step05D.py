"""Externally supported mRNA backbone readiness and provisional archived miRNA evidence audit."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('MKL_NUM_THREADS','2')
os.environ.setdefault('OMP_NUM_THREADS','2')
import argparse,csv,io,json,re,sys,zipfile,functools
from collections import Counter,defaultdict
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import MLCLA_P2_Step05A as A
import MLCLA_P2_Step05B as B
import MLCLA_P2_Step05C as C
import MLCLA_P2_Step04E as E
ROOT=Path(__file__).resolve().parents[1]
PIN_C='bf1b63002f409af1f8ecf5d0af890963c56d13ead617ad4b149d1ecdee5c395b'
C_SCRIPT='89e78b85e6a44a24d365c41f536af7a9e69dcefede5f99dc65d0dcd3a231252c'
PIN_04A='766992802ae952823b579ea2ba2bd863516e519e07a0f247259a496fcb49442f'
PIN_04E='365a0030ef706772c37b26b0001fe4d766c39f280e086626bd92903f49fdaf9f'
TARGET_ID='C320ef936438c9eaa'
D=A.require
def verified_zip(run,stem,pin):
    bundled=ROOT/'Data'/(stem+'_local_review.zip')
    D(A.sha(bundled)==pin and A.sha(run/(stem+'_review_bundle.zip'))==pin,'Review archive mismatch: '+stem)
    with zipfile.ZipFile(bundled) as z:
        manifest=json.loads(z.read('output_sha256.json'))
        for n,h in manifest.items():D(Path(n).name==n and A.digest(z.read(n))==h and A.sha(run/n)==h,'Reviewed report digest mismatch: '+stem+'/'+n)
        return {n:z.read(n) for n in manifest}
def read_rows(raw):return list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
def verify_c(run):
    r=verified_zip(run,'Step05C',PIN_C);cfg=json.loads(r['config.json']);summary=json.loads(r['summary.json'])
    D(A.sha(Path(C.__file__))==C_SCRIPT and cfg['script_sha256']==C_SCRIPT,'Step05C source digest mismatch')
    D(cfg['step05a_review_sha256']==B.PIN and cfg['step05b_review_sha256']==C.PIN_B and cfg['step04f_review_sha256']==A.PIN,'Step05C provenance mismatch')
    D(cfg['permutations']==C.N_PERM and cfg['minimum_stability_count']==12 and cfg['minimum_directional_rho']==.3 and cfg['alpha']==.05,'Step05C settings differ')
    D(summary['status']=='EXTERNAL_MRNA_EDGE_REPLICATION_COMPLETE_REVIEW_REQUIRED','Step05C not completed')
    rows=read_rows(r['external_replication_summary.csv']);D(len(rows)==30,'Step05C summary inventory differs')
    loc=run/'LOCAL_ONLY';local=A.jread(loc/'local_artifact_sha256.json')
    D(set(local)=={p.name for p in loc.iterdir() if p.is_file() and p.name!='local_artifact_sha256.json'},'Step05C local manifest mismatch')
    for n,h in local.items():D(Path(n).name==n and A.sha(loc/n)==h,'Step05C local hash mismatch: '+n)
    for row in rows:D(local.get(row['evidence_file'])==row['evidence_sha256'],'Step05C edge evidence not independently pinned')
    return loc,rows,len(local)
def reconcile_c(path,fam,cohorts):
    with np.load(path,allow_pickle=False) as z:
        D(all(np.array_equal(z[k],v) for k,v in fam.items()),'Step05C family differs from prior graph/stability')
        res={}
        for cohort in cohorts:
            v={k:z[cohort+'__'+k] for k in ('measured','covered','rho','effect','pilot_p','full','p','exceed')}
            D(all(x.shape==fam['sign'].shape for x in v.values()),'External evidence misaligned')
            D(np.all(~v['covered']|v['measured']) and np.array_equal(np.isfinite(v['rho']),v['covered']), 'Invalid external coverage')
            D(np.all(np.abs(v['rho'][v['covered']])<=1) and np.array_equal(v['effect'],v['covered']&(v['rho']*fam['sign']>=C.MIN_RHO)), 'External effect gate mismatch')
            D(np.all(~v['full']|v['effect']) and np.all(v['pilot_p'][v['full']]<=C.PILOT_GATE),'Invalid full test flags')
            D(np.all(v['p'][~v['full']]==1) and np.all(v['exceed'][~v['full']]==-1) and np.all((v['exceed'][v['full']]>=0)&(v['exceed'][v['full']]<=C.N_PERM)), 'Invalid assigned p/exceedance')
            D(np.array_equal(v['p'][v['full']],(v['exceed'][v['full']]+1)/(C.N_PERM+1)), 'Permutation tail count mismatch')
            res[cohort]=v
        overall=C.combine(fam,res)
        for k,v in overall.items():
            D(np.allclose(z[k],v,rtol=1e-12,atol=1e-14) if v.dtype.kind=='f' else np.array_equal(z[k],v),'Step05C recomputed joint evidence differs: '+k)
        return res,overall
def topology(rows):
    if not rows:return dict(nodes=0,edges=0,components=0,largest_component_nodes=0,largest_component_fraction=0,median_degree=None,max_degree=0)
    genes=sorted({r[k] for r in rows for k in ('gene_a','gene_b')});ind={g:i for i,g in enumerate(genes)}
    a=np.asarray([ind[r['gene_a']] for r in rows]);b=np.asarray([ind[r['gene_b']] for r in rows])
    D(np.all(a<b) and len(set(zip(a,b)))==len(a),'Invalid backbone endpoints')
    adj=coo_matrix((np.ones(2*len(a)),(np.r_[a,b],np.r_[b,a])),shape=(len(genes),len(genes))).tocsr()
    nc,lab=connected_components(adj,directed=False);largest=int(np.bincount(lab).max())
    deg=np.diff(adj.indptr)
    return dict(nodes=len(genes),edges=len(rows),components=int(nc),largest_component_nodes=largest,largest_component_fraction=largest/len(genes),median_degree=float(np.median(deg)),max_degree=int(deg.max()))
def backbone(disease,fam,res,overall,reviewed):
    rows=[];signed=np.stack([v['rho']*fam['sign'] for v in res.values()])
    for i in np.flatnonzero(overall['by_hit']):
        rows.append(dict(disease=disease,sign='positive' if fam['sign'][i]==1 else 'negative',gene_a=str(fam['gene_a'][i]),gene_b=str(fam['gene_b'][i]),
            signed_discovery_rho=float(fam['discovery_rho'][i]),min_external_directional_rho=float(signed[:,i].min()),
            stability_count=int(fam['stability_count'][i]),joint_p=float(overall['joint_p'][i]),q_by=float(overall['q_by'][i]),
            source_graph=str(fam['source_graph'][i]),source_index=int(fam['source_index'][i]),parent_sha256=str(fam['parent_sha256'][i])))
    metrics=[];nodes={}
    for sign in ('positive','negative'):
        for cut in (12,16):
            sel=[r for r in rows if r['sign']==sign and r['stability_count']>=cut]
            ref=next(r for r in reviewed if r['disease']==disease and r['sign']==sign and r['scope']=='joint_required_cohorts' and r['stability_subset']==('discovery_stable_60' if cut==12 else 'nested_stable_80'))
            D(len(sel)==int(ref['BY_supported']),'Backbone edge count differs from reviewed BY result')
            met=topology(sel);metrics.append(dict(disease=disease,sign=sign,stability_count_min=cut,**met))
            nodes[sign,cut]={r[k] for r in sel for k in ('gene_a','gene_b')}
    return rows,metrics,nodes
def crossmodal(disease,gene,mir,loc_a,rep_a,loc_b,rep_b,core_genes):
    result=[]
    for sign in ('negative','positive'):
        name=disease+'_crossmodal_'+sign;r=rep_a[name]['primary']
        c=B.load_graph(loc_a/r['candidate_file'],rep_a[name],mir,gene,False,'crossmodal',sign)
        counts=C.stability_counts(loc_b/rep_b[name]['primary']['stability_file'],c,rep_b[name],r['candidate_sha256'])
        for i in np.flatnonzero(c['primary']&(counts>=12)):
            g=str(gene[c['dst_idx'][i]]);m=str(mir[c['src_idx'][i]])
            result.append(dict(disease=disease,sign=sign,miRNA_id=m,gene_id=g,discovery_rho=float(c['rho'][i]),stability_count=int(counts[i]),
                gene_in_positive_backbone=g in core_genes,source_graph=name,source_index=int(i),parent_sha256=r['candidate_sha256']))
    D(len({(r['miRNA_id'],r['gene_id']) for r in result})==len(result),'Duplicate crossmodal candidate pair')
    return result
def refs_and_source(loc_f):
    # Step04F's overlap-table loop reused its variable 'a', writing the
    # last dataset label into step04a_run. Never use that damaged locator.
    # Recover the exact Step04A run from the earlier Step04E provenance;
    # then independently enforce its pinned review digest and report hashes.
    p=A.jread(loc_f/'source_provenance.json');e=Path(p['step04e_run'])
    D(e.is_absolute(),'Step04E provenance path must be absolute')
    e=e.resolve();er=verified_zip(e,'Step04E',PIN_04E)
    elocal=e/'LOCAL_ONLY';emanifest=A.jread(elocal/'local_artifact_sha256.json')
    ep_path=elocal/'source_provenance.json'
    D(emanifest.get(ep_path.name)==A.sha(ep_path),'Step04E source provenance digest mismatch')
    ep=A.jread(ep_path);a=Path(ep['step04a']);refdir=Path(ep['reference_dir'])
    D(a.is_absolute() and refdir.is_absolute(),'Step04E Step04A/reference provenance paths must be absolute')
    a=a.resolve();refdir=refdir.resolve()
    ar=verified_zip(a,'Step04A',PIN_04A)
    print('Step04A source provenance recovered from verified Step04E run',flush=True)
    refs=json.loads(er['reference_manifest.json'])
    D(len(refs)==3 and {r['filename'] for r in refs}=={'hgnc_complete_set.txt','miRBase_v21_hsa.gff3','miRBase_v22_hsa.gff3'},'Unexpected reference manifest')
    for r in refs:D(A.sha(refdir/r['filename'])==r['sha256'],'Reference bytes changed: '+r['filename'])
    catalog=read_rows(ar['candidates.csv']);record=next(r for r in catalog if r['candidate_id']==TARGET_ID)
    D(record['filename']=='miRTarBase_MTI.csv' and record['storage']=='file','Archive source record differs')
    raw=A.read_csv(a/'LOCAL_ONLY_candidate_paths.csv');index={r['candidate_id']:r for r in raw}
    D(len(index)==len(raw)==8909,'Step04A candidate path inventory differs')
    entry=index[TARGET_ID];D('C'+A.digest((entry['relative_path']+'/'+entry['zip_member']).encode())[:16]==TARGET_ID and not entry['zip_member'],'Target file identity mismatch')
    root=Path(A.jread(a/'LOCAL_ONLY_source_root.json')['phase1_root']).resolve();path=(root/entry['relative_path']).resolve()
    D(path.is_relative_to(root) and path.name==record['filename'],'Unexpected source location')
    return refdir,path,record,refs
def normalize(s):return re.sub(r'[^a-z0-9]','',s.casefold())
ALIASES={
    'mti':{'mirtarbaseid','mtiid','mirtarbaseinteractionid'},
    'mir':{'mirna','mirnaname','mirnaid'},
    'mir_species':{'speciesmirna','mirnaspecies','speciesofmirna'},
    'gene':{'targetgene','targetgenesymbol','genesymbol'},
    'entrez':{'targetgeneentrezgeneid','targetgeneentrezid','entrezgeneid','entrezid','targetgeneid'},
    'gene_species':{'speciestargetgene','targetgenespecies','speciesoftargetgene'},
    'experiment':{'experiments','experiment','experimentalevidence','experimentmethod'},
    'support':{'supporttype','support','evidencetype'},
    'pmid':{'referencespmid','referencepmid','pmid','references','pubmedid'}
}
def schema(header):
    out={}
    for k,names in ALIASES.items():
        ix=[i for i,f in enumerate(header) if normalize(f) in names]
        if len(ix)!=1:return None
        out[k]=ix[0]
    return out if len(set(out.values()))==len(out) else None
def human(x):return x.strip().casefold() in {'homo sapiens','human','hsa','9606','homo sapiens (human)'}
def pmids(x):
    out=set()
    for part in re.split(r'[;,|\s]+',x.strip()):
        t=re.sub(r'^PMID:?','',part,flags=re.I)
        if re.fullmatch(r'[1-9]\d{0,8}',t):out.add(t)
    return out
def reporter_functional(exp,support,refs):
    tokens={normalize(t) for t in re.split(r'[;,|/]+',exp)}
    return bool(refs) and normalize(support)=='functional mti'.replace(' ','') and bool(tokens&{'reporterassay','luciferasereporterassay','dualluciferasereporterassay','luciferaseassay'})
def mapper(refdir):
    genes,gi=E.parse_hgnc(refdir/'hgnc_complete_set.txt')
    v21=E.parse_gff(refdir/'miRBase_v21_hsa.gff3',21);v22=E.parse_gff(refdir/'miRBase_v22_hsa.gff3',22)
    names=defaultdict(set)
    for v in (v21,v22):
        for acc,ns in v['mature'].items():
            for n in ns:names[n].add(acc)
    @functools.lru_cache(maxsize=50000)
    def gene(symbol,entrez):
        symbol=symbol.strip();entrez=entrez.strip()
        if not re.fullmatch(r'[1-9]\d*(?:\.0+)?',entrez):return None
        ids=gi['entrez'].get(entrez.split('.')[0],set())
        if len(ids)!=1:return None
        g=next(iter(ids))
        if genes[g]['locus_group']!='protein-coding gene':return None
        # Exact approved symbol takes precedence; otherwise unambiguous previous/alias.
        options=gi['symbol'].get(symbol,set())
        if not options:options=gi['previous'].get(symbol,set())|gi['alias'].get(symbol,set())
        return g if options=={g} else None
    @functools.lru_cache(maxsize=10000)
    def mir(name):
        x=name.strip()
        ac={x} if re.fullmatch(r'MIMAT\d+',x) else names.get(x,set())
        if len(ac)!=1:return (None,None)
        m=next(iter(ac))
        if len(v22['mature'].get(m,set()))!=1:return (None,None)
        p=v21['parents'].get(m,set())
        stable=(len(p)==1 and p==v22['parents'].get(m,set()) and m not in v21['unresolved_parent_accessions'] and m not in v22['unresolved_parent_accessions'])
        return m,next(iter(p)) if stable else None
    return gene,mir
def audit_source(path,record,candidates,refdir,loc):
    # Source was inventoried but not hashed in Step04A; a newly recorded
    # digest identifies this snapshot, not an official release.
    counts=Counter();supports=Counter();experiments=Counter();matched=defaultdict(set);details=set()
    info=dict(filename=record['filename'],candidate_id=TARGET_ID,inventory_bytes=int(record['bytes']),release='UNVERIFIED_ARCHIVED_SNAPSHOT',source_sha256=None,header=[],status='SOURCE_NOT_AVAILABLE',rows=0)
    if not path.is_file():return info,counts,supports,experiments,matched,details
    info['actual_bytes']=path.stat().st_size
    if info['actual_bytes']!=info['inventory_bytes']:
        info['status']='SOURCE_SIZE_CHANGED_REVIEW_REQUIRED';return info,counts,supports,experiments,matched,details
    info['source_sha256']=A.sha(path)
    lookup={(r['disease'],r['miRNA_id'],r['gene_id']):r for r in candidates}
    gene,mir=mapper(refdir)
    try:
        with path.open(encoding='utf-8-sig',newline='') as f:
            rd=csv.reader(f);header=next(rd,[]);info['header']=header;col=schema(header)
            if col is None:info['status']='SOURCE_SCHEMA_REVIEW_REQUIRED';return info,counts,supports,experiments,matched,details
            for row in rd:
                counts['rows']+=1
                if counts['rows']%500000==0:print('miRTarBase scanned',counts['rows'],'rows',flush=True)
                if len(row)!=len(header):
                    counts['malformed_rows']+=1;continue
                q={k:row[ix].strip() for k,ix in col.items()}
                if not (human(q['mir_species']) and human(q['gene_species'])):
                    counts['nonhuman_or_species_unresolved']+=1;continue
                counts['human_human_rows']+=1;supports[q['support']]+=1;experiments[q['experiment']]+=1
                m,parent=mir(q['mir'])
                if m is None:counts['human_mature_unresolved']+=1;continue
                g=gene(q['gene'],q['entrez'])
                if g is None:counts['human_gene_unresolved_after_mature']+=1;continue
                counts['human_mature_gene_mapped']+=1
                refs=pmids(q['pmid']);strict=reporter_functional(q['experiment'],q['support'],refs)
                for disease,mid in [('COPD',m),('LUAD',parent)]:
                    k=(disease,mid,g)
                    if k not in lookup:continue
                    rec=(q['mti'],m,q['mir'],q['gene'],q['entrez'],q['experiment'],q['support'],';'.join(sorted(refs)),strict)
                    matched[k].add(rec);details.add(k+rec)
    except (UnicodeDecodeError,csv.Error) as exc:
        info['status']='SOURCE_PARSE_REVIEW_REQUIRED';info['error_type']=type(exc).__name__
        return info,counts,supports,experiments,defaultdict(set),set()
    D(A.sha(path)==info['source_sha256'],'Archived target source changed during scan')
    info['status']='ARCHIVED_SOURCE_AUDITED_RELEASE_UNVERIFIED';info['rows']=counts['rows']
    return info,counts,supports,experiments,matched,details
def audit_rows(candidates,matched,source_ok):
    rows=[]
    for r in candidates:
        key=(r['disease'],r['miRNA_id'],r['gene_id']);records=matched.get(key,set())
        refs={p for rec in records for p in rec[7].split(';') if p}
        strict=[rec for rec in records if rec[8]]
        strict_refs={p for rec in strict for p in rec[7].split(';') if p}
        rows.append({**r,'source_audited':source_ok,'archived_evidence_rows':len(records),'archived_distinct_MTI_ids':len({v[0] for v in records if v[0]}),
            'archived_distinct_PMIDs':len(refs),'archived_reporter_functional_PMIDs':len(strict_refs),
            'archived_reporter_functional_support':bool(strict),'evidence_mature_accessions':';'.join(sorted({v[1] for v in records})),
            'evidence_semantics':'mature_accession_match' if r['disease']=='COPD' else 'mature_target_at_stable_precursor_locus_not_measured_mature_activity'})
    return rows
def audit_summary(rows,source_ok):
    out=[]
    for disease in ('COPD','LUAD'):
        for sign in ('negative','positive'):
            for cut in (12,16):
                q=[r for r in rows if r['disease']==disease and r['sign']==sign and r['stability_count']>=cut]
                out.append(dict(disease=disease,sign=sign,stability_count_min=cut,candidate_edges=len(q),mirna_nodes=len({r['miRNA_id'] for r in q}),
                    genes_in_positive_backbone=sum(r['gene_in_positive_backbone'] for r in q),archived_source_audited=source_ok,
                    any_archived_evidence=sum(r['archived_evidence_rows']>0 for r in q) if source_ok else None,
                    reporter_functional_PMID_support=sum(r['archived_reporter_functional_support'] for r in q) if source_ok else None,
                    reporter_support_and_backbone_gene=sum(r['archived_reporter_functional_support'] and r['gene_in_positive_backbone'] for r in q) if source_ok else None))
    return out
def run(args):
    a=Path(args.step05a).resolve();b=Path(args.step05b).resolve();c=Path(args.step05c).resolve();f=Path(args.step04f).resolve()
    loc_a,rep_a,n_a=B.verify_a(a);loc_b,rep_b,n_b=C.verify_b(b);loc_c,rep_c,n_c=verify_c(c);loc_f,rep_f,_,link_report,n_f=A.verify_review(f)
    print('Step05D verified',n_a,n_b,n_c,n_f,'prior local artifacts (Step05A/B/C, Step04F)',flush=True)
    out=ROOT/'Results'/'Step05D'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False)
    loc=out/'LOCAL_ONLY';loc.mkdir();all_edges=[];metrics=[];cores={};cm=[]
    for disease,cohorts in C.COHORTS.items():
        gene,_,_=A.load_scope(loc_f,disease+'_mRNA',rep_f[disease+'_mRNA']);mir,_,_=A.load_scope(loc_f,disease+'_miRNA',rep_f[disease+'_miRNA'])
        fam=C.assemble_family(disease,gene,loc_a,rep_a,loc_b,rep_b)
        ev=next(r for r in rep_c if r['disease']==disease)
        res,overall=reconcile_c(loc_c/ev['evidence_file'],fam,cohorts)
        rows,m,nodes=backbone(disease,fam,res,overall,rep_c);all_edges.extend(rows);metrics.extend(m);cores[disease]=nodes
        cm.extend(crossmodal(disease,gene,mir,loc_a,rep_a,loc_b,rep_b,nodes['positive',12]))
        print(disease,'positive backbone edges',m[0]['edges'],'nodes',m[0]['nodes'],'negative sensitivity edges',m[2]['edges'],flush=True)
    A.csvout(loc/'externally_supported_mRNA_edges.csv',all_edges);A.csvout(out/'backbone_topology.csv',metrics)
    memberships=[];shared=[]
    for cut in (12,16):
        for disease,n in cores.items():
            memberships.extend(dict(layer=disease+'_mRNA',hgnc_id=g,stability_count_min=cut) for g in sorted(n['positive',cut]))
        x=cores['COPD']['positive',cut]&cores['LUAD']['positive',cut]
        shared.extend(dict(hgnc_id=g,layer_a='COPD_mRNA',layer_b='LUAD_mRNA',stability_count_min=cut) for g in sorted(x))
        print('Positive backbone stability',cut,'/20 shared incident HGNC',len(x),flush=True)
    A.csvout(loc/'positive_backbone_membership.csv',memberships,['layer','hgnc_id','stability_count_min'])
    A.csvout(loc/'positive_backbone_identity_candidates.csv',shared,['hgnc_id','layer_a','layer_b','stability_count_min'])
    A.jwrite(out/'backbone_correspondence.json',{str(cut):sum(r['stability_count_min']==cut for r in shared) for cut in (12,16)})
    refdir,path,record,refs=refs_and_source(loc_f)
    print('Auditing archived miRTarBase snapshot; release not verified',flush=True)
    info,counts,supports,experiments,matched,details=audit_source(path,record,cm,refdir,loc)
    ok=info['status']=='ARCHIVED_SOURCE_AUDITED_RELEASE_UNVERIFIED'
    ec=audit_rows(cm,matched,ok);A.csvout(loc/'crossmodal_candidate_evidence.csv',ec)
    fields=['disease','miRNA_id','gene_id','MTI_id','mature_accession','source_mature_name','source_gene_symbol','source_entrez','experiment','support','PMIDs','reporter_functional_PMID']
    A.csvout(loc/'archived_target_matched_records.csv',[dict(zip(fields,t)) for t in sorted(details)],fields)
    A.csvout(out/'crossmodal_evidence_summary.csv',audit_summary(ec,ok))
    link_rows=A.read_csv(loc_f/'expression_eligible_mature_precursor_links.csv')
    links={(r['copd_mature_accession'],r['luad_precursor_accession']) for r in link_rows}
    D(len(links)==len(link_rows)==link_report['expression_eligible_links'] and all(r['correspondence']=='stable_unique_parent_locus_not_expression_identity' for r in link_rows),'Eligible locus links changed')
    link_summary=[];link_detail=[]
    for cut in (12,16):
        for tier in ('stable_negative','provisional_reporter','provisional_reporter_backbone_gene'):
            if not ok and tier!='stable_negative':
                link_summary.append(dict(stability_count_min=cut,tier=tier,eligible_locus_pairs=len(links),observed_pairs=None));continue
            groups={d:set() for d in C.COHORTS}
            for r in ec:
                if r['stability_count']<cut or r['sign']!='negative':continue
                if tier!='stable_negative' and not r['archived_reporter_functional_support']:continue
                if tier=='provisional_reporter_backbone_gene' and not r['gene_in_positive_backbone']:continue
                groups[r['disease']].add(r['miRNA_id'])
            active=sorted((m,p) for m,p in links if m in groups['COPD'] and p in groups['LUAD'])
            link_summary.append(dict(stability_count_min=cut,tier=tier,eligible_locus_pairs=len(links),observed_pairs=len(active)))
            link_detail.extend(dict(stability_count_min=cut,tier=tier,copd_mature_accession=m,luad_precursor_accession=p,relation='locus_correspondence_not_expression_identity') for m,p in active)
    A.csvout(out/'crossmodal_locus_coverage.csv',link_summary)
    A.csvout(loc/'crossmodal_locus_candidates.csv',link_detail,['stability_count_min','tier','copd_mature_accession','luad_precursor_accession','relation'])
    A.jwrite(out/'target_source_audit.json',{'source':info,'counts':dict(counts),'human_support_type_counts':dict(supports),'human_top_experiment_counts':dict(experiments.most_common(30)),
        'reference_hashes':{r['filename']:r['sha256'] for r in refs},'official_release_verified':False})
    A.jwrite(out/'config.json',dict(script_sha256=A.sha(__file__),step05c_review_sha256=PIN_C,step05b_review_sha256=C.PIN_B,step05a_review_sha256=B.PIN,step04f_review_sha256=A.PIN,
        step04a_review_sha256=PIN_04A,step04e_review_sha256=PIN_04E,step04a_locator='Step04E LOCAL_ONLY/source_provenance.json (Step04F overwritten path ignored)',python=sys.version,numpy=np.__version__,primary_mRNA='BY-supported positive edges; discovery rho retained, no weight normalization/coupling yet',
        crossmodal='primary-rule >=12/20 or nested >=16/20, signs kept separate; archived evidence annotation only'))
    A.jwrite(out/'summary.json',dict(status='EVIDENCE_STRATIFIED_BACKBONE_AND_TARGET_AUDIT_COMPLETE_REVIEW_REQUIRED',archived_source_status=info['status'],official_release_verified=False,
        regulatory_evidence_is_provisional=True,mirna_external_validation=False,community_detection=False,interlayer_coupling_applied=False,phase1_modified=False,
        limitations=['Only externally supported positive mRNA edges are proposed as the backbone. Negative mRNA edges retained for sensitivity.',
        'miRTarBase source is inventoried local snapshot with newly computed digest; release not established by that digest. No primary regulatory claims or cross-modal edge filtering.',
        'Reporter assay functional PMID matches are contextual evidence, not proof of disease-specific regulation. LUAD precursor locus matches are not measured mature miRNA expression.']))
    A.jwrite(loc/'source_provenance.json',{'step05a_run':str(a),'step05b_run':str(b),'step05c_run':str(c),'step04f_run':str(f),'archived_target_source':str(path),'archived_target_sha256':info['source_sha256']})
    A.jwrite(loc/'local_artifact_sha256.json',{p.name:A.sha(p) for p in sorted(loc.iterdir()) if p.is_file()})
    pub=sorted(p for p in out.iterdir() if p.is_file());A.jwrite(out/'output_sha256.json',{p.name:A.sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step05D_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    for r in audit_summary(ec,ok):
        if r['stability_count_min']==12 and r['sign']=='negative':print(r['disease'],'negative crossmodal stable',r['candidate_edges'],'reporter-context',r['reporter_functional_PMID_support'],'also backbone gene',r['reporter_support_and_backbone_gene'],flush=True)
    print('Target source:',info['status'])
    print('Status: EVIDENCE_STRATIFIED_BACKBONE_AND_TARGET_AUDIT_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step05D_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    p=argparse.ArgumentParser()
    for s in ('step05a','step05b','step05c','step04f'):p.add_argument('--'+s,required=True)
    run(p.parse_args())
if __name__=='__main__':main()
