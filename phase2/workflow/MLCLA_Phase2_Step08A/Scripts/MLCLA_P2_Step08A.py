"""Read-only final evidence freeze; no new model fitting or statistical tests."""
import argparse,csv,hashlib,io,json,os,zipfile,math
from collections import Counter,defaultdict
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
MODULES={12:50,28:66,34:39,64:39}
COHORTS=('GSE103174','GSE31210')
def require(x,msg):
    if not x:raise ValueError(msg)
def digest(b):return hashlib.sha256(b).hexdigest()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def jread(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def jwrite(p,x):Path(p).write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+'\n',encoding='utf-8')
def csvbytes(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def csvread(p):return csvbytes(Path(p).read_bytes())
def csvwrite(p,rows,fields=None):
    if fields is None:fields=list(rows[0])
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def candidates(phase,pins):
    expected={f'{k}_review_bundle.zip':k for k in pins if k!='Step05E'}
    by=defaultdict(list);e=[]
    ignore={'local_only','references','data','scripts','tests','protocols','__pycache__','checkpoints','checkpoint','logs','.git'}
    for d,dirs,files in os.walk(phase):
        dirs[:]=[v for v in dirs if v.casefold() not in ignore and not v.startswith('MLCLA_Phase2_Step08A')]
        root=Path(d)
        # Only actual run directories under Results, never included reference copies.
        if not (root.parent.parent.name.casefold()=='results'):continue
        for n in files:
            if n in expected:by[expected[n]].append(root/n)
            if n=='output_sha256.json' and root.parent.name=='Step05E':e.append(root/n)
    return by,e

def verify_archive(path,pin):
    require(sha(path)==pin['sha256'],'Archive digest mismatch')
    with zipfile.ZipFile(path) as z:
        mm=json.loads(z.read('output_sha256.json').decode('utf-8-sig'))
        require(len(mm)==pin['reports'],'Report count differs')
        names=set(z.namelist());missing=sorted(set(mm)-names)
        require(missing==pin['omitted_archive_members'],'Unexpected missing report')
        data={n:z.read(n) for n in mm if n in names}
        require(all(digest(v)==mm[n] for n,v in data.items()),'Internal report digest mismatch')
    # Step01 intentionally kept the partition comparison outside the archive.
    recovered=[];unavailable=[]
    for n in missing:
        f=path.parent/n
        if f.is_file():
            require(sha(f)==mm[n],'Omitted local report digest mismatch: '+n)
            recovered.append(n)
        else:unavailable.append(n)
    return data,len(data),recovered,unavailable

def verify_all(phase,pins):
    cand,e=candidates(phase,pins);data={};runs={};audit=[]
    for k,p in sorted(pins.items()):
        if k=='Step05E':
            hits=[x for x in e if sha(x)==p['manifest_sha256']]
            require(hits,'Step05E reviewed manifest not found in Results; retain original run folder')
            f=sorted(hits,key=str)[0];mm=jread(f);require(len(mm)==p['reports'],'Step05E report count differs')
            d={n:(f.parent/n).read_bytes() for n in mm};require(all(digest(v)==mm[n] for n,v in d.items()),'Step05E report digest mismatch')
            data[k]=d;runs[k]=f.parent;included=len(d);recover=[];missing=[]
            method='individual_reports_and_manifest'
        else:
            hits=[x for x in cand[k] if sha(x)==p['sha256']]
            require(hits,k+' exact reviewed archive not found under Results; restore original archive')
            # Prefer a complete run directory if multiple exact archive copies exist.
            f=sorted(hits,key=lambda x:(not (x.parent/'LOCAL_ONLY').is_dir(),str(x)))[0]
            d,included,recover,missing=verify_archive(f,p);data[k]=d;runs[k]=f.parent;method='pinned_archive'
        audit.append(dict(stage=k,source=method,reports_listed=p['reports'],archive_reports_verified=included,local_omitted_reports_verified=len(recover),omitted_not_available=';'.join(missing),sha256=p.get('sha256',p.get('manifest_sha256',''))))
        print(k,'reports verified',included+len(recover),'/',p['reports'],('intentional archive omission unavailable: '+','.join(missing)) if missing else '',flush=True)
    return data,runs,audit

def readj(data,k,n):return json.loads(data[k][n].decode('utf-8-sig'))
def readc(data,k,n):return csvbytes(data[k][n])

def pin_local(data,runs):
    # Local-only data are verified, not copied wholesale.
    manifests={'Step06A':'graph_artifact_sha256.json','Step06B':'local_graph_and_partition_sha256.json','Step06C':'local_partition_sha256.json','Step06D':'local_artifact_sha256.json','Step06E':'local_artifact_sha256.json','Step07A':'local_artifact_sha256.json','Step07B':'local_artifact_sha256.json','Step07C':'local_artifact_sha256.json','Step07D':'local_artifact_sha256.json'}
    audits=[]
    for k,n in manifests.items():
        mm=readj(data,k,n)
        for f,h in mm.items():
            p=runs[k]/'LOCAL_ONLY'/f
            require(sha(p)==h,k+' local artifact digest differs: '+f)
            audits.append(dict(stage=k,artifact=f,sha256=h))
        print(k,'pinned local files verified',len(mm),flush=True)
    return audits

def unique_index(rows,fields):
    d={tuple(r[f] for f in fields):r for r in rows}
    require(len(d)==len(rows),'Duplicate key: '+str(fields));return d

def export_core(data,runs,out):
    ea=runs['Step06E']/'LOCAL_ONLY';aa=runs['Step07A']/'LOCAL_ONLY';ca=runs['Step07C']/'LOCAL_ONLY';da=runs['Step07D']/'LOCAL_ONLY'
    core=csvread(ea/'frozen_core_genes.csv');annotation=csvread(aa/'frozen_core_gene_annotation.csv')
    ckey={(r['community'],r['hgnc_id']) for r in core}
    require(len(core)==len(ckey)==len({r['hgnc_id'] for r in core})==194 and Counter(int(r['community']) for r in core)==Counter(MODULES),'Frozen core differs')
    require(len(annotation)==194 and {(r['community'],r['hgnc_id']) for r in annotation}==ckey and all(r['mapping_status']=='mapped' for r in annotation),'Core annotation mismatch')
    bg=csvread(aa/'shared_background_mapping.csv');require(len(bg)==1596 and len({r['hgnc_id'] for r in bg})==1596,'Background mismatch')
    by={r['hgnc_id']:r for r in bg};require(all(r[f]==by[r['hgnc_id']][f] for r in annotation for f in ('approved_symbol','entrez_id','stratum')),'Core annotation differs from background')
    cov=unique_index(csvread(ca/'disease_gene_coverage.csv'),('cohort','hgnc_id'))
    adj=unique_index(csvread(da/'adjusted_gene_coverage.csv'),('cohort','hgnc_id'))
    require(len(cov)==len(adj)==3192,'Coverage universe count mismatch')
    exported=[]
    for r in annotation:
        h=r['hgnc_id'];t=dict(r)
        for a in COHORTS:
            t[a+'_disease_eligible']=cov[(a,h)]['eligible_disease']
            t[a+'_adjusted_eligible']=adj[(a,h)]['adjusted_eligible']
        exported.append(t)
    csvwrite(out/'frozen_core_gene_inventory.csv',exported)
    pc=readc(data,'Step07C','module_coherence.csv');ad=readc(data,'Step07D','adjusted_module_coherence.csv')
    for records,suffix in [(pc,'_disease_eligible'),(ad,'_adjusted_eligible')]:
        for r in records:
            count=sum(t['community']==r['community'] and t[r['cohort']+suffix]=='True' for t in exported)
            require(count==int(r['covered']),'Core coverage export differs')
    nodes=csvread(ea/'frozen_module_nodes.csv');edges=csvread(ea/'frozen_module_intralayer_edges.csv')
    inv={r['community']:r for r in readc(data,'Step06E','frozen_module_inventory.csv')}
    nkeys=unique_index(nodes,('community','layer','hgnc_id'))
    require(all((r['strict_core']=='True')==((r['community'],r['hgnc_id']) in ckey) for r in nodes),'Core node flags differ')
    gfile=runs['Step06A']/'LOCAL_ONLY'/'positive_60_intralayer_edges.csv'
    g=csvread(gfile);gmap={(r['layer'],*sorted((r['gene_a'],r['gene_b']))):r for r in g}
    require(len(gmap)==len(g)==11967,'Primary edges differ')
    exported_edges=[]
    for r in edges:
        k,d,a,b=[r[f] for f in ('community','layer','gene_a','gene_b')]
        require((k,d,a) in nkeys and (k,d,b) in nkeys,'Module edge endpoint missing')
        require((r['both_strict_core']=='True')==((k,a) in ckey and (k,b) in ckey),'Core edge flag differs')
        gr=gmap[(d,*sorted((a,b)))]
        require(math.isclose(float(gr['signed_discovery_rho']),float(r['discovery_rho']),rel_tol=0,abs_tol=1e-10),'Module edge rho differs from backbone')
        t=dict(r); t.update({f:gr[f] for f in ('stability_count','min_external_directional_rho','joint_p','q_by')});exported_edges.append(t)
    for k,v in inv.items():
        pair={}
        for d in ('COPD','LUAD'):
            a=[r for r in nodes if r['community']==k and r['layer']==d]
            b=[r for r in edges if r['community']==k and r['layer']==d]
            strict=[r for r in b if r['both_strict_core']=='True']
            require(len(a)==int(v[d.lower()+'_nodes']) and len(b)==int(v[d.lower()+'_internal_edges']) and len(strict)==int(v[d.lower()+'_core_edges']),'Frozen topology count differs')
            require(sum(r['strict_core']=='True' for r in a)==MODULES[int(k)],'Strict core layer count differs')
            pair[d]={tuple(sorted((r['gene_a'],r['gene_b']))) for r in strict}
        require(len(pair['COPD']&pair['LUAD'])==int(v['exact_shared_core_edges']) and len(pair['COPD']|pair['LUAD'])==int(v['core_edge_union']),'Core edge overlap differs')
    csvwrite(out/'frozen_module_nodes.csv',nodes)
    csvwrite(out/'frozen_module_edges_with_replication.csv',exported_edges)
    hits=csvread(aa/'pathway_overlap_genes.csv')
    sig=readc(data,'Step07A','BY_significant_pathways.csv');counts={(r['community'],r['collection'],r['term']):int(r['overlap']) for r in sig}
    hits=[r for r in hits if (r['community'],r['collection'],r['term']) in counts]
    require(Counter((r['community'],r['collection'],r['term']) for r in hits)==Counter(counts),'Pathway overlaps differ')
    require(all((r['community'],r['hgnc_id']) in ckey and r['symbol']==by[r['hgnc_id']]['approved_symbol'] for r in hits),'Pathway gene mismatch')
    csvwrite(out/'BY_significant_pathway_genes.csv',hits)
    print('Exported',len(exported),'strict core genes;',len(nodes),'module node-layer objects;',len(exported_edges),'module intralayer edges;',len(hits),'significant pathway-gene occurrences',flush=True)
    return len(exported),len(nodes),len(exported_edges),len(hits)

def write_summary(data,out):
    primary=unique_index(readc(data,'Step06D','observed_module_tests.csv'),('community',))
    sens=unique_index(readc(data,'Step06E','sensitivity_module_tests.csv'),('community',))
    inv=unique_index(readc(data,'Step06E','frozen_module_inventory.csv'),('community',))
    rec=unique_index(readc(data,'Step06D','primary_module_recurrence.csv'),('community','other_seed'))
    funcs=readj(data,'Step07A','summary.json')['module_summary']
    raw=unique_index(readc(data,'Step07C','module_coherence.csv'),('cohort','community'))
    adj=unique_index(readc(data,'Step07D','adjusted_module_coherence.csv'),('cohort','community'))
    comp=unique_index(readc(data,'Step07D','common_coverage_comparison.csv'),('cohort','community'))
    js=unique_index(readc(data,'Step07C','cross_cohort_conjunction.csv'),('community',))
    ja=unique_index(readc(data,'Step07D','adjusted_conjunction.csv'),('community',))
    jn=unique_index(readc(data,'Step07D','non_disease_descriptive_conjunction.csv'),('community',))
    result=[]
    for k,n in MODULES.items():
        key=(str(k),);p=primary[key];s=sens[key];i=inv[key];f=funcs[str(k)]
        require(int(p['overlap'])==n==int(i['core_genes']) and s['passes_both']=='True','Final module counts differ')
        t=dict(community=k,core_size=n,shared_identity_jaccard=p['jaccard'],graph_ranking_score=p['ranking_score'],primary_max_null_p=p['max_null_adjusted_p'],component_degree_max_null_p=s['sensitivity_adjusted_p'],seed11_core_jaccard=rec[(str(k),'11')]['strict_identity_jaccard'],seed0_core_jaccard=rec[(str(k),'0')]['strict_identity_jaccard'],exact_shared_core_edges=i['exact_shared_core_edges'],core_edge_union=i['core_edge_union'],BY_pathways=f['BY_significant'],best_term=f['best_term'] if f['BY_significant'] else '',best_BY_q=f['best_stratified_q_BY'],heldout_primary_Holm_p=js[key]['holm_p'],heldout_adjusted_Holm_p=ja[key]['holm_p'],non_disease_descriptive_Holm_p=jn[key]['holm_p'])
        for a,d in zip(COHORTS,('COPD','LUAD')):
            q=(a,str(k));t.update({d+'_covered':raw[q]['covered'],d+'_primary_rho':raw[q]['observed'],d+'_adjusted_rho':adj[q]['observed'],d+'_non_disease_rho':comp[q]['non_disease_rho'],d+'_equal_n_disease_median':comp[q]['equal_n_disease_median'],d+'_equal_n_disease_q025':comp[q]['equal_n_disease_q025'],d+'_equal_n_disease_q975':comp[q]['equal_n_disease_q975']})
        result.append(t)
    csvwrite(out/'module_evidence_summary.csv',result)
    # Exact selected aggregate output bytes, without sample membership or personal paths.
    selected={
        'Step04F':['expression_preprocessing_summary.csv'],
        'Step05B':['stability_null_summary.csv'],
        'Step05C':['external_replication_summary.csv'],
        'Step05E':['crossmodal_evidence_comparison.csv','crossmodal_locus_coverage.csv'],
        'Step06A':['graph_summary.csv'],
        'Step06B':['paired_fit_summary.csv','stability_summary.csv'],
        'Step06C':['joint_fit_summary.csv','policy_ablation.csv','seed_stability.csv'],
        'Step06D':['observed_metrics.json','observed_module_tests.csv','primary_module_recurrence.csv','null_draw_metrics.csv','summary.json'],
        'Step06E':['frozen_module_inventory.csv','sensitivity_module_tests.csv','null_draw_metrics.csv','summary.json'],
        'Step07A':['all_pathway_tests.csv','BY_significant_pathways.csv','summary.json'],
        'Step07C':['cohort_qc.csv','module_coherence.csv','cross_cohort_conjunction.csv','null_draws.csv'],
        'Step07D':['adjusted_module_coherence.csv','adjusted_conjunction.csv','non_disease_module_coherence.csv','non_disease_descriptive_conjunction.csv','common_coverage_comparison.csv','covariate_design_audit.json','null_draws.csv','equal_n_disease_draws.csv']}
    d=out/'Aggregate_Results';d.mkdir()
    for k,names in selected.items():
        for n in names:(d/(k+'_'+n)).write_bytes(data[k][n])

def run(args):
    phase=Path(args.phase2).resolve();require(phase.is_dir(),'Phase 2 path not found')
    pins=jread(ROOT/'Data'/'review_pins.json');require(len(pins)==25,'Stage pin set differs')
    data,runs,audit=verify_all(phase,pins)
    local_audit=pin_local(data,runs)
    out=ROOT/'Results'/'Step08A'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');out.mkdir(parents=True,exist_ok=False)
    csvwrite(out/'review_archive_audit.csv',audit);csvwrite(out/'local_artifact_audit.csv',local_audit)
    n,m,e,h=export_core(data,runs,out);write_summary(data,out)
    (out/'Analysis_Interpretation.md').write_bytes((ROOT/'Protocols'/'Analysis_Interpretation.md').read_bytes())
    status='FINAL_EVIDENCE_FREEZE_COMPLETE_AUTHOR_REVIEW_REQUIRED'
    jwrite(out/'summary.json',dict(status=status,stages=len(audit),listed_reports=sum(r['reports_listed'] for r in audit),verified_reports=sum(r['archive_reports_verified']+r['local_omitted_reports_verified'] for r in audit),unavailable_intentional_omissions=[r['stage']+':'+r['omitted_not_available'] for r in audit if r['omitted_not_available']],local_files_verified=len(local_audit),core_genes=n,module_node_layer_objects=m,module_edges=e,significant_pathway_gene_occurrences=h,primary_heldout_supported=list(MODULES),adjusted_heldout_supported=list(MODULES),non_disease_coherence_supported=list(MODULES),disease_specificity_established=False,adaptive_superiority_established=False,new_statistical_tests=False,public_release_performed=False,script_sha256=sha(__file__),review_pin_sha256=sha(ROOT/'Data'/'review_pins.json')))
    files=sorted(p for p in out.rglob('*') if p.is_file())
    jwrite(out/'output_sha256.json',{p.relative_to(out).as_posix():sha(p) for p in files})
    with zipfile.ZipFile(out/'Step08A_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in files+[out/'output_sha256.json']:z.write(p,p.relative_to(out).as_posix())
    print('Status:',status);print('Review:',out/'Step08A_review_bundle.zip')
    print('No raw expression, sample membership, or source metadata exported. Do not publish until author review.')
def main():
    p=argparse.ArgumentParser();p.add_argument('--phase2',required=True);run(p.parse_args())
if __name__=='__main__':main()
