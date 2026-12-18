"""Frozen core module functional annotation with degree/component-stratified exact enrichment."""
import MLCLA_P2_Step06E as E
import argparse, csv, json, re, sys, zipfile, urllib.request, os, math
from collections import Counter, defaultdict
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.stats import hypergeom
B=E.B; C=E.C; require=B.require; ROOT=Path(__file__).resolve().parents[1]
PIN_E='c9f3d8e63229d47d80863f59edb7d489cdf46c05aac793d15a84613ed51aca07'
PIN_E_SCRIPT='e92af2a424fc3484d11fdb6d261ee6a0fcef7377539ede7eec1fb12fa90a6ff7'
PIN_HGNC='40c6b8be5076a51627fad2ce94a7d3b454d02eeae29a235548b1d73834bca4ea'
PIN_04E='365a0030ef706772c37b26b0001fe4d766c39f280e086626bd92903f49fdaf9f'
CORE={12:50,28:66,34:39,64:39}
RELEASE='2025.1.Hs'
BASE='https://data.broadinstitute.org/gsea-msigdb/msigdb/release/'+RELEASE+'/'
FILES={'Hallmark':'h.all.v2025.1.Hs.entrez.gmt','Reactome':'c2.cp.reactome.v2025.1.Hs.entrez.gmt'}
MIN_SIZE=10; MAX_SIZE=300; ALPHA=.05

def verify_e(run,gh):
    path=ROOT/'Data'/'Step06E_review_bundle.zip'
    require(B.sha(path)==PIN_E==B.sha(run/'Step06E_review_bundle.zip'),'Step06E reviewed archive mismatch')
    with zipfile.ZipFile(path) as z:
        mm=json.loads(z.read('output_sha256.json'))
        require(len(mm)==7 and B.sha(run/'output_sha256.json')==B.digest(z.read('output_sha256.json')),'Step06E report manifest differs')
        for n,h in mm.items():require(B.digest(z.read(n))==h==B.sha(run/n),'Step06E report differs: '+n)
        cfg=json.loads(z.read('frozen_config.json'));summ=json.loads(z.read('summary.json'))
        manifest=json.loads(z.read('local_artifact_sha256.json')); tests=B.csvraw(z.read('sensitivity_module_tests.csv'))
    require(B.sha(E.__file__)==PIN_E_SCRIPT==cfg['script_sha256'] and cfg['primary']==E.D.PRIMARY and cfg['graph_hashes']==gh and cfg['step06d_review_sha256']==E.PIN_D and cfg['component_size_cutpoints']==[10,50,200],'Step06E frozen config differs')
    require(summ['status']=='COMPONENT_SIZE_NULL_SENSITIVITY_AND_MODULE_INVENTORY_COMPLETE_REVIEW_REQUIRED' and summ['secondary_only'] and summ['no_new_module_promotion'] and summ['core_ids_passing_sensitivity']==sorted(CORE) and summ['primary_core_genes']==194,'Missing reviewed Step06E result')
    require({int(r['community']):int(r['overlap']) for r in tests if r['primary_core']=='True' and r['passes_both']=='True'}==CORE,'Frozen module sizes differ')
    loc=run/'LOCAL_ONLY'
    require(set(manifest)=={'frozen_core_genes.csv','frozen_module_intralayer_edges.csv','frozen_module_nodes.csv','layer_gene_universes.csv','sensitivity_draw_partitions_and_slots.npz','shared_gene_universe.csv'},'Unexpected Step06E files')
    for n,h in manifest.items():require(B.sha(loc/n)==h,'Step06E local artifact differs: '+n)
    print('Step06E verified 7 reports and 6 pinned local artifacts',flush=True)
    return loc,cfg

def hgnc_mapping(path):
    # Both original HGNC bytes and reviewed reference digest must match.
    archive=ROOT/'Data'/'Step04E_review_bundle.zip'
    require(B.sha(archive)==PIN_04E,'Step04E reference archive differs')
    with zipfile.ZipFile(archive) as z:
        manifest=json.loads(z.read('reference_manifest.json'));h=[r for r in manifest if r['filename']=='hgnc_complete_set.txt']
    require(len(h)==1 and h[0]['sha256']==PIN_HGNC==B.sha(path),'Original HGNC snapshot differs')
    return parse_hgnc(path,45633)

def parse_hgnc(path,n_expected=None):
    rows={};reverse=defaultdict(set)
    with path.open(encoding='utf-8-sig',newline='') as f:
        rd=csv.DictReader(f,delimiter='\t')
        require({'hgnc_id','symbol','status','entrez_id','locus_group'}.issubset(rd.fieldnames or []),'Invalid HGNC schema')
        for r in rd:
            if r['status']!='Approved':continue
            g=r['hgnc_id'];require(re.fullmatch(r'HGNC:[1-9]\d*',g) and g not in rows and r['symbol'],'Invalid approved HGNC record')
            vals={x.strip() for x in r['entrez_id'].split('|') if x.strip()}
            valid={x for x in vals if re.fullmatch(r'[1-9]\d*',x)}
            rows[g]=(r['symbol'],vals,r['locus_group'])
            for v in valid:reverse[v].add(g)
    require(n_expected is None or len(rows)==n_expected,'HGNC approved record count mismatch')
    mapping={};statuses={}
    for g,(symbol,vals,group) in rows.items():
        if not vals:status='missing_entrez'
        elif len(vals)!=1:status='multiple_entrez'
        elif not re.fullmatch(r'[1-9]\d*',next(iter(vals))):status='invalid_entrez'
        elif len(reverse[next(iter(vals))])!=1:status='ambiguous_entrez'
        else:
            status='mapped';mapping[g]=next(iter(vals))
        statuses[g]=status
    return rows,mapping,statuses

def get_gmt(ref,collection):
    filename=FILES[collection];p=ref/filename;record=ref/(filename+'.provenance.json');url=BASE+filename
    if record.exists():
        r=B.jread(record);require(p.is_file() and r['sha256']==B.sha(p) and r['url']==url,'Cached gene-set bytes/provenance differ: '+filename)
        return p,r
    if p.exists():
        acquisition='manual_file_exact_release_filename_not_server_verified';final_url=None
    else:
        acquisition='official_https_download';temp=p.with_suffix('.tmp')
        try:
            request=urllib.request.Request(url,headers={'User-Agent':'MLCLA-Net reproducibility analysis/2'})
            with urllib.request.urlopen(request,timeout=60) as response:
                final_url=response.geturl()
                require(final_url.startswith('https://data.broadinstitute.org/'),'Unexpected download redirection')
                data=response.read(12*1024*1024+1);require(0<len(data)<=12*1024*1024,'Invalid download size')
            temp.write_bytes(data);parse_gmt(temp,collection);os.replace(temp,p)
        except Exception as exc:
            if temp.exists():temp.unlink()
            raise RuntimeError(f'Download failed for {filename}. See START_HERE.txt to download the exact release file manually, then rerun: {exc}') from exc
    parse_gmt(p,collection)
    r=dict(filename=filename,url=url,final_url=final_url,acquisition=acquisition,sha256=B.sha(p),bytes=p.stat().st_size,acquired_utc=datetime.now(timezone.utc).isoformat())
    B.jwrite(record,r)
    return p,r

def parse_gmt(path,collection,check_count=True):
    prefix={'Hallmark':'HALLMARK_','Reactome':'REACTOME_'}[collection]
    terms={}
    with path.open(encoding='utf-8-sig') as f:
        for i,line in enumerate(f,1):
            if not line.strip():continue
            x=line.rstrip('\r\n').split('\t')
            require(len(x)>=3 and x[0].startswith(prefix) and x[0] not in terms and all(re.fullmatch(r'[1-9]\d*',v) for v in x[2:]),f'Invalid {collection} GMT at line {i}')
            terms[x[0]]=set(x[2:])
    if check_count:require((len(terms)==50 if collection=='Hallmark' else len(terms)>=1000),f'Unexpected {collection} gene-set count: {len(terms)}')
    return terms

@lru_cache(maxsize=16384)
def pmf(N,K,n):
    require(0<=K<=N and 0<=n<=N,'Invalid stratified hypergeometric parameters')
    if n==0 or K==0:return np.array([1.])
    hi=min(K,n)
    x=hypergeom.pmf(np.arange(hi+1),N,K,n)
    require(np.all(np.isfinite(x)) and abs(float(x.sum())-1)<1e-8,'Invalid hypergeometric mass')
    return x/float(x.sum())

def exact_tail(strata,hit):
    # Counts in disjoint strata; condition on each observed core size.
    require(hit>=0,'Negative overlap')
    dist=np.array([1.]);exp=0.
    for N,K,n in strata:
        exp+=n*K/N
        if n and K:dist=np.convolve(dist,pmf(N,K,n))
    require(abs(float(dist.sum())-1)<1e-8 and hit<len(dist),'Impossible observed overlap')
    return min(1.,max(0.,float(dist[hit:].sum()))),exp

def adjust(p,method):
    v=np.asarray(p,dtype=float);m=len(v)
    require(m>0 and np.all(np.isfinite(v)) and np.all((v>=0)&(v<=1)),'Invalid p family')
    ind=np.argsort(v,kind='stable')
    factor=1. if method=='BH' else sum(1/i for i in range(1,m+1))
    s=np.minimum(1.,np.minimum.accumulate((v[ind]*m*factor/np.arange(1,m+1))[::-1])[::-1])
    out=np.empty(m);out[ind]=s
    return out

def analyze(core,universe,strata_by_gene,collections):
    N=len(universe);counts=Counter(strata_by_gene[g] for g in universe)
    mcounts={k:Counter(strata_by_gene[g] for g in gs) for k,gs in core.items()}
    keys=sorted(counts);results=[];overlaps=[];inventory=[]
    for col,terms in collections.items():
        for term,annotated in sorted(terms.items()):
            pathway=annotated & universe;K=len(pathway)
            eligible=MIN_SIZE<=K<=MAX_SIZE
            inventory.append(dict(collection=col,term=term,original_size=len(annotated),background_size=K,eligible=eligible))
            if not eligible:continue
            ks=Counter(strata_by_gene[g] for g in pathway)
            for k,gs in sorted(core.items()):
                n=len(gs);hit=gs&pathway;h=len(hit)
                strat=[(counts[s],ks[s],mcounts[k][s]) for s in keys]
                p,expected=exact_tail(strat,h)
                # Hypergeometric under uniform sampling, descriptive comparison only.
                u=float(hypergeom.sf(h-1,N,K,n))
                results.append(dict(community=k,collection=col,term=term,mapped_core_size=n,mapped_background_size=N,pathway_background_size=K,overlap=h,stratified_expected_overlap=expected,stratified_fold_enrichment=h/expected if expected else None,stratified_p=p,unstratified_p=u))
                for g in sorted(hit):overlaps.append(dict(community=k,collection=col,term=term,entrez_id=g))
    require(bool(results),'No eligible pathways in tested universe')
    q=adjust([r['stratified_p'] for r in results],'BY');bh=adjust([r['stratified_p'] for r in results],'BH')
    for r,a,b in zip(results,q,bh):
        r.update(stratified_q_BY=float(a),stratified_q_BH=float(b),passes_BY=bool(a<=ALPHA))
    results.sort(key=lambda r:(r['stratified_q_BY'],r['stratified_p'],r['community'],r['collection'],r['term']))
    return results,overlaps,inventory

def run(args):
    gl,review,gh=B.verify(Path(args.step06a).resolve());loc,cfg=verify_e(Path(args.step06e).resolve(),gh)
    nr,ids,genes,edges,shared=B.load_graph(gl,'positive_60',review['positive_60'])
    require(len(shared)==1596,'Unexpected shared background')
    g=C.graph_input(nr,ids,genes,edges,shared,.10);lab,sizes=E.components(g)
    groups,cut_c,cut_l=E.refined_strata(g,[int(r['degree']) for r in nr],sizes)
    require(cfg['degree_cutpoints_COPD']==cut_c and cfg['degree_cutpoints_LUAD']==cut_l and cfg['stratum_sizes']=={str(k):len(v) for k,v in sorted(groups.items())},'Recomputed strata differ')
    with np.load(loc/'sensitivity_draw_partitions_and_slots.npz',allow_pickle=False) as a:
        require(a['partition'].shape==(500,g.n) and a['partner_nodes'].shape==(500,len(shared)) and np.array_equal(a['draw'],np.arange(500)),'Step06E partition array shape differs')
        require(np.array_equal(a['observed_slot_anchor'],[u for u,v in g.links]) and np.array_equal(a['partner_nodes'][0],[v for u,v in g.links]),'Observed slot map differs')
        z=list(map(int,a['partition'][0]))
    core={k:set() for k in CORE}
    for (u,v),h in zip(g.links,shared):
        if z[u]==z[v] and z[u] in CORE:core[z[u]].add(h)
    require({k:len(v) for k,v in core.items()}==CORE,'Recomputed core sizes differ')
    archived=B.csvread(loc/'frozen_core_genes.csv')
    require(len(archived)==194 and {(int(r['community']),r['hgnc_id']) for r in archived}=={(k,h) for k,v in core.items() for h in v},'Archived core memberships differ')
    require([r['hgnc_id'] for r in B.csvread(loc/'shared_gene_universe.csv')]==shared,'Shared background differs')
    hgnc_path=Path(args.hgnc).resolve()
    hr,hm,status=hgnc_mapping(hgnc_path)
    require(set(shared)<=set(hr),'Graph HGNC IDs missing from pinned reference')
    gene_strata={shared[i]:k for k,ix in groups.items() for i in ix}
    active={h:hm[h] for h in shared if h in hm};universe=set(active.values());require(len(active)==len(universe)>0,'Entrez mapping not one-to-one')
    invmap={e:h for h,e in active.items()}
    entcore={k:{active[h] for h in v if h in active} for k,v in core.items()}
    require(all(entcore.values()),'A frozen module has no eligible mapped genes')
    estrata={e:gene_strata[h] for h,e in active.items()}
    coverage=[dict(scope='shared_background',total=len(shared),mapped=len(universe),unmapped=len(shared)-len(universe),mapped_fraction=len(universe)/len(shared))]
    for k in sorted(core):
        coverage.append(dict(scope=str(k),total=len(core[k]),mapped=len(entcore[k]),unmapped=len(core[k])-len(entcore[k]),mapped_fraction=len(entcore[k])/len(core[k])))
    for r in coverage:print('Mapping coverage:',r['scope'],r['mapped'],'/',r['total'],flush=True)
    ref=Path(args.reference_dir).resolve() if args.reference_dir else ROOT/'References'
    ref.mkdir(parents=True,exist_ok=True)
    refs=[];collections={}
    for col in FILES:
        path,r=get_gmt(ref,col);refs.append(r);collections[col]=parse_gmt(path,col)
        print(col,'gene sets:',len(collections[col]),flush=True)
    results,overlaps,inventory=analyze(entcore,universe,estrata,collections)
    out=ROOT/'Results'/'Step07A'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');local=out/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    hitgenes=[dict(**r,hgnc_id=invmap[r['entrez_id']],symbol=hr[invmap[r['entrez_id']]][0]) for r in overlaps]
    mappedrows=[dict(hgnc_id=h,approved_symbol=hr[h][0],entrez_id=hm.get(h,''),mapping_status=status[h],stratum=str(gene_strata[h])) for h in shared]
    B.csvwrite(local/'pathway_overlap_genes.csv',hitgenes,['community','collection','term','entrez_id','hgnc_id','symbol'])
    B.csvwrite(local/'shared_background_mapping.csv',mappedrows)
    B.csvwrite(local/'frozen_core_gene_annotation.csv',[dict(community=k,hgnc_id=h,approved_symbol=hr[h][0],entrez_id=hm.get(h,''),mapping_status=status[h],stratum=str(gene_strata[h])) for k in sorted(core) for h in sorted(core[k])])
    B.jwrite(out/'local_artifact_sha256.json',{x.name:B.sha(x) for x in sorted(local.iterdir()) if x.is_file()})
    B.jwrite(out/'reference_manifest.json',refs)
    B.jwrite(out/'frozen_config.json',dict(script_sha256=B.sha(__file__),step06e_review_sha256=PIN_E,step06a_review_sha256=B.PIN,hgnc_sha256=PIN_HGNC,msigdb_release=RELEASE,collections=list(FILES),core_sizes=CORE,pathway_size_min=MIN_SIZE,pathway_size_max=MAX_SIZE,alpha=ALPHA,background='shared incident HGNC identities with unique approved Entrez mapping; genes absent from GMT retained as nonmembers',test='exact upper tail of convolution of stratum-specific hypergeom distributions conditional on module stratum counts',stratification='joint original degree bins and source component size bins from Step06E, restricted to uniquely mapped background',multiplicity='BY across all 4 modules x pooled eligible Hallmark and Reactome; BH descriptive',exploratory=True,python=sys.version,numpy=np.__version__))
    B.csvwrite(out/'mapping_coverage.csv',coverage)
    B.csvwrite(out/'pathway_inventory.csv',inventory)
    B.csvwrite(out/'all_pathway_tests.csv',results)
    B.csvwrite(out/'BY_significant_pathways.csv',[r for r in results if r['passes_BY']],list(results[0]))
    summary={}
    for k in sorted(core):
        res=[r for r in results if r['community']==k];sig=[r for r in res if r['passes_BY']]
        summary[str(k)]=dict(tests=len(res),BY_significant=len(sig),BH_significant=sum(r['stratified_q_BH']<=ALPHA for r in res),best_term=res[0]['term'],best_stratified_q_BY=res[0]['stratified_q_BY'])
        print('Module',k,'BY significant',len(sig),'/',len(res),'| best',res[0]['term'],'q',res[0]['stratified_q_BY'],flush=True)
    B.jwrite(out/'summary.json',dict(status='FROZEN_CORE_FUNCTIONAL_ENRICHMENT_COMPLETE_REVIEW_REQUIRED',tested_core_modules=sorted(CORE),mapped_background=len(universe),all_tests=len(results),BY_significant=sum(r['passes_BY'] for r in results),module_summary=summary,exploratory=True,independent_biological_replication_claimed=False,clinical_claims=False))
    pub=sorted(x for x in out.iterdir() if x.is_file());B.jwrite(out/'output_sha256.json',{x.name:B.sha(x) for x in pub})
    with zipfile.ZipFile(out/'Step07A_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as zf:
        for x in pub+[out/'output_sha256.json']:zf.write(x,x.name)
    print('Status: FROZEN_CORE_FUNCTIONAL_ENRICHMENT_COMPLETE_REVIEW_REQUIRED');print('Review:',out/'Step07A_review_bundle.zip');print('Keep LOCAL_ONLY and References locally; do not upload.')
def main():
    parser=argparse.ArgumentParser()
    for name in ('step06a','step06e','hgnc'):parser.add_argument('--'+name,required=True)
    parser.add_argument('--reference-dir')
    run(parser.parse_args())
if __name__=='__main__':main()
