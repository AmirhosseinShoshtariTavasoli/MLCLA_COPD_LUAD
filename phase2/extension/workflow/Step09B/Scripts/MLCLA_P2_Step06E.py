"""Prespecified-for-this-sensitivity degree and component-size correspondence null, plus frozen core module inventory."""
import MLCLA_P2_Step06D as D
import argparse, csv, json, zipfile, concurrent.futures, sys
from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime, timezone
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
B=D.B;C=D.C;require=B.require;ROOT=Path(__file__).resolve().parents[1]
PIN_D='127e0c2f1f3f608716ee352d58f465d622fc389f31f018ec84d065c4e0248c06'
PIN_D_SCRIPT='5d3e612621e49594885fc651ae814077a2083ea01a89a546768a60e2ffe3c201'
CORE={12,28,34,64}
def verify_d(run,gh):
    path=ROOT/'Data'/'Step06D_review_bundle.zip'
    require(B.sha(path)==PIN_D==B.sha(run/'Step06D_review_bundle.zip'),'Step06D archive mismatch')
    with zipfile.ZipFile(path) as z:
        mm=json.loads(z.read('output_sha256.json'))
        require(len(mm)==8 and B.sha(run/'output_sha256.json')==B.digest(z.read('output_sha256.json')),'Step06D manifest differs')
        for n,h in mm.items():require(B.digest(z.read(n))==h==B.sha(run/n),'Step06D report differs: '+n)
        cfg=json.loads(z.read('frozen_config.json'));summ=json.loads(z.read('summary.json'))
        manifest=json.loads(z.read('local_artifact_sha256.json'));obs=json.loads(z.read('observed_metrics.json'))
        tests=B.csvraw(z.read('observed_module_tests.csv'));null=B.csvraw(z.read('null_draw_metrics.csv'))
    require(B.sha(D.__file__)==PIN_D_SCRIPT==cfg['script_sha256'] and cfg['primary']==D.PRIMARY and cfg['graph_hashes']==gh and cfg['null_draws']==D.N_NULL and cfg['null_seed_base']==D.NULL_SEED and cfg['alpha']==.05,'Step06D config mismatch')
    require(cfg['step06a_review_sha256']==B.PIN and cfg['step06b_review_sha256']==C.PIN_B and cfg['step06c_review_sha256']==D.PIN_C and cfg['optimizer_sha256']==D.PIN_C_SCRIPT and cfg['baseline_script_sha256']==C.PIN_B_SCRIPT,'Step06D upstream mismatch')
    require(summ['status']=='PRIMARY_WEIGHTED_CORRESPONDENCE_NULL_COMPLETE_REVIEW_REQUIRED' and summ['primary_graph_p']==.002 and summ['calibrated_modules']==4 and len(tests)==52,'Unexpected primary result')
    require(len(null)==D.N_NULL and {int(r['draw']) for r in null}==set(range(1,D.N_NULL+1)),'Incomplete primary draws')
    maxima=[float(r['max_ranking_score']) for r in null]
    for r in tests:require(D.calibrated_p(float(r['ranking_score']),maxima)==float(r['max_null_adjusted_p']),'Primary p mismatch')
    require({int(r['community']) for r in tests if r['calibrated_at_005']=='True'}==CORE,'Unexpected frozen core modules')
    loc=run/'LOCAL_ONLY'
    require(set(manifest)=={'all_draw_partitions_and_slots.npz','observed_eligible_module_nodes.csv','observed_eligible_shared_genes.csv'},'Unexpected Step06D artifact manifest')
    for n,h in manifest.items():require(B.sha(loc/n)==h,'Step06D artifact differs: '+n)
    print('Step06D: 8 reports and 3 pinned local artifacts verified',flush=True)
    return loc,obs,tests
def components(g):
    u=np.array([u for u,v,w in g.edges]);v=np.array([v for u,v,w in g.edges])
    a=coo_matrix((np.ones(2*len(u)),(np.r_[u,v],np.r_[v,u])),shape=(g.n,g.n)).tocsr()
    _,lab=connected_components(a,directed=False)
    sizes=np.bincount(lab)[lab]
    require(np.all(sizes>=2),'Unexpected isolate')
    return lab,sizes
def size_bin(n):
    return sum(int(n)>=c for c in (10,50,200))
def refined_strata(g,deg,sizes):
    coarse,c,l,cb,lb=D.strata_for(g.links,deg)
    groups=defaultdict(list)
    for i,(u,v) in enumerate(g.links):
        groups[(cb[i],lb[i],size_bin(sizes[u]),size_bin(sizes[v]))].append(i)
    require(sorted(i for ix in groups.values() for i in ix)==list(range(len(g.links))),'Invalid refined slot coverage')
    require(all(set(ix).issubset(set(coarse[k[:2]])) for k,ix in groups.items()),'Not a refinement')
    return dict(groups),c,l
def core_inventory(g,nr,z,shared,lab,sizes,tests):
    primary={int(r['community']):r for r in tests}
    core={k:set() for k in CORE};nodes=[];edges=[];rows=[]
    for i,(u,v) in enumerate(g.links):
        if z[u]==z[v] and z[u] in CORE:core[z[u]].add(shared[i])
    for k in sorted(CORE):
        require(len(core[k])==int(primary[k]['overlap']),'Frozen core membership count differs')
        row=dict(community=k,core_genes=len(core[k]),primary_adjusted_p=float(primary[k]['max_null_adjusted_p']))
        ep={}
        for d,ln in enumerate(B.LAYERS):
            members={i for i in range(g.n) if z[i]==k and g.layers[i]==d}
            strict={i for i in members if nr[i]['hgnc_id'] in core[k]}
            require(len(strict)==len(core[k]),'Core missing in layer')
            internal=[(u,v,w) for u,v,w in g.edges if u in members and v in members]
            se=[(u,v,w) for u,v,w in internal if u in strict and v in strict]
            ep[ln]={tuple(sorted((nr[u]['hgnc_id'],nr[v]['hgnc_id']))) for u,v,w in se}
            prefix=ln.lower()
            row.update({prefix+'_nodes':len(members),prefix+'_internal_edges':len(internal),prefix+'_core_edges':len(se),prefix+'_source_components':len({int(lab[i]) for i in members}),prefix+'_core_source_components':len({int(lab[i]) for i in strict}),prefix+'_largest_source_component':max(int(sizes[i]) for i in members)})
            for i in sorted(members):
                nodes.append(dict(community=k,layer=ln,node_id=i,hgnc_id=nr[i]['hgnc_id'],strict_core=i in strict,degree=nr[i]['degree'],source_component_size=int(sizes[i])))
            for u,v,w in internal:edges.append(dict(community=k,layer=ln,gene_a=nr[u]['hgnc_id'],gene_b=nr[v]['hgnc_id'],discovery_rho=w,both_strict_core=u in strict and v in strict))
        row['exact_shared_core_edges']=len(ep['COPD']&ep['LUAD'])
        row['core_edge_union']=len(ep['COPD']|ep['LUAD'])
        rows.append(row)
    require(len(set.union(*core.values()))==sum(map(len,core.values()))==194,'Core identity set differs')
    return rows,nodes,edges,[dict(community=k,hgnc_id=h) for k in sorted(core) for h in sorted(core[k])]
def run(args):
    pA,pB,pC,pD=[Path(getattr(args,x)).resolve() for x in ('step06a','step06b','step06c','step06d')]
    gl,review,gh=B.verify(pA);pl,pr=C.verify_b(pB,gh);cl,fit,mods=D.verify_c(pC,gh);dl,old,tests=verify_d(pD,gh)
    nr,ids,genes,edges,shared=B.load_graph(gl,'positive_60',review['positive_60']);g=C.graph_input(nr,ids,genes,edges,shared,.10)
    starts=C.read_starts(pl);rr=starts['positive_60','leiden',42];prior=C.check_start(nr,ids,edges,genes,shared,rr,pr['positive_60','leiden',42])
    obs=D.read_observed(cl,nr)
    with np.load(dl/'all_draw_partitions_and_slots.npz',allow_pickle=False) as a:
        require(np.array_equal(a['draw'],np.arange(D.N_NULL+1)) and a['partition'].shape==(D.N_NULL+1,g.n) and a['partner_nodes'].shape==(D.N_NULL+1,len(g.links)),'Primary NPZ shape mismatch')
        require(np.array_equal(a['observed_slot_anchor'],[u for u,v in g.links]) and np.array_equal(a['partner_nodes'][0],[v for u,v in g.links]) and C.canon(a['partition'][0])==C.canon(obs[42]),'Primary observed NPZ mismatch')
    lab,sizes=components(g);deg=[int(r['degree']) for r in nr];groups,cut_c,cut_l=refined_strata(g,deg,sizes)
    payload=dict(layers=g.layers,edges=g.edges,links=g.links,groups=groups,shared=shared,ids=ids,independent_a=[rr[i][2] for i in ids['COPD']],independent_b=[rr[i][2] for i in ids['LUAD']],local_a={i:j for j,i in enumerate(ids['COPD'])},local_b={i:j for j,i in enumerate(ids['LUAD'])})
    zz,_=D.rematch(payload,g.links);require(C.canon(zz)==C.canon(prior),'Observed Hungarian initializer differs')
    inv,ns,es,gs=core_inventory(g,nr,obs[42],shared,lab,sizes,tests)
    cfg=dict(script_sha256=B.sha(__file__),step06d_script_sha256=PIN_D_SCRIPT,step06d_review_sha256=PIN_D,graph_hashes=gh,primary=D.PRIMARY,null_draws=D.N_NULL,null_seed_base=D.NULL_SEED,degree_cutpoints_COPD=cut_c,degree_cutpoints_LUAD=cut_l,component_size_cutpoints=[10,50,200],stratum_sizes={str(k):len(v) for k,v in sorted(groups.items())},frozen_primary_module_ids=sorted(CORE),alpha=.05,scope='secondary sensitivity; conditional on degree and source component size bins; not independent replication',python=sys.version,numpy=np.__version__)
    fingerprint=D.jsdigest(cfg)
    out=Path(args.resume).resolve() if args.resume else ROOT/'Results'/'Step06E'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    loc=out/'LOCAL_ONLY';ck=loc/'checkpoints'
    if args.resume:require(ck.is_dir() and B.jread(out/'frozen_config.json')==cfg and not (out/'Step06E_review_bundle.zip').exists(),'Resume path/config differs or completed')
    else:ck.mkdir(parents=True,exist_ok=False);B.jwrite(out/'frozen_config.json',cfg)
    singleton=sum(len(ix)==1 for ix in groups.values());mobile=len(g.links)-singleton
    print('Refined strata:',len(groups),'singleton slots:',singleton,'permutable slots:',mobile,'/',len(g.links),flush=True)
    print('Run/checkpoint directory:',out,flush=True)
    results={}
    for draw in range(D.N_NULL+1):
        x=D.load_checkpoint(ck,fingerprint,draw,payload)
        if x is not None:results[draw]=x
    if 0 not in results:
        results[0]=D.fit_draw(payload,0);D.check_observed(results[0],obs[42],fit[42],mods);D.checkpoint(ck,fingerprint,0,results[0])
    D.check_observed(results[0],obs[42],fit[42],mods)
    require(abs(results[0]['metrics']['max_ranking_score']-old['max_ranking_score'])<=1e-9,'Primary score mismatch')
    print('Exact Step06D observed fit reproduced',flush=True)
    missing=[i for i in range(1,D.N_NULL+1) if i not in results]
    if args.workers==1:
        for i in missing:
            r=D.fit_draw(payload,i);D.checkpoint(ck,fingerprint,i,r);results[i]=r
            if len(results)%25==0 or len(results)==D.N_NULL+1:print('Draw',i,'complete |',len(results),'/',D.N_NULL+1,flush=True)
    elif missing:
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers,initializer=D.init_worker,initargs=(payload,)) as pool:
            futures={pool.submit(D.work,i):i for i in missing}
            for f in concurrent.futures.as_completed(futures):
                i=futures[f];r=f.result();D.checkpoint(ck,fingerprint,i,r);results[i]=r
                if len(results)%25==0 or len(results)==D.N_NULL+1:print('Draw',i,'complete |',len(results),'/',D.N_NULL+1,flush=True)
    require(set(results)==set(range(D.N_NULL+1)),'Incomplete sensitivity draws')
    null=[results[i]['metrics'] for i in range(1,D.N_NULL+1)];maxima=[r['max_ranking_score'] for r in null]
    p=D.calibrated_p(old['max_ranking_score'],maxima)
    sensitivity=[]
    for r in tests:
        k=int(r['community']);v=D.calibrated_p(float(r['ranking_score']),maxima)
        sensitivity.append(dict(community=k,overlap=int(r['overlap']),ranking_score=float(r['ranking_score']),primary_adjusted_p=float(r['max_null_adjusted_p']),sensitivity_adjusted_p=v,primary_core=k in CORE,passes_both=k in CORE and v<=.05))
    retained=[r['community'] for r in sensitivity if r['passes_both']]
    B.csvwrite(out/'component_degree_strata.csv',[dict(copd_degree_bin=k[0],luad_degree_bin=k[1],copd_component_bin=k[2],luad_component_bin=k[3],slots=len(ix)) for k,ix in sorted(groups.items())])
    B.csvwrite(out/'null_draw_metrics.csv',null)
    B.csvwrite(out/'sensitivity_module_tests.csv',sensitivity)
    B.csvwrite(out/'frozen_module_inventory.csv',inv)
    B.csvwrite(loc/'frozen_module_nodes.csv',ns);B.csvwrite(loc/'frozen_module_intralayer_edges.csv',es);B.csvwrite(loc/'frozen_core_genes.csv',gs)
    B.csvwrite(loc/'shared_gene_universe.csv',[dict(hgnc_id=h) for h in shared])
    B.csvwrite(loc/'layer_gene_universes.csv',[dict(layer=d,hgnc_id=h) for d in B.LAYERS for h in sorted(genes[d])])
    np.savez_compressed(loc/'sensitivity_draw_partitions_and_slots.npz',draw=np.arange(D.N_NULL+1),partner_nodes=np.array([results[d]['partner_nodes'] for d in range(D.N_NULL+1)],dtype=np.int32),partition=np.array([results[d]['partition'] for d in range(D.N_NULL+1)],dtype=np.int32),observed_slot_anchor=np.array([u for u,v in g.links],dtype=np.int32))
    B.jwrite(out/'local_artifact_sha256.json',{x.name:B.sha(x) for x in sorted(loc.iterdir()) if x.is_file()})
    B.jwrite(out/'summary.json',dict(status='COMPONENT_SIZE_NULL_SENSITIVITY_AND_MODULE_INVENTORY_COMPLETE_REVIEW_REQUIRED',primary_graph_p=.002,sensitivity_graph_p=p,primary_core_ids=sorted(CORE),core_ids_passing_sensitivity=retained,primary_core_genes=194,draws=D.N_NULL,observed_max=old['max_ranking_score'],null_median_max=float(np.median(maxima)),null_95_percentile=float(np.quantile(maxima,.95)),null_max=max(maxima),strata=len(groups),singleton_slots=singleton,permutable_slots=mobile,median_changed_slots=float(np.median([r['changed_slots'] for r in null])),minimum_changed_slots=min(r['changed_slots'] for r in null),secondary_only=True,no_new_module_promotion=True,biological_replication_claimed=False))
    pub=sorted(x for x in out.iterdir() if x.is_file());B.jwrite(out/'output_sha256.json',{x.name:B.sha(x) for x in pub})
    with zipfile.ZipFile(out/'Step06E_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as zf:
        for x in pub+[out/'output_sha256.json']:zf.write(x,x.name)
    print('Sensitivity graph p:',p,'| primary modules passing:',len(retained),'/ 4',flush=True)
    for r in sensitivity:
        if r['primary_core']:print('Module',r['community'],'genes',r['overlap'],'primary p',r['primary_adjusted_p'],'sensitivity p',r['sensitivity_adjusted_p'],flush=True)
    print('Status: COMPONENT_SIZE_NULL_SENSITIVITY_AND_MODULE_INVENTORY_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step06E_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    parser=argparse.ArgumentParser()
    for name in ('step06a','step06b','step06c','step06d'):parser.add_argument('--'+name,required=True)
    parser.add_argument('--workers',type=int,default=4);parser.add_argument('--resume')
    args=parser.parse_args();require(1<=args.workers<=16,'workers must be between 1 and 16');run(args)
if __name__=='__main__':main()
