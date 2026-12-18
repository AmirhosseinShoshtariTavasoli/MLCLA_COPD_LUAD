"""Frozen independent weighted community baselines for the revised positive graphs."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ.setdefault(var,'2')
import argparse,csv,hashlib,io,json,math,re,sys,time,zipfile,itertools,importlib.metadata
from collections import Counter,defaultdict
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.stats import hypergeom
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score
ROOT=Path(__file__).resolve().parents[1]
PIN='e046236b2d6aae28ba6578386924e8a5e2d97ff64bf7a3dd2ff8ce854678a796'
PIN_SCRIPT='a274993168d4a92f410d6928c470362a3ea75513cd180fc1416babdae767ee5c'
GRAPHS=('positive_60','positive_80')
LAYERS=('COPD','LUAD')
METHODS=('leiden','louvain')
SEEDS=(42,*range(19))
GAMMA=1.0;LAMBDA_PRIMARY=.10;LAMBDA_GRID=(0.,.05,.10,.25,.50);MIN_SHARED=5
def require(ok,msg):
    if not ok:raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def digest(b):return hashlib.sha256(b).hexdigest()
def jread(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def jwrite(p,x):Path(p).write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+'\n',encoding='utf-8')
def csvread(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def csvraw(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def csvwrite(p,rows,fields=None):
    if fields is None:fields=list(rows[0])
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def verify(run):
    bundle=ROOT/'Data'/'Step06A_review_bundle.zip'
    require(sha(bundle)==PIN and sha(run/'Step06A_review_bundle.zip')==PIN,'Step06A reviewed ZIP hash mismatch')
    with zipfile.ZipFile(bundle) as z:
        m=json.loads(z.read('output_sha256.json'))
        require(set(m)=={'config.json','graph_artifact_sha256.json','graph_inventory.csv','graph_summary.csv','summary.json'},'Unexpected review manifest')
        require(sha(run/'output_sha256.json')==digest(z.read('output_sha256.json')),'Local reviewed report manifest changed')
        for n,h in m.items():require(digest(z.read(n))==h==sha(run/n),'Reviewed report bytes differ: '+n)
        cfg=json.loads(z.read('config.json'));summary=json.loads(z.read('summary.json'))
        require(cfg['script_sha256']==PIN_SCRIPT and cfg['primary']=='positive_60','Unexpected construction protocol')
        require(summary['status']=='REVISED_TWO_LAYER_NETWORK_CONSTRUCTION_COMPLETE_REVIEW_REQUIRED' and not summary['community_detection'] and not summary['interlayer_coupling_assigned'] and not summary['regulatory_primary_edges_accepted'],'Unexpected Step06A status')
        gh=json.loads(z.read('graph_artifact_sha256.json'))
        inv=csvraw(z.read('graph_inventory.csv'));met=csvraw(z.read('graph_summary.csv'))
    expected={f'{g}_{s}.csv' for g in ('positive_60','positive_80','negative_60','negative_80') for s in ('nodes','intralayer_edges','identity_links')}
    require(set(gh)==expected and len(inv)==len(met)==4,'Unexpected graph table inventory')
    local=run/'LOCAL_ONLY';local_m=jread(local/'local_artifact_sha256.json')
    for n,h in gh.items():require(sha(local/n)==h and local_m.get(n)==h,'Graph artifact differs: '+n)
    print('Step06A verified 5 public reports and all 12 graph artifacts',flush=True)
    return local,{r['graph']:r for r in met},gh

def load_graph(local,name,review):
    require(name in GRAPHS,'Negative graphs are not eligible for positive modularity')
    nr=csvread(local/(name+'_nodes.csv'));er=csvread(local/(name+'_intralayer_edges.csv'));ir=csvread(local/(name+'_identity_links.csv'))
    require([int(r['node_id']) for r in nr]==list(range(len(nr))) and len({(r['layer'],r['hgnc_id']) for r in nr})==len(nr),'Invalid node inventory')
    require(all(r['layer'] in LAYERS and re.fullmatch(r'HGNC:[1-9]\d*',r['hgnc_id']) for r in nr),'Noncanonical node')
    layer_ids={d:[i for i,r in enumerate(nr) if r['layer']==d] for d in LAYERS}
    local_id={d:{i:j for j,i in enumerate(layer_ids[d])} for d in LAYERS}
    layer_genes={d:{nr[i]['hgnc_id']:j for i,j in local_id[d].items()} for d in LAYERS}
    shared=sorted(set(layer_genes['COPD'])&set(layer_genes['LUAD']))
    ed={d:[] for d in LAYERS};degree=Counter();strength=Counter();seen=set()
    cut=12 if name=='positive_60' else 16
    require([int(r['edge_id']) for r in er]==list(range(len(er))),'Invalid edge IDs')
    for r in er:
        d=r['layer'];u=int(r['node_a']);v=int(r['node_b']);w=float(r['signed_discovery_rho'])
        require(d in LAYERS and u in local_id[d] and v in local_id[d] and u<v and (u,v) not in seen,'Invalid or repeated intralayer edge')
        require(nr[u]['hgnc_id']==r['gene_a'] and nr[v]['hgnc_id']==r['gene_b'],'Edge identifier mismatch')
        require(r['sign']=='positive' and .4<=w<=1 and cut<=int(r['stability_count'])<=20 and .3<=float(r['min_external_directional_rho'])<=1 and 0<=float(r['q_by'])<=.05,'Ineligible positive edge')
        seen.add((u,v));degree.update((u,v));strength[u]+=w;strength[v]+=w
        ed[d].append((local_id[d][u],local_id[d][v],w))
    require(all(degree[i]==int(r['degree'])>0 and math.isclose(strength[i],float(r['signed_strength']),rel_tol=1e-12,abs_tol=1e-12) for i,r in enumerate(nr)),'Degree/strength mismatch')
    require([int(r['identity_id']) for r in ir]==list(range(len(ir))),'Invalid identity IDs')
    used=set();covered=set()
    for r in ir:
        u=int(r['copd_node']);v=int(r['luad_node']);g=r['hgnc_id']
        require(u in local_id['COPD'] and v in local_id['LUAD'] and u not in used and v not in used and g not in covered,'Invalid identity endpoints')
        require(nr[u]['hgnc_id']==nr[v]['hgnc_id']==g and r['relation']=='exact_HGNC_identity','False identity')
        used.update((u,v));covered.add(g)
    require(covered==set(shared) and len(ir)==len(shared),'Incomplete identity coverage')
    require(all(r['shared_identity']==str(r['hgnc_id'] in covered) for r in nr),'Wrong identity participation flag')
    for d in LAYERS:
        require(len(layer_ids[d])==int(review[d.lower()+'_nodes']) and len(ed[d])==int(review[d.lower()+'_edges']),'Reviewed layer size differs')
    require(len(ir)==int(review['identity_links']) and len(er)==int(review['intralayer_edges']),'Reviewed graph sizes differ')
    return nr,layer_ids,layer_genes,ed,shared

def canonical(labels):
    out={};return np.array([out.setdefault(int(x),len(out)) for x in labels],dtype=np.int64)
def modularity(n,edges,labels,gamma=GAMMA):
    require(len(labels)==n and n>0 and len(edges)>0,'Empty partition or graph')
    z=canonical(labels);k=int(z.max())+1
    u=np.array([e[0] for e in edges],dtype=np.int64);v=np.array([e[1] for e in edges],dtype=np.int64);w=np.array([e[2] for e in edges],dtype=float)
    require(np.all((u>=0)&(u<v)&(v<n)) and np.all(w>0) and np.all(np.isfinite(w)),'Invalid positive graph')
    m=float(w.sum());s=np.bincount(np.r_[u,v],weights=np.r_[w,w],minlength=n)
    volume=np.bincount(z,weights=s,minlength=k)
    same=z[u]==z[v];within=float(w[same].sum())
    return float(within/m-gamma*np.sum((volume/(2*m))**2))
def disconnected_communities(n,edges,labels):
    z=canonical(labels)
    u=np.array([a for a,b,w in edges if z[a]==z[b]],dtype=np.int64);v=np.array([b for a,b,w in edges if z[a]==z[b]],dtype=np.int64)
    adj=coo_matrix((np.ones(2*len(u)),(np.r_[u,v],np.r_[v,u])),shape=(n,n)).tocsr()
    _,comp=connected_components(adj,directed=False)
    groups=defaultdict(set)
    for i,c in enumerate(comp):groups[int(z[i])].add(int(c))
    return sum(len(x)>1 for x in groups.values())

def prepare_backends(n,edges):
    import networkx as nx
    import igraph as ig
    import leidenalg as la
    g1=nx.Graph();g1.add_nodes_from(range(n));g1.add_weighted_edges_from(edges)
    g2=ig.Graph(n=n,edges=[(u,v) for u,v,w in edges],directed=False);g2.es['weight']=[w for u,v,w in edges]
    require(g1.number_of_edges()==g2.ecount()==len(edges),'Backend edge inventory mismatch')
    def fit(method,seed):
        start=time.perf_counter()
        if method=='louvain':
            cs=nx.community.louvain_communities(g1,weight='weight',resolution=GAMMA,seed=seed)
            labels=np.full(n,-1,dtype=np.int64)
            for k,comm in enumerate(cs):
                for i in comm:
                    require(labels[i]==-1,'Duplicate Louvain membership');labels[i]=k
            require(np.all(labels>=0),'Incomplete Louvain membership')
            library_q=float(nx.community.modularity(g1,cs,weight='weight',resolution=GAMMA))
        elif method=='leiden':
            part=la.find_partition(g2,la.RBConfigurationVertexPartition,weights='weight',resolution_parameter=GAMMA,n_iterations=-1,seed=seed)
            labels=np.asarray(part.membership,dtype=np.int64)
            # RBConfiguration quality equals 2*m*Q for an undirected graph.
            library_q=float(part.quality()/(2*sum(w for u,v,w in edges)))
        else:raise ValueError('Unknown algorithm')
        seconds=time.perf_counter()-start
        require(labels.shape==(n,) and np.all(labels>=0),'Invalid solver membership')
        labels=canonical(labels)
        q=modularity(n,edges,labels)
        require(abs(q-library_q)<=1e-8,'Direct weighted modularity disagrees with '+method)
        return labels,q,library_q,seconds
    return fit

def aligned_pair(labels_a,labels_b,shared_a,shared_b,genes):
    a=canonical(labels_a);b=canonical(labels_b)
    require(len(shared_a)==len(shared_b)==len(genes)>0,'Invalid shared identity scope')
    sa=a[np.asarray(shared_a,dtype=int)];sb=b[np.asarray(shared_b,dtype=int)];N=len(genes)
    aa,ai=np.unique(sa,return_inverse=True);bb,bi=np.unique(sb,return_inverse=True)
    table=np.zeros((len(aa),len(bb)),dtype=np.int64)
    np.add.at(table,(ai,bi),1)
    ri,ci=linear_sum_assignment(table,maximize=True)
    mapping={int(bb[j]):int(aa[i]) for i,j in zip(ri,ci) if table[i,j]>0}
    next_id=int(a.max())+1
    for v in range(int(b.max())+1):
        if v not in mapping:mapping[v]=next_id;next_id+=1
    aligned_b=np.array([mapping[int(v)] for v in b],dtype=np.int64)
    matches=int(np.sum(a[np.asarray(shared_a,dtype=int)]==aligned_b[np.asarray(shared_b,dtype=int)]))
    require(matches==int(table[ri,ci].sum()),'Hungarian alignment score mismatch')
    scores=[];members=[]
    na=table.sum(axis=1);nb=table.sum(axis=0)
    for i,j in zip(*np.where(table>=MIN_SHARED)):
        k=int(table[i,j]);p,q=int(na[i]),int(nb[j])
        logtail=float(hypergeom.logsf(k-1,N,p,q))
        require(math.isfinite(logtail),'Nonfinite hypergeometric ranking statistic')
        sc=max(0.,-logtail/math.log(10))
        scores.append(dict(copd_community=int(aa[i]),luad_community=int(bb[j]),copd_shared_size=p,luad_shared_size=q,overlap=k,jaccard=k/(p+q-k),ranking_score=sc,aligned_by_matching=mapping[int(bb[j])]==int(aa[i])))
        members.extend((int(aa[i]),int(bb[j]),genes[t]) for t in np.flatnonzero((ai==i)&(bi==j)))
    stats=dict(shared_genes=N,shared_partition_ARI=float(adjusted_rand_score(sa,sb)),shared_partition_NMI=float(normalized_mutual_info_score(sa,sb)),maximum_one_to_one_aligned_identities=matches,alignment_fraction=matches/N,qualifying_module_pairs=len(scores),max_ranking_score=max((r['ranking_score'] for r in scores),default=0.))
    return a,aligned_b,stats,scores,members

def stability(rows,labels,shared_indices):
    res=[]
    for name in GRAPHS:
        for method in METHODS:
            for d in LAYERS:
                pairs=[]
                xy=shared_indices[name,d]
                for s,t in itertools.combinations(SEEDS,2):
                    a=labels[name,method,d,s];b=labels[name,method,d,t]
                    pairs.append((adjusted_rand_score(a,b),adjusted_rand_score(a[xy],b[xy])))
                qs=[r['Q'] for r in rows if (r['graph'],r['method'],r['layer'])==(name,method,d)]
                res.append(dict(graph=name,method=method,layer=d,seeds=len(SEEDS),median_Q=float(np.median(qs)),min_Q=min(qs),max_Q=max(qs),median_all_node_seed_pair_ARI=float(np.median([p[0] for p in pairs])),min_all_node_seed_pair_ARI=float(min(p[0] for p in pairs)),median_shared_node_seed_pair_ARI=float(np.median([p[1] for p in pairs]))))
    return res

def run(args):
    source=Path(args.step06a).resolve();local,review,gh=verify(source)
    versions={}
    for pkg in ('numpy','scipy','scikit-learn','networkx','igraph','leidenalg'):
        try:versions[pkg]=importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:raise RuntimeError('Missing required package '+pkg+'; use the existing analysis Python 3.12 environment. Install only if missing.')
    fixture=prepare_backends(4,[(0,1,.8),(2,3,.8)])
    for method in METHODS:
        _,q,_,_=fixture(method,42);require(abs(q-.5)<=1e-8,'Solver toy benchmark failed: '+method)
    print('Both installed solver backends passed weighted modularity preflight',flush=True)
    out=ROOT/'Results'/'Step06B'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    loc=out/'LOCAL_ONLY';loc.mkdir(parents=True,exist_ok=False)
    fit_rows=[];pair_rows=[];overlap_rows=[];member_rows=[];assignments=[];labels={};shared_indices={}
    for name in GRAPHS:
        nr,ids,genes,edges,shared=load_graph(local,name,review[name])
        for d in LAYERS:shared_indices[name,d]=np.array([genes[d][g] for g in shared],dtype=int)
        fit={d:prepare_backends(len(ids[d]),edges[d]) for d in LAYERS}
        for method in METHODS:
            for seed in SEEDS:
                q={};z={}
                for d in LAYERS:
                    zz,q[d],libq,seconds=fit[d](method,seed);z[d]=zz;labels[name,method,d,seed]=zz
                    fit_rows.append(dict(graph=name,method=method,layer=d,seed=seed,Q=q[d],backend_Q=libq,communities=len(set(zz.tolist())),disconnected_communities=disconnected_communities(len(ids[d]),edges[d],zz),runtime_seconds=seconds))
                al,bl,stats,scores,members=aligned_pair(z['COPD'],z['LUAD'],shared_indices[name,'COPD'],shared_indices[name,'LUAD'],shared)
                mean=(q['COPD']+q['LUAD'])/2
                pair_rows.append(dict(graph=name,method=method,seed=seed,Q_COPD=q['COPD'],Q_LUAD=q['LUAD'],mean_Q=mean,**stats,aligned_F_lambda_010=mean+LAMBDA_PRIMARY*stats['alignment_fraction']))
                for d,az in [('COPD',al),('LUAD',bl)]:
                    for j,i in enumerate(ids[d]):assignments.append(dict(graph=name,method=method,seed=seed,node_id=i,layer=d,hgnc_id=nr[i]['hgnc_id'],independent_community=int(z[d][j]),matched_supra_community=int(az[j])))
                overlap_rows.extend(dict(graph=name,method=method,seed=seed,**r) for r in scores)
                if seed==42:member_rows.extend(dict(graph=name,method=method,seed=seed,copd_community=i,luad_community=j,hgnc_id=g) for i,j,g in members)
            primary=next(r for r in pair_rows if (r['graph'],r['method'],r['seed'])==(name,method,42))
            print(name,method,'20 seed pairs complete | seed42 Qmean',round(primary['mean_Q'],6),'shared ARI',round(primary['shared_partition_ARI'],6),'matched',primary['maximum_one_to_one_aligned_identities'],'/',primary['shared_genes'],flush=True)
    require(len(fit_rows)==160 and len(pair_rows)==80,'Incomplete frozen fit plan')
    stable=stability(fit_rows,labels,shared_indices)
    csvwrite(out/'layer_fits.csv',fit_rows);csvwrite(out/'paired_fit_summary.csv',pair_rows);csvwrite(out/'stability_summary.csv',stable)
    csvwrite(out/'seed42_module_overlap_scores.csv',[r for r in overlap_rows if r['seed']==42],['graph','method','seed','copd_community','luad_community','copd_shared_size','luad_shared_size','overlap','jaccard','ranking_score','aligned_by_matching'])
    csvwrite(loc/'all_module_overlap_scores.csv',overlap_rows,['graph','method','seed','copd_community','luad_community','copd_shared_size','luad_shared_size','overlap','jaccard','ranking_score','aligned_by_matching'])
    csvwrite(loc/'seed42_module_overlap_members.csv',member_rows,['graph','method','seed','copd_community','luad_community','hgnc_id'])
    csvwrite(loc/'independent_and_matched_assignments.csv',assignments)
    jwrite(out/'local_graph_and_partition_sha256.json',{p.name:sha(p) for p in sorted(loc.iterdir()) if p.is_file()})
    jwrite(out/'config.json',dict(script_sha256=sha(__file__),step06a_review_sha256=PIN,graph_hashes=gh,python=sys.version,versions=versions,graphs=list(GRAPHS),methods=list(METHODS),seeds=list(SEEDS),resolution=GAMMA,primary_graph='positive_60',primary_independent_comparator='leiden',primary_seed=42,minimum_overlap_genes=MIN_SHARED,
         proposed_joint_objective='mean of two raw-rho weighted modularities + lambda * same-community fraction of exact identities',lambda_primary=LAMBDA_PRIMARY,lambda_sensitivity_grid=list(LAMBDA_GRID),matching='one-to-one maximum number of coassigned shared IDs; unmatched communities stay separate',ranking='hypergeom upper-tail -log10 on shared-gene universe, descriptive not calibrated'))
    jwrite(out/'summary.json',dict(status='INDEPENDENT_WEIGHTED_BASELINES_COMPLETE_REVIEW_REQUIRED',layer_fits=len(fit_rows),paired_fits=len(pair_rows),joint_optimization=False,null_calibration=False,miRNA_in_primary=False,negative_graphs_clustered=False,phase1_modified=False))
    jwrite(loc/'source_provenance.json',{'step06a_run':str(source)})
    jwrite(loc/'local_artifact_sha256.json',{p.name:sha(p) for p in sorted(loc.iterdir()) if p.is_file()})
    pub=sorted(p for p in out.iterdir() if p.is_file());jwrite(out/'output_sha256.json',{p.name:sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step06B_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    print('Status: INDEPENDENT_WEIGHTED_BASELINES_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step06B_review_bundle.zip')
    print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    p=argparse.ArgumentParser();p.add_argument('--step06a',required=True);run(p.parse_args())
if __name__=='__main__':main()
