"""Primary degree-stratified full-pipeline correspondence calibration, 499 null draws."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[v]='1'
import argparse,csv,json,math,random,sys,time,zipfile,concurrent.futures
from collections import defaultdict,Counter
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from sklearn.metrics import adjusted_rand_score
import MLCLA_P2_Step06C as C
B=C.B;require=B.require
ROOT=Path(__file__).resolve().parents[1]
PIN_C='b61d948e74d34dd39e65846411a0b7bc0eeefc87949e9bbc4270703f9668af49'
PIN_C_SCRIPT='5d8c0cfa9cbee23dae47579a3e1e19d2f258784d8ad918ca5223dc7d7a040654'
N_NULL=499;NULL_SEED=202612180600;PRIMARY={'graph':'positive_60','policy':'greedy','initializer':'matched_leiden','coupling':.10,'seed':42}
def verify_c(run,gh):
    path=ROOT/'Data'/'Step06C_review_bundle.zip'
    require(B.sha(path)==PIN_C and B.sha(run/'Step06C_review_bundle.zip')==PIN_C,'Step06C archive mismatch')
    with zipfile.ZipFile(path) as z:
        mm=json.loads(z.read('output_sha256.json'));require(len(mm)==8 and B.sha(run/'output_sha256.json')==B.digest(z.read('output_sha256.json')),'Step06C manifest differs')
        for n,h in mm.items():require(B.digest(z.read(n))==h==B.sha(run/n),'Step06C report differs: '+n)
        cfg=json.loads(z.read('config.json'));summary=json.loads(z.read('summary.json'));manifest=json.loads(z.read('local_partition_sha256.json'));fits=B.csvraw(z.read('joint_fit_summary.csv'));mods=B.csvraw(z.read('seed42_module_scores.csv'))
    require(B.sha(C.__file__)==PIN_C_SCRIPT==cfg['script_sha256'] and cfg['baseline_script_sha256']==C.PIN_B_SCRIPT and cfg['step06a_review_sha256']==B.PIN and cfg['step06b_review_sha256']==C.PIN_B and cfg['graph_hashes']==gh,'Step06C input/source mismatch')
    require(cfg['primary']==PRIMARY and cfg['max_sweeps']==C.SWEEPS and cfg['gain_epsilon']==C.EPS and cfg['eligibility']==B.MIN_SHARED,'Primary design differs')
    require(summary['status']=='WEIGHTED_JOINT_OPTIMIZATION_AND_ABLATION_COMPLETE_REVIEW_REQUIRED' and summary['fits']==48 and not summary['null_calibration'],'Unexpected Step06C status')
    loc=run/'LOCAL_ONLY';local=B.jread(loc/'local_artifact_sha256.json')
    for n,h in manifest.items():require(B.sha(loc/n)==h==local.get(n),'Step06C partition artifact changed: '+n)
    print('Step06C verified 8 reports and 3 pinned local partition artifacts',flush=True)
    def primary(r):return r['graph']=='positive_60' and r['policy']=='greedy' and r['initializer']=='matched_leiden' and float(r['coupling'])==.10
    fit={int(r['seed']):r for r in fits if primary(r)}
    require(set(fit)==set(C.SEEDS),'Primary observed fits missing')
    return loc,fit,[r for r in mods if primary(r) and int(r['seed'])==42]

def read_observed(loc,nr):
    parts=defaultdict(dict)
    with (loc/'joint_assignments.csv').open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            if (r['graph'],r['policy'],r['initializer'],float(r['coupling']))!=('positive_60','greedy','matched_leiden',.10):continue
            i=int(r['node_id']);s=int(r['seed']);require(0<=i<len(nr) and i not in parts[s] and (r['layer'],r['hgnc_id'])==(nr[i]['layer'],nr[i]['hgnc_id']),'Invalid observed assignment')
            parts[s][i]=int(r['community'])
    require(set(parts)==set(C.SEEDS) and all(set(x)==set(range(len(nr))) for x in parts.values()),'Missing primary assignments')
    return {s:[x[i] for i in range(len(nr))] for s,x in parts.items()}

def tertile(values):
    a=sorted(values);n=len(a);require(n>0,'Empty shared-node degree distribution')
    cuts=[a[math.ceil(n/3)-1],a[math.ceil(2*n/3)-1]]
    return cuts,[sum(v>c for c in cuts) for v in values]
def strata_for(links,degrees):
    c,cb=tertile([degrees[u] for u,v in links]);l,lb=tertile([degrees[v] for u,v in links])
    groups=defaultdict(list)
    for i,k in enumerate(zip(cb,lb)):groups[k].append(i)
    return dict(groups),c,l,cb,lb
def shuffled(links,groups,draw):
    out=list(links)
    if draw:
        rng=random.Random(NULL_SEED+draw)
        for k,ix in sorted(groups.items()):
            v=[links[i][1] for i in ix];rng.shuffle(v)
            for i,j in zip(ix,v):out[i]=(links[i][0],j)
    require([u for u,v in out]==[u for u,v in links] and sorted(v for u,v in out)==sorted(v for u,v in links),'Invalid null participation')
    for ix in groups.values():require(sorted(out[i][1] for i in ix)==sorted(links[i][1] for i in ix),'Null stratum membership changed')
    return out

def rematch(payload,links):
    ids=payload['ids'];a=payload['independent_a'];b=payload['independent_b'];ia=payload['local_a'];ib=payload['local_b']
    aa,bb,st,scores,_=B.aligned_pair(a,b,[ia[u] for u,v in links],[ib[v] for u,v in links],payload['shared'])
    z=[-1]*len(payload['layers'])
    for d,az in [('COPD',aa),('LUAD',bb)]:
        for i,k in zip(ids[d],az):z[i]=int(k)
    require(min(z)>=0,'Invalid rematched start')
    return z,st
def fit_draw(payload,draw):
    links=shuffled(payload['links'],payload['groups'],draw)
    z0,base=rematch(payload,links)
    g=C.Graph(payload['layers'],payload['edges'],links,.10)
    z,trace,diag=C.optimize(g,z0,42,'greedy');m=g.evaluate(z);sc=C.module_scores(g,z)
    metric=dict(draw=draw,null_seed=NULL_SEED+draw if draw else None,changed_slots=sum(x!=y for x,y in zip(links,payload['links'])),independent_alignment=base['alignment_fraction'],independent_max_score=base['max_ranking_score'],initial_F=g.evaluate(z0)['F'],**m,qualifying_modules=len(sc),max_ranking_score=max((r['ranking_score'] for r in sc),default=0.),**diag)
    return {'metrics':metric,'partner_nodes':[v for u,v in links],'partition':z,'module_scores':sc,'trace':trace}
PAYLOAD=None
def init_worker(p):
    global PAYLOAD;PAYLOAD=p
def work(draw):return fit_draw(PAYLOAD,draw)
def jsdigest(x):return B.digest(json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode())
def checkpoint(directory,cfg,draw,result):
    obj={'fingerprint':cfg,'draw':draw,'result':result};obj['sha256']=jsdigest(obj)
    p=directory/f'draw_{draw:04d}.json';tmp=p.with_suffix('.tmp');B.jwrite(tmp,obj);os.replace(tmp,p)
def load_checkpoint(directory,cfg,draw,payload):
    p=directory/f'draw_{draw:04d}.json'
    if not p.is_file():return None
    x=B.jread(p);h=x.pop('sha256');require(h==jsdigest(x) and x['fingerprint']==cfg and x['draw']==draw,'Checkpoint digest/config mismatch')
    r=x['result'];links=shuffled(payload['links'],payload['groups'],draw)
    require(r['partner_nodes']==[v for u,v in links] and r['metrics']['draw']==draw and len(r['partition'])==len(payload['layers']),'Checkpoint mapping/partition mismatch')
    return r
def calibrated_p(score,null):
    require(len(null)>0,'Empty null distribution')
    return (1+sum(x>=score-1e-12 for x in null))/(len(null)+1)
def recurrence(g,obs,others):
    rows=[]
    def sets(z):
        full=defaultdict(set);strict=defaultdict(set)
        for i,k in enumerate(z):full[k].add(i)
        for slot,(u,v) in enumerate(g.links):
            if z[u]==z[v]:strict[z[u]].add(slot)
        return full,strict
    full,strict=sets(obs)
    for seed,z in others.items():
        f,s=sets(z)
        for cid,shared in sorted(strict.items()):
            if len(shared)<B.MIN_SHARED:continue
            x=full[cid]
            def j(a,b):return len(a&b)/len(a|b) if a|b else 0.
            k=max(f,key=lambda k:(j(x,f[k]),-k));jj=j(x,f[k]);js=j(shared,s.get(k,set()))
            rows.append(dict(community=cid,other_seed=seed,matched_community=k,node_layer_jaccard=jj,strict_identity_jaccard=js,matched_qualifying=len(s.get(k,set()))>=B.MIN_SHARED,strict_J50=js>=.5,strict_J75=js>=.75))
    return rows
def check_observed(result,observed,fit,mods):
    r=result['metrics'];require(C.canon(result['partition'])==C.canon(observed),'Exact primary partition replay failed')
    for k in ('F','mean_Q','Q_COPD','Q_LUAD','alignment','max_ranking_score','initial_F'):require(abs(float(r[k])-float(fit[k]))<=1e-9,'Primary metric replay failed: '+k)
    require(r['qualifying_modules']==int(fit['qualifying_modules'])==len(mods),'Primary module count replay failed')
    for x,y in zip(result['module_scores'],mods):
        for k in ('community','copd_shared_size','luad_shared_size','overlap','jaccard','ranking_score'):require(abs(float(x[k])-float(y[k]))<=1e-9,'Observed module replay differs: '+k)

def run(args):
    pA=Path(args.step06a).resolve();pB=Path(args.step06b).resolve();pC=Path(args.step06c).resolve()
    gl,review,gh=B.verify(pA);pl,pr=C.verify_b(pB,gh);cl,fit,mods=verify_c(pC,gh)
    nr,ids,genes,edges,shared=B.load_graph(gl,'positive_60',review['positive_60']);g=C.graph_input(nr,ids,genes,edges,shared,.10)
    starts=C.read_starts(pl);rr=starts['positive_60','leiden',42];prior=C.check_start(nr,ids,edges,genes,shared,rr,pr['positive_60','leiden',42])
    obs=read_observed(cl,nr)
    deg=[int(r['degree']) for r in nr];groups,cut_c,cut_l,cb,lb=strata_for(g.links,deg)
    payload=dict(layers=g.layers,edges=g.edges,links=g.links,groups=groups,shared=shared,ids=ids,independent_a=[rr[i][2] for i in ids['COPD']],independent_b=[rr[i][2] for i in ids['LUAD']],local_a={i:j for j,i in enumerate(ids['COPD'])},local_b={i:j for j,i in enumerate(ids['LUAD'])})
    zz,_=rematch(payload,g.links);require(C.canon(zz)==C.canon(prior),'Observed Hungarian initializer differs')
    cfg=dict(script_sha256=B.sha(__file__),optimizer_sha256=PIN_C_SCRIPT,baseline_script_sha256=C.PIN_B_SCRIPT,step06a_review_sha256=B.PIN,step06b_review_sha256=C.PIN_B,step06c_review_sha256=PIN_C,graph_hashes=gh,primary=PRIMARY,null_draws=N_NULL,null_seed_base=NULL_SEED,degree_cutpoints_COPD=cut_c,degree_cutpoints_LUAD=cut_l,degree_stratum_sizes={str(k):len(v) for k,v in sorted(groups.items())},max_sweeps=C.SWEEPS,alpha=.05,ranking='maximum eligible module hypergeometric ranking score after full rematching and optimization',python=sys.version,numpy=np.__version__)
    fingerprint=jsdigest(cfg)
    out=Path(args.resume).resolve() if args.resume else ROOT/'Results'/'Step06D'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    loc=out/'LOCAL_ONLY';ck=loc/'checkpoints'
    if args.resume:
        require(out.is_dir() and B.jread(out/'frozen_config.json')==cfg and not (out/'Step06D_review_bundle.zip').exists(),'Resume path/config differs or run already complete')
    else:
        ck.mkdir(parents=True,exist_ok=False);B.jwrite(out/'frozen_config.json',cfg)
    require(ck.is_dir(),'Missing checkpoint folder')
    print('Primary degree strata:',len(groups),'slots',len(shared),'singleton strata',sum(len(v)==1 for v in groups.values()),'workers',args.workers,flush=True)
    print('Run/checkpoint directory:',out,flush=True)
    results={}
    for draw in range(N_NULL+1):
        x=load_checkpoint(ck,fingerprint,draw,payload)
        if x is not None:results[draw]=x
    if 0 not in results:
        results[0]=fit_draw(payload,0);check_observed(results[0],obs[42],fit[42],mods);checkpoint(ck,fingerprint,0,results[0])
    else:check_observed(results[0],obs[42],fit[42],mods)
    print('Exact observed primary partition and score reproduced |',len(results),'/',N_NULL+1,flush=True)
    missing=[i for i in range(1,N_NULL+1) if i not in results]
    if missing:
        if args.workers==1:
            for i in missing:
                r=fit_draw(payload,i);checkpoint(ck,fingerprint,i,r);results[i]=r
                if len(results)%10==0 or len(results)==N_NULL+1:print('Draw',i,'complete |',len(results),'/',N_NULL+1,flush=True)
        else:
            with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers,initializer=init_worker,initargs=(payload,)) as pool:
                futures={pool.submit(work,i):i for i in missing}
                for future in concurrent.futures.as_completed(futures):
                    i=futures[future];r=future.result();checkpoint(ck,fingerprint,i,r);results[i]=r
                    if len(results)%10==0 or len(results)==N_NULL+1:print('Draw',i,'complete |',len(results),'/',N_NULL+1,flush=True)
    require(set(results)==set(range(N_NULL+1)),'Incomplete frozen draw plan')
    null=[results[i]['metrics'] for i in range(1,N_NULL+1)];maxima=[r['max_ranking_score'] for r in null]
    observed=results[0]['metrics'];p=calibrated_p(observed['max_ranking_score'],maxima)
    tests=[{**r,'max_null_adjusted_p':calibrated_p(r['ranking_score'],maxima)} for r in results[0]['module_scores']]
    for r in tests:r['calibrated_at_005']=r['max_null_adjusted_p']<=.05
    sig={r['community'] for r in tests if r['calibrated_at_005']}
    recur=recurrence(g,obs[42],{s:obs[s] for s in C.SEEDS if s!=42})
    B.csvwrite(out/'null_draw_metrics.csv',null)
    B.csvwrite(out/'observed_module_tests.csv',tests,['community','copd_shared_size','luad_shared_size','overlap','jaccard','ranking_score','max_null_adjusted_p','calibrated_at_005'])
    B.csvwrite(out/'primary_module_recurrence.csv',recur,['community','other_seed','matched_community','node_layer_jaccard','strict_identity_jaccard','matched_qualifying','strict_J50','strict_J75'])
    B.csvwrite(out/'degree_strata_summary.csv',[dict(copd_degree_bin=k[0],luad_degree_bin=k[1],slots=len(v)) for k,v in sorted(groups.items())])
    B.jwrite(out/'observed_metrics.json',observed)
    B.jwrite(out/'summary.json',dict(status='PRIMARY_WEIGHTED_CORRESPONDENCE_NULL_COMPLETE_REVIEW_REQUIRED',observed_draws=1,null_draws=N_NULL,observed_primary_max=observed['max_ranking_score'],null_median_max=float(np.median(maxima)),null_95_percentile=float(np.quantile(maxima,.95)),null_max=max(maxima),primary_graph_p=p,eligible_modules=len(tests),calibrated_modules=len(sig),alpha=.05,smallest_possible_p=1/(N_NULL+1),median_null_alignment=float(np.median([r['alignment'] for r in null])),median_null_changed_slots=float(np.median([r['changed_slots'] for r in null])),minimum_null_changed_slots=min(r['changed_slots'] for r in null),independent_max_score_observed=observed['independent_max_score'],independent_max_score_null_median=float(np.median([r['independent_max_score'] for r in null])),conditional_on_frozen_graph=True,miRNA_in_primary=False,other_arms_inferential=False,biological_replication_claimed=False))
    z=obs[42];eligible={r['community'] for r in tests};nodes=[];strict=[]
    for i,r in enumerate(nr):
        if z[i] in eligible:nodes.append(dict(community=z[i],node_id=i,layer=r['layer'],hgnc_id=r['hgnc_id'],calibrated=z[i] in sig))
    for (u,v),h in zip(g.links,shared):
        if z[u]==z[v] and z[u] in eligible:strict.append(dict(community=z[u],hgnc_id=h,copd_node=u,luad_node=v,calibrated=z[u] in sig))
    B.csvwrite(loc/'observed_eligible_module_nodes.csv',nodes,['community','node_id','layer','hgnc_id','calibrated'])
    B.csvwrite(loc/'observed_eligible_shared_genes.csv',strict,['community','hgnc_id','copd_node','luad_node','calibrated'])
    np.savez_compressed(loc/'all_draw_partitions_and_slots.npz',draw=np.arange(N_NULL+1),partner_nodes=np.array([results[d]['partner_nodes'] for d in range(N_NULL+1)],dtype=np.int32),partition=np.array([results[d]['partition'] for d in range(N_NULL+1)],dtype=np.int32),observed_slot_anchor=np.array([u for u,v in g.links],dtype=np.int32))
    B.jwrite(out/'local_artifact_sha256.json',{x.name:B.sha(x) for x in sorted(loc.iterdir()) if x.is_file()})
    B.jwrite(loc/'source_provenance.json',{'step06a_run':str(pA),'step06b_run':str(pB),'step06c_run':str(pC)})
    pub=sorted(x for x in out.iterdir() if x.is_file());B.jwrite(out/'output_sha256.json',{x.name:B.sha(x) for x in pub})
    with zipfile.ZipFile(out/'Step06D_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as zf:
        for x in pub+[out/'output_sha256.json']:zf.write(x,x.name)
    print('Primary graph p:',p,'| calibrated modules:',len(sig),'/',len(tests),flush=True)
    print('Status: PRIMARY_WEIGHTED_CORRESPONDENCE_NULL_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step06D_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    parser=argparse.ArgumentParser()
    for name in ('step06a','step06b','step06c'):parser.add_argument('--'+name,required=True)
    parser.add_argument('--workers',type=int,default=min(4,os.cpu_count() or 1));parser.add_argument('--resume')
    args=parser.parse_args();require(1<=args.workers<=16,'workers must be between 1 and 16');run(args)
if __name__=='__main__':main()
