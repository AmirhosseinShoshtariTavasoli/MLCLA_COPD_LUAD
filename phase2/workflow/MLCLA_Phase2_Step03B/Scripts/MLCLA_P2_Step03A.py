"""Fresh multilayer development benchmark of adaptive and exact greedy optimizers."""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from itertools import combinations, product
from pathlib import Path
from statistics import mean, median, pstdev
import json
import math
import platform
import random
import sys
import time
import zipfile

sys.dont_write_bytecode=True
import MLCLA_P2_Step01 as audit
import MLCLA_P2_Step02 as step

ROOT=Path(__file__).resolve().parents[1]
SEEDS=(11,42,97)
SWEEPS=30
POLICIES=('greedy','uniform','adaptive')
REWARD=.25
PENALTY=.05
EXPLORATION=.10
NEW=1e-6
GROUPS=((72,90,66,84),(48,42,36,54),(60,45,57,51))
DEGREES=(18,9,15)
REV_SHA='750bb349c3d79d5cbe7befb4d770005498c3c6eca29547f0f65946a10d00e91f'


def generate(design,mu,rep):
    seed=1234567+100000*('aligned','partial','negative').index(design)+int(mu*100)*100+rep
    r=random.Random(seed)
    if design=='aligned':
        triples=[(a,a,a) for a in range(4) for _ in range(16)]
    elif design=='partial':
        triples=[(a,a,a) for a in range(4) for _ in range(8)]
        triples += [(a,(a+shift)%4,(a+2*shift)%4) for a in range(4) for shift in (1,2) for _ in range(4)]
    else:
        triples=list(product(range(4),repeat=3))
    r.shuffle(triples)
    records=[(l,f'T{i:03d}',t[l]) for i,t in enumerate(triples) for l in range(3)]
    for l,k in combinations(range(3),2):
        if design=='aligned':
            pairs=[(a,a) for a in range(4) for _ in range(4)]
        elif design=='partial':
            pairs=[(a,(a+s)%4) for a in range(4) for s in (0,1) for _ in range(2)]
        else:
            pairs=list(product(range(4),repeat=2))
        r.shuffle(pairs)
        for i,(a,b) in enumerate(pairs):
            base=f'P{l}{k}_{i:02d}'
            records.extend(((l,base,a),(k,base,b)))
    occupied=Counter((l,c) for l,n,c in records)
    for l,sizes in enumerate(GROUPS):
        for c,n in enumerate(sizes):
            for i in range(n-occupied[l,c]):
                records.append((l,f'U{l}_{c}_{i:03d}',c))
    r.shuffle(records)
    names=[f'{l}_{n}' for l,n,c in records]
    layers=[l for l,n,c in records]
    truth=[c for l,n,c in records]
    by_base=defaultdict(list)
    by_layer=defaultdict(list)
    by_block=defaultdict(list)
    for i,(l,n,c) in enumerate(records):
        by_base[n].append(i)
        by_layer[l].append(i)
        by_block[l,c].append(i)
    for l,sizes in enumerate(GROUPS):
        audit.check([len(by_block[l,c]) for c in range(4)]==list(sizes),'Planted block count')
    factors=[r.choice((.5,.8,1.,1.4,2.)) for _ in records]
    for ns in by_block.values():
        u=mean(factors[i] for i in ns)
        for i in ns:factors[i]/=u
    edges=[]
    for l,ns in by_layer.items():
        n=len(ns)
        deg=DEGREES[l]
        for a,b in combinations(ns,2):
            c,d=truth[a],truth[b]
            if c==d:
                prob=deg*(1-mu)/(GROUPS[l][c]-1)
            else:
                prob=.5*deg*mu*(1/(n-GROUPS[l][c])+1/(n-GROUPS[l][d]))
            prob=min(.95,prob*factors[a]*factors[b])
            if r.random()<prob:
                edges.append((a,b))
    ids=[tuple(v) for n,v in sorted(by_base.items()) if len(v)==3]
    links=[e for v in by_base.values() for e in combinations(v,2)]
    g=step.Graph(names,layers,edges,ids,links)
    audit.check(g.n==705 and len(ids)==64 and len(g.links)==240,'Wrong node/identity total')
    patterns=Counter(tuple(truth[i] for i in sorted(t,key=lambda i:layers[i])) for t in ids)
    diag=[patterns[(a,a,a)] for a in range(4)]
    audit.check(diag==[{'aligned':16,'partial':8,'negative':1}[design]]*4,'Wrong alignment pattern')
    if design=='negative':
        audit.check(len(patterns)==64 and max(patterns.values())==1,'Negative has repeated triplet group')
    if design=='partial':
        audit.check(Counter((layers[i],truth[i]) for triple in ids for i in triple)=={(l,a):16 for l in range(3) for a in range(4)},
                    'Partial truth unbalanced')
    mixing=[sum(layers[a]==l and truth[a]!=truth[b] for a,b in g.edges)/g.m[l] for l in range(3)]
    cv=[pstdev(g.degree[i] for i in by_layer[l])/mean(g.degree[i] for i in by_layer[l]) for l in range(3)]
    stats=dict(graph_seed=seed,graph_sha256=audit.sha(json.dumps([g.names,g.layers,g.edges,g.links,truth],
                       separators=(',',':')).encode()),nodes=g.n,intralayer_edges=len(g.edges),
               triple_ids=len(ids),pair_only_ids=48,identity_links=len(g.links),
               mixing0=mixing[0],mixing1=mixing[1],mixing2=mixing[2],
               degree_cv0=cv[0],degree_cv1=cv[1],degree_cv2=cv[2],
               planted_qualifying=4 if design!='negative' else 0)
    return g,truth,stats


def propose(candidates, previous, rng, policy):
    if policy=='uniform':
        return rng.choice(candidates),None
    audit.check(policy=='adaptive','Invalid stochastic policy')
    if previous is None:
        p={k:1/len(candidates) for k in candidates}
    else:
        p={k:previous.get(k,NEW) for k in candidates}
        s=sum(p.values())
        p={k:v/s for k,v in p.items()}
    w=[(1-EXPLORATION)*p[k]+EXPLORATION/len(candidates) for k in candidates]
    return rng.choices(candidates,weights=w,k=1)[0],p


def update(p,k,reward):
    if len(p)==1:return {k:1.}
    if reward:
        new={a:(1-REWARD)*v+REWARD*(a==k) for a,v in p.items()}
    else:
        new={a:(1-PENALTY)*v+(PENALTY/(len(p)-1) if a!=k else 0.) for a,v in p.items()}
    total=sum(new.values())
    return {a:v/total for a,v in new.items()}


def optimize(g,start,seed,policy,merge_enabled):
    st=step.State(g,start)
    rng_order=random.Random(seed)
    rng_action=random.Random(seed+100000)
    prob=[None]*g.n
    order=list(range(g.n))
    total_accepted=0
    total_proposed=0
    total_improvable=0
    total_improvement_missed=0
    trace=[]
    f=g.evaluate(st.labels)['objective']
    for sweep in range(1,SWEEPS+1):
        moved=0; merged=0; predicted=0.; improvable=0; missed=0
        rng_order.shuffle(order)
        for i in order:
            gains=st.gains(i)
            improvable+=max(gains.values())>step.EPS
            fresh=st.next
            # Keep singleton as a persistent symbolic action.
            options={-1 if k==fresh else k:v for k,v in gains.items()}
            if policy=='greedy':
                k=max(options,key=lambda k:(options[k],-(fresh if k==-1 else k)))
                p=None
            else:
                k,p=propose(sorted(options),prob[i],rng_action,policy)
            gain=options[k]
            reward=gain>step.EPS
            missed+=int(not reward and max(gains.values())>step.EPS)
            if policy=='adaptive':
                prob[i]=update(p,k,reward)
            if reward:
                st.move(i,fresh if k==-1 else k)
                moved+=1
                predicted+=gain
        if merge_enabled:
            used=set()
            for gain,a,b in st.merge_candidates():
                if a in used or b in used:
                    continue
                st.merge(a,b)
                used.update((a,b))
                predicted+=gain
                merged+=1
        new=g.evaluate(st.labels)['objective']
        audit.check(abs(new-f-predicted)<1e-9 and new>=f-step.EPS,'Objective gain discrepancy')
        trace.append(dict(sweep=sweep,node_visits=g.n,node_moves=moved,merges=merged,objective=new,
                          delta=new-f,calculated_gain=predicted,positive_move_available=improvable,
                          positive_move_missed=missed))
        total_accepted+=moved
        total_proposed+=g.n
        total_improvable+=improvable
        total_improvement_missed+=missed
        f=new
        if policy=='greedy' and not moved and not merged:
            break
    return st.labels,trace,dict(node_visits=total_proposed,accepted_moves=total_accepted,
        positive_move_available=total_improvable,positive_move_missed=total_improvement_missed,
        merge_count=sum(r['merges'] for r in trace),**st.residual())


def evaluate(g,labels,truth,design):
    d=g.evaluate(labels)
    t={i:f'GT_{v}' for i,v in enumerate(truth)}
    p=dict(enumerate(labels))
    layer_sets=audit.groups(dict(enumerate(g.layers)))
    d['layer_ARI']=mean(audit.ari(t,p,n) for n in layer_sets.values())
    if design=='negative':
        d.update(full_ARI='',matched_J25='',matched_J50='',matched_J75='')
    else:
        ids=dict(enumerate(g.ids))
        tc=audit.qualifies(audit.strict(t,ids)); pc=audit.qualifies(audit.strict(p,ids))
        audit.check(len(tc)==4,'Unexpected planted qualifying count')
        m=audit.compare(audit.groups(t),tc,audit.groups(p),pc)
        d['full_ARI']=audit.ari(t,p,t)
        d.update({f'matched_J{x}':sum(a['node_jaccard']>=x/100 for a in m) for x in (25,50,75)})
    return d


def summary(run_rows):
    metrics=('objective','mean_Q','pair_alignment','layer_ARI','qualifying','seconds','node_visits')
    result=[]
    graph_stats={}
    for design,mu in product(('aligned','partial','negative'),(.15,.35)):
        for policy,merge in product(POLICIES,(False,True)):
            rows=[r for r in run_rows if (r['design'],r['mu'],r['policy'],r['merge'])==(design,mu,policy,int(merge))]
            audit.check(len(rows)==9,'Incomplete condition')
            graphs=defaultdict(list)
            for r in rows:graphs[r['graph']].append(r)
            met=metrics if design=='negative' else metrics+('full_ARI','matched_J50','matched_J75')
            per_graph={g:{k:mean(r[k] for r in vals) for k in met} for g,vals in graphs.items()}
            for g,d in per_graph.items():graph_stats[g,policy,int(merge)]=d
            result.append(dict(design=design,mu=mu,policy=policy,merge=int(merge),graphs=len(graphs),runs=len(rows),
                **{'mean_'+k:mean(d[k] for d in per_graph.values()) for k in metrics},
                mean_full_ARI=mean(r['full_ARI'] for r in rows) if design!='negative' else '',
                matched_J50=sum(r['matched_J50'] for r in rows) if design!='negative' else '',
                possible_matches=4*len(rows) if design!='negative' else '',
                positive_runs=sum(r['qualifying']>0 for r in rows),
                positive_graphs=sum(any(x['qualifying']>0 for x in rs) for rs in graphs.values()),
                stationary_nodes=sum(r['improvable_nodes']==0 for r in rows),
                stationary_merges=sum(r['profitable_merges']==0 for r in rows)))
    paired=[]
    comparisons=[('adaptive_vs_greedy',('adaptive',1),('greedy',1)),
                 ('adaptive_vs_uniform',('adaptive',1),('uniform',1)),
                 ('adaptive_without_merges_vs_uniform',('adaptive',0),('uniform',0))]
    comparisons.extend((f'{p}_merge_effect',(p,1),(p,0)) for p in POLICIES)
    for name,left,right in comparisons:
        for scope in ('all','positive','aligned','partial','negative'):
            graphs=sorted({g for g,p,m in graph_stats if scope=='all' or
                    (scope=='positive' and not g.startswith('negative')) or g.startswith(scope)})
            for metric in ('objective','layer_ARI','qualifying','matched_J50'):
                if metric=='matched_J50':
                    gs=[g for g in graphs if not g.startswith('negative')]
                else:gs=graphs
                if not gs:continue
                deltas=[graph_stats[g,*left][metric]-graph_stats[g,*right][metric] for g in gs]
                paired.append(dict(comparison=name,scope=scope,metric=metric,graphs=len(gs),mean_delta=mean(deltas),
                    median_delta=median(deltas),wins=sum(d>1e-10 for d in deltas),
                    ties=sum(abs(d)<=1e-10 for d in deltas),losses=sum(d< -1e-10 for d in deltas)))
    return result,paired


def run():
    prev=ROOT/'Data'/'Step02_local_review.zip'
    audit.check(audit.sha(prev.read_bytes())==REV_SHA,'Step02 review differs')
    with zipfile.ZipFile(prev) as z:
        old=json.loads(z.read('summary.json'))
        for name,h in json.loads(z.read('output_sha256.json')).items():
            audit.check(audit.sha(z.read(name))==h,'Step02 review member failed digest')
    design_doc=ROOT/'Protocols'/'Step03A_design.txt'
    out=ROOT/'Results'/'Step03A'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    out.mkdir(parents=True,exist_ok=False)
    all_rows=[]; all_traces=[]; graph_rows=[]; assignments=[]; graph_truth=[]; edge_rows=[]
    for design,mu,rep in product(('aligned','partial','negative'),(.15,.35),range(1,4)):
        name=f'{design}_mu{mu:.2f}_{rep:02d}'
        g,truth,stats=generate(design,mu,rep)
        graph_rows.append(dict(graph=name,design=design,mu=mu,replicate=rep,**stats))
        graph_truth.extend(dict(graph=name,node=node,layer=l,truth_group=t) for node,l,t in zip(g.names,g.layers,truth))
        edge_rows.extend(dict(graph=name,source=g.names[a],target=g.names[b],type='intralayer') for a,b in g.edges)
        edge_rows.extend(dict(graph=name,source=g.names[a],target=g.names[b],type='identity') for a,b in g.links)
        start=step.identity_start(g)
        start_F=g.evaluate(start)['objective']
        for seed,policy,merge in product(SEEDS,POLICIES,(False,True)):
            t=time.perf_counter()
            lab,trace,diagnostics=optimize(g,start,seed,policy,merge)
            elapsed=time.perf_counter()-t
            prefix=dict(graph=name,design=design,mu=mu,replicate=rep,seed=seed,policy=policy,merge=int(merge))
            metrics=evaluate(g,lab,truth,design)
            all_rows.append(dict(**prefix,start_F=start_F,**metrics,**diagnostics,sweeps=len(trace),
                partition_sha256=audit.sha(json.dumps(step.canonical(lab),separators=(',',':')).encode()),seconds=elapsed))
            canon=step.canonical(lab)
            assignments.extend(dict(graph=name,seed=seed,policy=policy,merge=int(merge),node=node,community=k)
                               for node,k in zip(g.names,canon))
            all_traces.extend(dict(**prefix,**r) for r in trace)
        print(name,'complete |',len(all_rows),'/',18*len(SEEDS)*6,flush=True)
    by_condition,paired=summary(all_rows)
    audit.write(out,'graph_conditions.csv',graph_rows)
    audit.write(out,'graph_truth.csv',graph_truth)
    audit.write(out,'graph_edges.csv',edge_rows)
    audit.write(out,'assignments.csv',assignments)
    audit.write(out,'per_run.csv',all_rows)
    audit.write(out,'condition_summary.csv',by_condition)
    audit.write(out,'paired_graph_differences.csv',paired)
    audit.write(out,'optimization_trace.csv',all_traces)
    key=[r for r in paired if r['scope'] in ('all','positive') and r['metric'] in ('objective','matched_J50') and
                            r['comparison'] in ('adaptive_vs_greedy','adaptive_vs_uniform')]
    audit.store_json(out/'summary.json',dict(status='ADAPTIVE_ABLATION_COMPLETE_REVIEW_REQUIRED',
        step02_review_sha256=REV_SHA,step02_script_sha256=old['script_sha256'],python=platform.python_version(),
        script_sha256=audit.sha(Path(__file__).read_bytes()),objective_kernel_sha256=audit.sha(Path(step.__file__).read_bytes()),
        design_sha256=audit.sha(design_doc.read_bytes()),graphs=len(graph_rows),runs=len(all_rows),seeds=list(SEEDS),
        sweep_budget=SWEEPS,lambda_=step.COUPLING,reward=REWARD,penalty=PENALTY,exploration=EXPLORATION,
        paired_key=key,condition_summary=by_condition))
    audit.store_json(out/'output_sha256.json',{p.name:audit.sha(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    bundle=out/'Step03A_review_bundle.zip'
    with zipfile.ZipFile(bundle,'x',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.suffix in ('.csv','.json'):
                z.write(p,p.name)
    for row in key:
        if row['scope']==('all' if row['metric']=='objective' else 'positive'):
            print(row['comparison'],row['metric'],'median delta',round(row['median_delta'],6),
                  'W/T/L',row['wins'],row['ties'],row['losses'])
    print('Status: ADAPTIVE_ABLATION_COMPLETE_REVIEW_REQUIRED')
    print('Review:',bundle)


if __name__=='__main__':
    run()
