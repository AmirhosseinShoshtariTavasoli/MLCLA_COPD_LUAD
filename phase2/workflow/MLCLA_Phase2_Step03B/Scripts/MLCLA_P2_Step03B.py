"""Full-pipeline conditional identity permutation on fresh synthetic networks."""
from bisect import bisect_left
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
from statistics import mean, median
import argparse
import json
import math
import os
import platform
import random
import sys
import time
import zipfile

sys.dont_write_bytecode=True
import MLCLA_P2_Step01 as audit
import MLCLA_P2_Step02 as step
import MLCLA_P2_Step03A as bench

ROOT=Path(__file__).resolve().parents[1]
PREV_SHA='5d3ea1fec4e9bde52e16fdcf092f83332a67f4cd599e8b842cd7612f397ec875'
ARMS=('all3_only','all_explicit')
B=49
ALPHA=.05
SEED=42
TOL=1e-10
DESIGNS=('aligned','partial','negative')


def identity_slots(graph):
    c=defaultdict(list)
    for i,k in enumerate(step.identity_start(graph)):
        c[k].append(i)
    slots=tuple(sorted(tuple(sorted(nodes,key=lambda n:graph.layers[n])) for nodes in c.values() if len(nodes)>1))
    audit.check(sum(len(s)==3 for s in slots)==len(graph.ids),'Identity triple count')
    audit.check(set(e for s in slots for e in combinations(sorted(s),2))==set(graph.links),'Invalid identity components')
    audit.check(all(len(set(graph.layers[n] for n in s))==len(s) for s in slots),'Duplicate layer')
    return slots


def strata(graph,slots):
    patterns=defaultdict(list)
    for slot,s in enumerate(slots):
        patterns[tuple(graph.layers[n] for n in s)].append(slot)
    buckets={}; slot_bins={}
    for pattern,choices in sorted(patterns.items()):
        for j,layer in enumerate(pattern):
            ds=sorted(graph.degree[slots[i][j]] for i in choices)
            # Inclusive cutpoints, ties stay together. The maximum is in the last bin.
            cuts=[ds[math.ceil(len(ds)*k/3)-1] for k in (1,2)]
            for i in choices:
                n=slots[i][j]
                b=bisect_left(cuts,graph.degree[n])
                slot_bins[i,j]=b
                if j>0:
                    buckets.setdefault((pattern,layer,b),[]).append((i,j))
    return buckets,slot_bins


def randomize(graph,slots,buckets,bins,seed):
    r=random.Random(seed)
    result=[list(s) for s in slots]
    node_to_position={n:(i,j) for i,s in enumerate(slots) for j,n in enumerate(s)}
    for _,pos in sorted(buckets.items()):
        values=[slots[i][j] for i,j in pos]
        r.shuffle(values)
        for (i,j),n in zip(pos,values):
            result[i][j]=n
    result=tuple(tuple(s) for s in result)
    audit.check(len(set(n for s in result for n in s))==sum(map(len,slots)), 'Reused identity node')
    for i,(before,after) in enumerate(zip(slots,result)):
        audit.check(before[0]==after[0],'Anchor changed')
        audit.check(tuple(graph.layers[n] for n in before)==tuple(graph.layers[n] for n in after),'Coverage changed')
        for j,n in enumerate(after):
            audit.check(bins[i,j]==bins[node_to_position[n]],'Degree bin changed')
            audit.check(tuple(graph.layers[v] for v in slots[node_to_position[n][0]])==tuple(graph.layers[v] for v in before),
                        'Coverage class changed')
    return result


def make_graph(original,slots,arm):
    ids=[s for s in slots if len(s)==3]
    links=[e for s in slots for e in combinations(s,2)]
    g=step.Graph(original.names,original.layers,original.edges,ids,links)
    audit.check(g.degree==original.degree and g.edges==original.edges and g.m==original.m,'Intralayer graph changed')
    if arm=='all_explicit':
        g.coupling=list(g.links)
        g.cross=[[] for _ in range(g.n)]
        for a,b in g.coupling:
            g.cross[a].append(b)
            g.cross[b].append(a)
        g.w=step.COUPLING/len(g.coupling)
    else:audit.check(arm=='all3_only','Invalid coupling arm')
    audit.check(len(g.coupling)==(192 if arm=='all3_only' else 240),'Wrong pair count')
    return g


@lru_cache(maxsize=100000)
def overlap_tail(n,a,b,c,k):
    """Exact rational-count construction of an unconditioned triple intersection tail."""
    a,b,c=sorted((a,b,c))
    audit.check(0<=k<=a<=b<=c<=n,'Impossible overlap')
    if k==0:return 1.
    total=math.comb(n,b)*math.comb(n,c)
    result=0
    for x in range(max(k,a+b-n),min(a,b)+1):
        ways1=math.comb(a,x)*math.comb(n-a,b-x)
        ways2=sum(math.comb(x,y)*math.comb(n-x,c-y)
                  for y in range(max(k,c+x-n),min(c,x)+1))
        result+=ways1*ways2
    p=result/total
    audit.check(0<p<=1,'Invalid exact overlap tail')
    return p


def module_stats(g,labels):
    triple=Counter()
    counts=defaultdict(lambda:[0,0,0])
    sizes=defaultdict(lambda:[0,0,0])
    n=len(g.ids)
    for i,c in enumerate(labels):
        sizes[c][g.layers[i]]+=1
    for t in g.ids:
        for i in t:counts[labels[i]][g.layers[i]]+=1
        if len(set(labels[i] for i in t))==1:
            triple[labels[t[0]]]+=1
    out=[]
    for c,k in sorted(triple.items()):
        if k<5:continue
        a,b,d=counts[c]
        p=overlap_tail(n,a,b,d,k)
        out.append(dict(community=c,strict_ids=k,copy_count0=a,copy_count1=b,copy_count2=d,
                        size0=sizes[c][0],size1=sizes[c][1],size2=sizes[c][2],
                        raw_tail_for_ranking=p,score=-math.log10(p)))
    return out


def maximum(modules):
    return max((r['score'] for r in modules),default=0.)


def permutation_p(obs,null):
    return (1+sum(x>=obs-TOL for x in null))/(len(null)+1)


def fit(g):
    lab,trace,d=bench.optimize(g,step.identity_start(g),SEED,'greedy',True)
    lab=step.canonical(lab)
    q=g.evaluate(lab)
    audit.close(trace[-1]['objective'],q['objective'])
    all_align=sum(lab[a]==lab[b] for a,b in g.links)/len(g.links)
    triple_align=sum(lab[a]==lab[b] for s in g.ids for a,b in combinations(s,2))/(3*len(g.ids))
    modules=module_stats(g,lab)
    audit.check(q['qualifying']==len(modules),'Eligibility differs')
    return lab,modules,dict(**q,all_explicit_alignment=all_align,all3_alignment=triple_align,
                          maximum_score=maximum(modules),sweeps=len(trace),
                          **d)


def recover(g,lab,truth,design,modules,calibrated):
    t={i:f'GT_{v}' for i,v in enumerate(truth)}; p=dict(enumerate(lab))
    layers=audit.groups(dict(enumerate(g.layers)))
    v=dict(layer_ARI=mean(audit.ari(t,p,n) for n in layers.values()))
    if design=='negative':
        return dict(**v,full_ARI='',matched_raw_J50='',matched_calibrated_J50='')
    ids=dict(enumerate(g.ids))
    gt=audit.groups(t); pr=audit.groups(p)
    tc=audit.qualifies(audit.strict(t,ids))
    audit.check(len(tc)==4,'Invalid positive truth')
    pc=audit.qualifies(audit.strict(p,ids))
    eligible={r['community'] for r in modules if r['adjusted_p']<=ALPHA}
    calibrated_pc={k:x for k,x in pc.items() if k in eligible}
    audit.check(len(calibrated_pc)==calibrated,'Calibrated count mismatch')
    r0=audit.compare(gt,tc,pr,pc)
    r1=audit.compare(gt,tc,pr,calibrated_pc)
    return dict(**v,full_ARI=audit.ari(t,p,t),matched_raw_J50=sum(r['node_jaccard']>=.5 for r in r0),
                matched_calibrated_J50=sum(r['node_jaccard']>=.5 for r in r1))


def task(args):
    design,mu,rep=args
    name=f'{design}_mu{mu:.2f}_{rep:03d}'
    start=time.perf_counter()
    original,truth,meta=bench.generate(design,mu,rep)
    slots=identity_slots(original)
    buckets,bins=strata(original,slots)
    prefix=dict(graph=name,design=design,mu=mu,replicate=rep)
    null=[]; observed={}; mods=[]; stats=[]; ass=[]; mapping=[]
    graph_row=dict(**prefix,**meta,movable_strata=len(buckets),
                   singleton_strata=sum(len(v)==1 for v in buckets.values()),
                   nonanchor_slots=sum(map(len,buckets.values())),
                   shuffleable_slots=sum(len(v) for v in buckets.values() if len(v)>1))
    for draw in range(B+1):
        seed=3_000_000+1000*meta['graph_seed']+draw
        s=slots if draw==0 else randomize(original,slots,buckets,bins,seed)
        digest=audit.sha(json.dumps(s,separators=(',',':')).encode())
        changed=sum(a!=b for a,b in zip(s,slots))
        # Save full identity slots, once per draw and shared across arms.
        for i,t in enumerate(s):
            mapping.append(dict(graph=name,draw=draw,slot=i,coverage=''.join(str(original.layers[n]) for n in t),
                node0=original.names[t[0]],node1=original.names[t[1]],node2=original.names[t[2]] if len(t)==3 else ''))
        for arm in ARMS:
            g=make_graph(original,s,arm)
            t0=time.perf_counter()
            lab,modules,metrics=fit(g)
            elapsed=time.perf_counter()-t0
            row=dict(**prefix,arm=arm,draw=draw,null_seed=seed,identity_sha256=digest,changed_slots=changed,
                     coupling_pairs=len(g.coupling),partition_sha256=audit.sha(json.dumps(lab,separators=(',',':')).encode()),
                     **metrics,seconds=elapsed)
            if draw==0:
                observed[arm]=(g,lab,modules,row)
                ass.extend(dict(graph=name,arm=arm,node=node,community=k) for node,k in zip(g.names,lab))
            else:
                null.append(row)
    for arm in ARMS:
        g,lab,modules,row=observed[arm]
        nmax=[x['maximum_score'] for x in null if x['arm']==arm]
        audit.check(len(nmax)==B,'Incomplete null arm')
        p=permutation_p(row['maximum_score'],nmax)
        bonus=0
        for r in modules:
            q=permutation_p(r['score'],nmax)
            r['adjusted_p']=q
            bonus+=q<=ALPHA
            mods.append(dict(**prefix,arm=arm,**r))
        audit.check((bonus>0)==(p<=ALPHA and bool(modules)),'Maximum-based test inconsistency')
        stats.append(dict(**row,raw_positive=int(bool(modules)),graph_p=p,calibrated_positive=int(bonus>0),
                   calibrated_qualifying=bonus,null_mean_max_score=mean(nmax),null_median_max_score=median(nmax),
                   null_positive_draws=sum(x['qualifying']>0 for x in null if x['arm']==arm),
                   min_changed_slots=min(x['changed_slots'] for x in null if x['arm']==arm),
                   **recover(g,lab,truth,design,modules,bonus)))
    truth_rows=[dict(graph=name,node=node,layer=l,truth_group=t,degree=d) for node,l,t,d in
                zip(original.names,original.layers,truth,original.degree)]
    edges=[dict(graph=name,source=original.names[a],target=original.names[b]) for a,b in original.edges]
    strata_rows=[dict(graph=name,slot=i,layer=original.layers[n],position=j,node=original.names[n],degree=original.degree[n],
                       degree_bin=bins[i,j],anchor=int(j==0)) for i,t in enumerate(slots) for j,n in enumerate(t)]
    return dict(name=name,graph=graph_row,null=null,observed=stats,modules=mods,assignments=ass,mapping=mapping,
                truth=truth_rows,edges=edges,strata=strata_rows,elapsed=time.perf_counter()-start)


def aggregate(rows):
    out=[]
    for arm,design,mu in product(ARMS,DESIGNS,('all',.15,.35)):
        subset=[r for r in rows if r['arm']==arm and r['design']==design and (mu=='all' or r['mu']==mu)]
        audit.check(len(subset)==(6 if mu=='all' else 3),'Incomplete design')
        pos=design!='negative'
        out.append(dict(arm=arm,design=design,mu=mu,graphs=len(subset),raw_positive=sum(r['raw_positive'] for r in subset),
                        calibrated_positive=sum(r['calibrated_positive'] for r in subset),
                        raw_modules=sum(r['qualifying'] for r in subset),
                        calibrated_modules=sum(r['calibrated_qualifying'] for r in subset),
                        matched_raw_J50=sum(r['matched_raw_J50'] for r in subset) if pos else '',
                        matched_calibrated_J50=sum(r['matched_calibrated_J50'] for r in subset) if pos else '',
                        possible_matches=4*len(subset) if pos else '',mean_layer_ARI=mean(r['layer_ARI'] for r in subset),
                        median_graph_p=median(r['graph_p'] for r in subset),
                        mean_null_positive_draws=mean(r['null_positive_draws'] for r in subset)))
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=min(4,os.cpu_count() or 1))
    args=parser.parse_args()
    audit.check(1<=args.workers<=16,'Choose 1 to 16 workers')
    prev=ROOT/'Data'/'Step03A_local_review.zip'
    audit.check(audit.sha(prev.read_bytes())==PREV_SHA,'Step03A review differs')
    with zipfile.ZipFile(prev) as z:
        old=json.loads(z.read('summary.json'))
        for n,h in json.loads(z.read('output_sha256.json')).items():
            audit.check(audit.sha(z.read(n))==h,'Step03A member digest mismatch')
    old_graphs={int(x['graph_seed']) for x in audit.rows(zipfile.ZipFile(prev),'graph_conditions.csv')}
    tasks=list(product(DESIGNS,(.15,.35),range(101,104)))
    out=ROOT/'Results'/'Step03B'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    out.mkdir(parents=True,exist_ok=False)
    results={}
    if args.workers==1:
        for t in tasks:
            r=task(t);results[t]=r
            print(r['name'],'complete |',len(results),'/',len(tasks),'graphs',flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures={pool.submit(task,t):t for t in tasks}
            for f in as_completed(futures):
                r=f.result();results[futures[f]]=r
                print(r['name'],'complete |',len(results),'/',len(tasks),'graphs',flush=True)
    graphs=[results[t]['graph'] for t in tasks]
    audit.check(len({g['graph_seed'] for g in graphs})==18 and not (set(g['graph_seed'] for g in graphs)&old_graphs),
                'Graph seed collision with Step03A')
    audit.write(out,'graph_conditions.csv',graphs)
    tables={'null':'null_runs.csv','observed':'observed_runs.csv','modules':'observed_modules.csv',
            'assignments':'observed_assignments.csv','mapping':'identity_slots.csv','truth':'graph_truth.csv',
            'edges':'graph_edges.csv','strata':'degree_strata.csv'}
    for key,filename in tables.items():
        rows=[r for t in tasks for r in results[t][key]]
        audit.write(out,filename,rows)
    rows=[r for t in tasks for r in results[t]['observed']]
    condensed=aggregate(rows)
    audit.write(out,'calibration_summary.csv',condensed)
    summary=dict(status='IDENTITY_NULL_CALIBRATION_COMPLETE_REVIEW_REQUIRED',
                 step03A_review_sha256=PREV_SHA,script_sha256=audit.sha(Path(__file__).read_bytes()),
                 generator_sha256=audit.sha(Path(bench.__file__).read_bytes()),
                 objective_kernel_sha256=audit.sha(Path(step.__file__).read_bytes()),
                 design_sha256=audit.sha((ROOT/'Protocols'/'Step03B_design.txt').read_bytes()),
                 python=platform.python_version(),workers=args.workers,graphs=18,arms=list(ARMS),null_draws=B,
                 total_optimizations=len(rows)*(B+1),alpha=ALPHA,lambda_=step.COUPLING,optimizer_seed=SEED,
                 optimizer_sweeps=bench.SWEEPS,calibration=condensed)
    audit.store_json(out/'summary.json',summary)
    audit.store_json(out/'output_sha256.json',{p.name:audit.sha(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    bundle=out/'Step03B_review_bundle.zip'
    with zipfile.ZipFile(bundle,'x',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.suffix in ('.csv','.json'):
                z.write(p,p.name)
    for r in condensed:
        if r['mu']=='all':
            print(r['arm'],r['design'],'raw',r['raw_positive'],'/',r['graphs'],
                  'calibrated',r['calibrated_positive'],'/',r['graphs'])
    print('Status:',summary['status'])
    print('Review:',bundle)


if __name__=='__main__':
    main()
