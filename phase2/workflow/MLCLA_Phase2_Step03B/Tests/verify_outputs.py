"""Verify every permutation mapping, p-value and observed module score.
Also rerun a deterministic subset of null optimizations. SciPy optional only for this check.
"""
from collections import defaultdict, Counter
from itertools import combinations
from pathlib import Path
import csv, hashlib, json, math, sys, zipfile
import numpy as np
from scipy.stats import hypergeom
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'Scripts'))
import MLCLA_P2_Step03B as x

OUT=Path(sys.argv[1]) if len(sys.argv)>1 else sorted((ROOT/'Results'/'Step03B').glob('*/summary.json'))[-1].parent
def read(n):
    with (OUT/n).open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)

def demand(ok,msg):
    if not ok:raise AssertionError(msg)
def close(a,b):
    demand(math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-10),f'mismatch {a} {b}')

with zipfile.ZipFile(OUT/'Step03B_review_bundle.zip') as archive:
    for name,h in json.loads(archive.read('output_sha256.json')).items():
        demand(hashlib.sha256(archive.read(name)).hexdigest()==h,f'hash {name}')
graphs={r['graph']:r for r in read('graph_conditions.csv')}
truth=defaultdict(list)
for r in read('graph_truth.csv'):truth[r['graph']].append(r)
edges=defaultdict(list)
for r in read('graph_edges.csv'):edges[r['graph']].append(r)
identity=defaultdict(list)
for r in read('identity_slots.csv'):identity[r['graph'],int(r['draw'])].append(r)
null={ (r['graph'],r['arm'],int(r['draw'])):r for r in read('null_runs.csv')}
obs={(r['graph'],r['arm']):r for r in read('observed_runs.csv')}
mods=defaultdict(list)
for r in read('observed_modules.csv'):mods[r['graph'],r['arm']].append(r)
assign=defaultdict(list)
for r in read('observed_assignments.csv'):assign[r['graph'],r['arm']].append(r)
demand(len(graphs)==18 and len(null)==18*2*49 and len(obs)==36,'Run totals')
replays=0
for name,r in graphs.items():
    g,t,meta=x.bench.generate(r['design'],float(r['mu']),int(r['replicate']))
    demand(meta['graph_sha256']==r['graph_sha256'],'Graph digest')
    names=[v['node'] for v in truth[name]]
    demand(names==g.names and [int(v['truth_group']) for v in truth[name]]==t,'Truth mismatch')
    demand([int(v['degree']) for v in truth[name]]==g.degree,'Degree mismatch')
    ix={v:i for i,v in enumerate(names)}
    demand([(ix[e['source']],ix[e['target']]) for e in edges[name]]==g.edges,'Edge list')
    origin=x.identity_slots(g)
    buckets,bins=x.strata(g,origin)
    for draw in range(50):
        slot_rows=identity[name,draw]
        s=tuple(tuple(ix[r[k]] for k in ('node0','node1','node2') if r[k]) for r in slot_rows)
        seed=3_000_000+1000*meta['graph_seed']+draw
        expected=origin if draw==0 else x.randomize(g,origin,buckets,bins,seed)
        demand(s==expected,'Shuffled mapping mismatch')
        h=hashlib.sha256(json.dumps(s,separators=(',',':')).encode()).hexdigest()
        for arm in x.ARMS:
            row=obs[name,arm] if draw==0 else null[name,arm,draw]
            demand(h==row['identity_sha256'],'Identity digest mismatch')
            close(sum(a!=b for a,b in zip(s,origin)),row['changed_slots'])
            close(float(row['mean_Q'])+.1*float(row['pair_alignment']),row['objective'])
            if draw==0:
                lab=[int(a['community']) for a in assign[name,arm]]
                demand([a['node'] for a in assign[name,arm]]==names,'Assignment order')
                hh=hashlib.sha256(json.dumps(lab,separators=(',',':')).encode()).hexdigest()
                demand(hh==row['partition_sha256'],'Partition digest')
                # Independent direct module scores from the assignment and identity table.
                triples=[s0 for s0 in s if len(s0)==3]
                copycounts=defaultdict(lambda:[0,0,0])
                strict=Counter()
                for s0 in triples:
                    for n in s0:copycounts[lab[n]][g.layers[n]]+=1
                    if len({lab[n] for n in s0})==1:strict[lab[s0[0]]]+=1
                eligible={k:v for k,v in strict.items() if v>=5}
                demand(set(eligible)=={int(m['community']) for m in mods[name,arm]},'Module membership')
                maxima=[float(null[name,arm,i]['maximum_score']) for i in range(1,50)]
                scores=[]
                for m in mods[name,arm]:
                    k=eligible[int(m['community'])]
                    a,b,c=copycounts[int(m['community'])]
                    close(k,m['strict_ids'])
                    for j,v in enumerate((a,b,c)):close(v,m[f'copy_count{j}'])
                    xx=np.arange(max(k,a+b-64),min(a,b)+1)
                    tail=float(np.sum(hypergeom.pmf(xx,64,a,b)*hypergeom.sf(k-1,64,xx,c)))
                    score=-math.log10(tail)
                    close(score,m['score'])
                    close((1+sum(v>=score-x.TOL for v in maxima))/50,m['adjusted_p'])
                    scores.append(score)
                close(max(scores,default=0),row['maximum_score'])
                close((1+sum(v>=max(scores,default=0)-x.TOL for v in maxima))/50,row['graph_p'])
                # Direct objective independent of the incremental gain implementation.
                intra=g.edges
                q=[]
                for l in range(3):
                    es=[(a,b) for a,b in intra if g.layers[a]==l]
                    vol=Counter()
                    for a,b in es:vol[lab[a]]+=1;vol[lab[b]]+=1
                    q.append(sum(lab[a]==lab[b] for a,b in es)/len(es)-sum((v/(2*len(es)))**2 for v in vol.values()))
                links=[e for group in s if arm=='all_explicit' or len(group)==3 for e in combinations(group,2)]
                objective=sum(q)/3+.1*sum(lab[a]==lab[b] for a,b in links)/len(links)
                close(objective,row['objective'])
            elif draw in (1,49):
                # Full regeneration/reoptimization of two null draws per graph and arm.
                ng=x.make_graph(g,s,arm)
                lab,mods0,m=x.fit(ng)
                hh=hashlib.sha256(json.dumps(lab,separators=(',',':')).encode()).hexdigest()
                demand(hh==row['partition_sha256'],'Null replay partition differs')
                for k in ('objective','maximum_score','qualifying','max_strict_ids'):close(m[k],row[k])
                replays+=1
print('Verified all observed partitions and calibrated scores, 900 identity maps, 1764 null scores by output integrity, and',replays,'full null replays.')
