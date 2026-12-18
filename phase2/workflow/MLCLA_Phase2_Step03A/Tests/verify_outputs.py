"""Independently recompute published pilot metrics from the exported graphs and partitions.
Uses sklearn/scipy for ARI and one-to-one matching. Optional; primary analysis has no dependencies.
"""
from pathlib import Path
from collections import defaultdict, Counter
from itertools import combinations
from statistics import mean
import csv
import hashlib
import io
import json
import math
import sys
import zipfile

import numpy as np
from sklearn.metrics import adjusted_rand_score
from scipy.optimize import linear_sum_assignment

ROOT=Path(__file__).resolve().parents[1]
OUT=Path(sys.argv[1]) if len(sys.argv)>1 else sorted((ROOT/'Results'/'Step03A').glob('*/summary.json'))[-1].parent

def require(test,description):
    if not test:raise AssertionError(description)

def table(file):
    with (OUT/file).open(encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)

def close(x,y):
    require(math.isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-10),f'mismatch {x} vs {y}')

with zipfile.ZipFile(OUT/'Step03A_review_bundle.zip') as archive:
    for name,h in json.loads(archive.read('output_sha256.json')).items():
        require(hashlib.sha256(archive.read(name)).hexdigest()==h,f'hash {name}')

graphs=defaultdict(list)
for r in table('graph_truth.csv'):graphs[r['graph']].append(r)
edges=defaultdict(list)
for r in table('graph_edges.csv'):edges[r['graph']].append(r)
parts=defaultdict(list)
for r in table('assignments.csv'):
    parts[tuple(r[k] for k in ('graph','seed','policy','merge'))].append(r)
graph_meta={r['graph']:r for r in table('graph_conditions.csv')}

def group_sets(values):
    out=defaultdict(set)
    for n,label in values.items():out[label].add(n)
    return out

n=0
for row in table('per_run.csv'):
    graph=row['graph']
    tr={r['node']:r['truth_group'] for r in graphs[graph]}
    lay={r['node']:r['layer'] for r in graphs[graph]}
    lab={r['node']:int(r['community']) for r in parts[tuple(row[k] for k in ('graph','seed','policy','merge'))]}
    require(set(lab)==set(tr),'node universe')
    names=list(tr)
    indices={v:i for i,v in enumerate(names)}
    layer=[int(lay[v]) for v in names]
    truth=[int(tr[v]) for v in names]
    require(hashlib.sha256(json.dumps([lab[v] for v in names],separators=(',',':')).encode()).hexdigest()==row['partition_sha256'],'partition hash')
    groups=defaultdict(list)
    for v in names:
        groups[v.split('_',1)[1]].append(v)
    # Node labels contain a prefix and an identifier. Extract true triple groups and valid coupling edges.
    ids=[v for v in groups.values() if len(v)==3]
    intra=[e for e in edges[graph] if e['type']=='intralayer']
    link=[e for e in edges[graph] if e['type']=='identity']
    for trp in ids:
        require({lay[v] for v in trp}=={'0','1','2'},'triple coverage')
    # Independently validate the exact graph fingerprint using exported row order.
    vert=lambda a,b:tuple(sorted((indices[a],indices[b])))
    ll=sorted(vert(e['source'],e['target']) for e in link)
    ee=sorted(vert(e['source'],e['target']) for e in intra)
    graph_digest=hashlib.sha256(json.dumps([names,layer,ee,ll,truth],separators=(',',':')).encode()).hexdigest()
    require(graph_digest==graph_meta[graph]['graph_sha256'],'graph fingerprint')
    scores=[]
    ari=[]
    for l in ('0','1','2'):
        nodes=[v for v in names if lay[v]==l]
        e=[(r['source'],r['target']) for r in intra if lay[r['source']]==l]
        # Independent undirected weighted degree-volume formula.
        vol=Counter()
        for a,b in e:
            vol[lab[a]]+=1;vol[lab[b]]+=1
        scores.append((sum(lab[a]==lab[b] for a,b in e)-sum(k*k/(4*len(e)) for k in vol.values()))/len(e))
        ari.append(adjusted_rand_score([tr[v] for v in nodes],[lab[v] for v in nodes]))
    align=sum(lab[a]==lab[b] for trip in ids for a,b in combinations(trip,2))/(3*len(ids))
    q=mean(scores)
    close(q,row['mean_Q']);close(align,row['pair_alignment']);close(q+.1*align,row['objective'])
    close(mean(ari),row['layer_ARI'])
    pred_counts=Counter(lab[a] for a,b,c in ids if lab[a]==lab[b]==lab[c])
    close(sum(v>=5 for v in pred_counts.values()),row['qualifying'])
    close(sum(pred_counts.values()),row['strict_ids'])
    tc=Counter(tr[a] for a,b,c in ids if tr[a]==tr[b]==tr[c])
    if row['design']=='negative':
        require(not row['full_ARI'] and not row['matched_J50'],'no global negative truth score')
        require(max(tc.values(),default=0)<5,'negative truth eligibility')
    else:
        close(adjusted_rand_score([tr[v] for v in names],[lab[v] for v in names]),row['full_ARI'])
        gs,ps=group_sets(tr),group_sets(lab)
        good=[v for k,v in ps.items() if pred_counts[k]>=5]
        for j in (25,50,75):
            if good:
                matrix=np.array([[len(x&y)/len(x|y) for y in gs.values()] for x in good])
                a,b=linear_sum_assignment(matrix,maximize=True)
                count=int(sum(matrix[a,b]>=j/100))
            else:count=0
            close(count,row[f'matched_J{j}'])
    n+=1
require(n==324,'incomplete run count')
print('Independent recomputation passed for',n,'partitions and 18 graphs.')
