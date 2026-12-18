"""Recompute observed scores and p-values independently; replay two null draws.
Uses NumPy and SciPy only for this optional check.
"""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import csv, hashlib, json, math, sys, zipfile
import numpy as np
from scipy.stats import hypergeom
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'Scripts'))
import MLCLA_P2_Step03C as x

OUT=Path(sys.argv[1]) if len(sys.argv)>1 else sorted((ROOT/'Results'/'Step03C').glob('*/summary.json'))[-1].parent
def read(n):
    with (OUT/n).open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)

def demand(ok,msg):
    if not ok:raise AssertionError(msg)

def close(a,b):
    demand(math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-10),f'mismatch {a} {b}')

with zipfile.ZipFile(OUT/'Step03C_review_bundle.zip') as archive:
    for name,h in json.loads(archive.read('output_sha256.json')).items():
        demand(hashlib.sha256(archive.read(name)).hexdigest()==h,f'hash {name}')
x.verify_inputs()
x.init_worker()
g,slots,buckets,bins=x.STATE
ix={n:i for i,n in enumerate(g.names)}
identity=defaultdict(list)
for r in read('identity_slots.csv'):identity[int(r['draw'])].append(r)
null={(int(r['draw']),r['arm']):r for r in read('null_runs.csv')}
obs={(r['arm'],int(r['seed'])):r for r in read('observed_runs.csv')}
mods=defaultdict(list)
for r in read('observed_modules.csv'):mods[r['arm'],int(r['seed'])].append(r)
assign=defaultdict(list)
for r in read('observed_assignments.csv'):assign[r['arm'],int(r['seed'])].append(r)
demand(len(null)==198 and len(obs)==6,'Run totals')
joint=[max(float(null[d,a]['maximum_score']) for a in x.ARMS) for d in range(1,100)]
maxima=list(read('null_maxima.csv'))
for i,r in enumerate(maxima):
    close(r['draw'],i+1)
    close(r['max_joint'],joint[i])
    for arm in x.ARMS:close(r['max_'+arm],null[i+1,arm]['maximum_score'])
for draw in range(100):
    s=tuple(tuple(ix[r[k]] for k in ('node0','node1','node2') if r[k]) for r in identity[draw])
    expected=slots if draw==0 else x.cal.randomize(g,slots,buckets,bins,x.NULL_SEED+draw)
    demand(s==expected,'Shuffled mapping mismatch')
    h=hashlib.sha256(json.dumps(s,separators=(',',':')).encode()).hexdigest()
    for arm in x.ARMS:
        if draw==0:
            for seed in (x.PRIMARY,*x.OTHER_SEEDS):
                row=obs[arm,seed]
                demand(h==row['identity_sha256'],'Observed identity digest')
                lab=[int(a['community']) for a in assign[arm,seed]]
                demand([a['node'] for a in assign[arm,seed]]==g.names,'Assignment order')
                hh=hashlib.sha256(json.dumps(lab,separators=(',',':')).encode()).hexdigest()
                demand(hh==row['partition_sha256'],'Partition digest')
                # Direct scores from exported assignment and explicit identity slots.
                triples=[s0 for s0 in s if len(s0)==3]
                copycounts=defaultdict(lambda:[0,0,0]);strict=Counter()
                for s0 in triples:
                    for n in s0:copycounts[lab[n]][g.layers[n]]+=1
                    if len({lab[n] for n in s0})==1:strict[lab[s0[0]]]+=1
                eligible={k:v for k,v in strict.items() if v>=5}
                demand(set(eligible)=={int(m['community']) for m in mods[arm,seed]},'Module membership')
                scores=[]
                for m in mods[arm,seed]:
                    community=int(m['community'])
                    k=eligible[community];a,b,c=copycounts[community]
                    close(k,m['strict_ids'])
                    for j,v in enumerate((a,b,c)):close(v,m[f'copy_count{j}'])
                    xx=np.arange(max(k,a+b-150),min(a,b)+1)
                    tail=float(np.sum(hypergeom.pmf(xx,150,a,b)*hypergeom.sf(k-1,150,xx,c)))
                    score=-math.log10(tail)
                    close(score,m['score'])
                    if seed==x.PRIMARY:
                        p=(1+sum(v>=score-x.cal.TOL for v in joint))/100
                        close(p,m['p_joint'])
                        close(int(p<=.05),m['calibrated'])
                    else:demand(not m['p_joint'],'Additional seed incorrectly tested')
                    scores.append(score)
                close(max(scores,default=0),row['maximum_score'])
                if seed==x.PRIMARY:
                    close((1+sum(v>=max(scores,default=0)-x.cal.TOL for v in joint))/100,row['p_joint_max'])
                else:demand(not row['p_joint_max'],'Additional seed incorrectly tested')
                q=[]
                for l in range(3):
                    es=[(a,b) for a,b in g.edges if g.layers[a]==l]
                    vol=Counter()
                    for a,b in es:vol[lab[a]]+=1;vol[lab[b]]+=1
                    q.append(sum(lab[a]==lab[b] for a,b in es)/len(es)-sum((v/(2*len(es)))**2 for v in vol.values()))
                links=[e for group in s if arm=='all_explicit' or len(group)==3 for e in combinations(group,2)]
                objective=sum(q)/3+.1*sum(lab[a]==lab[b] for a,b in links)/len(links)
                close(objective,row['objective'])
        else:
            row=null[draw,arm]
            demand(h==row['identity_sha256'],'Null digest mismatch')
            close(sum(a!=b for a,b in zip(s,slots)),row['changed_slots'])
            close(float(row['mean_Q'])+.1*float(row['pair_alignment']),row['objective'])
            if draw in (1,99):
                ng=x.graph_for(g,s,arm)
                lab,mods0,m=x.fit(ng,42)
                hh=hashlib.sha256(json.dumps(lab,separators=(',',':')).encode()).hexdigest()
                demand(hh==row['partition_sha256'],'Null replay partition differs')
                for k in ('objective','maximum_score','qualifying','max_strict_ids'):close(m[k],row[k])
p= (1+sum(v>=max(float(obs[a,42]['maximum_score']) for a in x.ARMS)-x.cal.TOL for v in joint))/100
close(p,json.loads((OUT/'summary.json').read_text())['primary_p_joint'])
print('Verified six observed partitions, 100 identity mappings, 198 null scores by integrity and four full null replays.')
