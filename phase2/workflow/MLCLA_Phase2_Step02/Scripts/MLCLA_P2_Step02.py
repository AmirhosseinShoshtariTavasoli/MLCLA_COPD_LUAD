"""Objective audit and conventional improvement control for MLCLA-Net.
Requires Python 3.10+ standard library only. Does not execute Phase 1 code.
"""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from itertools import combinations, product
from pathlib import Path
from statistics import mean, median
import csv
import hashlib
import io
import json
import math
import platform
import random
import sys
import time
import zipfile

sys.dont_write_bytecode = True
import MLCLA_P2_Step01 as audit

ROOT = Path(__file__).resolve().parents[1]
COUPLING = 0.10
EPS = 1e-12
SOLVER_SEED = 42
MAX_ROUNDS = 20
LOCAL_REVIEW_HASH = 'b997ea12a2675ce47e81f74e3180820d6cc503ce26477e483e6d0f75b7fb1170'
LAYER_NAMES = ('COPD mRNA-mRNA co-expression', 'miRNA (cross edges to mRNA)', 'LUAD mRNA-mRNA co-expression')


def canonical(labels):
    """Integer labels in first-member order, independent of input label names."""
    mapping = {}
    return [mapping.setdefault(label, len(mapping)) for label in labels]


class Graph:
    def __init__(self, names, layers, edges, shared, links):
        self.names = list(names)
        self.n = len(names)
        self.layers = list(layers)
        self.edges = sorted(tuple(sorted(e)) for e in edges)
        self.ids = [tuple(x) for x in shared]
        self.links = sorted(tuple(sorted(e)) for e in links)
        self.coupling = sorted(pair for t in self.ids for pair in combinations(sorted(t), 2))
        audit.check(len(set(names)) == self.n, 'Duplicate node names')
        audit.check(len(layers) == self.n and set(layers) == {0, 1, 2}, 'Layers differ')
        audit.check(len(self.edges) == len(set(self.edges)), 'Duplicate intralayer edge')
        audit.check(len(self.links) == len(set(self.links)), 'Duplicate identity edge')
        audit.check(set(self.coupling) <= set(self.links), 'Coupling absent from declared links')
        audit.check(len({i for t in self.ids for i in t}) == 3*len(self.ids), 'Invalid shared identifier set')
        self.intra = [[] for _ in names]
        self.cross = [[] for _ in names]
        self.local = [[] for _ in names]
        self.m = [0, 0, 0]
        for a,b in self.edges:
            l = layers[a]
            audit.check(a != b and l == layers[b], 'Bad intralayer edge')
            self.intra[a].append(b)
            self.intra[b].append(a)
            self.m[l] += 1
        for a,b in self.links:
            audit.check(layers[a] != layers[b], 'Bad identity edge')
            self.local[a].append(b)
            self.local[b].append(a)
        for a,b in self.coupling:
            self.cross[a].append(b)
            self.cross[b].append(a)
        audit.check(all(self.m) and self.coupling, 'Empty layer or coupling set')
        self.degree = [len(x) for x in self.intra]
        self.alpha = [1/(3*m) for m in self.m]
        self.beta = [1/(6*m*m) for m in self.m]
        self.w = COUPLING/len(self.coupling)

    def evaluate(self, labels):
        counts = defaultdict(int)
        within = [0,0,0]
        for i,k in enumerate(labels):
            counts[self.layers[i],k] += self.degree[i]
        for a,b in self.edges:
            if labels[a] == labels[b]:
                within[self.layers[a]] += 1
        q = [within[l]/m - sum((k/(2*m))**2 for (layer,_),k in counts.items() if layer == l)
             for l,m in enumerate(self.m)]
        a = sum(labels[u] == labels[v] for u,v in self.coupling)/len(self.coupling)
        strict = Counter(labels[u] for u,v,w in self.ids if labels[u] == labels[v] == labels[w])
        return dict(objective=mean(q)+COUPLING*a, mean_Q=mean(q), Q0=q[0], Q1=q[1], Q2=q[2],
                    pair_alignment=a, strict_ids=sum(strict.values()), qualifying=sum(x >= 5 for x in strict.values()),
                    max_strict_ids=max(strict.values(), default=0), communities=len(set(labels)))


class State:
    """Incrementally maintains per-layer degree totals. Objective checked by a separate direct calculation."""
    def __init__(self,g,labels):
        self.g = g
        self.labels = canonical(labels)
        self.next = max(self.labels)+1
        self.tot = defaultdict(int)
        self.members = defaultdict(set)
        for i,k in enumerate(self.labels):
            self.tot[g.layers[i],k] += g.degree[i]
            self.members[k].add(i)

    def gains(self,i):
        g = self.g
        old = self.labels[i]
        l,degree = g.layers[i],g.degree[i]
        a = Counter(self.labels[j] for j in g.intra[i])
        b = Counter(self.labels[j] for j in g.cross[i])
        old_volume = self.tot[l,old]
        # All existing non-neighbor labels are weakly dominated by a fresh singleton.
        return {k:g.alpha[l]*(a[k]-a[old]) + g.beta[l]*degree*(old_volume-self.tot.get((l,k),0)-degree)
                   + g.w*(b[k]-b[old])
                for k in (a.keys() | b.keys() | {self.next}) if k!=old}

    def move(self,i,k):
        old = self.labels[i]
        if old == k:
            return
        l,d = self.g.layers[i],self.g.degree[i]
        self.tot[l,old] -= d
        self.tot[l,k] += d
        self.members[old].remove(i)
        if not self.members[old]:
            del self.members[old]
        self.members[k].add(i)
        self.labels[i] = k
        if k == self.next:
            self.next += 1

    def merge_candidates(self):
        g = self.g
        e = defaultdict(float)
        for a,b in g.edges:
            x,y = self.labels[a],self.labels[b]
            if x!=y:
                e[min(x,y),max(x,y)] += g.alpha[g.layers[a]]
        for a,b in g.coupling:
            x,y = self.labels[a],self.labels[b]
            if x!=y:
                e[min(x,y),max(x,y)] += g.w
        result=[]
        for (x,y),w in e.items():
            gain=w-sum(g.beta[l]*self.tot.get((l,x),0)*self.tot.get((l,y),0) for l in range(3))
            if gain > EPS:
                result.append((gain,x,y))
        # Nonadjacent merges have no positive gain.
        return sorted(result,key=lambda r:(-r[0],r[1],r[2]))

    def merge(self,x,y):
        for i in sorted(self.members[y]):
            self.move(i,x)

    def residual(self):
        possible=0
        high=0.
        for i in range(self.g.n):
            best=max(self.gains(i).values(),default=0.)
            possible+=int(best>EPS)
            high=max(high,best)
        merges=self.merge_candidates()
        return dict(improvable_nodes=possible, best_node_gain=high, profitable_merges=len(merges),
                    best_merge_gain=merges[0][0] if merges else 0.)


def optimize(g, labels, seed=SOLVER_SEED):
    st=State(g,labels)
    rng=random.Random(seed)
    trace=[]
    old=g.evaluate(st.labels)['objective']
    order=list(range(g.n))
    for k in range(1, MAX_ROUNDS+1):
        nodes=0
        predicted=0.
        rng.shuffle(order)
        for i in order:
            choices=st.gains(i)
            j=max(choices,key=lambda x:(choices[x],-x))
            delta=choices[j]
            if delta>EPS:
                st.move(i,j)
                predicted+=delta
                nodes+=1
        # Gain calculation for disjoint simultaneous pairs is independent.
        seen=set()
        merges=0
        for gain,x,y in st.merge_candidates():
            if x in seen or y in seen:
                continue
            st.merge(x,y)
            predicted+=gain
            seen.update((x,y))
            merges+=1
        now=g.evaluate(st.labels)['objective']
        audit.check(abs(now-old-predicted)<1e-9 and now>=old-EPS, 'Objective delta audit failed')
        trace.append(dict(round=k,node_moves=nodes,merges=merges,objective=now,calculated_gain=predicted,
                          observed_gain=now-old))
        old=now
        if not nodes and not merges:
            break
    return st.labels,trace,st.residual()


def historical_style(g, seed=SOLVER_SEED):
    """Controlled implementation of the archived learning rule, for fresh pilot graphs.
    RNG and ordering differ from archived NumPy/NetworkX code. Explicit links only.
    This is not a byte-for-byte reproduction of archived executions.
    """
    rng=random.Random(seed)
    labels=identity_start(g)
    def actions(i,labs):
        return sorted({labs[i]} | {labs[j] for j in g.intra[i]} | {labs[j] for j in g.local[i]})
    def local(i,k,labs):
        a,b=g.intra[i],g.local[i]
        return (sum(labs[j]==k for j in a)/len(a) if a else 0.) + COUPLING*(sum(labs[j]==k for j in b)/len(b) if b else 0.)
    prob=[{a:1/len(aa) for a in aa} for i in range(g.n) for aa in [actions(i,labels)]]
    best=list(labels)
    best_f=g.evaluate(best)['objective']
    stale=0
    trace=[]
    for sweep in range(1,1001):
        p=[]
        proposals=[]
        for i in range(g.n):
            pp={k:prob[i].get(k,1e-6) for k in actions(i,labels)}
            total=sum(pp.values())
            pp={a:v/total for a,v in pp.items()}
            a=rng.choices(list(pp),weights=list(pp.values()),k=1)[0]
            proposals.append(a)
            p.append(pp)
        f0=g.evaluate(labels)['objective']
        f1=g.evaluate(proposals)['objective']
        new=list(labels)
        accepted=0
        for i,a in enumerate(proposals):
            o,n=local(i,labels[i],labels),local(i,a,labels)
            reward=(f1>=f0 and n>=o) or n>o
            pp=p[i]
            if len(pp)==1:
                prob[i]={a:1.}
            elif reward:
                prob[i]={k:0.75*v+0.25*(k==a) for k,v in pp.items()}
            else:
                prob[i]={k:0.95*v+(0.05/(len(pp)-1) if k!=a else 0.) for k,v in pp.items()}
            probtotal=sum(prob[i].values())
            prob[i]={k:v/probtotal for k,v in prob[i].items()}
            if reward:
                accepted+=a!=labels[i]
                new[i]=a
        labels=new
        f=g.evaluate(labels)['objective']
        trace.append(dict(round=sweep,node_moves=accepted,merges=0,objective=f,
                          calculated_gain='',observed_gain=f-f0))
        if f>best_f:
            best=list(labels); best_f=f; stale=0
        else:
            stale+=1
            if stale>=40:
                break
    return best,trace,State(g,best).residual()


def identity_start(g):
    lab=list(range(g.n))
    # Explicit graph components; pairs/workflows can only share a label when a link exists.
    def find(i):
        while lab[i]!=i:
            i=lab[i]
        return i
    for a,b in g.links:
        x,y=find(a),find(b)
        if x!=y:
            lab[max(x,y)]=min(x,y)
    return canonical([find(i) for i in range(g.n)])


def relink(g, labels):
    names=g.names
    labels_by_node=dict(zip(names,labels))
    layers=dict(zip(names,g.layers))
    new=audit.relink(labels_by_node,layers,{i:tuple(names[v] for v in t) for i,t in enumerate(g.ids)})
    result=canonical([new[n] for n in names])
    audit.close(g.evaluate(result)['mean_Q'],g.evaluate(labels)['mean_Q'])
    return result


def real_graph(z):
    names=set()
    intra=[]
    links=[]
    for r in audit.rows(z,'real/Corrected_Harmonized_Supra_Network_MLCLA_Input.csv'):
        a,b=r['Source'],r['Target']
        names.update((a,b))
        if a.split('_',1)[0]==b.split('_',1)[0]:
            intra.append((a,b))
        else:
            links.append((a,b))
    names=sorted(names)
    index={n:i for i,n in enumerate(names)}
    layer=[LAYER_NAMES.index(n.split('_',1)[0]) for n in names]
    ids=[tuple(index[l+'_'+r['Gene']] for l in LAYER_NAMES) for r in audit.rows(z,'real/MLCLA_corrected_150_shared_genes.csv')]
    g=Graph(names,layer,[(index[a],index[b]) for a,b in intra],ids,[(index[a],index[b]) for a,b in links])
    audit.check((g.n,len(g.edges),len(g.links),len(g.ids))==(9546,185353,2319,150),'Unexpected graph')
    return g


def generate(mu, design, rep):
    # Four balanced groups per layer, 30 nodes/group, 64 triplicate IDs.
    # In the negative case every triplet of planted groups has exactly one ID.
    # This avoids a hidden conserved module obtainable by just renaming truth labels.
    seed=910000 + int(mu*100)*1000 + (100 if design=='negative' else 0) + rep
    rng=random.Random(seed)
    assigned=[[] for _ in range(3)]
    if design=='aligned':
        tuples=[(k,k,k) for k in range(4) for _ in range(16)]
    else:
        tuples=list(product(range(4),repeat=3))
    rng.shuffle(tuples)
    for l in range(3):
        assigned[l]=[(f'SHARED_{i:03d}',t[l]) for i,t in enumerate(tuples)]
        for c in range(4):
            assigned[l]+=[(f'UNIQUE_{l}_{c}_{i:02d}',c) for i in range(14)]
    records=[(l,n,c) for l in range(3) for n,c in assigned[l]]
    rng.shuffle(records)
    names=[f'{l}_{n}' for l,n,c in records]
    layer=[l for l,n,c in records]
    truth=[c for l,n,c in records]
    by_name=defaultdict(list)
    for i,(_,n,_) in enumerate(records):
        by_name[n].append(i)
    ids=[tuple(v) for n,v in sorted(by_name.items()) if len(v)==3]
    links=[p for t in ids for p in combinations(t,2)]
    edges=[]
    for l,k in enumerate((16,12,16)):
        nodes=[i for i in range(len(names)) if layer[i]==l]
        for a,b in combinations(nodes,2):
            prob=(1-mu)*k/29 if truth[a]==truth[b] else mu*k/90
            if rng.random()<prob:
                edges.append((a,b))
    g=Graph(names,layer,edges,ids,links)
    audit.check(len(ids)==64 and g.n==360 and len(links)==192,'Pilot generator size')
    for l in range(3):
        audit.check(Counter(truth[i] for i in range(g.n) if layer[i]==l)=={c:30 for c in range(4)},'Pilot block size')
    patterns=Counter(tuple(truth[i] for i in sorted(t,key=lambda i:layer[i])) for t in ids)
    audit.check(patterns==({(c,c,c):16 for c in range(4)} if design=='aligned' else {t:1 for t in product(range(4),repeat=3)}),'Pilot identity pattern')
    return g,truth,seed


def metrics(g,lab,truth,design):
    result=g.evaluate(lab)
    if truth is None:
        return result
    groups=audit.groups(dict(enumerate(g.layers)))
    t={i:f'GT_{v}' for i,v in enumerate(truth)}; p=dict(enumerate(lab))
    result['layer_ARI']=mean(audit.ari(t,p,ns) for ns in groups.values())
    if design=='aligned':
        result['full_ARI']=audit.ari(t,p,t)
        gt=audit.groups(t); pr=audit.groups(p)
        ids={i:v for i,v in enumerate(g.ids)}
        tc=audit.qualifies(audit.strict(t,ids)); pc=audit.qualifies(audit.strict(p,ids))
        result['matched_J50']=sum(m['node_jaccard']>=.5 for m in audit.compare(gt,tc,pr,pc))
    else:
        result['full_ARI']=''
        result['matched_J50']=''
    return result


def run():
    audit.check(audit.sha(audit.REFERENCE.read_bytes())==audit.PIN,'Reference differs')
    local=ROOT/'Data'/'Step01_local_review.zip'
    audit.check(audit.sha(local.read_bytes())==LOCAL_REVIEW_HASH,'Local Step 01 review differs')
    with zipfile.ZipFile(local) as z:
        old=json.loads(z.read('summary.json'))
        audit.check(old['phase1']['table_S4_5_hashes_matched']==5,'S4.5 check failed')
        audit.check(old['reference_sha256']==audit.PIN,'Reference snapshot changed')
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    out=ROOT/'Results'/'Step02'/stamp
    out.mkdir(parents=True,exist_ok=False)
    real=[]; synt=[]; traces=[]
    def record(g, labels, collection, name, method, trace=None,residual=None,truth=None,design=None,extra=None,duration=0.):
        q=metrics(g,labels,truth,design)
        if residual is None:
            residual=State(g,labels).residual()
        collection.append(dict(graph=name,method=method,**(extra or {}),**q,**residual,
                               rounds=len(trace or []),seconds=duration))
        if trace:
            traces.extend(dict(graph=name,method=method,**r) for r in trace)
    with zipfile.ZipFile(audit.REFERENCE) as z:
        g=real_graph(z)
        lookup={r['method']:r for r in audit.rows(z,'real/corrected_structural_benchmark_summary.csv')}
        all_labels={}
        for method,r in lookup.items():
            name='real/MLCLA_corrected_lambda0.1_assignments.csv' if method=='MLCLA' else 'real/'+method+'_assignments.csv'
            mp={r['node']:r['community'] for r in audit.rows(z,name)}
            audit.check(set(mp)==set(g.names),'Assignment node universe')
            lab=canonical([mp[n] for n in g.names])
            got=g.evaluate(lab)
            audit.close(got['mean_Q'],r['average_intralayer_modularity'])
            audit.close(got['qualifying'],r['qualifying_communities_all3_plus_ge5_shared'])
            all_labels[method]=lab
            record(g,lab,real,'COPD_LUAD',method+'_archived')
        audit.close(g.evaluate(all_labels['MLCLA'])['objective'],old['reference_graph']['seed42'][0]['objective'])
        for name,lab in [('MLCLA',all_labels['MLCLA']),('Leiden',all_labels['Leiden']),('Louvain',all_labels['Louvain']),
                         ('identity',identity_start(g))]:
            if name!='identity':
                r=relink(g,lab)
                if name=='MLCLA':
                    audit.close(g.evaluate(r)['objective'],old['reference_graph']['seed42'][1]['objective'])
                record(g,r,real,'COPD_LUAD',name+'_relinked')
            t=time.perf_counter()
            result,h,res=optimize(g,lab)
            record(g,result,real,'COPD_LUAD',name+'_greedy_refined',h,res,duration=time.perf_counter()-t)
            write_partition(out,name,g,result)
            print('Real:',name,'F',round(g.evaluate(result)['objective'],5),'qualifying',g.evaluate(result)['qualifying'],flush=True)
    audit.write(out,'empirical_objective_comparison.csv',real)
    # Fresh exploratory pilot. Identical graphs and starts for methods. No parameter tuning.
    for mu,design,rep in product((.10,.30),('aligned','negative'),range(1,6)):
        g,truth,seed=generate(mu,design,rep)
        graph_id=f'{design}_mu{mu:.2f}_{rep:02d}'
        extra=dict(mu=mu,design=design,replicate=rep,graph_seed=seed,edge_count=len(g.edges),
                   graph_sha256=audit.sha(json.dumps([g.names,g.layers,g.edges,g.links,truth],separators=(',',':')).encode()))
        start=time.perf_counter()
        original,h,res=historical_style(g)
        record(g,original,synt,graph_id,'learning_rule',h,res,truth,design,extra,time.perf_counter()-start)
        t=time.perf_counter()
        aligned=relink(g,original)
        record(g,aligned,synt,graph_id,'learning_rule_relinked',truth=truth,design=design,extra=extra,duration=time.perf_counter()-t)
        for method,lab in [('identity_greedy',identity_start(g)),('learning_rule_greedy',original)]:
            t=time.perf_counter()
            reslab,h,res=optimize(g,lab)
            record(g,reslab,synt,graph_id,method,h,res,truth,design,extra,time.perf_counter()-t)
        print('Pilot:',graph_id, 'complete',flush=True)
    audit.write(out,'synthetic_pilot.csv',synt)
    summary=[]
    for design,mu in product(('aligned','negative'),(.10,.30)):
        for name in ('learning_rule','learning_rule_relinked','identity_greedy','learning_rule_greedy'):
            rows=[r for r in synt if (r['design'],r['mu'],r['method'])==(design,mu,name)]
            summary.append(dict(design=design,mu=mu,method=name,N=len(rows),
                     mean_F=mean(r['objective'] for r in rows),mean_Q=mean(r['mean_Q'] for r in rows),
                     mean_layer_ARI=mean(r['layer_ARI'] for r in rows),
                     mean_full_ARI=mean(r['full_ARI'] for r in rows) if design=='aligned' else '',
                     qualifying_positive_graphs=sum(r['qualifying']>0 for r in rows),
                     mean_qualifying=mean(r['qualifying'] for r in rows),
                     matched_J50=sum(r['matched_J50'] for r in rows) if design=='aligned' else '',
                     nonstationary=sum(r['improvable_nodes']>0 or r['profitable_merges']>0 for r in rows)))
    audit.write(out,'synthetic_summary.csv',summary)
    audit.write(out,'optimization_trace.csv',traces)
    audit.store_json(out/'summary.json',dict(status='OBJECTIVE_DIAGNOSTIC_COMPLETE_REVIEW_REQUIRED',
        reference_sha256=audit.PIN,local_review_sha256=LOCAL_REVIEW_HASH,
        script_sha256=audit.sha(Path(__file__).read_bytes()),python=platform.python_version(),
        coupling=COUPLING,seed=SOLVER_SEED,max_rounds=MAX_ROUNDS,pilot_graphs=20,
        local_phase1=old['phase1'],empirical=real,pilot_summary=summary,
        interpretation='Conventional control optimizes the original objective with verified monotone gains. Fresh pilot uses a reimplementation of the old learning rule. Negative graph eligibility is intentionally absent in the planted groups. No biological inference.'))
    audit.store_json(out/'output_sha256.json',{p.name:audit.sha(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    bundle=out/'Step02_review_bundle.zip'
    with zipfile.ZipFile(bundle,'x',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.suffix in ('.csv','.json'):
                z.write(p,p.name)
    print('Status: OBJECTIVE_DIAGNOSTIC_COMPLETE_REVIEW_REQUIRED')
    print('Review:',bundle)


def write_partition(out,name,g,lab):
    audit.write(out,'partition_'+name+'.csv',[dict(node=n,community=c) for n,c in zip(g.names,lab)])


if __name__=='__main__':
    run()
