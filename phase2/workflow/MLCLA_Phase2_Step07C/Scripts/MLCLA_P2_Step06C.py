"""Weighted two-layer joint objective, exact-gain control and adaptive ablation."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ.setdefault(v,'2')
import argparse,csv,json,math,random,sys,time,zipfile,itertools
from collections import Counter,defaultdict
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from scipy.stats import hypergeom
from sklearn.metrics import adjusted_rand_score
import MLCLA_P2_Step06B as B
ROOT=Path(__file__).resolve().parents[1]
PIN_B='464812a6942fa560c9fd7f7e2557335ffbe6c199bcf1f77581bbdac95b904402'
PIN_B_SCRIPT='17850f5613180cb840f982d5d0c6f8c13ef3e5546ff40f2031186bc1d5daee64'
require=B.require
SEEDS=(42,11,0);SWEEPS=30;EPS=1e-12
REWARD=.25;PENALTY=.05;EXPLORATION=.10;NEW=1e-6
def canon(z):
    m={};return [m.setdefault(int(k),len(m)) for k in z]
class Graph:
    def __init__(self,layers,edges,links,lam):
        self.layers=list(layers);self.n=len(layers);self.edges=list(edges);self.links=list(links);self.lam=float(lam)
        require(set(self.layers)=={0,1} and self.lam>=0 and self.links,'Invalid graph layers/coupling')
        self.intra=[[] for _ in layers];self.cross=[[] for _ in layers];self.strength=[0.]*self.n;self.m=[0.,0.]
        seen=set()
        for u,v,w in self.edges:
            require(0<=u<v<self.n and self.layers[u]==self.layers[v] and math.isfinite(w) and w>0 and (u,v) not in seen,'Invalid positive intralayer edge')
            seen.add((u,v));l=self.layers[u];self.m[l]+=w
            self.intra[u].append((v,w));self.intra[v].append((u,w));self.strength[u]+=w;self.strength[v]+=w
        used=set()
        for u,v in self.links:
            require(0<=u<self.n and 0<=v<self.n and self.layers[u]==0 and self.layers[v]==1 and u not in used and v not in used,'Invalid identity slot')
            used.update((u,v));self.cross[u].append(v);self.cross[v].append(u)
        require(all(self.m) and all(x>0 for x in self.strength),'Empty layer or nonincident node')
        self.alpha=[1/(2*m) for m in self.m];self.beta=[1/(4*m*m) for m in self.m];self.w=self.lam/len(self.links)
        self.u=np.array([u for u,v,w in self.edges]);self.v=np.array([v for u,v,w in self.edges]);self.ew=np.array([w for u,v,w in self.edges])
        self.el=np.array([self.layers[u] for u in self.u]);self.ll=np.array(self.layers);self.ss=np.array(self.strength);self.iu=np.array([p[0] for p in self.links]);self.iv=np.array([p[1] for p in self.links])
    def evaluate(self,labels):
        z=np.asarray(canon(labels),dtype=np.int64);require(z.shape==(self.n,),'Invalid partition length')
        k=int(z.max())+1;same=z[self.u]==z[self.v];q=[]
        for l in (0,1):
            ix=self.ll==l;vol=np.bincount(z[ix],weights=self.ss[ix],minlength=k)
            within=float(self.ew[same&(self.el==l)].sum());q.append(within/self.m[l]-float(np.sum((vol/(2*self.m[l]))**2)))
        matched=int(np.sum(z[self.iu]==z[self.iv]));a=matched/len(self.links)
        return dict(F=sum(q)/2+self.lam*a,mean_Q=sum(q)/2,Q_COPD=q[0],Q_LUAD=q[1],alignment=a,aligned_identities=matched,communities=k)
class State:
    def __init__(self,g,z):
        self.g=g;self.z=canon(z);require(len(self.z)==g.n,'Invalid initialization')
        self.next=max(self.z)+1;self.tot=defaultdict(float);self.mem=defaultdict(set)
        for i,k in enumerate(self.z):self.tot[g.layers[i],k]+=g.strength[i];self.mem[k].add(i)
    def gains(self,i):
        g=self.g;old=self.z[i];l=g.layers[i];s=g.strength[i];a=defaultdict(float);b=Counter()
        for j,w in g.intra[i]:a[self.z[j]]+=w
        for j in g.cross[i]:b[self.z[j]]+=1
        old_w=a.get(old,0.);old_c=b[old];old_vol=self.tot[l,old]
        return {k:g.alpha[l]*(a.get(k,0.)-old_w)+g.beta[l]*s*(old_vol-self.tot.get((l,k),0.)-s)+g.w*(b[k]-old_c)
                for k in (set(a)|set(b)|{self.next}) if k!=old}
    def move(self,i,k):
        old=self.z[i];require(old!=k,'Null move')
        l=self.g.layers[i];s=self.g.strength[i]
        self.tot[l,old]-=s;self.tot[l,k]+=s;self.mem[old].remove(i)
        if not self.mem[old]:del self.mem[old]
        # Eliminate cancellation residual on the last member of either layer.
        if abs(self.tot[l,old])<1e-12:self.tot[l,old]=0.
        self.mem[k].add(i);self.z[i]=k
        if k==self.next:self.next+=1
    def merge_candidates(self):
        g=self.g;w=defaultdict(float)
        for u,v,x in g.edges:
            a,b=self.z[u],self.z[v]
            if a!=b:w[min(a,b),max(a,b)]+=g.alpha[g.layers[u]]*x
        if g.w:
            for u,v in g.links:
                a,b=self.z[u],self.z[v]
                if a!=b:w[min(a,b),max(a,b)]+=g.w
        out=[]
        for (a,b),x in w.items():
            gain=x-sum(g.beta[l]*self.tot.get((l,a),0.)*self.tot.get((l,b),0.) for l in (0,1))
            if gain>EPS:out.append((gain,a,b))
        return sorted(out,key=lambda r:(-r[0],r[1],r[2]))
    def merge(self,a,b):
        for i in sorted(self.mem[b]):self.move(i,a)
    def residual(self):
        q=[max(self.gains(i).values(),default=0.) for i in range(self.g.n)];mm=self.merge_candidates()
        return dict(residual_improvable_nodes=sum(x>EPS for x in q),residual_best_node_gain=max(0.,max(q)),residual_profitable_merges=len(mm),residual_best_merge_gain=mm[0][0] if mm else 0.)
def identity_start(g):
    z=list(range(g.n))
    for u,v in g.links:z[v]=z[u]
    return canon(z)
def adapt_probs(options,old):
    if old is None:return {k:1/len(options) for k in options}
    p={k:old.get(k,NEW) for k in options};s=sum(p.values());return {k:x/s for k,x in p.items()}
def update(p,k,reward):
    if len(p)==1:return {k:1.}
    if reward:q={a:(1-REWARD)*x+REWARD*(a==k) for a,x in p.items()}
    else:q={a:(1-PENALTY)*x+(PENALTY/(len(p)-1) if a!=k else 0.) for a,x in p.items()}
    s=sum(q.values());return {a:x/s for a,x in q.items()}
def optimize(g,start,seed,policy='greedy',sweeps=SWEEPS):
    require(policy in ('greedy','adaptive','uniform'),'Invalid policy')
    st=State(g,start);order=list(range(g.n));rng=random.Random(seed);act=random.Random(seed+100000);prob=[None]*g.n
    old=g.evaluate(st.z)['F'];trace=[];tic=time.perf_counter()
    for sweep in range(1,sweeps+1):
        moved=merged=missed=improvable=0;pred=0.;rng.shuffle(order)
        for i in order:
            gains=st.gains(i);fresh=st.next
            opts={(-1 if k==fresh else k):x for k,x in gains.items()};aa=sorted(opts);best=max(opts.values());improvable+=best>EPS
            if policy=='greedy':k=max(aa,key=lambda j:(opts[j],-(fresh if j==-1 else j)))
            elif policy=='uniform':k=act.choice(aa)
            else:
                p=adapt_probs(aa,prob[i]);k=act.choices(aa,weights=[(1-EXPLORATION)*p[j]+EXPLORATION/len(aa) for j in aa],k=1)[0];prob[i]=update(p,k,opts[k]>EPS)
            gain=opts[k]
            if gain>EPS:st.move(i,fresh if k==-1 else k);moved+=1;pred+=gain
            else:missed+=best>EPS
        used=set()
        for gain,a,b in st.merge_candidates():
            if a in used or b in used:continue
            st.merge(a,b);used.update((a,b));pred+=gain;merged+=1
        metric=g.evaluate(st.z);now=metric['F']
        require(abs(now-old-pred)<1e-9 and now>=old-EPS,'Exact-gain monotonicity audit failed')
        trace.append(dict(sweep=sweep,node_moves=moved,merges=merged,objective=now,observed_gain=now-old,calculated_gain=pred,positive_move_available=improvable,positive_move_missed=missed));old=now
        if policy=='greedy' and not moved and not merged:break
    z=canon(st.z);diag=st.residual()
    return z,trace,{**diag,'sweeps':len(trace),'runtime_seconds':time.perf_counter()-tic,'node_moves':sum(x['node_moves'] for x in trace),'merges':sum(x['merges'] for x in trace)}

def module_scores(g,z):
    a=Counter(z[u] for u,v in g.links);b=Counter(z[v] for u,v in g.links);both=Counter(z[u] for u,v in g.links if z[u]==z[v]);n=len(g.links)
    rows=[]
    for c,k in sorted(both.items()):
        if k<B.MIN_SHARED:continue
        p,q=a[c],b[c];logtail=float(hypergeom.logsf(k-1,n,p,q))
        require(math.isfinite(logtail),'Invalid ranking tail')
        rows.append(dict(community=c,copd_shared_size=p,luad_shared_size=q,overlap=k,jaccard=k/(p+q-k),ranking_score=max(0.,-logtail/math.log(10))))
    return rows

def verify_b(run,graph_hashes):
    path=ROOT/'Data'/'Step06B_review_bundle.zip'
    require(B.sha(path)==PIN_B and B.sha(run/'Step06B_review_bundle.zip')==PIN_B,'Step06B archive mismatch')
    with zipfile.ZipFile(path) as z:
        mm=json.loads(z.read('output_sha256.json'));require(len(mm)==7 and B.sha(run/'output_sha256.json')==B.digest(z.read('output_sha256.json')),'Step06B report manifest differs')
        for n,h in mm.items():require(B.digest(z.read(n))==h==B.sha(run/n),'Step06B report changed: '+n)
        cfg=json.loads(z.read('config.json'));summary=json.loads(z.read('summary.json'));manifest=json.loads(z.read('local_graph_and_partition_sha256.json'));pair=B.csvraw(z.read('paired_fit_summary.csv'));layer=B.csvraw(z.read('layer_fits.csv'))
    require(B.sha(B.__file__)==PIN_B_SCRIPT==cfg['script_sha256'] and cfg['step06a_review_sha256']==B.PIN and cfg['graph_hashes']==graph_hashes,'Step06B source/graph provenance differs')
    require(cfg['lambda_primary']==B.LAMBDA_PRIMARY and cfg['lambda_sensitivity_grid']==list(B.LAMBDA_GRID) and cfg['minimum_overlap_genes']==B.MIN_SHARED and cfg['primary_seed']==42 and cfg['resolution']==1.0,'Joint objective plan differs')
    require(summary['status']=='INDEPENDENT_WEIGHTED_BASELINES_COMPLETE_REVIEW_REQUIRED' and summary['layer_fits']==160 and summary['paired_fits']==80 and not summary['joint_optimization'],'Unexpected baseline status')
    require(len(pair)==80 and len(layer)==160,'Baseline fit inventory changed')
    loc=run/'LOCAL_ONLY';local=B.jread(loc/'local_artifact_sha256.json')
    for n,h in manifest.items():require(B.sha(loc/n)==h==local.get(n),'Baseline artifact differs: '+n)
    print('Step06B verified 7 reports and 3 pinned local fit artifacts',flush=True)
    return loc,{(r['graph'],r['method'],int(r['seed'])):r for r in pair}

def read_starts(loc):
    starts=defaultdict(dict)
    with (loc/'independent_and_matched_assignments.csv').open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            seed=int(r['seed'])
            if seed not in SEEDS:continue
            k=r['graph'],r['method'],seed;i=int(r['node_id'])
            require(i not in starts[k],'Duplicate baseline assignment')
            starts[k][i]=(r['layer'],r['hgnc_id'],int(r['independent_community']),int(r['matched_supra_community']))
    require(set(starts)==set(itertools.product(B.GRAPHS,B.METHODS,SEEDS)),'Baseline start inventory differs')
    return starts

def check_start(nr,ids,edges,genes,shared,rr,reviewed):
    n=len(nr);require(set(rr)==set(range(n)),'Baseline assignment missing or extra node')
    for i,r in enumerate(nr):require(rr[i][:2]==(r['layer'],r['hgnc_id']),'Baseline node identity differs')
    a=np.array([rr[i][2] for i in ids['COPD']]);b=np.array([rr[i][2] for i in ids['LUAD']])
    aa=np.array([genes['COPD'][g] for g in shared]);bb=np.array([genes['LUAD'][g] for g in shared])
    ax,bx,stats,_,_=B.aligned_pair(a,b,aa,bb,shared)
    z=[rr[i][3] for i in range(n)]
    for d,raw in [('COPD',a),('LUAD',b)]:
        zz=[z[i] for i in ids[d]]
        require(list(B.canonical(raw))==list(B.canonical(zz)),'Matched start altered layer partition')
        q=B.modularity(len(ids[d]),edges[d],raw)
        require(abs(q-float(reviewed['Q_'+d]))<1e-9,'Independent objective replay differs')
    actual=sum(z[ids['COPD'][x]]==z[ids['LUAD'][y]] for x,y in zip(aa,bb))
    require(actual==stats['maximum_one_to_one_aligned_identities']==int(reviewed['maximum_one_to_one_aligned_identities']),'Independent alignment replay differs')
    require(abs(stats['shared_partition_ARI']-float(reviewed['shared_partition_ARI']))<1e-9,'Independent ARI replay differs')
    return z

def graph_input(nr,ids,genes,edges,shared,lam):
    zz=[0 if r['layer']=='COPD' else 1 for r in nr]
    ee=[(ids[d][u],ids[d][v],w) for d in B.LAYERS for u,v,w in edges[d]]
    links=[(ids['COPD'][genes['COPD'][g]],ids['LUAD'][genes['LUAD'][g]]) for g in shared]
    return Graph(zz,ee,links,lam)

def run(args):
    pA=Path(args.step06a).resolve();pB=Path(args.step06b).resolve()
    gl,review,gh=B.verify(pA);pl,pr=verify_b(pB,gh);starts=read_starts(pl)
    out=ROOT/'Results'/'Step06C'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');loc=out/'LOCAL_ONLY';loc.mkdir(parents=True,exist_ok=False)
    fits=[];traces=[];modrows=[];members=[];parts=[];store={};runs=0
    arms=[('greedy','matched_leiden',x) for x in B.LAMBDA_GRID]+[('greedy','identity',B.LAMBDA_PRIMARY),('adaptive','matched_leiden',B.LAMBDA_PRIMARY),('uniform','matched_leiden',B.LAMBDA_PRIMARY)]
    for name in B.GRAPHS:
        nr,ids,genes,edges,shared=B.load_graph(gl,name,review[name])
        verified={(method,s):check_start(nr,ids,edges,genes,shared,starts[name,method,s],pr[name,method,s]) for method in B.METHODS for s in SEEDS}
        graphs={x:graph_input(nr,ids,genes,edges,shared,x) for x in B.LAMBDA_GRID}
        for policy,init,lam in arms:
            g=graphs[lam]
            for seed in SEEDS:
                start=verified['leiden',seed] if init=='matched_leiden' else identity_start(g)
                baseL=g.evaluate(verified['leiden',seed]);baseV=g.evaluate(verified['louvain',seed]);initial=g.evaluate(start)
                z,trace,diag=optimize(g,start,seed,policy);m=g.evaluate(z);sc=module_scores(g,z)
                key=dict(graph=name,policy=policy,initializer=init,coupling=lam,seed=seed)
                ari={d:float(adjusted_rand_score([verified['leiden',seed][i] for i in ids[d]],[z[i] for i in ids[d]])) for d in B.LAYERS}
                fits.append(dict(**key,initial_F=initial['F'],**m,delta_F_vs_start=m['F']-initial['F'],matched_leiden_F=baseL['F'],matched_louvain_F=baseV['F'],delta_F_vs_matched_leiden=m['F']-baseL['F'],delta_F_vs_matched_louvain=m['F']-baseV['F'],delta_mean_Q_vs_leiden=m['mean_Q']-baseL['mean_Q'],ARI_COPD_vs_leiden=ari['COPD'],ARI_LUAD_vs_leiden=ari['LUAD'],qualifying_modules=len(sc),max_ranking_score=max((r['ranking_score'] for r in sc),default=0.),**diag))
                traces.extend(dict(**key,**t) for t in trace);modrows.extend(dict(**key,**r) for r in sc)
                store[name,policy,init,lam,seed]=np.asarray(z)
                for i,r in enumerate(nr):parts.append(dict(**key,node_id=i,layer=r['layer'],hgnc_id=r['hgnc_id'],community=z[i]))
                if seed==42:
                    good={r['community'] for r in sc}
                    members.extend(dict(**key,community=z[u],hgnc_id=h) for (u,v),h in zip(g.links,shared) if z[u]==z[v] and z[u] in good)
                runs+=1;print(name,policy,init,'lambda',lam,'seed',seed,'F',round(m['F'],6),'Qmean',round(m['mean_Q'],6),'A',round(m['alignment'],5),'|',runs,'/ 48',flush=True)
    require(runs==48,'Incomplete observed fit plan')
    stab=[];comp=[]
    for name in B.GRAPHS:
        for policy,init,lam in arms:
            pp=[adjusted_rand_score(store[name,policy,init,lam,s],store[name,policy,init,lam,t]) for s,t in itertools.combinations(SEEDS,2)]
            stab.append(dict(graph=name,policy=policy,initializer=init,coupling=lam,median_seed_pair_ARI=float(np.median(pp)),min_seed_pair_ARI=float(min(pp))))
        for seed in SEEDS:
            g=next(r for r in fits if (r['graph'],r['policy'],r['initializer'],r['coupling'],r['seed'])==(name,'greedy','matched_leiden',.10,seed))
            for policy in ('adaptive','uniform'):
                x=next(r for r in fits if (r['graph'],r['policy'],r['initializer'],r['coupling'],r['seed'])==(name,policy,'matched_leiden',.10,seed))
                comp.append(dict(graph=name,seed=seed,policy=policy,delta_F_vs_greedy=x['F']-g['F'],delta_mean_Q_vs_greedy=x['mean_Q']-g['mean_Q'],delta_alignment_vs_greedy=x['alignment']-g['alignment'],delta_qualifying_vs_greedy=x['qualifying_modules']-g['qualifying_modules']))
    for filename,rows in [('joint_fit_summary.csv',fits),('seed_stability.csv',stab),('policy_ablation.csv',comp),('sweep_trace.csv',traces)]:B.csvwrite(out/filename,rows)
    mf=['graph','policy','initializer','coupling','seed','community','copd_shared_size','luad_shared_size','overlap','jaccard','ranking_score']
    B.csvwrite(out/'seed42_module_scores.csv',[r for r in modrows if r['seed']==42],mf)
    B.csvwrite(loc/'all_module_scores.csv',modrows,mf)
    B.csvwrite(loc/'seed42_module_shared_members.csv',members,['graph','policy','initializer','coupling','seed','community','hgnc_id'])
    B.csvwrite(loc/'joint_assignments.csv',parts)
    B.jwrite(out/'local_partition_sha256.json',{p.name:B.sha(p) for p in sorted(loc.iterdir()) if p.is_file()})
    B.jwrite(out/'config.json',dict(script_sha256=B.sha(__file__),step06a_review_sha256=B.PIN,step06b_review_sha256=PIN_B,baseline_script_sha256=PIN_B_SCRIPT,graph_hashes=gh,python=sys.version,numpy=np.__version__,seeds=list(SEEDS),max_sweeps=SWEEPS,gain_epsilon=EPS,objective='equal mean weighted layer modularity + lambda*identity alignment',lambda_grid=list(B.LAMBDA_GRID),primary=dict(graph='positive_60',policy='greedy',initializer='matched_leiden',coupling=.10,seed=42),adaptive=dict(reward=REWARD,penalty=PENALTY,exploration=EXPLORATION,new_action=NEW),eligibility=B.MIN_SHARED,ranking='descriptive hypergeometric score, not a significance test'))
    B.jwrite(out/'summary.json',dict(status='WEIGHTED_JOINT_OPTIMIZATION_AND_ABLATION_COMPLETE_REVIEW_REQUIRED',fits=runs,adaptive_superiority_claimed=False,null_calibration=False,phase1_modified=False,miRNA_in_primary=False))
    B.jwrite(loc/'source_provenance.json',{'step06a_run':str(pA),'step06b_run':str(pB)})
    B.jwrite(loc/'local_artifact_sha256.json',{p.name:B.sha(p) for p in sorted(loc.iterdir()) if p.is_file()})
    pub=sorted(p for p in out.iterdir() if p.is_file());B.jwrite(out/'output_sha256.json',{p.name:B.sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step06C_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    print('Status: WEIGHTED_JOINT_OPTIMIZATION_AND_ABLATION_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step06C_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    p=argparse.ArgumentParser();p.add_argument('--step06a',required=True);p.add_argument('--step06b',required=True);run(p.parse_args())
if __name__=='__main__':main()
