"""Real-graph conditional correspondence test. Standard library only."""
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from copy import copy
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path
from statistics import mean, median
import argparse
import json
import os
import platform
import sys
import time
import zipfile

sys.dont_write_bytecode=True
import MLCLA_P2_Step01 as audit
import MLCLA_P2_Step02 as step
import MLCLA_P2_Step03A as bench
import MLCLA_P2_Step03B as cal

ROOT=Path(__file__).resolve().parents[1]
REFERENCE=ROOT/'Data'/'Step01_reference.zip'
PREV=ROOT/'Data'/'Step03B_local_review.zip'
PREV_SHA='aae7b95e115fc5ab0d1bdf7ed55be82ff7705048d6fdac90bf32d7c98c6daadd'
ARMS=('all3_only','all_explicit')
B=99
ALPHA=.05
PRIMARY=42
OTHER_SEEDS=(11,97)
NULL_SEED=93_000_000
STATE=None


def verify_inputs():
    audit.check(audit.sha(REFERENCE.read_bytes())==audit.PIN,'Phase 1 snapshot differs')
    audit.check(audit.sha(PREV.read_bytes())==PREV_SHA,'Step03B review differs')
    with zipfile.ZipFile(PREV) as z:
        old=json.loads(z.read('summary.json'))
        for n,h in json.loads(z.read('output_sha256.json')).items():
            audit.check(audit.sha(z.read(n))==h,'Step03B member digest mismatch')
    audit.check(old['total_optimizations']==1800,'Wrong previous review')
    return old


def init_worker():
    global STATE
    with zipfile.ZipFile(REFERENCE) as z:
        g=step.real_graph(z)
        audit.check(audit.sha(z.read('real/Corrected_Harmonized_Supra_Network_MLCLA_Input.csv'))==
                    audit.TARGETS['Corrected_Harmonized_Supra_Network_MLCLA_Input.csv'],'Graph hash')
    slots=cal.identity_slots(g)
    buckets,bins=cal.strata(g,slots)
    audit.check(len(slots)==2019 and len(g.ids)==150 and len(g.links)==2319,'Unexpected identity slots')
    audit.check(Counter(tuple(g.layers[n] for n in s) for s in slots)=={(0,1):1283,(0,2):508,(1,2):78,(0,1,2):150},
                'Coverage pattern differs')
    STATE=(g,slots,buckets,bins)


def graph_for(base,slots,arm):
    # Share immutable intralayer structure. Rebuild only explicit identity information.
    g=copy(base)
    g.ids=[tuple(s) for s in slots if len(s)==3]
    g.links=sorted(tuple(sorted(e)) for s in slots for e in combinations(s,2))
    g.local=[[] for _ in range(g.n)]
    for a,b in g.links:
        g.local[a].append(b)
        g.local[b].append(a)
    if arm=='all3_only':
        g.coupling=sorted(tuple(sorted(e)) for s in g.ids for e in combinations(s,2))
    elif arm=='all_explicit':
        g.coupling=list(g.links)
    else:
        raise ValueError('Unknown arm')
    g.cross=[[] for _ in range(g.n)]
    for a,b in g.coupling:
        g.cross[a].append(b)
        g.cross[b].append(a)
    g.w=step.COUPLING/len(g.coupling)
    audit.check(len(g.ids)==150 and len(g.links)==len(set(g.links))==2319 and
                len(g.coupling)==(450 if arm=='all3_only' else 2319),'Identity count differs')
    return g


def fit(g,seed):
    lab,trace,diag=bench.optimize(g,step.identity_start(g),seed,'greedy',True)
    lab=step.canonical(lab)
    q=g.evaluate(lab)
    audit.close(trace[-1]['objective'],q['objective'])
    all_align=sum(lab[a]==lab[b] for a,b in g.links)/len(g.links)
    triple_align=sum(lab[a]==lab[b] for s in g.ids for a,b in combinations(s,2))/(3*len(g.ids))
    modules=cal.module_stats(g,lab)
    audit.check(q['qualifying']==len(modules),'Eligibility differs')
    return lab,modules,dict(**q,all_explicit_alignment=all_align,all3_alignment=triple_align,
                          maximum_score=cal.maximum(modules),sweeps=len(trace),**diag)


def run_draw(draw):
    g,slots,buckets,bins=STATE
    started=time.perf_counter()
    if draw==0:
        s=slots
        seeds=(PRIMARY,*OTHER_SEEDS)
    else:
        s=cal.randomize(g,slots,buckets,bins,NULL_SEED+draw)
        seeds=(PRIMARY,)
    digest=audit.sha(json.dumps(s,separators=(',',':')).encode())
    changed=sum(a!=b for a,b in zip(s,slots))
    rows=[]; observed=[]
    for arm in ARMS:
        graph=graph_for(g,s,arm)
        for seed in seeds:
            t0=time.perf_counter()
            lab,modules,metrics=fit(graph,seed)
            elapsed=time.perf_counter()-t0
            row=dict(arm=arm,draw=draw,seed=seed,identity_sha256=digest,changed_slots=changed,
                     coupling_pairs=len(graph.coupling),partition_sha256=audit.sha(json.dumps(lab,separators=(',',':')).encode()),
                     **metrics,seconds=elapsed)
            rows.append(row)
            if draw==0:
                observed.append(dict(arm=arm,seed=seed,labels=lab,modules=modules))
    return dict(draw=draw,identity_sha256=digest,slots=s,rows=rows,observed=observed,seconds=time.perf_counter()-started)


def config(mode):
    return dict(mode=mode,reference_sha256=audit.PIN,previous_sha256=PREV_SHA,
                script_sha256=audit.sha(Path(__file__).read_bytes()),objective_kernel_sha256=audit.sha(Path(step.__file__).read_bytes()),
                optimizer_sha256=audit.sha(Path(bench.__file__).read_bytes()),calibration_kernel_sha256=audit.sha(Path(cal.__file__).read_bytes()),
                design_sha256=audit.sha((ROOT/'Protocols'/'Step03C_design.txt').read_bytes()),draws=B,
                arms=list(ARMS),primary_seed=PRIMARY,additional_seeds=list(OTHER_SEEDS),alpha=ALPHA,
                lambda_=step.COUPLING,sweep_budget=bench.SWEEPS,null_seed_base=NULL_SEED,
                python=platform.python_version())


def atomic_json(path,obj):
    tmp=path.with_suffix(path.suffix+'.tmp')
    with tmp.open('w',encoding='utf-8',newline='\n') as f:
        json.dump(obj,f,separators=(',',':'),allow_nan=False)
        f.write('\n')
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp,path)


def load_checkpoint(path,expected,draw):
    rec=json.loads(path.read_text(encoding='utf-8'))
    audit.check(rec['config']==expected and rec['result']['draw']==draw,'Checkpoint config/draw mismatch')
    data=json.dumps(rec['result'],separators=(',',':'),allow_nan=False).encode()
    audit.check(audit.sha(data)==rec['result_sha256'],'Checkpoint digest mismatch')
    return rec['result']


def save_checkpoint(path,expected,result):
    data=json.dumps(result,separators=(',',':'),allow_nan=False).encode()
    atomic_json(path,dict(config=expected,result_sha256=audit.sha(data),result=result))


def module_sets(g,labels,community):
    nodes={i for i,k in enumerate(labels) if k==community}
    triples={g.names[t[0]].split('_',1)[1] for t in g.ids if all(labels[n]==community for n in t)}
    return nodes,triples


def jaccard(a,b):
    return len(a&b)/len(a|b) if a or b else 1.


def summarize(out,results,cfg,complete):
    g,slots,buckets,bins=STATE
    raw=results[0]
    observed=[dict(r) for r in raw['rows']]
    null=[dict(r) for d in sorted(results) if d for r in results[d]['rows']]
    drawlist=sorted(d for d in results if d)
    null_joint=[]
    arm_null={arm:[] for arm in ARMS}
    for d in drawlist:
        r=results[d]['rows']
        audit.check(len(r)==2 and all(v['seed']==PRIMARY for v in r),'Null fit count')
        null_joint.append(max(v['maximum_score'] for v in r))
        for arm in ARMS:
            arm_null[arm].append(next(v['maximum_score'] for v in r if v['arm']==arm))
    mods=[]; ass=[]; members=[]; recurrence=[]
    obs_parts={(v['arm'],v['seed']):v for v in raw['observed']}
    audit.check(len(obs_parts)==6,'Observed partitions incomplete')
    # Only complete 99-draw run receives calibrated results.
    primary_max=max(r['maximum_score'] for r in observed if r['seed']==PRIMARY)
    graph_p=cal.permutation_p(primary_max,null_joint) if complete else ''
    for row in observed:
        arm,seed=row['arm'],row['seed']
        part=obs_parts[arm,seed]; lab=part['labels']
        ass.extend(dict(arm=arm,seed=seed,node=n,community=k) for n,k in zip(g.names,lab))
        count=0
        for m0 in part['modules']:
            m=dict(m0)
            p_joint=cal.permutation_p(m['score'],null_joint) if complete and seed==PRIMARY else ''
            p_arm=cal.permutation_p(m['score'],arm_null[arm]) if complete and seed==PRIMARY else ''
            calibrated=int(p_joint<=ALPHA) if p_joint!='' else ''
            count+=int(calibrated==1)
            nodes,ids=module_sets(g,lab,m['community'])
            m.update(arm=arm,seed=seed,p_joint=p_joint,p_arm_descriptive=p_arm,calibrated=calibrated,
                     strict_genes=';'.join(sorted(ids)),nodes_total=len(nodes))
            mods.append(m)
            members.extend(dict(arm=arm,seed=seed,community=m['community'],node=g.names[i],layer=g.layers[i]) for i in sorted(nodes))
            if seed==PRIMARY:
                for other in OTHER_SEEDS:
                    otherlab=obs_parts[arm,other]['labels']
                    other_groups=audit.groups(dict(enumerate(otherlab)))
                    candidates=[(k,jaccard(nodes,ns)) for k,ns in other_groups.items() if nodes&ns]
                    best,js=max(candidates,key=lambda x:(x[1],-x[0])) if candidates else (-1,0.)
                    _,other_ids=module_sets(g,otherlab,best)
                    recurrence.append(dict(arm=arm,seed=seed,community=m['community'],other_seed=other,
                        other_community=best,node_Jaccard=js,strict_gene_Jaccard=jaccard(ids,other_ids),
                        other_strict_genes=len(other_ids),other_qualifies=int(len(other_ids)>=5),match_J50=int(js>=.5),match_J75=int(js>=.75)))
        row['p_joint_max']=cal.permutation_p(row['maximum_score'],null_joint) if complete and seed==PRIMARY else ''
        row['p_arm_descriptive']=cal.permutation_p(row['maximum_score'],arm_null[arm]) if complete and seed==PRIMARY else ''
        row['calibrated_modules']=count if complete and seed==PRIMARY else ''
    slot_map=[]; strata_rows=[]
    for d in sorted(results):
        s=results[d]['slots']
        for i,t in enumerate(s):
            slot_map.append(dict(draw=d,slot=i,coverage=''.join(str(g.layers[n]) for n in t),
                node0=g.names[t[0]],node1=g.names[t[1]],node2=g.names[t[2]] if len(t)==3 else ''))
    for i,t in enumerate(slots):
        for j,n in enumerate(t):
            strata_rows.append(dict(slot=i,layer=g.layers[n],position=j,node=g.names[n],degree=g.degree[n],degree_bin=bins[i,j],anchor=int(j==0)))
    maxima=[dict(draw=d,max_joint=null_joint[i],max_all3_only=arm_null['all3_only'][i],max_all_explicit=arm_null['all_explicit'][i])
            for i,d in enumerate(drawlist)]
    tables={'observed_runs.csv':observed,'null_runs.csv':null,'null_maxima.csv':maxima,
            'observed_modules.csv':mods,'observed_assignments.csv':ass,'eligible_module_members.csv':members,
            'identity_slots.csv':slot_map,'degree_strata.csv':strata_rows,'module_recurrence.csv':recurrence}
    for name,rows in tables.items():
        audit.write(out,name,rows)
    summary=dict(status='REAL_IDENTITY_NULL_COMPLETE_REVIEW_REQUIRED' if complete else 'REAL_IDENTITY_NULL_SMOKE_NO_INFERENCE',
                 config=cfg,graph_nodes=g.n,intralayer_edges=len(g.edges),explicit_identity_edges=len(g.links),
                 triples=len(g.ids),identity_slots=len(slots),movable_strata=len(buckets),
                 singleton_strata=sum(len(v)==1 for v in buckets.values()),
                 null_draws_completed=len(drawlist),fits=len(observed)+len(null),
                 primary_p_joint=graph_p,observed=observed,
                 minimum_changed_slots=min((r['changed_slots'] for r in null),default=0),
                 mean_null_maximum=mean(null_joint) if null_joint else '',
                 median_null_maximum=median(null_joint) if null_joint else '')
    audit.store_json(out/'summary.json',summary)
    audit.store_json(out/'output_sha256.json',{p.name:audit.sha(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    bundle=out/'Step03C_review_bundle.zip'
    with zipfile.ZipFile(bundle,'x',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.suffix in ('.csv','.json'):
                z.write(p,p.name)
    for r in observed:
        print(r['arm'],'seed',r['seed'],'qualifying',r['qualifying'],
              'F',round(r['objective'],6),'joint p',r['p_joint_max'],'calibrated',r['calibrated_modules'])
    print('Joint primary graph p:',graph_p if complete else 'not computed (smoke only)')
    print('Status:',summary['status'])
    print('Review:',bundle)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=min(4,os.cpu_count() or 1))
    parser.add_argument('--resume',type=Path,help='Exact path to a previously incomplete run directory')
    parser.add_argument('--smoke',action='store_true',help='Only observed fits and two null draws; no p-values')
    args=parser.parse_args()
    audit.check(1<=args.workers<=16,'Choose 1 to 16 workers')
    verify_inputs()
    cfg=config('smoke' if args.smoke else 'full')
    mode=ROOT/'Results'/'Step03C'
    n=2 if args.smoke else B
    if args.resume:
        out=args.resume.resolve()
        audit.check(out.parent==mode.resolve() and out.is_dir(),'Resume must refer to a Step03C run in this package')
        audit.check(not (out/'Step03C_review_bundle.zip').exists(),'Run is already finalized')
        audit.check(json.loads((out/'config.json').read_text(encoding='utf-8'))==cfg,'Resume configuration differs')
    else:
        out=mode/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
        out.mkdir(parents=True,exist_ok=False)
        atomic_json(out/'config.json',cfg)
    ck=out/'checkpoints';ck.mkdir(exist_ok=True)
    results={}
    for d in range(n+1):
        p=ck/f'draw_{d:03d}.json'
        if p.exists():
            results[d]=load_checkpoint(p,cfg,d)
    pending=[d for d in range(n+1) if d not in results]
    print('Step03C',cfg['mode'],'|',n+1,'draws including observed | workers',args.workers,'| resume',str(out),flush=True)
    # Initialize one reference copy in each worker. The parent loads it only for serial
    # execution or finalization. Each draw stores an independent hash-verified checkpoint.
    if args.workers==1:
        init_worker()
        for d in pending:
            r=run_draw(d); save_checkpoint(ck/f'draw_{d:03d}.json',cfg,r); results[d]=r
            print('draw',d,'complete |',len(results),'/',n+1,flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers,initializer=init_worker) as pool:
            jobs={pool.submit(run_draw,d):d for d in pending}
            for f in as_completed(jobs):
                d=jobs[f];r=f.result()
                audit.check(r['draw']==d,'Worker draw mismatch')
                save_checkpoint(ck/f'draw_{d:03d}.json',cfg,r);results[d]=r
                print('draw',d,'complete |',len(results),'/',n+1,flush=True)
        init_worker()
    audit.check(len(results)==n+1,'Run incomplete')
    summarize(out,results,cfg,not args.smoke)


if __name__=='__main__':
    main()
