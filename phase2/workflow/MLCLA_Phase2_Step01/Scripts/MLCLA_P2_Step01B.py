"""Exploratory conditional identity shuffle. Always reads the pinned Phase 2 snapshot."""
from collections import Counter
import csv, json, zipfile, random, platform, sys
from pathlib import Path
from statistics import mean, median
from datetime import datetime, timezone
sys.dont_write_bytecode=True
import MLCLA_P2_Step01 as audit

B=999
SEED=1729
LAYERS=('COPD mRNA-mRNA co-expression','miRNA (cross edges to mRNA)','LUAD mRNA-mRNA co-expression')
SEEDS=list(range(1,20))+[42]

def prepare(z,seed,genes):
    lab={r['node']:r['community'] for r in audit.rows(z,f'seeds/seed_{seed:02d}/assignments.csv')}
    layer={n:n.split('_',1)[0] for n in lab}
    blocks=audit.groups({n:(layer[n],c) for n,c in lab.items()})
    key={b:audit.sha(json.dumps(sorted(ns),separators=(',',':')).encode()) for b,ns in blocks.items()}
    codes={b:i for i,b in enumerate(sorted(blocks,key=key.get))}
    block_layer=[0]*len(codes)
    original=[None]*len(codes)
    for (l,c),i in codes.items():
        block_layer[i]=1<<LAYERS.index(l)
        original[i]=c
    triple=[[codes[l,lab[l+'_'+g]] for g in genes] for l in LAYERS]
    ids={g:tuple(l+'_'+g for l in LAYERS) for g in genes}
    ref=audit.relink(lab,layer,ids)
    counts=audit.strict(ref,ids)
    target=(round(450*audit.agreement(ref,ids)),max(map(len,counts.values()),default=0),len(audit.qualifies(counts)))
    return (block_layer,original,triple),target

def stats(state,p,q):
    layer,orig,(a,b,c)=state
    edges=Counter()
    ns=list(zip(a,[b[k] for k in p],[c[k] for k in q]))
    for x,y,z in ns:
        u,v,w=sorted((x,y,z))
        edges[u,v]+=1;edges[v,w]+=1;edges[u,w]+=1
    parent=list(range(len(layer)))
    taken=layer.copy()
    # Numeric block indices are in ascending digest order.
    prev=0
    for (x,y),w in sorted(edges.items(),key=lambda t:(-t[1],t[0])):
        if orig[x]==orig[y]:
            prev+=w
        while parent[x]!=x:x=parent[x]
        while parent[y]!=y:y=parent[y]
        if not (taken[x]&taken[y]):
            parent[y]=x
            taken[x]|=taken[y]
    for k in range(len(parent)):
        while parent[k]!=parent[parent[k]]:parent[k]=parent[parent[k]]
    score=sum(w for (x,y),w in edges.items() if parent[x]==parent[y])
    best=parent if score>prev else orig
    group=Counter(best[x] for x,y,z in ns if best[x]==best[y]==best[z])
    return max(score,prev),max(group.values(),default=0),sum(v>=audit.MIN_IDS for v in group.values())

def summarize(outcomes):
    return dict(positive_seeds=sum(t[2]>0 for t in outcomes),
                mean_qualifying=mean(t[2] for t in outcomes),
                mean_max_strict=mean(t[1] for t in outcomes),
                mean_alignment=mean(t[0] for t in outcomes)/450)

def main():
    audit.check(audit.sha(audit.REFERENCE.read_bytes())==audit.PIN,'Damaged reference')
    rng=random.Random(SEED)
    with zipfile.ZipFile(audit.REFERENCE) as z:
        genes=sorted(r['Gene'] for r in audit.rows(z,'real/MLCLA_corrected_150_shared_genes.csv'))
        prepared=[prepare(z,s,genes) for s in SEEDS]
    index=list(range(len(genes)))
    observed=[stats(d,index,index) for d,t in prepared]
    audit.check(observed==[t for d,t in prepared],'Mismatch with Step 01')
    observed=summarize(observed)
    draws=[]
    for i in range(1,B+1):
        p,q=index.copy(),index.copy()
        rng.shuffle(p);rng.shuffle(q)
        # Within each permutation the same shuffled correspondences are used across all 20 seeds.
        draw=summarize([stats(d,p,q) for d,t in prepared])
        draws.append(dict(draw=i,**draw))
        if i%200==0:print('Shuffles',i,'/',B,flush=True)
    stats_table=[]
    for k,v in observed.items():
        sample=sorted(x[k] for x in draws)
        count=sum(x>=v for x in sample)
        stats_table.append(dict(statistic=k,observed=v,shuffle_mean=mean(sample),shuffle_median=median(sample),
                            shuffle_p025=sample[24],shuffle_p975=sample[974],n_ge=count,
                            upper_tail_fraction_plus_one=(1+count)/(B+1)))
    out=audit.ROOT/'Results'/'Step01B'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    out.mkdir(parents=True,exist_ok=False)
    audit.write(out,'identity_shuffles.csv',draws)
    audit.write(out,'shuffle_summary.csv',stats_table)
    audit.store_json(out/'settings.json',dict(draws=B,seed=SEED,empirical_seeds=SEEDS,python=platform.python_version(),
        reference_sha256=audit.PIN,script_sha256=audit.sha(Path(__file__).read_bytes()),
        parent_script_sha256=audit.sha(Path(audit.__file__).read_bytes()),fixed_layer=LAYERS[0],
        scope='Conditional exploratory check on fixed within-layer blocks, no optimizer or sample resampling.'))
    print(*stats_table,sep='\n')
    print('Summary:',out/'shuffle_summary.csv')

if __name__=='__main__':
    main()
