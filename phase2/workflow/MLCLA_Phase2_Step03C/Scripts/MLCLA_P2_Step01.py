"""MLCLA-Net Phase 2. Read-only reconciliation, archived recovery and alignment diagnostic.
Python 3.10+ standard library. Run from Phase 2 using py -3.12 Scripts/MLCLA_P2_Step01.py
"""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from itertools import combinations, product
from pathlib import Path
from statistics import mean, median
import csv, io, json, hashlib, zipfile, re, sys, os, math, argparse, platform

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "Data" / "Step01_reference.zip"
PIN = "10ca6ce04859c12a28243ddefd9c628da4eff06b696226083e19759284ac0b84"
LAM = (0.10, 0.25, 0.50, 1.00)
MIN_IDS = 5
TARGETS = {
    "Corrected_Harmonized_Supra_Network_MLCLA_Input.csv":"bdc73ad737cb8051919bc089054f5378e74bb25acff8a2475783a4c7ebb16a08",
    "MLCLA_corrected_150_shared_genes.csv":"98a664e07cfef305cddf66dfff56e3edda198fa3cd49c19c1bb775cc1fbd1a78",
    "corrected_structural_benchmark_summary.csv":"8ef93d6ff776e369287dca542fb56ff1f4c7ccc6aa8b215d9b3802532a98f613",
    "corrected_community_detail.csv":"7653e1b61aa85f361bf41caa2e4a04459f34e5338ce7c12e2aacf40332faf6b1",
    "corrected_shared_gene_alignment_detail.csv":"f98a7798add5391c53ded5b12e2de1537038fd44d5e79d5bb471205906c67669"
}

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def close(x,y):
    check(math.isclose(float(x),float(y),abs_tol=1e-9,rel_tol=1e-9), f"Mismatch {x} vs {y}")

def sha(data):
    return hashlib.sha256(data).hexdigest()

def rows(z, path):
    return csv.DictReader(io.StringIO(z.read(path).decode('utf-8-sig'),newline=''))

def write(folder, name, data):
    if not data:
        return
    with (folder/name).open("x", encoding="utf-8-sig", newline="") as f:
        w=csv.DictWriter(f, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)

def store_json(path, data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")

def reconcile(p1, origins, out):
    """Match only known-size files and recognized project ZIP members. No extracts or code execution."""
    targets={r['sha256']:r for r in origins}
    sizes={r['size'] for r in origins}
    archives={r['source_sha256'] for r in origins}
    names={Path(r['member']).name.casefold() for r in origins}
    hits={}; issues=Counter(); counts=Counter(); seen_zips=set()
    def match(buf,kind):
        h=sha(buf)
        if h in targets:
            hits.setdefault(h,kind)
    def scan_error(e):
        issues[type(e).__name__]+=1
    if p1:
        for folder,dirs,files in os.walk(p1,followlinks=False,onerror=scan_error):
            def skip(p):
                return p.is_symlink() or getattr(p,'is_junction',lambda:False)()
            dirs[:]=[d for d in dirs if d.casefold() not in {'.git','.venv','venv','__pycache__','node_modules'} and not skip(Path(folder)/d)]
            for f in files:
                p=Path(folder)/f
                if skip(p):
                    continue
                try:
                    counts['files_seen']+=1
                    size=p.stat().st_size
                    norm=re.sub(r'\s*\(\d+\)(?=\.[^.]+$)','',f.casefold())
                    if p.suffix.lower() in ('.csv','.py') and size in sizes and (norm in names or 'mlcla' in norm or 'benchmark' in norm):
                        match(p.read_bytes(),'loose_file')
                    elif p.suffix.lower()=='.zip' and size<=250_000_000 and re.search('mlcla|synthetic|benchmark|harmoniz|multiseed|supra',f,re.I):
                        counts['zip_scanned']+=1
                        if size<15_000_000:
                            h=sha(p.read_bytes())
                            if h in archives:
                                seen_zips.add(h)
                                for r in origins:
                                    if r['source_sha256']==h:
                                        hits[r['sha256']]='exact_zip'
                                continue
                        with zipfile.ZipFile(p) as z:
                            for m in z.infolist():
                                if m.file_size in sizes and m.filename.replace(chr(92),'/').split('/')[-1].casefold() in names:
                                    match(z.read(m),'zip_member')
                except (OSError, EOFError, RuntimeError, zipfile.BadZipFile,ValueError) as e:
                    scan_error(e)
    status='no_phase1_found' if not p1 else 'matched' if len(hits)==len(targets) else 'partial_or_different_layout'
    links=[dict(reference=r['reference'],sha256=r['sha256'],match=hits.get(r['sha256'],'unconfirmed')) for r in origins]
    write(out,'phase1_matches.csv',links)
    return dict(status=status,scan_counts=dict(counts),warnings=dict(issues),exact_source_zips=len(seen_zips),
                reference_files_matched=sum(i['match']!='unconfirmed' for i in links),reference_files=len(links),
                table_S4_5_hashes_matched=sum(h in hits for h in TARGETS.values()))

def groups(labels):
    out=defaultdict(set)
    for n,c in labels.items():
        out[c].add(n)
    return dict(out)

def load_assignment(z,name,layer):
    d={}
    for r in rows(z,name):
        node=r['node']
        check(node not in d and r['community'],f"Duplicate node or empty label in {name}")
        d[node]=r['community']
    check(d.keys()==layer.keys(),f"Node universe differs in {name}")
    return d

def triples(layer,base):
    idx=groups(base)
    check(all(len({layer[n] for n in nodes})==len(nodes) for nodes in idx.values()),'Repeated layer for same ID')
    return {i:tuple(sorted(nodes)) for i,nodes in idx.items() if len(nodes)==3}

def strict(labels,ids):
    inside=defaultdict(set)
    for gene,(a,b,c) in ids.items():
        if labels[a]==labels[b]==labels[c]:
            inside[labels[a]].add(gene)
    return dict(inside)

def qualifies(inside):
    return {k:v for k,v in inside.items() if len(v)>=MIN_IDS}

def agreement(labels,ids):
    return sum(labels[a]==labels[b] for ns in ids.values() for a,b in combinations(ns,2))/(3*len(ids))

def ari(truth,pred,nodes):
    def pairs(vs):
        return sum(n*(n-1)//2 for n in Counter(vs).values())
    n=len(nodes)
    p=pairs(truth[i] for i in nodes)
    q=pairs(pred[i] for i in nodes)
    t=pairs((truth[i],pred[i]) for i in nodes)
    exp=p*q/(n*(n-1)/2)
    denom=(p+q)/2-exp
    return (t-exp)/denom if denom else 1.0

def jac(a,b):
    return len(a&b)/len(a|b)

def compare(gt,truth_ids,pred,inside):
    """Exact maximum-total Jaccard one-to-one pairing with unmatched communities allowed."""
    keys=sorted(truth_ids)
    pc=sorted(inside)
    check(len(keys)<=6,'Expected six planted groups')
    matrix=[[jac(pred[x],gt[y]) for y in keys] for x in pc]
    states={0:(0.,())}
    for scores in matrix:
        new={}
        for mask,(total,choices) in states.items():
            for j in [-1]+[i for i,v in enumerate(scores) if v and not mask>>i&1]:
                newmask=mask if j<0 else mask | (1<<j)
                val=(total+(scores[j] if j>=0 else 0),choices+(j,))
                if newmask not in new or val>new[newmask]:
                    new[newmask]=val
        states=new
    _,choice=max(states.values())
    result=[]
    for i,(x,j) in enumerate(zip(pc,choice)):
        y=keys[j] if j>=0 else ''
        result.append(dict(predicted=x,planted=y,pred_nodes=len(pred[x]),pred_strict_ids=len(inside[x]),
                           shared_nodes=len(pred[x]&gt[y]) if y else 0,
                           node_jaccard=matrix[i][j] if y else 0.,best_node_jaccard=max(matrix[i]),
                           strict_id_jaccard=jac(inside[x],truth_ids[y]) if y else 0.))
    return result

def relink(labels,layer,ids):
    """Exploratory control. No planted labels or evaluation scores enter this function."""
    block={n:(layer[n],c) for n,c in labels.items()}
    blocks=groups(block)
    # Tie order uses digests of node sets, independent of the arbitrary community names.
    key={b:sha(json.dumps(sorted(ns),separators=(',',':')).encode()) for b,ns in blocks.items()}
    weights=Counter(tuple(sorted((block[a],block[b]))) for ns in ids.values() for a,b in combinations(ns,2))
    parent={b:b for b in blocks}
    layers={b:{b[0]} for b in blocks}
    def find(b):
        while parent[b]!=b:
            b=parent[b]
        return b
    for a,b in sorted(weights,key=lambda p:(-weights[p],*sorted((key[p[0]],key[p[1]])))):
        a,b=find(a),find(b)
        if layers[a].isdisjoint(layers[b]):
            parent[b]=a
            layers[a]|=layers[b]
    candidate={n:key[find(b)] for n,b in block.items()}
    # A full within-layer equivalence check for every node, not only the 150 IDs.
    check(len(set(candidate.values()))==len(set(parent.values()) & {b for b in blocks if parent[b]==b}), 'Block digest collision')
    check(len({(layer[n],candidate[n]) for n in labels})==len(blocks),'Within-layer blocks changed')
    if agreement(candidate,ids)>agreement(labels,ids):
        return candidate
    return labels

def relation_scores(truth,pred,ids):
    counts=Counter((truth[a]==truth[b],pred[a]==pred[b]) for v in ids.values() for a,b in combinations(v,2))
    tp,tn,fp,fn=[counts[k] for k in ((True,True),(False,False),(False,True),(True,False))]
    return dict(tp=tp,tn=tn,fp=fp,fn=fn,pair_F1=2*tp/(2*tp+fp+fn),
                balanced_accuracy=(tp/(tp+fn)+tn/(tn+fp))/2 if tn+fp else None)

def synthetic(z,out):
    base_rows={r['task_id']:r for r in rows(z,'base/synthetic_benchmark_per_run.csv') if r['method']=='MLCLA'}
    all_rows=list(rows(z,'sweep/MLCLA_synthetic_lambda_sensitivity_per_run.csv'))
    by_key={(r['task_id'],float(r['lambda'])):r for r in all_rows}
    check(len(base_rows)==90 and len(all_rows)==len(by_key)==360,'Run count failed')
    per_truth=[]; per_run=[]; details=[]; seeds=set()
    for mu,rho,rep in product((.1,.3,.5),(1.,.8,.6),range(1,11)):
        task=f'mu{mu:.2f}_rho{rho:.2f}_rep{rep:02d}'.replace('.','p')
        source=base_rows[task]
        check(source['topology_seed'] not in seeds,'Repeated topology seed')
        seeds.add(source['topology_seed'])
        folder='base/tasks/'+task+'/'
        data=list(rows(z,folder+'ground_truth.csv'))
        truth={r['node']:r['truth_community'] for r in data}
        layer={r['node']:r['layer'] for r in data}
        ids=triples(layer,{r['node']:r['base_id'] for r in data})
        truth_ids=qualifies(strict(truth,ids)); gt=groups(truth); layers=groups(layer)
        check(len(data)==len(truth)==1800 and len(gt)==6 and len(layers)==3 and len(ids)==150,'Truth dimensions')
        check(all(len(a&b)==100 for a in gt.values() for b in layers.values()),'Unbalanced planted blocks')
        check(sum(map(len,strict(truth,ids).values()))==round(rho*150),'Inconsistent truth alignment')
        for k,members in sorted(gt.items()):
            v=strict(truth,ids).get(k,set())
            per_truth.append(dict(task=task,planted=k,nodes=len(members),strict_ids=len(v),qualifies=int(k in truth_ids)))
        for lam in LAM:
            r=by_key[task,lam]
            for k in ['topology_seed','nodes_total','edges_total','identity_edges','truth_all3_aligned_shared_IDs']:
                close(source[k],r[k])
            close(mu,r['mu']);close(rho,r['rho']);close(rep,r['replicate'])
            # The extension script omits method in its 270 new MLCLA-only rows.
            check(r['method']=='MLCLA' or (lam!=.1 and r['method']==''),'Incorrect method')
            if lam==.10:
                for k in ('ARI_full','ARI_layer_mean','qualifying_communities','MLCLA_best_alignment'):
                    close(source[k],r[k])
            dn=folder if lam==.1 else 'sweep/tasks/'+task+'_lambda'+str(lam).replace('.','p')+'/'
            pred=load_assignment(z,dn+'MLCLA_assignment.csv',layer)
            ctrl=relink(pred,layer,ids)
            for tag,lab in [('original',pred),('exploratory',ctrl)]:
                prefix=dict(task=task,mu=mu,rho=rho,rep=rep,coupling=lam,version=tag)
                inner=strict(lab,ids); eligible=qualifies(inner); partition=groups(lab)
                matches=compare(gt,truth_ids,partition,eligible)
                details.extend({**prefix,**m} for m in matches)
                a=agreement(lab,ids)
                score=ari(truth,lab,truth)
                layer_ari=mean(ari(truth,lab,l) for l in layers.values())
                rel=relation_scores(truth,lab,ids)
                q=float(r['MLCLA_best_average_modularity'])
                if tag=='original':
                    for x,k in [(len(partition),'detected_communities'),(len(eligible),'qualifying_communities'),
                                (sum(map(len,eligible.values())),'shared_IDs_in_qualifying'),(score,'ARI_full'),
                                (layer_ari,'ARI_layer_mean'),(a,'MLCLA_best_alignment'),(q+lam*a,'MLCLA_best_objective'),
                                ((rel['tp']+rel['tn'])/450,'shared_pair_relation_accuracy')]:
                        close(x,r[k])
                per_run.append(dict(**prefix,truth_n=len(truth_ids),predicted_n=len(eligible),
                       max_strict_ids=max(map(len,inner.values()),default=0),alignment=a,
                       mean_Q_archived=q,objective=q+lam*a,full_ARI=score,layer_ARI=layer_ari,**rel,
                       sum_jaccard=sum(m['node_jaccard'] for m in matches),
                       **{f'J{t}':sum(m['node_jaccard']>=t/100 for m in matches) for t in (25,50,75)}))
    write(out,'planted.csv',per_truth); write(out,'runs.csv',per_run); write(out,'matches.csv',details)
    summaries=[]
    for kind in ('original','exploratory'):
        for lam in LAM:
            run=[r for r in per_run if r['version']==kind and r['coupling']==lam]
            for mu,rho in [('all','all')]+list(product((.1,.3,.5),(1.,.8,.6))):
                subset=[r for r in run if mu=='all' or (r['mu'],r['rho'])==(mu,rho)]
                totals={k:sum(r[k] for r in subset) for k in ['truth_n','predicted_n','J25','J50','J75']}
                averages={k:mean(r[k] for r in subset) for k in ('layer_ARI','full_ARI','alignment','pair_F1')}
                summaries.append(dict(version=kind,coupling=lam,mu=mu,rho=rho,graphs=len(subset),
                    positive_graphs=sum(r['predicted_n']>0 for r in subset),**totals,
                    mean_matched_J_per_planted=sum(r['sum_jaccard'] for r in subset)/totals['truth_n'],
                    max_strict_ids=max(r['max_strict_ids'] for r in subset),**averages))
    write(out,'recovery_summary.csv',summaries)
    return [r for r in summaries if r['mu']=='all' or (r['mu'],r['rho'])==(.1,1.)]

def real_data(z,out):
    evidence=[]
    for f,h in TARGETS.items():
        actual=sha(z.read('real/'+f))
        check(h==actual,'Table S4.5 differs for '+f)
        evidence.append(dict(file=f,S4_5_SHA256=h,observed=actual))
    write(out,'hashes.csv',evidence)
    edges=set(); link=set(); intra=defaultdict(list); layer={}; base={}; degree=Counter()
    for r in rows(z,'real/Corrected_Harmonized_Supra_Network_MLCLA_Input.csv'):
        a,b=sorted((r['Source'],r['Target']))
        check(a!=b and (a,b) not in edges and float(r['Weight'])==1.,'Unexpected graph row')
        edges.add((a,b))
        for n in (a,b):
            layer[n],base[n]=n.split('_',1)
        if layer[a]==layer[b]:
            intra[layer[a]].append((a,b))
            degree[a]+=1;degree[b]+=1
        else:
            check(base[a]==base[b],'Unequal identity endpoints')
            link.add((a,b))
    check((len(layer),len(edges),len(link))==(9546,187672,2319),'Graph counts differ')
    ids=triples(layer,base)
    check(set(ids)=={r['Gene'] for r in rows(z,'real/MLCLA_corrected_150_shared_genes.csv')} and len(ids)==150,
          'Three-way gene set differs')
    possible={pair for ns in groups(base).values() for pair in combinations(sorted(ns),2)}
    absent=possible-link
    reasons={r['BaseIdentifier']:r['ExclusionReason'] for r in rows(z,'real/Excluded_Ambiguous_Identity_Candidates.csv')}
    check(set(reasons)=={base[a] for a,b in absent},'Unexpected excluded identifier')
    write(out,'identity_exclusions.csv',[dict(identifier=base[a],layer_1=layer[a],layer_2=layer[b],
          reason=reasons[base[a]],explicit_edge='absent',name_based_lookup='possible') for a,b in sorted(absent)])
    def modularity(lab):
        qs=[]
        for l,pairs in intra.items():
            n=len(pairs)
            total=Counter()
            for u in layer_nodes[l]:
                total[lab[u]]+=degree[u]
            qs.append(sum(lab[a]==lab[b] for a,b in pairs)/n-sum((k/(2*n))**2 for k in total.values()))
        return mean(qs)
    layer_nodes=groups(layer)
    frozen=load_assignment(z,'real/MLCLA_corrected_lambda0.1_assignments.csv',layer)
    empirical=[]; methods=[]
    for r in rows(z,'real/corrected_structural_benchmark_summary.csv'):
        name=r['method']
        part=frozen if name=='MLCLA' else load_assignment(z,'real/'+name+'_assignments.csv',layer)
        inside=strict(part,ids)
        q=modularity(part)
        for actual,field in [(len(set(part.values())),'total_communities'),(len(qualifies(inside)),'qualifying_communities_all3_plus_ge5_shared'),
                             (sum(map(len,inside.values())),'aligned_shared_genes_all3'),(q,'average_intralayer_modularity')]:
            close(actual,r[field])
        methods.append(dict(method=name,communities=len(set(part.values())),qualifying=len(qualifies(inside)),
             strict_ids=sum(map(len,inside.values())),pair_alignment=agreement(part,ids),mean_Q=q))
    check(len(methods)==6,'Incomplete benchmark')
    write(out,'empirical_baselines.csv',methods)
    for r in rows(z,'seeds/MultiSeed_Run_Summary.csv'):
        seed=int(r['seed'])
        orig=load_assignment(z,f'seeds/seed_{seed:02d}/assignments.csv',layer)
        if seed==42:
            check(orig==frozen,'Seed 42 differs from frozen labels')
        ctrl=relink(orig,layer,ids)
        q=modularity(orig)
        close(q,modularity(ctrl)); close(q,r['average_modularity']); close(r['lambda'],.1)
        close(agreement(orig,ids),r['interlayer_alignment'])
        close(q+.1*agreement(orig,ids),r['objective'])
        close(sum(map(len,strict(orig,ids).values())),r['strict_aligned_shared_genes'])
        close(len(qualifies(strict(orig,ids))),r['qualifying_communities'])
        for tag,lab in [('original',orig),('exploratory',ctrl)]:
            v=strict(lab,ids); a=agreement(lab,ids)
            empirical.append(dict(seed=seed,version=tag,mean_Q=q,alignment=a,objective=q+.1*a,
                                  strict_ids=sum(map(len,v.values())),qualifying=len(qualifies(v)),
                                  max_strict_ids=max(map(len,v.values()),default=0)))
        if seed==42:
            write(out,'seed42_comparison.csv',[dict(node=n,original=orig[n],exploratory=ctrl[n]) for n in sorted(layer)])
    check({d['seed'] for d in empirical}==set(range(1,20))|{42} and len(empirical)==40,'Seed coverage')
    write(out,'empirical_seeds.csv',empirical)
    return dict(S4_5_matched=len(evidence),nodes=len(layer),edges=len(edges),interlayer=len(link),
           intra_edges={a:len(v) for a,v in intra.items()},triple_ids=len(ids),excluded_pairs=len(absent),
           seeds_checked=20,original_positive_seeds=sum(x['qualifying']>0 for x in empirical if x['version']=='original'),
           exploratory_positive_seeds=sum(x['qualifying']>0 for x in empirical if x['version']=='exploratory'),
           seed42=[x for x in empirical if x['seed']==42])

def locate(arg):
    if arg:
        p=Path(arg).resolve()
        check(p.is_dir(),'Cannot find the specified Phase 1 directory.')
    else:
        roots=[p for p in ROOT.parent.iterdir() if p.is_dir() and re.fullmatch(r'phase[ _-]*0?1',p.name,re.I)]
        if len(roots)!=1:
            return None
        p=roots[0].resolve()
    check(p!=ROOT and p not in ROOT.parents and ROOT not in p.parents, 'Use separate Phase 1 and 2 folders.')
    return p

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--phase1',help='Path to a read-only Phase 1 project folder')
    parser.add_argument('--reference-only',action='store_true',help='Skip the local Phase 1 comparison')
    args=parser.parse_args()
    p1=None if args.reference_only else locate(args.phase1)
    check(sha(REFERENCE.read_bytes())==PIN,'Reference ZIP differs from the frozen package. Obtain a fresh copy.')
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    out=ROOT/'Results'/'Step01'/stamp
    out.mkdir(parents=True,exist_ok=False)
    print('MLCLA-Net | Phase 2 | Step 01',flush=True)
    with zipfile.ZipFile(REFERENCE) as z:
        origins=json.loads(z.read('origins.json'))
        for rec in origins:
            check(sha(z.read(rec['reference']))==rec['sha256'],'Damaged reference member')
        audit=reconcile(p1,origins,out)
        if args.reference_only:
            audit['status']='skipped'
        print('Local Phase 1 comparison:',audit['status'],'| S4.5:',audit['table_S4_5_hashes_matched'],'/ 5',flush=True)
        print('Analyzing the included reference snapshot. No Phase 1 files are being modified.',flush=True)
        real=real_data(z,out)
        summaries=synthetic(z,out)
    result=dict(project='MLCLA-Net COPD-LUAD',status='ARCHIVE_AUDIT_COMPLETE_REVIEW_REQUIRED',
                reference_sha256=PIN,script_sha256=sha(Path(__file__).read_bytes()),python=platform.python_version(),
                phase1=audit,reference_graph=real,synthetic=summaries,
                scope='Archived assignments only. No optimization rerun. Exploratory relinking is a new post hoc control.')
    store_json(out/'summary.json',result)
    store_json(out/'output_sha256.json',{p.name:sha(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    with zipfile.ZipFile(out/'Step01_review_bundle.zip','x',compression=zipfile.ZIP_DEFLATED) as bundle:
        for p in sorted(out.iterdir()):
            if p.suffix in ('.csv','.json') and p.name!='seed42_comparison.csv':
                bundle.write(p,p.name)
    print('Reference checks: S4.5 5/5 | 20 archived empirical seeds | 360 synthetic partitions')
    print('Original MLCLA: coupling | positive graphs | qualifying modules | matched at J >= 0.50')
    for r in summaries:
        if r['version']=='original' and r['mu']=='all':
            print(f"{r['coupling']:.2f} | {r['positive_graphs']}/90 | {r['predicted_n']} | {r['J50']}/540")
    print('Status:',result['status'])
    print('Review:',out/'Step01_review_bundle.zip')

if __name__=='__main__':
    try:
        main()
    except Exception as exc:
        sys.exit(f'AUDIT INCOMPLETE | {type(exc).__name__}: {exc}')
