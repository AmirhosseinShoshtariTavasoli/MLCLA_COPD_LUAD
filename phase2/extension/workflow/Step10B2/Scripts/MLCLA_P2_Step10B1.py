"""Frozen WGCNA consensus comparison on the reviewed shared gene universe."""
import argparse, csv, hashlib, io, json, os, re, shutil, subprocess, sys, zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

ROOT=Path(__file__).resolve().parents[1]
PINS={
    'Step04F':'924bc0b2d348d55b8d52a2609ee8be3926f85b344a9307f0cda69fed85ac76cc',
    'Step06A':'e046236b2d6aae28ba6578386924e8a5e2d97ff64bf7a3dd2ff8ce854678a796',
    'Step07A':'f711353c02db78695a3e7ecf2e13219d9fbf2119a299601e3af7f00e853a379f',
    'Step10A1':'56cf93ce194d15b0c19c9b20795f3a44f6e70a092a154f11394fd5514b2b2f53'}
COUNTS={'Step04F':6,'Step06A':5,'Step07A':8,'Step10A1':9}
CORE={12:50,28:66,34:39,64:39}
POWERS=(12,6)
NGENES=1596
SEED=2026121912
def require(ok,msg):
    if not ok: raise ValueError(msg)
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def digest(b): return hashlib.sha256(b).hexdigest()
def jwrite(path, obj): Path(path).write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+'\n',encoding='utf-8')
def jread(path): return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def readcsv(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def writecsv(path, rows, fields):
    with Path(path).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def verify_review(step,run=None):
    fn=step+'_review_bundle.zip'; p=ROOT/'Data'/fn
    require(sha(p)==PINS[step],step+' pinned archive differs')
    if run is not None: require(sha(run/fn)==PINS[step],step+' local archive differs')
    with zipfile.ZipFile(p) as z:
        mm=json.loads(z.read('output_sha256.json'))
        require(len(mm)==COUNTS[step] and len(z.namelist())==len(mm)+1 and set(z.namelist())==set(mm)|{'output_sha256.json'},step+' review inventory differs')
        result={}
        if run is not None: require(sha(run/'output_sha256.json')==digest(z.read('output_sha256.json')),step+' local manifest differs')
        for n,h in mm.items():
            b=z.read(n);require(digest(b)==h,step+' digest mismatch: '+n)
            if run is not None: require(sha(run/n)==h,step+' local report differs: '+n)
            result[n]=json.loads(b) if n.endswith('.json') else list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    print(step,'pinned review verified',flush=True)
    return result
def checked(path,h):
    require(sha(path)==h,'Pinned private artifact differs: '+path.name)
    return path
def read_background(run06,rev06,run07,rev07):
    m=rev06['graph_artifact_sha256.json']; local=run06/'LOCAL_ONLY'
    # Verify the exact positive graph artifacts used for defining the common universe.
    for n in ('positive_60_nodes.csv','positive_60_identity_links.csv','positive_60_intralayer_edges.csv'):
        checked(local/n,m[n])
    nodes=readcsv(local/'positive_60_nodes.csv')
    links=readcsv(local/'positive_60_identity_links.csv')
    require(len(nodes)==len({r['node_id'] for r in nodes})==len({(r['layer'],r['hgnc_id']) for r in nodes}),'Duplicate graph nodes')
    nd={r['node_id']:r for r in nodes}
    universe={r['hgnc_id'] for r in links}
    require(len(universe)==len(links)==NGENES,'Identity universe size differs')
    require(all(nd[r['copd_node']]['layer']=='COPD' and nd[r['luad_node']]['layer']=='LUAD' and nd[r['copd_node']]['hgnc_id']==nd[r['luad_node']]['hgnc_id']==r['hgnc_id'] and r['relation']=='exact_HGNC_identity' for r in links),'Invalid identity linkage')
    genes_by_layer={d:{r['hgnc_id'] for r in nodes if r['layer']==d} for d in ('COPD','LUAD')}
    require(universe==genes_by_layer['COPD']&genes_by_layer['LUAD'],'Shared universe mismatch')
    local=run07/'LOCAL_ONLY'; hh=rev07['local_artifact_sha256.json']
    for n in hh: checked(local/n,hh[n])
    bg=readcsv(local/'shared_background_mapping.csv')
    require(len(bg)==NGENES and {r['hgnc_id'] for r in bg}==universe and all(r['mapping_status']=='mapped' for r in bg),'Background cross-check failed')
    require(all(re.fullmatch(r'HGNC:[1-9]\d*',g) for g in universe),'Invalid canonical gene ID')
    core={k:set() for k in CORE};rows=readcsv(local/'frozen_core_gene_annotation.csv')
    for r in rows:
        k=int(r['community']);g=r['hgnc_id']
        require(k in core and g in universe,'Invalid frozen core member')
        core[k].add(g)
    require(len(rows)==len(set.union(*core.values()))==194 and {k:len(v) for k,v in core.items()}==CORE,'Frozen core membership differs')
    return sorted(universe),core
def select_matrix(path,genes,group,n):
    with np.load(path,allow_pickle=False) as a:
        ids=a['ids'].astype(str); x=a['expression']; groups=a['groups'].astype(str); prime=a['primary_samples']; eligible=a['primary_eligible']
        require(x.shape==(len(ids),len(groups)) and len(ids)==len(set(ids)) and eligible.shape==(len(ids),) and prime.shape==(len(groups),) and prime.dtype==bool and eligible.dtype==bool,'Expression schema differs')
        require(np.array_equal(prime,groups==group) and int(prime.sum())==n,'Discovery sample mask differs')
        index={g:i for i,g in enumerate(ids)}
        require(set(genes)<=set(index),'Shared gene absent from frozen expression')
        ii=[index[g] for g in genes];require(np.all(eligible[ii]),'Frozen gene is not primary-eligible')
        matrix=np.asarray(x[ii][:,prime],dtype=float)
    require(np.isfinite(matrix).all() and (np.ptp(matrix,axis=1)>0).all(),'Invalid discovery expression; no gene deletion permitted')
    ranks=rankdata(matrix,method='average',axis=1).T
    require(ranks.shape==(n,len(genes)) and np.isfinite(ranks).all(),'Invalid rank matrix')
    return ranks
def write_rank(path,X,genes):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(genes);w.writerows(X)
def read_membership(path,genes):
    rows=readcsv(path)
    require(len(rows)==len(genes) and [r['gene'] for r in rows]==genes,'WGCNA membership must retain all genes in frozen order')
    result={}
    for r in rows:
        require(re.fullmatch(r'0|[1-9][0-9]*',r['module']) is not None,'Invalid WGCNA numeric module label')
        result[r['gene']]=int(r['module'])
    return result
def summarize(labels,core,power):
    counts=Counter(labels.values())
    modules={k:{g for g,v in labels.items() if v==k} for k in sorted(counts) if k!=0}
    sizes=[dict(power=power,wgcna_module=k,genes=v,grey=(k==0)) for k,v in sorted(counts.items())]
    pairs=[];best=[]
    for cid,gs in sorted(core.items()):
        this=[]
        for k,ms in modules.items():
            overlap=len(gs&ms);union=len(gs|ms)
            row=dict(power=power,mlcla_core=cid,mlcla_genes=len(gs),wgcna_module=k,wgcna_genes=len(ms),overlap=overlap,jaccard=overlap/union,core_fraction=overlap/len(gs),wgcna_fraction=overlap/len(ms))
            this.append(row);pairs.append(row)
        top=sorted(this,key=lambda r:(-r['jaccard'],-r['overlap'],r['wgcna_module']))[0] if this else None
        best.append(dict(power=power,mlcla_core=cid,mlcla_genes=len(gs),core_assigned=sum(labels[g]!=0 for g in gs),grey=sum(labels[g]==0 for g in gs),best_module=top['wgcna_module'] if top and top['overlap']>0 else '',best_module_size=top['wgcna_genes'] if top and top['overlap']>0 else '',overlap=top['overlap'] if top else 0,jaccard=top['jaccard'] if top else 0.0,core_fraction=top['core_fraction'] if top else 0.0))
    return sizes,pairs,best
SIZE_FIELDS=['power','wgcna_module','genes','grey']
PAIR_FIELDS=['power','mlcla_core','mlcla_genes','wgcna_module','wgcna_genes','overlap','jaccard','core_fraction','wgcna_fraction']
BEST_FIELDS=['power','mlcla_core','mlcla_genes','core_assigned','grey','best_module','best_module_size','overlap','jaccard','core_fraction']
def public_bundle(out,names):
    require(all(Path(n).name==n and (out/n).is_file() for n in names),'Invalid public bundle inventory')
    jwrite(out/'output_sha256.json',{n:sha(out/n) for n in names})
    with zipfile.ZipFile(out/'Step10B1_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for n in sorted(names+['output_sha256.json']): z.write(out/n,n)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for step in ('step04f','step06a','step07a'): p.add_argument('--'+step,type=Path,required=True)
    p.add_argument('--rscript',default=shutil.which('Rscript'))
    a=p.parse_args()
    require(a.rscript is not None,'Rscript not available; follow START_HERE.txt to install/find R')
    rs=shutil.which(str(a.rscript))
    require(rs is not None,'Rscript executable not found')
    rs=str(Path(rs).resolve())
    v04=verify_review('Step04F',a.step04f);v06=verify_review('Step06A',a.step06a);v07=verify_review('Step07A',a.step07a);v10=verify_review('Step10A1')
    require(v10['summary.json']['status']=='DONOR_MAPPED_SENSITIVITY_COMPLETE_REVIEW_REQUIRED','Step10A1 status differs')
    genes,core=read_background(a.step06a,v06,a.step07a,v07)
    report={r['dataset']:r for r in v04['expression_preprocessing_summary.csv']}
    matrices={};source_hashes={}
    for d,group,n in [('COPD','case',17),('LUAD','tumor',117)]:
        scope=d+'_mRNA';r=report[scope];require(r['primary_group']==group and int(r['primary_samples'])==n,'Source discovery counts differ')
        path=checked(a.step04f/'LOCAL_ONLY'/(scope+'_processed.npz'),r['matrix_sha256'])
        matrices[d]=select_matrix(path,genes,group,n);source_hashes[d]=r['matrix_sha256']
    out=ROOT/'Results'/'Step10B1'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');loc=out/'LOCAL_ONLY';loc.mkdir(parents=True,exist_ok=False)
    for d,X in matrices.items():write_rank(loc/(d+'_ranks.tsv'),X,genes)
    rcode=ROOT/'Scripts'/'fit_consensus.R'
    cfg=dict(review_sha256=PINS,discovery_matrix_sha256=source_hashes,wrapper_sha256=sha(__file__),r_script_sha256=sha(rcode),rank_input_sha256={d:sha(loc/(d+'_ranks.tsv')) for d in matrices},n_genes=NGENES,discovery_samples={'COPD':17,'LUAD':117},primary_power=12,sensitivity_power=6,seed=SEED,networkType='signed',TOMType='signed',corType='pearson_on_within_cohort_average_ranks',calibration='single quantile',calibrationQuantile=.95,sampleForCalibration=False,consensusQuantile=0,deepSplit=2,minModuleSize=30,mergeCutHeight=.25,threads=1,blocks=1,grey_excluded=True,heldout_expression_used_for_fit=False,graph_universe_preselected_using_previous_edge_replication=True)
    jwrite(out/'frozen_config.json',cfg)
    print('Fitting WGCNA on 1,596 shared genes; COPD 17, LUAD 117. Power 12 primary; power 6 sensitivity.',flush=True)
    cmd=[rs,'--vanilla',str(rcode),str(loc)]
    env=os.environ.copy()
    for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):env[k]='1'
    with (loc/'R_console.log').open('w',encoding='utf-8') as log:
        proc=subprocess.run(cmd,cwd=loc,stdout=log,stderr=subprocess.STDOUT,env=env,check=False)
    if proc.returncode:
        print('R execution failed. See LOCAL_ONLY/R_console.log locally; no successful review was created.',flush=True)
        return 2
    for d in matrices: require(sha(loc/(d+'_ranks.tsv'))==cfg['rank_input_sha256'][d],'R input changed')
    version=readcsv(loc/'runtime.csv')
    require(len(version)==1 and set(version[0])=={'R_version','WGCNA_version','fastcluster_version','dynamicTreeCut_version','platform'} and all(version[0].values()),'R environment report missing or invalid')
    jwrite(out/'runtime.json',version[0])
    sizes=[];pairs=[];best=[];stats={}
    for power in POWERS:
        labels=read_membership(loc/f'wgcna_membership_power{power}.csv',genes)
        s,p,b=summarize(labels,core,power);sizes.extend(s);pairs.extend(p);best.extend(b)
        grey=sum(v==0 for v in labels.values());non_grey=len(set(labels.values())-{0})
        stats[str(power)]=dict(non_grey_modules=non_grey,assigned_genes=len(genes)-grey,grey_genes=grey)
        print('Power',power,'non-grey modules',non_grey,'assigned',len(genes)-grey,'grey',grey,flush=True)
        for row in b: print('  M'+str(row['mlcla_core']),'best overlap',row['overlap'],'Jaccard',round(row['jaccard'],4),flush=True)
    writecsv(out/'wgcna_module_sizes.csv',sizes,SIZE_FIELDS)
    writecsv(out/'all_core_module_overlaps.csv',pairs,PAIR_FIELDS)
    writecsv(out/'best_core_module_overlaps.csv',best,BEST_FIELDS)
    localnames=['COPD_ranks.tsv','LUAD_ranks.tsv','runtime.csv','R_console.log','sessionInfo.txt']+[f'wgcna_membership_power{p}.csv' for p in POWERS]
    jwrite(out/'local_artifact_sha256.json',{n:sha(loc/n) for n in localnames})
    jwrite(out/'summary.json',dict(status='WGCNA_CONSENSUS_DISCOVERY_COMPARISON_COMPLETE_REVIEW_REQUIRED',results=stats,universe=NGENES,core_genes=194,core_sizes=CORE,comparison_descriptive=True,heldout_evaluation_performed=False,independent_replication=False,superiority_established=False,limitations=['The shared graph universe was selected using previous edge-replication evidence; fitting uses discovery expression only, not a fully discovery-selected universe.','COPD discovery n=17; WGCNA modules may be unstable.','WGCNA uses dense signed topological overlap, while MLCLA uses sparse positive multilayer graphs and cross-layer identity links; overlap is descriptive, not a matched objective benchmark.','No tuning or selection based on held-out outcomes; power 6 remains a sensitivity analysis.','Grey means unassigned; no new module promotion or causal claims.']))
    names=['frozen_config.json','runtime.json','wgcna_module_sizes.csv','all_core_module_overlaps.csv','best_core_module_overlaps.csv','local_artifact_sha256.json','summary.json']
    public_bundle(out,names)
    print('STATUS: WGCNA_CONSENSUS_DISCOVERY_COMPARISON_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step10B1_review_bundle.zip')
    print('Send review ZIP and aggregate terminal output only; keep LOCAL_ONLY private.')
    return 0
if __name__=='__main__':
    try: sys.exit(main())
    except (ValueError,OSError,KeyError,zipfile.BadZipFile) as e:
        print('STOP:',e,file=sys.stderr);sys.exit(1)
