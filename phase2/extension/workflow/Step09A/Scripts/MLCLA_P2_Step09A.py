"""Secondary fixed-core comparison: conventional partition intersections, shared nulls,
nested graph recurrence and held-out coherence. Read only upstream inputs."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[v]='1'
import argparse, csv, json, math, sys, zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.stats import hypergeom
import MLCLA_P2_Step07C as V
H=V.H; A=H.A; E=A.E; D=E.D; C=D.C; B=C.B
require=B.require
ROOT=Path(__file__).resolve().parents[1]
SIZES={12:50,28:66,34:39,64:39}
SEEDS=(42,11,0)
PIN_V='ba008fb46a35b71d761c90c0ae37169304646101ab01e10a2f99dfe8391632d6'
PIN_VZIP='8b941f1db9c626ed41f11611cd842c5b6bc9d954eb6741ea885ed0572e5570fa'
DRAW_COUNT=499

def reviewed_zip(step,pin):
    p=ROOT/'Data'/f'{step}_review_bundle.zip'
    require(B.sha(p)==pin, 'Incorrect bundled archive: '+step)
    with zipfile.ZipFile(p) as z:
        mm=json.loads(z.read('output_sha256.json'))
        for n,h in mm.items(): require(B.digest(z.read(n))==h, 'Bundled internal checksum mismatch: '+n)
        return {n:z.read(n) for n in mm}

def pair_scores(a,b,shared=None):
    """All nonempty pair intersections >= 5; no matching, no coupling.
    Marginal counts and N refer to genuine shared slots; null maps only permute partners."""
    a=np.asarray(a,dtype=int); b=np.asarray(b,dtype=int)
    require(a.ndim==1 and b.shape==a.shape and len(a)>0 and min(a)>=0 and min(b)>=0,'Invalid paired labels')
    aa,ai,ac=np.unique(a,return_inverse=True,return_counts=True)
    bb,bi,bc=np.unique(b,return_inverse=True,return_counts=True)
    p,k=np.unique(ai*len(bb)+bi,return_counts=True)
    eligible=k>=B.MIN_SHARED
    p,k=p[eligible],k[eligible]
    if not len(k):return [],{}
    i,j=np.divmod(p,len(bb))
    tails=hypergeom.logsf(k-1,len(a),ac[i],bc[j])
    require(np.isfinite(tails).all(),'Invalid baseline hypergeometric score')
    rows=[];members={}
    for ii,jj,kk,t in zip(i,j,k,tails):
        ca,cb=int(aa[ii]),int(bb[jj]);n1,n2,n3=int(ac[ii]),int(bc[jj]),int(kk)
        key=f'{ca}_{cb}'
        rows.append(dict(pair_id=key,copd_community=ca,luad_community=cb,copd_shared_size=n1,
                         luad_shared_size=n2,overlap=n3,jaccard=n3/(n1+n2-n3),
                         ranking_score=max(0.,-float(t)/math.log(10))))
        if shared is not None:
            members[key]={shared[t] for t in np.flatnonzero((ai==ii)&(bi==jj))}
            require(len(members[key])==n3,'Intersection membership mismatch')
    return rows,members

def mx(rows):return max((r['ranking_score'] for r in rows),default=0.)

def pmax(score,null):return D.calibrated_p(score,null)

def jaccard(x,y):return len(x&y)/len(x|y) if x|y else 0.

def remap_frozen(core,candidates,universe):
    """One-to-one maximum-sum conditional Jaccard; absent genes count as lost in full Jaccard.
    Report both; a zero match is explicitly unmatched."""
    ids=sorted(core); labels=sorted(candidates)
    reduced=[core[k]&universe for k in ids]
    sim=np.array([[jaccard(x,candidates[y]) for y in labels] for x in reduced],dtype=float)
    mapping={}
    if labels:
        ii,jj=linear_sum_assignment(sim,maximize=True)
        mapping={ids[i]:labels[j] for i,j in zip(ii,jj) if sim[i,j]>0}
    out=[]
    for k,x in zip(ids,reduced):
        y=mapping.get(k); z=candidates[y] if y is not None else set()
        out.append(dict(frozen_module=k,original_size=len(core[k]),observable_size=len(x),
                        observable_fraction=len(x)/len(core[k]),matched_candidate=str(y) if y is not None else '',
                        candidate_size=len(z),intersection=len(x&z),
                        conditional_jaccard=jaccard(x,z) if x else None,
                        full_jaccard=jaccard(core[k],z),fraction_original_recovered=len(x&z)/len(core[k]),
                        fraction_observable_recovered=len(x&z)/len(x) if x else None,
                        best_unrestricted_conditional_jaccard=max((jaccard(x,v) for v in candidates.values()),default=0.) if x else None))
    return out

def strict_sets(g,z,shared):
    require(len(z)==g.n and len(shared)==len(g.links),'Invalid strict partition')
    result=defaultdict(set)
    for (u,v),h in zip(g.links,shared):
        if z[u]==z[v]:result[int(z[u])].add(h)
    return {str(k):s for k,s in result.items() if len(s)>=B.MIN_SHARED}

def strict_partitions(loc,nr,fitrows):
    all_z=defaultdict(dict)
    for r in B.csvread(loc/'joint_assignments.csv'):
        if (r['graph'],r['policy'],r['initializer'],float(r['coupling']))!=('positive_80','greedy','matched_leiden',.10):continue
        s=int(r['seed']);i=int(r['node_id'])
        require(s in SEEDS and i not in all_z[s] and 0<=i<len(nr) and (r['layer'],r['hgnc_id'])==(nr[i]['layer'],nr[i]['hgnc_id']),'Invalid nested assignment')
        all_z[s][i]=int(r['community'])
    require(set(all_z)==set(SEEDS) and all(set(x)==set(range(len(nr))) for x in all_z.values()),'Missing nested fit')
    z={s:[d[i] for i in range(len(nr))] for s,d in all_z.items()}
    f={int(r['seed']):r for r in fitrows if (r['graph'],r['policy'],r['initializer'],float(r['coupling']))==('positive_80','greedy','matched_leiden',.10)}
    require(set(f)==set(SEEDS),'Missing reviewed nested fit summary')
    return z,f

def run(args):
    require(B.sha(V.__file__)==PIN_V,'Step07C source changed')
    paths={s:Path(getattr(args,s)).resolve() for s in ('step06a','step06b','step06c','step06e','step07a','step07b')}
    for k,p in paths.items():require(p.is_dir(),f'{k} result directory not found: {p}')
    gl,review,gh=B.verify(paths['step06a'])
    pl,pr=C.verify_b(paths['step06b'],gh)
    cl,fit,mods=D.verify_c(paths['step06c'],gh)
    el,ecfg=A.verify_e(paths['step06e'],gh)
    bg,core=H.verify_a(paths['step07a'])
    ref=Path(args.reference_dir).resolve() if args.reference_dir else paths['step07b'].parents[2]/'References'
    vl,coverage=V.verify_b(paths['step07b'],ref)
    gs=defaultdict(set)
    for row in B.csvread(el/'frozen_core_genes.csv'):gs[int(row['community'])].add(row['hgnc_id'])
    require(dict(gs)==core and {k:len(v) for k,v in core.items()}==SIZES,'Frozen membership disagreement')
    report_d=reviewed_zip('Step06D',E.PIN_D)
    report_e=reviewed_zip('Step06E',A.PIN_E)
    report_c=reviewed_zip('Step06C',D.PIN_C)
    report_v=reviewed_zip('Step07C',PIN_VZIP)
    original_v={(r['cohort'],int(r['community'])):r for r in B.csvraw(report_v['module_coherence.csv'])}
    require(len(original_v)==8,'Missing prior coherence table')
    nr,ids,genes,edges,shared=B.load_graph(gl,'positive_60',review['positive_60'])
    require(set(shared)==set(bg),'Background graph mismatch')
    g=C.graph_input(nr,ids,genes,edges,shared,.10)
    zobs=D.read_observed(cl,nr)[42]
    require({k:strict_sets(g,zobs,shared)[str(k)] for k in SIZES}==core,'Primary partition/core mismatch')
    _,sizes=E.components(g); deg=[int(r['degree']) for r in nr]
    degree,*_=D.strata_for(g.links,deg)
    refined,*_=E.refined_strata(g,deg,sizes)
    require(len(degree)==9 and len(refined)==77,'Prior strata mismatch')
    start=C.read_starts(pl)
    mapA=np.array([u for u,v in g.links],dtype=int)
    mapB=np.array([v for u,v in g.links],dtype=int)
    with np.load(el/'sensitivity_draw_partitions_and_slots.npz',allow_pickle=False) as f:
        require(np.array_equal(f['draw'],np.arange(500)) and np.array_equal(f['observed_slot_anchor'],mapA) and np.array_equal(f['partner_nodes'][0],mapB) and C.canon(f['partition'][0])==C.canon(zobs),'Refined slot archive mismatch')
        partners=f['partner_nodes'].copy()
    require(partners.shape==(500,len(shared)),'Invalid partner archive')
    oldnull={}
    for tag,rep in [('degree',report_d),('refined',report_e)]:
        oldnull[tag]={int(r['draw']):r for r in B.csvraw(rep['null_draw_metrics.csv'])}
        require(set(oldnull[tag])==set(range(1,500)),'Prior draw count mismatch')
    allpart={}
    for method in B.METHODS:
        rr=start['positive_60',method,42]
        C.check_start(nr,ids,edges,genes,shared,rr,pr['positive_60',method,42])
        allpart[method]=np.array([rr[i][2] for i in range(len(nr))],dtype=int)
    obsrows={};members={};nulls=defaultdict(list);nullout=[]
    for method,z in allpart.items():
        rows,mem=pair_scores(z[mapA],z[mapB],shared)
        obsrows[method]=rows;members[method]=mem
        require(abs(mx(rows)-float(pr['positive_60',method,42]['max_ranking_score']))<1e-8,'Independent score replay differs')
    for tag,groups in [('degree',degree),('refined',refined)]:
        for draw in range(1,500):
            pp=np.array([v for u,v in D.shuffled(g.links,groups,draw)],dtype=int)
            if tag=='refined':require(np.array_equal(partners[draw],pp),'Refined permutation replay differs')
            for method,z in allpart.items():
                rows,_=pair_scores(z[mapA],z[pp])
                val=mx(rows)
                if method=='leiden':require(abs(val-float(oldnull[tag][draw]['independent_max_score']))<1e-8,'Archived independent Leiden null maximum mismatch')
                nulls[method,tag].append(val)
                nullout.append(dict(method=method,null=tag,draw=draw,max_score=val,eligible_pairs=len(rows)))
        print(tag,'499 null maps replayed for Leiden and Louvain',flush=True)
    summaryrows=[];tests=[];comparison=[];inventory=[];candidate_meta={};candidate_genes={}
    for k in sorted(core):
        key='joint_M'+str(k)
        candidate_meta[key]=dict(method='joint_frozen',structurally_calibrated=True)
        candidate_genes[key]=core[k]
    for method in B.METHODS:
        rows=obsrows[method]
        for tag in ('degree','refined'):
            dist=nulls[method,tag]
            passed=sum(pmax(r['ranking_score'],dist)<=.05 for r in rows)
            summaryrows.append(dict(method=method,null=tag,eligible_pairs=len(rows),calibrated_pairs=passed,
                                    observed_max=mx(rows),null_median=float(np.median(dist)),null_q95=float(np.quantile(dist,.95)),
                                    graph_p=pmax(mx(rows),dist) if rows else 1.))
        for r in rows:
            key=method+'_'+r['pair_id']
            d=pmax(r['ranking_score'],nulls[method,'degree'])
            e=pmax(r['ranking_score'],nulls[method,'refined'])
            passed=d<=.05 and e<=.05
            tests.append(dict(method=method,candidate=key,**r,degree_p=d,refined_p=e,passes_both=passed))
            candidate_meta[key]=dict(method=method,structurally_calibrated=passed)
            candidate_genes[key]=members[method][r['pair_id']]
        for subset in ('all_eligible','passes_both'):
            subset_candidates={key:v for key,v in candidate_genes.items() if candidate_meta[key]['method']==method and (subset=='all_eligible' or candidate_meta[key]['structurally_calibrated'])}
            comparison.extend(dict(method=method,subset=subset,**r) for r in remap_frozen(core,subset_candidates,set(shared)))
        print(method,'eligible intersections',len(rows),'passing both',sum(r['method']==method and r['passes_both'] for r in tests),flush=True)
    # Compare identical fixed four cores to the nested threshold at every existing seed.
    nr8,ids8,genes8,edges8,shared8=B.load_graph(gl,'positive_80',review['positive_80'])
    require(set(shared8)<=set(shared),'Nested shared-gene set is not a subset')
    g8=C.graph_input(nr8,ids8,genes8,edges8,shared8,.10)
    zz,ff=strict_partitions(cl,nr8,B.csvraw(report_c['joint_fit_summary.csv']))
    nest=[];nested_members=[]
    for s,z in zz.items():
        m=g8.evaluate(z);sc=C.module_scores(g8,z)
        for k in ('F','alignment','mean_Q'):require(abs(m[k]-float(ff[s][k]))<1e-9,'Nested metric mismatch')
        require(len(sc)==int(ff[s]['qualifying_modules']),'Nested qualifying count mismatch')
        cand=strict_sets(g8,z,shared8)
        nest.extend(dict(seed=s,**r) for r in remap_frozen(core,cand,set(shared8)))
        nested_members.extend(dict(seed=s,candidate=k,hgnc_id=h) for k,gg in sorted(cand.items()) for h in sorted(gg))
    print('Nested coverage / recurrence: all 4 frozen cores x 3 archived seed fits',flush=True)
    # Freeze all candidate membership before reading expression effects; joint 4 plus every
    # conventional >=5 intersection (including structurally nonsignificant candidates).
    for key,gg in sorted(candidate_genes.items()):
        inventory.extend(dict(candidate=key,**candidate_meta[key],hgnc_id=h) for h in sorted(gg))
    out=ROOT/'Results'/'Step09A'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    local=out/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    cfg=dict(status='SECONDARY_COMPARATOR_AND_RECONSTRUCTION_SENSITIVITY',script_sha256=B.sha(__file__),
             upstream_script_sha256={p.name:B.sha(p) for p in (ROOT/'Scripts').glob('*.py')},
             upstream_review_sha256={p.name:B.sha(p) for p in (ROOT/'Data').glob('*.zip')},
             frozen_core_sizes=SIZES,baseline_methods=list(B.METHODS),baseline_seed=42,baseline_minimum_intersection=5,
             null_draws=499,structural_alpha=.05,nested_graph='positive_80',nested_seeds=list(SEEDS),
             nested_matching='one-to-one maximum sum conditional Jaccard; both full and conditional reported',
             candidate_coherence_family='all independent intersections >=5 plus fixed four joint cores; no outcome-based exclusion',
             heldout_draws=V.DRAWS,heldout_coverage=.8,minimum_disease_n=25,holdout_joint_test='max p of two disease cohorts; Holm across entire comparison family',
             prior_cohort_reuse=True,no_new_primary_modules=True,python=sys.version,numpy=np.__version__)
    B.jwrite(out/'frozen_config.json',cfg)
    B.csvwrite(local/'candidate_genes.csv',inventory,['candidate','method','structurally_calibrated','hgnc_id'])
    B.csvwrite(local/'nested_members.csv',nested_members,['seed','candidate','hgnc_id'])
    B.csvwrite(out/'baseline_graph_tests.csv',summaryrows)
    B.csvwrite(out/'baseline_module_tests.csv',tests,['method','candidate','pair_id','copd_community','luad_community','copd_shared_size','luad_shared_size','overlap','jaccard','ranking_score','degree_p','refined_p','passes_both'])
    B.csvwrite(out/'baseline_null_maxima.csv',nullout)
    B.csvwrite(out/'baseline_frozen_matches.csv',comparison)
    B.csvwrite(out/'nested_frozen_recurrence.csv',nest)
    scores=[];nullarrays={};pvals=defaultdict(dict)
    keys=sorted(candidate_genes)
    for ci,acc in enumerate(V.COHORTS):
        gg,s,x,md=V.read_cohort(vl,acc,bg,core,coverage)
        case,_,_,_=V.select_disease(acc,s,md)
        y=x[:,case];keep=np.ptp(y,axis=1)>0
        g2=list(gg[keep]);r=V.normalize_ranks(y[keep]);strata={i:bg[i]['stratum'] for i in g2};available=set(g2)
        for j,key in enumerate(keys):
            ggset=candidate_genes[key];n=len(ggset&available);cover=n/len(ggset)
            base=dict(cohort=acc,candidate=key,**candidate_meta[key],core_size=len(ggset),covered=n,coverage=cover,disease_subjects=int(case.sum()))
            if cover<.8 or n<2 or int(case.sum())<25:
                row=dict(**base,status='coverage_or_n_failed',observed=None,positive_pair_fraction=None,null_median=None,null_q95=None,delta_vs_null_median=None,empirical_p=None,effective_p=1.,draws=0,movable_slots=None)
            else:
                seed=V.BASE_SEED+1000*ci+int(key.split('M')[-1]) if key.startswith('joint_M') else 202612190900+ci*10000+j
                metric,ns,_,_=V.validate_core(r,g2,strata,ggset,seed)
                fields=('observed','positive_pair_fraction','null_median','null_q95','delta_vs_null_median','empirical_p','effective_p','draws','movable_slots')
                row=dict(**base,status='tested',**{k:metric[k] for k in fields})
                nullarrays[f'{acc}_{key}']=ns
                if key.startswith('joint_M'):
                    m=original_v[acc,int(key.split('M')[-1])]
                    require(abs(float(m['observed'])-row['observed'])<1e-9 and float(m['effective_p'])==row['effective_p'] and int(m['covered'])==n,'Original frozen coherence does not replay')
            scores.append(row);pvals[key][acc]=row['effective_p']
            print(acc,key,'coverage',round(cover,3),'rho',None if row['observed'] is None else round(row['observed'],5),'p',row['effective_p'],flush=True)
    require(all(set(v)==set(V.COHORTS) for v in pvals.values()),'Incomplete coherence family')
    raw={k:max(v.values()) for k,v in pvals.items()}
    adj=V.holm(raw)
    joint=[dict(candidate=k,**candidate_meta[k],core_size=len(candidate_genes[k]),copd_p=pvals[k][V.COHORTS[0]],luad_p=pvals[k][V.COHORTS[1]],conjunction_p=raw[k],holm_p=adj[k],passes_joint_coherence=adj[k]<=.05,
                structural_and_coherence_support=adj[k]<=.05 and candidate_meta[k]['structurally_calibrated']) for k in keys]
    B.csvwrite(out/'comparative_heldout_coherence.csv',scores)
    B.csvwrite(out/'comparative_heldout_conjunction.csv',joint)
    np.savez_compressed(local/'comparative_null_scores.npz',**nullarrays)
    B.jwrite(out/'local_artifact_sha256.json',{p.name:B.sha(p) for p in sorted(local.iterdir()) if p.is_file()})
    summary=dict(status='CONVENTIONAL_BASELINE_AND_NESTED_CORE_COMPARISON_COMPLETE_REVIEW_REQUIRED',
                 frozen_primary_unchanged=True,original_joint_coherence_replayed=True,comparison_family=len(keys),
                 methods={method:dict(conventional_eligible=sum(r['method']==method for r in tests),conventional_calibrated=sum(r['method']==method and r['passes_both'] for r in tests),
                                      conjunction_pass=sum(r['method']==method and r['passes_joint_coherence'] for r in joint),
                                      structural_and_coherence_pass=sum(r['method']==method and r['structural_and_coherence_support'] for r in joint)) for method in B.METHODS},
                 frozen_joint_conjunction_pass=sum(r['method']=='joint_frozen' and r['passes_joint_coherence'] for r in joint),
                 nested_rows=len(nest),nested_inference='descriptive, conditional on coverage; not newly calibrated',algorithmic_superiority_claimed=False,
                 existing_holdout_reused=True,disease_specificity_claimed=False)
    B.jwrite(out/'summary.json',summary)
    pub=sorted(p for p in out.iterdir() if p.is_file()); B.jwrite(out/'output_sha256.json',{p.name:B.sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step09A_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    print(json.dumps(summary,indent=2),flush=True)
    print('Review:',out/'Step09A_review_bundle.zip',flush=True)
    print('Keep LOCAL_ONLY locally; no sample or expression data exported.',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for s in ('step06a','step06b','step06c','step06e','step07a','step07b'):p.add_argument('--'+s,required=True)
    p.add_argument('--reference-dir')
    run(p.parse_args())
if __name__=='__main__':main()
