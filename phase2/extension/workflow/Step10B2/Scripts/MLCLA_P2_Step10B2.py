"""Frozen comparative external coherence and descriptive edge-pattern preservation."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[v]='1'
import argparse, csv, hashlib, io, json, math, sys, zipfile, platform
from pathlib import Path
from collections import defaultdict, Counter
from datetime import datetime, timezone
import numpy as np
import scipy
from scipy.stats import rankdata
import MLCLA_P2_Step10B1 as W
import MLCLA_P2_Step07C as V
ROOT=Path(__file__).resolve().parents[1]
require=W.require
PIN_B1='da7ed2438736b58078da52cb3bc8c9656089984ce1b237363c491cfea2afba7f'
PIN_C='8b941f1db9c626ed41f11611cd842c5b6bc9d954eb6741ea885ed0572e5570fa'
PIN_C_SCRIPT='ba008fb46a35b71d761c90c0ae37169304646101ab01e10a2f99dfe8391632d6'
COHORTS=('GSE103174','GSE31210')
DISEASE={'GSE103174':'COPD','GSE31210':'LUAD'}
EXPECTED={'GSE103174':(37,1427),'GSE31210':(226,1552)}
DRAWS=9999
BOOT=1999
SEED=2026121913
MIN_COVERAGE=.8
TOL=1e-12
def read_review(step,pin,count,run=None,local=False):
    p=ROOT/'Data'/(step+'_review_bundle.zip')
    require(W.sha(p)==pin,step+' archive differs')
    if run is not None: require(W.sha(run/p.name)==pin,step+' original archive differs')
    result={}
    with zipfile.ZipFile(p) as z:
        mm=json.loads(z.read('output_sha256.json'))
        require(len(mm)==count and set(z.namelist())==set(mm)|{'output_sha256.json'} and len(z.namelist())==count+1,'Unexpected review inventory '+step)
        if run is not None:require(W.sha(run/'output_sha256.json')==W.digest(z.read('output_sha256.json')),step+' original manifest differs')
        for n,h in mm.items():
            b=z.read(n);require(W.digest(b)==h,step+' digest differs '+n)
            if run is not None:require(W.sha(run/n)==h,step+' original report differs '+n)
            result[n]=json.loads(b) if n.endswith('.json') else list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    if local:
        require(run is not None and 'local_artifact_sha256.json' in result,'Missing local manifest')
        for n,h in result['local_artifact_sha256.json'].items():
            require(Path(n).name==n,'Unexpected local artifact path');W.checked(run/'LOCAL_ONLY'/n,h)
    print(step,'pinned review and requested local artifacts verified',flush=True)
    return result
def bykey(rows,fields):
    d={tuple(str(r[f]) for f in fields):r for r in rows}
    require(len(d)==len(rows),'Duplicate report key: '+str(fields));return d
def near(x,y):
    return math.isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-12)
def same_report(actual,previous,fields):
    a=bykey(actual,fields);p=bykey(previous,fields)
    require(a.keys()==p.keys(),'Report keys differ')
    for key,row in a.items():
        require(set(row)==set(p[key]),'Report columns differ')
        for k,v in row.items():
            ok=near(v,p[key][k]) if isinstance(v,(int,float)) and not isinstance(v,bool) else str(v)==str(p[key][k])
            require(ok,'Reconstructed WGCNA report differs: '+str(key)+' '+k)
def verify_b1(run,run04,genes,core):
    review=read_review('Step10B1',PIN_B1,7,run,True);cfg=review['frozen_config.json']
    require(review['summary.json']['status']=='WGCNA_CONSENSUS_DISCOVERY_COMPARISON_COMPLETE_REVIEW_REQUIRED','B1 not complete')
    require(cfg['review_sha256']==W.PINS and cfg['n_genes']==1596 and cfg['primary_power']==12 and cfg['sensitivity_power']==6 and not cfg['heldout_expression_used_for_fit'],'B1 protocol differs')
    require(W.sha(W.__file__)==cfg['wrapper_sha256'] and W.sha(ROOT/'Scripts'/'fit_consensus.R')==cfg['r_script_sha256'],'B1 source provenance differs')
    step04=W.verify_review('Step04F',run04)
    report={r['dataset']:r for r in step04['expression_preprocessing_summary.csv']}
    loc=run/'LOCAL_ONLY';discovery={}
    for d,group,n in [('COPD','case',17),('LUAD','tumor',117)]:
        row=report[d+'_mRNA'];require(row['matrix_sha256']==cfg['discovery_matrix_sha256'][d],'Discovery matrix hash differs')
        path=W.checked(run04/'LOCAL_ONLY'/(d+'_mRNA_processed.npz'),row['matrix_sha256'])
        rank=W.select_matrix(path,genes,group,n)
        t=loc/(d+'_ranks.tsv')
        require(W.sha(t)==cfg['rank_input_sha256'][d],'B1 rank bytes differ')
        with t.open(encoding='utf-8',newline='') as f:
            reader=csv.reader(f,delimiter='\t');require(next(reader)==genes,'Rank column order differs')
            actual=np.array([[float(x) for x in r] for r in reader],dtype=float)
        require(np.array_equal(rank,actual),'B1 discovery ranks differ on replay')
        discovery[d]=V.normalize_ranks(rank.T)
    sets={f'M{k}':v for k,v in sorted(core.items())};membership={};bests=[];sizes=[];pairs=[]
    for power in W.POWERS:
        labels=W.read_membership(loc/f'wgcna_membership_power{power}.csv',genes)
        found={lab:{g for g,v in labels.items() if v==lab} for lab in sorted(set(labels.values())-{0})}
        require(len(found)==(20 if power==12 else 17),'WGCNA module count differs')
        for k,gs in found.items():sets[f'W{power}_{k}']=gs
        membership[power]=found
        s,p,b=W.summarize(labels,core,power);sizes.extend(s);pairs.extend(p);bests.extend(b)
    same_report(sizes,review['wgcna_module_sizes.csv'],('power','wgcna_module'))
    same_report(pairs,review['all_core_module_overlaps.csv'],('power','mlcla_core','wgcna_module'))
    same_report(bests,review['best_core_module_overlaps.csv'],('power','mlcla_core'))
    require(len(sets)==41 and len(bests)==8 and all(b['best_module']!='' for b in bests),'Frozen set or match inventory differs')
    print('All 41 fixed gene sets and 8 B1 best matches replayed; discovery inputs independently reconstructed',flush=True)
    return sets,bests,discovery
def checked_prior_c(run):
    require(W.sha(V.__file__)==PIN_C_SCRIPT,'Step07C source differs')
    review=read_review('Step07C',PIN_C,8,run,True)
    require(review['summary.json']['status']=='HELDOUT_MODULE_COHERENCE_COMPLETE_REVIEW_REQUIRED' and review['summary.json']['supported_modules']==[12,28,34,64],'Prior Step07C differs')
    require(review['frozen_config.json']['draws_per_test']==DRAWS and review['frozen_config.json']['minimum_coverage']==MIN_COVERAGE,'Prior null protocol differs')
    nulls=defaultdict(list)
    for r in review['null_draws.csv']:nulls[(r['cohort'],int(r['community']))].append((int(r['draw']),float(r['mean_signed_spearman']),int(r['core_overlap'])))
    require(set(nulls)=={(a,k) for a in COHORTS for k in W.CORE},'Prior null family differs')
    for k,data in nulls.items():require([r[0] for r in data]==list(range(1,DRAWS+1)),'Prior draw order/count differs')
    return review,nulls
def heldout(loc,acc,bg,core,coverage,prior,run_c):
    g,s,x,md=V.read_cohort(loc,acc,bg,core,coverage)
    case,rows,groups,stages=V.select_disease(acc,s,md)
    stored=[r for r in W.readcsv(run_c/'LOCAL_ONLY'/'sample_membership.csv') if r['cohort']==acc]
    require(len(stored)==len(rows),'Prior sample inventory differs')
    for got,old in zip(rows,stored):require(all(str(got[k])==str(old[k]) for k in got),'Prior sample membership differs')
    y=x[:,case];keep=np.ptp(y,axis=1)>0;gg=list(g[keep]);y=y[keep]
    counts=(int(case.sum()),len(gg));require(counts==EXPECTED[acc],'Disease cohort size differs')
    prior_gene=[r for r in W.readcsv(run_c/'LOCAL_ONLY'/'disease_gene_coverage.csv') if r['cohort']==acc]
    require(len(prior_gene)==len(bg) and {r['hgnc_id'] for r in prior_gene if r['eligible_disease']=='True'}==set(gg) and all(r['stratum']==bg[r['hgnc_id']]['stratum'] for r in prior_gene),'Prior disease gene eligibility differs')
    return gg,y,V.normalize_ranks(y),{h:bg[h]['stratum'] for h in gg}
def replay_core_result(normal,genes,gs,old,draws):
    idx={g:i for i,g in enumerate(genes)};ids=np.array(sorted(idx[g] for g in gs if g in idx))
    obs=V.score(normal,ids);corr=normal[ids]@normal[ids].T
    pos=float(np.mean(corr[np.triu_indices(len(ids),k=1)]>TOL))
    scores=np.array([r[1] for r in draws]); overlaps=np.array([r[2] for r in draws])
    exc=int(np.count_nonzero(scores>=obs-TOL));p=(1+exc)/(len(scores)+1)
    require(int(old['covered'])==len(ids) and near(obs,old['observed']) and near(pos,old['positive_pair_fraction']) and near(np.median(scores),old['null_median']) and near(np.quantile(scores,.95),old['null_q95']) and near(p,old['empirical_p']) and near(p,old['effective_p']) and int(old['null_ge_observed'])==exc and near(overlaps.mean(),old['mean_null_core_overlap']),'Prior core statistics do not replay')
    keys=['observed','positive_pair_fraction','null_median','null_q95','delta_vs_null_median','empirical_p','effective_p','draws','matched_strata','fixed_slots','movable_slots','expected_core_overlap','mean_null_core_overlap','distinct_from_observed_fraction','null_ge_observed']
    return {k:float(old[k]) if k not in ('draws','matched_strata','fixed_slots','movable_slots','null_ge_observed') else int(old[k]) for k in keys},scores,overlaps
def edge_pattern(ref,ref_idx,target,target_idx):
    """Same covered genes and aligned unique edges, correlation is descriptive."""
    require(len(ref_idx)==len(target_idx)>=2,'Mismatched edge pattern indices')
    i,j=np.triu_indices(len(ref_idx),1)
    a=(ref[ref_idx]@ref[ref_idx].T)[i,j];b=(target[target_idx]@target[target_idx].T)[i,j]
    aa=a-a.mean();bb=b-b.mean();norm=np.linalg.norm(aa)*np.linalg.norm(bb)
    e=float(np.clip((aa@bb)/norm,-1,1)) if norm>TOL else None
    return dict(reference_mean_rho=float(a.mean()),test_mean_rho=float(b.mean()),test_minus_reference=float(b.mean()-a.mean()),edge_pattern_pearson=e,edge_sign_agreement=float(np.mean(np.where(np.abs(a)<=TOL,0,np.sign(a))==np.where(np.abs(b)<=TOL,0,np.sign(b)))),pairs=len(a))
def module_type(key):
    return ('MLCLA',0,int(key[1:])) if key.startswith('M') else ('WGCNA',int(key[1:].split('_')[0]),int(key.split('_')[1]))
def module_result(acc,ci,key,gs,genes,normal,strata,ref,refgenes,old,nulls):
    method,power,label=module_type(key)
    covered=sorted(gs&set(genes));coverage=len(covered)/len(gs)
    row=dict(cohort=acc,module=key,method=method,power=power,label=label,full_size=len(gs),covered=len(covered),coverage=coverage,disease_samples=normal.shape[1],status='coverage_gate_failed',effective_p=1.,null_source='none')
    if coverage<MIN_COVERAGE or len(covered)<2:return row,None,None
    if method=='MLCLA':
        met,scores,overlaps=replay_core_result(normal,genes,gs,old[(acc,label)],nulls[(acc,label)])
        row['null_source']='Step07C_pinned_replayed';row['seed']=int(old[(acc,label)]['seed'])
    else:
        seed=SEED+ci*100000+power*1000+label
        met,scores,overlaps,_=V.validate_core(normal,genes,strata,gs,seed,draws=DRAWS)
        row['null_source']='Step10B2_same_stratified_algorithm';row['seed']=seed
    row.update(met);row['status']='null_immobile' if met['movable_slots']==0 else 'tested'
    gi={g:i for i,g in enumerate(genes)};ri={g:i for i,g in enumerate(refgenes)}
    row.update(edge_pattern(ref,[ri[g] for g in covered],normal,[gi[g] for g in covered]))
    require(near(row['test_mean_rho'],row['observed']),'Edge/score coherence differs')
    return row,scores,overlaps
def family(results,sets,power):
    keys=[key for key in sets if key.startswith('M') or key.startswith(f'W{power}_')]
    d={(r['cohort'],r['module']):r for r in results}
    raw={k:max(d[(a,k)]['effective_p'] for a in COHORTS) for k in keys}
    adjusted=V.holm(raw)
    return [dict(family_power=power,module=k,method=module_type(k)[0],full_size=len(sets[k]),COPD_status=d[(COHORTS[0],k)]['status'],LUAD_status=d[(COHORTS[1],k)]['status'],COPD_effective_p=d[(COHORTS[0],k)]['effective_p'],LUAD_effective_p=d[(COHORTS[1],k)]['effective_p'],conjunction_p=raw[k],holm_p=adjusted[k],supported=adjusted[k]<=.05) for k in keys]
def bootstrap_pairs(x,genes,sets,comparisons,rows,acc,seed,draws=BOOT,batch=16):
    """Use one sample resample per draw across every pair; rank again with ties."""
    lookup={r['module']:r for r in rows if r['cohort']==acc}
    valid={k for k in lookup if lookup[k]['status']=='tested'}
    requested={k for pair in comparisons for k in pair if k in valid}
    union=sorted(set.union(*(sets[k]&set(genes) for k in requested))) if requested else []
    gene_index={g:i for i,g in enumerate(genes)}
    sub=x[[gene_index[g] for g in union],:] if union else np.zeros((0,x.shape[1]))
    local={g:i for i,g in enumerate(union)}
    indices={k:np.array([local[g] for g in sorted(sets[k]&set(genes))],dtype=int) for k in requested}
    estimates={k:np.full(draws,np.nan) for k in requested}
    rng=np.random.default_rng(seed);n=x.shape[1]
    if requested:
        for i in range(0,draws,batch):
            b=min(batch,draws-i);res=rng.integers(0,n,size=(b,n))
            # gene x B x n, ranks recomputed per gene in each bootstrap sample.
            ranks=rankdata(sub[:,res],axis=-1,method='average').astype(float)
            ranks-=ranks.mean(axis=-1,keepdims=True)
            norms=np.linalg.norm(ranks,axis=-1);ok=norms>0
            ranks=np.divide(ranks,norms[:,:,None],out=np.zeros_like(ranks),where=ok[:,:,None])
            for k,ix in indices.items():
                usable=np.all(ok[ix],axis=0);v=ranks[ix].sum(axis=0);m=len(ix)
                score=(np.einsum('ij,ij->i',v,v)-m)/(m*(m-1))
                estimates[k][i:i+b]=np.where(usable,score,np.nan)
    output=[]; private={}
    for m,w in comparisons:
        a=lookup[m];b=lookup[w];pw=module_type(w)[1]
        record=dict(cohort=acc,power=pw,mlcla_module=m,wgcna_module=w,MLCLA_coverage=a['coverage'],WGCNA_coverage=b['coverage'],status='coverage_or_null_gate_failed',bootstrap_requested=draws,bootstrap_valid=0)
        if m in estimates and w in estimates:
            diff=estimates[m]-estimates[w];private[f'{m}__{w}']=diff
            good=diff[np.isfinite(diff)];record['bootstrap_valid']=len(good)
            record.update(MLCLA_mean_rho=a['observed'],WGCNA_mean_rho=b['observed'],difference=a['observed']-b['observed'],MLCLA_excess=a['delta_vs_null_median'],WGCNA_excess=b['delta_vs_null_median'],excess_difference=a['delta_vs_null_median']-b['delta_vs_null_median'],MLCLA_edge_concordance=a['edge_pattern_pearson'],WGCNA_edge_concordance=b['edge_pattern_pearson'])
            if len(good)>=math.ceil(.95*draws):
                lo,hi=np.quantile(good,[.025,.975]);record.update(status='descriptive_interval',pointwise_percentile_lower=float(lo),pointwise_percentile_upper=float(hi))
            else:record['status']='bootstrap_support_gate_failed'
        output.append(record)
    return output,private
def write_rows(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    W.writecsv(path,rows,fields)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for step in ('step04f','step07a','step07b','step07c','step10b1'):parser.add_argument('--'+step,type=Path,required=True)
    parser.add_argument('--reference-dir',required=True,type=Path);a=parser.parse_args()
    bg,core=V.H.verify_a(a.step07a);genes=sorted(bg)
    require(len(genes)==1596 and len({v['stratum'] for v in bg.values()})==77,'Background differs')
    sets,bests,discovery=verify_b1(a.step10b1,a.step04f,genes,core)
    loc,cov=V.verify_b(a.step07b,a.reference_dir)
    prior,nulls=checked_prior_c(a.step07c)
    old={(r['cohort'],int(r['community'])):r for r in prior['module_coherence.csv']}
    matches=[(f"M{r['mlcla_core']}",f"W{r['power']}_{r['best_module']}") for r in bests]
    out=ROOT/'Results'/'Step10B2'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ');private=out/'LOCAL_ONLY';private.mkdir(parents=True,exist_ok=False)
    results=[];pair_rows=[];qc=[];allnull={};allbootstrap={}
    for ci,acc in enumerate(COHORTS):
        gg,x,r,strata=heldout(loc,acc,bg,core,cov,prior,a.step07c)
        qc.append(dict(cohort=acc,disease=DISEASE[acc],disease_samples=x.shape[1],eligible_background=len(gg),full_background=1596,prior_disease_membership_replayed=True,cross_study_donor_overlap_verified=False))
        print(acc,x.shape[1],'disease samples,',len(gg),'eligible background genes',flush=True)
        for key,gs in sets.items():
            row,ns,ol=module_result(acc,ci,key,gs,gg,r,strata,discovery[DISEASE[acc]],genes,old,nulls)
            results.append(row)
            if ns is not None:
                allnull[f'{acc}__{key}__score']=ns;allnull[f'{acc}__{key}__overlap']=ol
            print(' ',key,'coverage',round(row['coverage'],3),'rho',round(row['observed'],4) if 'observed' in row else 'NA','p',row['effective_p'],row['status'],flush=True)
        b,arrays=bootstrap_pairs(x,gg,sets,matches,results,acc,SEED+900000+ci)
        pair_rows.extend(b);allbootstrap.update({f'{acc}__{k}':v for k,v in arrays.items()})
        print(acc,'matched contrasts',len(b),'pointwise intervals',sum(r['status']=='descriptive_interval' for r in b),flush=True)
    j=family(results,sets,12)+family(results,sets,6)
    require(len(results)==82 and len(pair_rows)==16 and len(j)==45,'Result inventory mismatch')
    inventory={}
    for power in (12,6):
        group=[r for r in j if r['family_power']==power]
        counts={m:dict(total=sum(r['method']==m for r in group),supported=sum(r['method']==m and r['supported'] for r in group)) for m in ('MLCLA','WGCNA')}
        inventory[str(power)]=counts
        print('Power',power,'joint coherence family:',counts,flush=True)
    for row in pair_rows:
        print(row['cohort'],row['mlcla_module'],'vs',row['wgcna_module'],'delta',round(row['difference'],4) if 'difference' in row else 'NA','interval',row.get('pointwise_percentile_lower','NA'),row.get('pointwise_percentile_upper','NA'),flush=True)
    write_rows(out/'cohort_qc.csv',qc);write_rows(out/'module_coherence_and_edge_pattern.csv',results);write_rows(out/'conjunction_holm.csv',j);write_rows(out/'frozen_match_contrasts.csv',pair_rows)
    np.savez_compressed(private/'coherence_null_draws.npz',**allnull);np.savez_compressed(private/'matched_bootstrap_differences.npz',**allbootstrap)
    W.jwrite(out/'local_artifact_sha256.json',{p.name:W.sha(p) for p in sorted(private.iterdir())})
    W.jwrite(out/'frozen_config.json',dict(step10b1_review_sha256=PIN_B1,step07c_review_sha256=PIN_C,step07b_review_sha256=V.PIN_B,step07a_review_sha256=V.H.PIN,step04f_review_sha256=W.PINS['Step04F'],script_sha256={p.name:W.sha(p) for p in sorted((ROOT/'Scripts').glob('*.py'))},cohorts=list(COHORTS),discovery_samples={'COPD':17,'LUAD':117},external_disease_samples={'COPD':37,'LUAD':226},primary_family='four MLCLA cores + all 20 WGCNA power12 non-grey modules',sensitivity_family='four MLCLA cores + all 17 WGCNA power6 non-grey modules',coverage_threshold=MIN_COVERAGE,null_draws=DRAWS,null='uniform within frozen 77 joint degree/component strata; same algorithm as Step07C',core_nulls='replayed pinned original draws; original inference unchanged',conjunction='maximum effective p across both cohorts; Holm within each fixed family',seed=SEED,bootstrap_draws=BOOT,bootstrap_seed_rule='seed + 900000 + cohort_index',bootstrap='joint array resample, rerank all genes, no gene deletion; percentile pointwise 95%, >=95% valid draws',edge_pattern='Pearson correlation of aligned upper-triangular signed Spearman edge vectors, same covered genes; descriptive only; sign agreement treats abs(rho)<=1e-12 as zero',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__))
    W.jwrite(out/'summary.json',dict(status='WGCNA_COMPARATIVE_EXTERNAL_COHERENCE_COMPLETE_REVIEW_REQUIRED',fixed_modules=41,cohort_tests=82,cohort_tests_estimated=sum('observed' in r for r in results),family_sizes={'primary':24,'sensitivity':21},joint_support=inventory,matched_contrasts=16,pointwise_intervals=sum(r['status']=='descriptive_interval' for r in pair_rows),original_inference_replaced=False,no_refitting=True,independent_participant_overlap_verified=False,superiority_established=False,formal_WGCNA_Zsummary_computed=False,limitations=['The external cohorts were previously analyzed for MLCLA cores; comparator evaluation is exploratory, not a new blinded validation.','Cross-study donor independence is unverified; bootstrap resamples arrays under a working independence assumption.','Common universe and null strata depend on prior graph construction; the null is conditional, not genome-wide.','Coverage masks are fixed by measured/variable genes, no outcome-based trimming; different modules can have different covered members.','Signed edge-pattern concordance is descriptive, not WGCNA Zsummary; discovery COPD n=17 limits stability.','Pointwise bootstrap intervals are not simultaneous tests; method-wide superiority, causality and clinical utility are not established.']))
    names=['cohort_qc.csv','module_coherence_and_edge_pattern.csv','conjunction_holm.csv','frozen_match_contrasts.csv','local_artifact_sha256.json','frozen_config.json','summary.json']
    W.jwrite(out/'output_sha256.json',{n:W.sha(out/n) for n in names})
    with zipfile.ZipFile(out/'Step10B2_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for n in sorted(names+['output_sha256.json']):z.write(out/n,n)
    print('STATUS: WGCNA_COMPARATIVE_EXTERNAL_COHERENCE_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step10B2_review_bundle.zip')
    print('Send review ZIP and aggregate terminal output only; keep LOCAL_ONLY and References private.')
if __name__=='__main__':
    try: main()
    except (ValueError,OSError,KeyError,zipfile.BadZipFile) as e:
        print('STOP:',e,file=sys.stderr);sys.exit(1)
