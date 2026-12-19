"""Descriptive follow-up to Step09C: same-gene, influence, and pathway context."""
import argparse, json, zipfile, sys
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
from scipy.stats import rankdata
import MLCLA_P2_Step09C as C
B=C.B; require=C.require; F=C.F
ROOT=Path(__file__).resolve().parents[1]
PIN='a35e53d075a1a20c29ab3f46ed7601a41f77bbe2165ad5980c7d141939b653d0'
SCRIPT_PIN='6b8a1b53bf3d40b21b2dc3dc596c3fbc1c0c2129d419b4b7ccc9a70546ab0096'
DRAWS=4999; SEED=2026121908

def close(a,b,msg):
    require(np.isclose(float(a),float(b),rtol=0,atol=1e-10),msg)

def verify(p):
    r=F.verified_review(p,'Step09C',PIN)
    cfg=r['frozen_config.json'];s=r['summary.json']
    require(B.sha(C.__file__)==SCRIPT_PIN==cfg['script_sha256'] and cfg['step09b_fix1_sha256']==C.PIN and cfg['step07a_sha256']==C.H.PIN and cfg['family']==8 and cfg['primary_draws']==9999 and cfg['sensitivity_draws']==4999,'Step09C provenance differs')
    require(s['status']=='DIFFERENTIAL_COHERENCE_COMPLETE_REVIEW_REQUIRED' and s['primary_estimated']==s['primary_tests']==8 and s['holm_supported']==3 and s['frozen_core_unchanged'] and not s['donor_independence_verified'],'Step09C state differs')
    loc=p/'LOCAL_ONLY'; manifest=r['local_artifact_sha256.json']
    require(set(manifest)=={'primary_aggregate_draws.npz','covariate_aggregate_draws.npz'},'Unexpected draw files')
    for n,h in manifest.items(): require(B.sha(loc/n)==h,'Step09C local artifact changed: '+n)
    primary=B.csvread(p/'primary_differential_coherence.csv'); sens=B.csvread(p/'covariate_sensitivity.csv')
    require(len(primary)==len(sens)==8,'Unexpected result family size')
    pm={(v['cohort'],int(v['community'])):v for v in primary}
    sm={(v['analysis'],int(v['community'])):v for v in sens}
    require(set(pm)=={(key,k) for key in C.PRIMARY for k in C.CORE} and set(sm)=={(typ,k) for typ in ('same_subset_unadjusted','age_sex_ever_smoking_adjusted') for k in C.CORE},'Unexpected result rows')
    def check(v,boot,need_p):
        m=C.inference(float(v['estimate']),boot,need_p)
        require(m['status']==v['status']=='ESTIMATED' and m['valid_draws']==m['requested_draws']==int(v['valid_draws'])==int(v['requested_draws']),'Draw count mismatch')
        for k in ('bootstrap_bias','basic_ci_low','basic_ci_high','percentile_ci_low','percentile_ci_high')+ (('p_centered',) if need_p else ()):
            close(m[k],v[k],'Step09C draw summary differs: '+k)
        if not need_p:require(v['p_centered']=='','Unexpected sensitivity p-value')
        return m['p_centered']
    with np.load(loc/'primary_aggregate_draws.npz',allow_pickle=False) as z:
        require(set(z.files)=={k+'_M'+str(m) for k,m in pm},'Unexpected draw keys')
        ps=[]
        for (k,m),v in pm.items():
            a=z[k+'_M'+str(m)]
            require(a.shape==(9999,),'Unexpected primary draw dimensions')
            ps.append(check(v,a,True))
        for v,q in zip(pm.values(),C.holm(ps)):
            close(q,v['holm_p'],'Holm replay differs')
            require(v['passes_holm']==str(q<=.05),'Holm decision differs')
    with np.load(loc/'covariate_aggregate_draws.npz',allow_pickle=False) as z:
        require(set(z.files)=={'draws','community'} and z['draws'].shape==(4999,2,4) and z['community'].tolist()==list(C.CORE),'Unexpected adjusted draw keys')
        a=z['draws']
        for i,typ in enumerate(('same_subset_unadjusted','age_sex_ever_smoking_adjusted')):
            for j,k in enumerate(C.CORE):check(sm[typ,k],a[:,i,j],False)
    print('Step09C verified 8 reports, 2 local aggregate files and all saved bootstrap summaries',flush=True)
    return pm,sm,r['covariate_gate.json']

def contrib(r):
    # Per-gene average signed correlation with all OTHER genes of module.
    a=r-r.mean(axis=1,keepdims=True)
    norm=np.linalg.norm(a,axis=1)
    if np.any(~np.isfinite(norm)) or np.any(norm<=1e-10):
        return None
    u=a/norm[:,None]
    return (u@u.sum(axis=0)-1)/(len(u)-1)

def rank_resid(x,c):
    ranks=rankdata(x,axis=1)
    d=C.design(c)
    require(d is not None,'Covariate design unexpectedly ineligible')
    q=np.linalg.qr(d,mode='reduced')[0]
    return ranks-(ranks@q)@q.T

def loo_genes(v):
    # Delta of whole module after removing a gene. Each edge occurs in two
    # per-gene means, hence exact formula below.
    k=len(v); require(k>=3,'Too few genes')
    return (k*v.mean()-2*v)/(k-2)

def deletion_summary(x,y,idxs,paired):
    a=C.observed(x,idxs); b=C.observed(y,idxs); est=a-b
    vals=[]
    for i in range(x.shape[1]):
        xx=np.delete(x,i,axis=1)
        if paired:vals.append(C.observed(xx,idxs)-C.observed(np.delete(y,i,axis=1),idxs))
        else:vals.append(C.observed(xx,idxs)-b)
    if not paired:
        for i in range(y.shape[1]):vals.append(a-C.observed(np.delete(y,i,axis=1),idxs))
    out=[]
    for j,k in enumerate(C.CORE):
        v=np.asarray(vals)[:,j]; g=v[np.isfinite(v)]
        out.append(dict(community=k,observed_delta=float(est[j]),total_deleted_units=len(v),valid_deleted_units=len(g),min_delta=float(g.min()) if len(g) else None,max_delta=float(g.max()) if len(g) else None,max_absolute_shift=float(np.max(abs(g-est[j]))) if len(g) else None,same_sign_count=int(np.sum(np.sign(g)==np.sign(est[j]))),all_deletions_same_sign=bool(len(g)==len(v) and np.all(np.sign(g)==np.sign(est[j])))))
    return out

def gene_rows(key,analysis,rg,sg,modules,ix,bg,terms,expect=None):
    rows=[];summary=[]
    for j,k in enumerate(C.CORE):
        ids=modules[k]; a=contrib(rg[ix[j]]); b=contrib(sg[ix[j]])
        if a is None or b is None:
            summary.append(dict(cohort=key,analysis=analysis,community=k,genes=len(ids),status='CONSTANT_GENE',observed_delta=None,loo_min=None,loo_max=None,loo_same_sign_count=0,top5_abs_fraction=None))
            continue
        v=a-b; est=v.mean()
        if expect is not None:close(est,expect[j],'Gene decomposition does not reproduce module delta')
        loo=loo_genes(v); order=sorted(range(len(ids)),key=lambda i:(-abs(v[i]),ids[i]))
        w=np.abs(v); frac=float(w[order[:5]].sum()/w.sum()) if w.sum()>0 else None
        for rank,i in enumerate(order,1):
            g=ids[i]; ts=terms.get((k,g),[])
            rows.append(dict(cohort=key,analysis=analysis,community=k,hgnc_id=g,approved_symbol=bg[g]['approved_symbol'],case_gene_mean=float(a[i]),control_gene_mean=float(b[i]),gene_delta=float(v[i]),absolute_rank=rank,additive_contribution=float(v[i]/len(ids)),module_delta_without_gene=float(loo[i]),prior_BY_terms=';'.join(ts)))
        summary.append(dict(cohort=key,analysis=analysis,community=k,genes=len(ids),status='ESTIMATED',observed_delta=float(est),loo_min=float(loo.min()),loo_max=float(loo.max()),loo_same_sign_count=int(np.sum(np.sign(loo)==np.sign(est))),top5_abs_fraction=frac))
    return rows,summary

def run(args):
    p=Path(args.step09c).resolve();pa=Path(args.step07a).resolve()
    bg,core=C.H.verify_a(pa)
    loc,inv,cv=C.verify(Path(args.step09b).resolve(),Path(args.reference_dir).resolve())
    pm,sm,gate=verify(p)
    data={key:C.load_cohort(loc,key,bg,core,inv,cv) for key in C.PRIMARY}
    expected_genes={(r['cohort'],int(r['community']),r['hgnc_id']) for r in B.csvread(p/'tested_gene_coverage.csv')}
    require(expected_genes=={(key,k,g) for key,(_,_,mods,_) in data.items() for k,gg in mods.items() for g in gg},'Prior tested gene membership differs')
    k0,k1=C.PRIMARY
    common={k:sorted(set(data[k0][2][k])&set(data[k1][2][k])) for k in C.CORE}
    old_counts={int(r['community']):int(r['common_tested_genes']) for r in B.csvread(p/'cross_cohort_gene_intersection.csv')}
    require({k:len(v) for k,v in common.items()}==old_counts and all(len(v)/C.CORE[k]>=.8 for k,v in common.items()),'Common coverage gate differs')
    paths=B.csvread(pa/'BY_significant_pathways.csv');require(len(paths)==18,'Prior significant pathways differ')
    pmap={(int(r['community']),r['collection'],r['term']):r for r in paths}
    tmap={};members={t:set() for t in pmap}
    for r in B.csvread(pa/'LOCAL_ONLY'/'pathway_overlap_genes.csv'):
        t=(int(r['community']),r['collection'],r['term'])
        if t in pmap:
            g=r['hgnc_id'];require(g in core[t[0]] and bg[g]['approved_symbol']==r['symbol'],'Prior pathway member differs')
            members[t].add(g);tmap.setdefault((t[0],g),set()).add(t[1]+':'+t[2])
    require(all(len(members[t])==int(v['overlap']) for t,v in pmap.items()),'Pathway overlap count differs')
    terms={k:sorted(v) for k,v in tmap.items()}
    out=ROOT/'Results'/'Step09D'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ'); local=out/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    gene=[];influence=[];sample=[];sensitivity=[];context=[];draws={}
    for i,(key,(nc,nn,paired,_)) in enumerate(C.PRIMARY.items()):
        (x,y),samples,mods,ix=data[key]
        a=C.observed(x,ix);b=C.observed(y,ix);delta=a-b
        for j,k in enumerate(C.CORE):
            r=pm[key,k];close(a[j],r['case_coherence'],'Case coherence replay differs');close(b[j],r['control_coherence'],'Control coherence replay differs');close(delta[j],r['estimate'],'Delta replay differs')
        rg,sg=rankdata(x,axis=1),rankdata(y,axis=1)
        rows,s=gene_rows(key,'primary',rg,sg,mods,ix,bg,terms,delta);gene+=rows;influence+=s
        sample.extend(dict(cohort=key,design='pair_deletion' if paired else 'single_specimen_deletion',**v) for v in deletion_summary(x,y,ix,paired))
        index={g:j for j,g in enumerate(sorted(set.union(*(set(v) for v in mods.values()))))}
        cx=[np.array([index[g] for g in common[k]]) for k in C.CORE]
        # All eight descriptive common-gene effects, preserving original grouping.
        aa=C.observed(x,cx);bb=C.observed(y,cx);boot=C.boot_primary(x,y,cx,paired,DRAWS,SEED+i,progress=True)
        for j,k in enumerate(C.CORE):
            v=C.inference(aa[j]-bb[j],boot[:,j],False)
            sensitivity.append(dict(cohort=key,community=k,covered_genes=len(common[k]),primary_delta=float(delta[j]),common_case_coherence=float(aa[j]),common_control_coherence=float(bb[j]),**v))
            draws[key+'_M'+str(k)]=boot[:,j]
            print(key,'M'+str(k),'common genes',len(common[k]),'delta',v['estimate'],'CI',v['basic_ci_low'],v['basic_ci_high'],flush=True)
        rows,s=gene_rows(key,'common_gene_subset',rg,sg,common,cx,bg,terms,aa-bb);gene+=rows;influence+=s
        if not paired:
            ii,cs,inf=C.sensitivity_gate(samples);require(ii is not None and inf==gate,'COPD covariate gate differs')
            obs0,obs1=C.sensitivity_scores(x[:,ii[0]],cs[0],ix);obs2,obs3=C.sensitivity_scores(y[:,ii[1]],cs[1],ix)
            for j,k in enumerate(C.CORE):
                close(obs0[j]-obs2[j],sm['same_subset_unadjusted',k]['estimate'],'Unadjusted restricted replay differs')
                close(obs1[j]-obs3[j],sm['age_sex_ever_smoking_adjusted',k]['estimate'],'Adjusted replay differs')
            for typ,u,v,ex in [('same_subset_unadjusted',rankdata(x[:,ii[0]],axis=1),rankdata(y[:,ii[1]],axis=1),obs0-obs2),('age_sex_ever_smoking_adjusted',rank_resid(x[:,ii[0]],cs[0]),rank_resid(y[:,ii[1]],cs[1]),obs1-obs3)]:
                rows,s=gene_rows(key,typ,u,v,mods,ix,bg,terms,ex);gene+=rows;influence+=s
    # Prior pathway context only; no new enrichment, no tests/causal interpretation.
    for key in C.PRIMARY:
        for t,r in sorted(pmap.items()):
            k,c,term=t;rows=[v for v in gene if v['cohort']==key and v['community']==k and v['analysis']=='primary' and v['hgnc_id'] in members[t]]
            context.append(dict(cohort=key,community=k,collection=c,term=term,prior_BY_q=float(r['stratified_q_BY']),prior_overlap=int(r['overlap']),measured_pathway_members=len(rows),member_mean_gene_delta=float(np.mean([v['gene_delta'] for v in rows])) if rows else None,member_symbols=';'.join(sorted(v['approved_symbol'] for v in rows))))
    B.csvwrite(out/'gene_contributions.csv',gene)
    B.csvwrite(out/'gene_deletion_summary.csv',influence)
    B.csvwrite(out/'specimen_deletion_summary.csv',sample)
    B.csvwrite(out/'common_gene_sensitivity.csv',sensitivity)
    B.csvwrite(out/'previous_pathway_context.csv',context)
    np.savez_compressed(local/'common_gene_aggregate_draws.npz',**draws)
    B.jwrite(out/'local_artifact_sha256.json',{f.name:B.sha(f) for f in local.iterdir()})
    B.jwrite(out/'frozen_config.json',dict(script_sha256=B.sha(__file__),step09c_sha256=PIN,step09b_fix1_sha256=C.PIN,step07a_sha256=C.H.PIN,draws=DRAWS,seed=SEED,core_sizes=C.CORE,common_gene_sizes=old_counts,primary_unchanged=True,analysis='descriptive common-gene sensitivity and additive gene/leave-one-out decomposition; no additional hypothesis tests',python=sys.version.split()[0],numpy=np.__version__))
    status='MODULE_INTERPRETATION_AND_INFLUENCE_COMPLETE_REVIEW_REQUIRED' if all(r['status']=='ESTIMATED' for r in sensitivity+influence) else 'MODULE_INTERPRETATION_AND_INFLUENCE_PARTIAL_REVIEW_REQUIRED'
    B.jwrite(out/'summary.json',dict(status=status,primary_replayed=8,covariate_replayed=8,common_gene_comparisons=len(sensitivity),gene_decompositions=len(influence),gene_rows=len(gene),sample_deletion_comparisons=len(sample),previous_BY_pathway_context_rows=len(context),novel_p_values_computed=False,frozen_core_unchanged=True,raw_expression_exported=False,donor_independence_verified=False,limitations=['Descriptive follow-up on same cohorts and results; not independent replication.','Gene contributions are additive summaries of changes in all within-module pairwise correlations, not causal drivers or individually significant genes.','Deletion analyses assess numerical sensitivity, not new significance or independent validation.','Prior module-level pathway enrichment cannot be attributed to individual genes; overlapping pathway context summaries are not independent.','Common gene comparison does not overcome cohort design, platform, bulk cell composition or independence limitations.']))
    public=sorted(f for f in out.iterdir() if f.is_file());B.jwrite(out/'output_sha256.json',{f.name:B.sha(f) for f in public})
    with zipfile.ZipFile(out/'Step09D_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for f in public+[out/'output_sha256.json']:z.write(f,f.name)
    print('Status:',status);print('Review:',out/'Step09D_review_bundle.zip');print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    p=argparse.ArgumentParser()
    for a in ('step09c','step09b','step07a','reference-dir'):p.add_argument('--'+a,required=True)
    run(p.parse_args())
if __name__=='__main__':main()
