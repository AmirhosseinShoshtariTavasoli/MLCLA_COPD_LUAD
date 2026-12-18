"""Reconstruct and freeze evidence-supported two-layer graphs; no optimizer."""
import argparse, csv, json, math, re, sys, zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import MLCLA_P2_Step05D as D
import MLCLA_P2_Step05E as E
A=D.A; B=D.B; C=D.C; require=A.require
ROOT=Path(__file__).resolve().parents[1]
PIN_E_MANIFEST='b2e83a67078dd7f164b755bba3a7a1833ceb826c267e9bfcb6ddea4c4f582f5b'
PIN_E_SCRIPT='61014bd174992e86d4fe7cc2d39b65618fae6aa496abb694da2d2431daa85cb4'
DISEASES=('COPD','LUAD')
VARIANTS=(('positive_60','positive',12),('positive_80','positive',16),('negative_60','negative',12),('negative_80','negative',16))
EDGE_FIELDS=['edge_id','layer','node_a','node_b','gene_a','gene_b','sign','signed_discovery_rho','min_external_directional_rho','stability_count','joint_p','q_by','source_graph','source_index','parent_sha256']
NODE_FIELDS=['node_id','layer','hgnc_id','degree','signed_strength','shared_identity']
IDENTITY_FIELDS=['identity_id','copd_node','luad_node','hgnc_id','relation']

def verify_e(run):
    p=ROOT/'Data'/'Step05E_review'; m=p/'output_sha256.json'
    require(A.sha(m)==PIN_E_MANIFEST and A.sha(run/m.name)==PIN_E_MANIFEST,'Step05E report manifest differs from reviewed upload')
    manifest=A.jread(m)
    expected={'config.json','summary.json','PMID_format_audit.json','crossmodal_evidence_comparison.csv','crossmodal_locus_coverage.csv'}
    require(set(manifest)==expected,'Unexpected Step05E report inventory')
    for n,h in manifest.items(): require(A.sha(p/n)==h and A.sha(run/n)==h,'Step05E report changed: '+n)
    cfg=A.jread(p/'config.json');s=A.jread(p/'summary.json')
    require(A.sha(E.__file__)==cfg['script_sha256']==PIN_E_SCRIPT,'Step05E executed source differs')
    require(cfg['step05d_review_sha256']==E.PIN_D and cfg['step05d_script_sha256']==E.D_SCRIPT,'Step05E parent provenance differs')
    require(s['status']=='ARCHIVED_TARGET_PMID_DIAGNOSTIC_COMPLETE_REVIEW_REQUIRED' and s['old_evidence_summary_rows_reproduced']==8 and s['backbone_topology_reproduced'],'Step05E not completed')
    require(not s['source_release_verified'] and not s['regulatory_primary_edges_accepted'] and not s['external_miRNA_validation'],'Unexpected regulatory validation assertion')
    locus=A.read_csv(p/'crossmodal_locus_coverage.csv')
    require(len(locus)==6 and all(int(r['observed_pairs'])==0 for r in locus if r['tier']!='stable_negative'),'Reviewed strict cross-disease locus counts differ')
    return cfg

def replay(paths):
    d=paths['step05d'];reviewed=D.verified_zip(d,'Step05D',E.PIN_D)
    require(A.sha(D.__file__)==E.D_SCRIPT==json.loads(reviewed['config.json'])['script_sha256'],'Step05D executed source differs')
    la,ra,na=B.verify_a(paths['step05a']);lb,rb,nb=C.verify_b(paths['step05b']);lc,rc,nc=D.verify_c(paths['step05c'])
    lf,rf,_,_,nf=A.verify_review(paths['step04f'])
    print('Verified prior local artifacts:',na,nb,nc,nf,flush=True)
    by_disease={};top=[];shared={}
    for disease in DISEASES:
        gene,_,_=A.load_scope(lf,disease+'_mRNA',rf[disease+'_mRNA'])
        fam=C.assemble_family(disease,gene,la,ra,lb,rb)
        ev=next(r for r in rc if r['disease']==disease)
        res,overall=D.reconcile_c(lc/ev['evidence_file'],fam,C.COHORTS[disease])
        rows,metrics,nodes=D.backbone(disease,fam,res,overall,rc)
        by_disease[disease]=rows;top.extend(metrics);shared[disease]=nodes
    prev=D.read_rows(reviewed['backbone_topology.csv'])
    require(len(top)==len(prev) and all(all(str(v)==s[k] for k,v in r.items()) for r,s in zip(top,prev)),'Reviewed Step05D topology changed')
    require({str(k):len(shared['COPD']['positive',k]&shared['LUAD']['positive',k]) for k in (12,16)}==json.loads(reviewed['backbone_correspondence.json']),'Reviewed shared HGNC counts changed')
    return by_disease,top

def build_variant(by_disease,sign,cut):
    require(sign in ('positive','negative') and cut in (12,16),'Unrecognized graph configuration')
    selected={};genes={};node_index={};nodes=[];edges=[];identity=[]
    for disease in DISEASES:
        rr=sorted((r for r in by_disease[disease] if r['sign']==sign and int(r['stability_count'])>=cut),key=lambda r:(r['gene_a'],r['gene_b']))
        pairs=[(r['gene_a'],r['gene_b']) for r in rr]
        require(len(set(pairs))==len(pairs) and all(a<b for a,b in pairs),'Invalid or duplicate intralayer edge')
        for r in rr:
            require(r['disease']==disease and all(re.fullmatch('HGNC:[1-9]\\d*',r[k]) for k in ('gene_a','gene_b')),'Noncanonical layer or gene')
            rho=float(r['signed_discovery_rho'])
            require(math.isfinite(rho) and (rho>=.4 if sign=='positive' else rho<=-.4) and abs(rho)<=1,'Unexpected discovery rho')
            require(cut<=int(r['stability_count'])<=20 and .3<=float(r['min_external_directional_rho'])<=1 and 0<=float(r['joint_p'])<=1 and 0<=float(r['q_by'])<=.05,'Edge evidence outside frozen selection')
            require(re.fullmatch(r'[0-9a-f]{64}',r['parent_sha256']) is not None and int(r['source_index'])>=0,'Invalid edge provenance')
        selected[disease]=rr;genes[disease]={g for pair in pairs for g in pair}
        degree=Counter(g for pair in pairs for g in pair)
        strength=Counter()
        for r in rr:
            for g in (r['gene_a'],r['gene_b']):strength[g]+=float(r['signed_discovery_rho'])
        for g in sorted(genes[disease]):
            i=len(nodes);node_index[disease,g]=i
            nodes.append(dict(node_id=i,layer=disease,hgnc_id=g,degree=degree[g],signed_strength=strength[g],shared_identity=False))
        for r in rr:
            u=node_index[disease,r['gene_a']];v=node_index[disease,r['gene_b']]
            edges.append(dict(edge_id=len(edges),layer=disease,node_a=u,node_b=v,**{k:r[k] for k in EDGE_FIELDS[4:]}))
    shared=genes['COPD']&genes['LUAD']
    for g in sorted(shared):
        u=node_index['COPD',g];v=node_index['LUAD',g]
        identity.append(dict(identity_id=len(identity),copd_node=u,luad_node=v,hgnc_id=g,relation='exact_HGNC_identity'))
        nodes[u]['shared_identity']=True;nodes[v]['shared_identity']=True
    validate_graph(nodes,edges,identity,sign,cut)
    return nodes,edges,identity

def validate_graph(nodes,edges,identity,sign,cut):
    require([r['node_id'] for r in nodes]==list(range(len(nodes))),'Non-contiguous node indices')
    require(len({(r['layer'],r['hgnc_id']) for r in nodes})==len(nodes),'Duplicate node-layer membership')
    require([r['edge_id'] for r in edges]==list(range(len(edges))),'Non-contiguous edge indices')
    degree=Counter();seen=set()
    for r in edges:
        u,v=r['node_a'],r['node_b']
        require(0<=u<v<len(nodes) and (u,v) not in seen,'Invalid or repeated edge endpoints')
        seen.add((u,v));degree.update((u,v))
        require(nodes[u]['layer']==nodes[v]['layer']==r['layer'] and (nodes[u]['hgnc_id'],nodes[v]['hgnc_id'])==(r['gene_a'],r['gene_b']),'Intralayer edge endpoint mismatch')
        require(r['sign']==sign and r['stability_count']>=cut,'Variant edge policy violated')
    require(all(degree[n['node_id']]==n['degree']>0 for n in nodes),'Artificial isolate or wrong degree')
    gene_sets={d:{n['hgnc_id'] for n in nodes if n['layer']==d} for d in DISEASES}
    expected=gene_sets['COPD']&gene_sets['LUAD'];covered=set();used=set()
    require([r['identity_id'] for r in identity]==list(range(len(identity))),'Non-contiguous identity indices')
    for r in identity:
        u,v=r['copd_node'],r['luad_node']
        require(0<=u<len(nodes) and 0<=v<len(nodes) and u not in used and v not in used,'Invalid identity endpoints')
        used.update((u,v));g=r['hgnc_id'];covered.add(g)
        require(nodes[u]['layer']=='COPD' and nodes[v]['layer']=='LUAD' and nodes[u]['hgnc_id']==nodes[v]['hgnc_id']==g,'False identity link')
    require(covered==expected and len(identity)==len(expected),'Identity coverage mismatch')
    require(all(n['shared_identity']==(n['hgnc_id'] in expected) for n in nodes),'Shared-node flag mismatch')

def metrics(name,sign,cut,nodes,edges,identity):
    gs={d:{n['hgnc_id'] for n in nodes if n['layer']==d} for d in DISEASES};shared=gs['COPD']&gs['LUAD']
    es={d:{(e['gene_a'],e['gene_b']) for e in edges if e['layer']==d} for d in DISEASES}
    ce={d:{(a,b) for a,b in es[d] if a in shared and b in shared} for d in DISEASES}
    numerator=len(ce['COPD']&ce['LUAD']);denominator=len(ce['COPD']|ce['LUAD'])
    def conn(include_identity):
        pairs=[(e['node_a'],e['node_b']) for e in edges]
        if include_identity:pairs.extend((e['copd_node'],e['luad_node']) for e in identity)
        if not nodes:return 0,0
        u=np.array([p[0] for p in pairs],dtype=np.int64);v=np.array([p[1] for p in pairs],dtype=np.int64)
        adj=coo_matrix((np.ones(2*len(pairs),dtype=np.int8),(np.r_[u,v],np.r_[v,u])),shape=(len(nodes),len(nodes))).tocsr()
        num,labels=connected_components(adj,directed=False)
        return int(num),int(np.bincount(labels).max())
    c0,l0=conn(False);c1,l1=conn(True)
    return dict(graph=name,sign=sign,stability_count_min=cut,copd_nodes=len(gs['COPD']),luad_nodes=len(gs['LUAD']),node_layer_objects=len(nodes),unique_hgnc_ids=len(gs['COPD']|gs['LUAD']),
        copd_edges=len(es['COPD']),luad_edges=len(es['LUAD']),intralayer_edges=len(edges),identity_links=len(identity),copd_only_genes=len(gs['COPD']-shared),luad_only_genes=len(gs['LUAD']-shared),
        genes_shared_fraction_of_union=len(shared)/len(gs['COPD']|gs['LUAD']) if nodes else None,
        copd_edges_with_both_endpoints_shared=len(ce['COPD']),luad_edges_with_both_endpoints_shared=len(ce['LUAD']),exact_shared_gene_pairs=numerator,edge_union_with_both_endpoints_shared=denominator,
        edge_jaccard_conditional_on_shared_gene_endpoints=numerator/denominator if denominator else None,
        disconnected_components_without_identity=c0,largest_component_without_identity=l0,components_with_identity_for_connectivity_only=c1,largest_component_with_identity_for_connectivity_only=l1,
        status='PRIMARY' if name=='positive_60' else 'NESTED_STABILITY_SENSITIVITY' if name=='positive_80' else 'NEGATIVE_ASSOCIATION_DIAGNOSTIC_ONLY')

def run(args):
    paths={s:Path(getattr(args,s)).resolve() for s in ('step05a','step05b','step05c','step05d','step05e','step04f')}
    ecfg=verify_e(paths['step05e'])
    print('Step05E all 5 reviewed report digests verified; miRNA not promoted to core',flush=True)
    by_disease,prior_top=replay(paths)
    out=ROOT/'Results'/'Step06A'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    local=out/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    all_metrics=[];graph_hashes={};variant_inventory=[]
    for name,sign,cut in VARIANTS:
        nodes,edges,identity=build_variant(by_disease,sign,cut)
        m=metrics(name,sign,cut,nodes,edges,identity)
        for disease in DISEASES:
            p=next(r for r in prior_top if r['disease']==disease and r['sign']==sign and r['stability_count_min']==cut)
            prefix=disease.lower()
            require((m[prefix+'_nodes'],m[prefix+'_edges'])==(p['nodes'],p['edges']),'Graph reconstruction differs from reviewed backbone')
        if sign=='positive':require(len(identity)=={12:1596,16:873}[cut],'Expected positive identity count differs')
        names={'nodes':name+'_nodes.csv','intralayer_edges':name+'_intralayer_edges.csv','identity_links':name+'_identity_links.csv'}
        A.csvout(local/names['nodes'],nodes,NODE_FIELDS)
        A.csvout(local/names['intralayer_edges'],edges,EDGE_FIELDS)
        A.csvout(local/names['identity_links'],identity,IDENTITY_FIELDS)
        for fn in names.values():graph_hashes[fn]=A.sha(local/fn)
        all_metrics.append(m);variant_inventory.append(dict(graph=name,sign=sign,stability_count_min=cut,role=m['status'],**names))
        print(name,'node-layer objects',len(nodes),'intralayer edges',len(edges),'identity links',len(identity),'exact same-layer-pair overlap',m['exact_shared_gene_pairs'],flush=True)
    A.csvout(out/'graph_summary.csv',all_metrics)
    A.csvout(out/'graph_inventory.csv',variant_inventory)
    A.jwrite(out/'graph_artifact_sha256.json',graph_hashes)
    A.jwrite(out/'config.json',dict(script_sha256=A.sha(__file__),python=sys.version,step05e_manifest_sha256=PIN_E_MANIFEST,step05d_review_sha256=E.PIN_D,step05c_review_sha256=D.PIN_C,step05b_review_sha256=C.PIN_B,step05a_review_sha256=B.PIN,step04f_review_sha256=A.PIN,
        primary='positive_60',node_identity='(disease,HGNC ID), genuine incident membership',weight='signed discovery rho; positive networks raw positive rho; negative networks never sign-flipped',coupling='exact identity eligibility only, no numeric coupling assigned',miRNA_policy='exploratory evidence retained at Step05E, excluded from primary graphs'))
    A.jwrite(out/'summary.json',dict(status='REVISED_TWO_LAYER_NETWORK_CONSTRUCTION_COMPLETE_REVIEW_REQUIRED',graph_variants=len(VARIANTS),primary='positive_60',independent_mRNA_replay=True,step05e_reports_verified=5,regulatory_primary_edges_accepted=False,interlayer_coupling_assigned=False,community_detection=False,phase1_modified=False,
        cautions=['Comparative backbone assembly only; not a test of statistical significance or disease causality.','Negative-only graphs are diagnostic signed-association inventories, not unsigned community detection inputs.','No miRNA-mediated regulatory inference; no layer is artificially replicated.','Connectivity with identity edges is descriptive; no coupling magnitude or objective evaluated.']))
    A.jwrite(local/'source_provenance.json',{s+'_run':str(p) for s,p in paths.items()})
    A.jwrite(local/'local_artifact_sha256.json',{p.name:A.sha(p) for p in sorted(local.iterdir()) if p.is_file()})
    public=sorted(p for p in out.iterdir() if p.is_file())
    A.jwrite(out/'output_sha256.json',{p.name:A.sha(p) for p in public})
    with zipfile.ZipFile(out/'Step06A_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in public+[out/'output_sha256.json']:z.write(p,p.name)
    print('Status: REVISED_TWO_LAYER_NETWORK_CONSTRUCTION_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step06A_review_bundle.zip')
    print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    p=argparse.ArgumentParser()
    for s in ('step05a','step05b','step05c','step05d','step05e','step04f'):p.add_argument('--'+s,required=True)
    run(p.parse_args())
if __name__=='__main__':main()
