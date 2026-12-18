"""Read-only diagnostic of archived target evidence, with exact PMID format audit."""
import argparse,csv,json,re,sys,zipfile
from pathlib import Path
from collections import Counter,defaultdict
from datetime import datetime,timezone
import MLCLA_P2_Step05D as D
A=D.A
C=D.C
B=D.B
require=A.require
ROOT=Path(__file__).resolve().parents[1]
PIN_D='4372715c0b9034ab4ccd537d5bb63ca07e031cfb724b493ae1bd485761cf1dc7'
D_SCRIPT='6a838dc6f7203c27654c284b5f066d6ecc60fe3d353f575afc998b27ed14ffef'

def parse_pmids(raw):
    """Same token delimiters as Step05D; only exact integral .0 suffixes added."""
    result=set()
    formats=set()
    for part in re.split(r'[;,|\s]+',raw.strip()):
        t=re.sub(r'^PMID:?','',part,flags=re.I)
        if not t:continue
        if re.fullmatch(r'[1-9]\d{0,8}',t):
            result.add(t);formats.add('integer')
        elif re.fullmatch(r'[1-9]\d{0,8}\.0+',t):
            result.add(t.split('.')[0]);formats.add('exact_integer_decimal')
        else:
            formats.add('other_token')
    if not formats:formats.add('empty')
    return result,'+'.join(sorted(formats))

def scan(path,refdir,candidates,expected):
    require(path.is_file() and path.stat().st_size==expected['source']['actual_bytes'],'Source missing or size changed')
    require(A.sha(path)==expected['source']['source_sha256'],'Archived database differs from Step05D bytes')
    counts=Counter();formats=defaultdict(Counter);support=Counter();experiments=Counter()
    old=defaultdict(set);new=defaultdict(set);details=set()
    lookup={(r['disease'],r['miRNA_id'],r['gene_id']):r for r in candidates}
    require(len(lookup)==len(candidates),'Duplicate candidate identifiers')
    gene,mir=D.mapper(refdir)
    def count_pmid(scope,raw,strict_context,old_refs,new_refs,fmt):
        x=formats[scope]
        x['rows']+=1;x['format:'+fmt]+=1
        x['old_valid_pmid']+=bool(old_refs);x['corrected_valid_pmid']+=bool(new_refs)
        x['reporter_functional_context']+=strict_context
        x['old_strict']+=bool(old_refs) and strict_context
        x['corrected_strict']+=bool(new_refs) and strict_context
        x['strict_newly_recovered']+=bool(new_refs) and not bool(old_refs) and strict_context
    with path.open(encoding='utf-8-sig',newline='') as f:
        rd=csv.reader(f);header=next(rd,[])
        require(header==expected['source']['header'],'Archived header changed')
        col=D.schema(header);require(col is not None,'Unrecognized schema')
        for row in rd:
            counts['rows']+=1
            if counts['rows']%500000==0:print('Target records audited',counts['rows'],flush=True)
            if len(row)!=len(header):
                counts['malformed_rows']+=1;continue
            q={k:row[ix].strip() for k,ix in col.items()}
            if not (D.human(q['mir_species']) and D.human(q['gene_species'])):
                counts['nonhuman_or_species_unresolved']+=1;continue
            counts['human_human_rows']+=1
            support[q['support']]+=1;experiments[q['experiment']]+=1
            op=D.pmids(q['pmid']);np_,fmt=parse_pmids(q['pmid'])
            require(op<=np_,'Corrected parser unexpectedly removed previously recognized PMID')
            context=D.reporter_functional(q['experiment'],q['support'],{'1'})
            count_pmid('human_human',q['pmid'],context,op,np_,fmt)
            m,parent=mir(q['mir'])
            if m is None:counts['human_mature_unresolved']+=1;continue
            g=gene(q['gene'],q['entrez'])
            if g is None:counts['human_gene_unresolved_after_mature']+=1;continue
            counts['human_mature_gene_mapped']+=1
            count_pmid('human_mapped',q['pmid'],context,op,np_,fmt)
            for disease,mid in [('COPD',m),('LUAD',parent)]:
                k=(disease,mid,g)
                if k not in lookup:continue
                count_pmid(disease+'_candidate_'+lookup[k]['sign'],q['pmid'],context,op,np_,fmt)
                base=(q['mti'],m,q['mir'],q['gene'],q['entrez'],q['experiment'],q['support'])
                old[k].add(base+(';'.join(sorted(op)),bool(op) and context))
                new[k].add(base+(';'.join(sorted(np_)),bool(np_) and context))
                details.add(k+base+(q['pmid'],';'.join(sorted(op)),';'.join(sorted(np_)),fmt,context))
    require(A.sha(path)==expected['source']['source_sha256'],'Source changed during scan')
    require(dict(counts)==expected['counts'],'Source row and mapping counts differ from Step05D')
    require(dict(support)==expected['human_support_type_counts'],'Source support counts changed')
    require(all(experiments[k]==v for k,v in expected['human_top_experiment_counts'].items()),'Source experiment counts changed')
    return old,new,details,{k:dict(v) for k,v in sorted(formats.items())}

def verify_prior(old_rows,reviewed):
    computed=D.audit_summary(old_rows,True)
    require(len(computed)==len(reviewed),'Step05D comparison row inventory changed')
    for r,s in zip(computed,reviewed):
        require(all(str(v)==s[k] for k,v in r.items()),'Old evidence results not reproduced: '+r['disease']+' '+r['sign']+' '+str(r['stability_count_min']))
    return len(computed)

def summaries(rows,old_rows,cores,links):
    old_lookup={(r['disease'],r['miRNA_id'],r['gene_id']):r for r in old_rows}
    summary=[];locus=[];active_rows=[]
    for cut in (12,16):
        for disease in ('COPD','LUAD'):
            for sign in ('negative','positive'):
                q=[r for r in rows if r['disease']==disease and r['sign']==sign and r['stability_count']>=cut]
                strict=[r for r in q if r['archived_reporter_functional_support']]
                matched=[r for r in q if r['archived_evidence_rows']>0]
                old_q=[old_lookup[disease,r['miRNA_id'],r['gene_id']] for r in q]
                incident=[r for r in q if r['gene_id'] in cores[disease]['positive',cut]]
                supported_incident=[r for r in strict if r['gene_id'] in cores[disease]['positive',cut]]
                summary.append(dict(disease=disease,sign=sign,stability_count_min=cut,candidate_edges=len(q),matched_any_edges=len(matched),
                    old_strict_edges=sum(r['archived_reporter_functional_support'] for r in old_q),corrected_strict_edges=len(strict),
                    newly_recovered_strict_edges=sum(not old_lookup[disease,r['miRNA_id'],r['gene_id']]['archived_reporter_functional_support'] for r in strict),
                    incident_candidate_edges=len(incident),distinct_backbone_genes=len({r['gene_id'] for r in incident}),
                    strict_incident_edges=len(supported_incident),strict_distinct_backbone_genes=len({r['gene_id'] for r in supported_incident})))
        for tier in ('stable_negative','reporter_functional_context','reporter_context_and_same_tier_backbone'):
            groups={d:set() for d in ('COPD','LUAD')}
            for r in rows:
                if r['sign']!='negative' or r['stability_count']<cut:continue
                if tier!='stable_negative' and not r['archived_reporter_functional_support']:continue
                if tier=='reporter_context_and_same_tier_backbone' and r['gene_id'] not in cores[r['disease']]['positive',cut]:continue
                groups[r['disease']].add(r['miRNA_id'])
            active=sorted((m,p) for m,p in links if m in groups['COPD'] and p in groups['LUAD'])
            locus.append(dict(stability_count_min=cut,tier=tier,eligible_locus_pairs=len(links),observed_pairs=len(active)))
            active_rows.extend(dict(stability_count_min=cut,tier=tier,copd_mature_accession=m,luad_precursor_accession=p) for m,p in active)
    return summary,locus,active_rows

def run(args):
    d=Path(args.step05d).resolve()
    reviewed=D.verified_zip(d,'Step05D',PIN_D);cfg=json.loads(reviewed['config.json'])
    require(A.sha(D.__file__)==D_SCRIPT==cfg['script_sha256'],'Step05D script digest mismatch')
    expected=json.loads(reviewed['target_source_audit.json'])
    require(expected['source']['status']=='ARCHIVED_SOURCE_AUDITED_RELEASE_UNVERIFIED' and not expected['official_release_verified'],'Unexpected archive status')
    # Reconstruct directly from independently reviewed Step05A/B/C/F artifacts;
    # do not trust candidate CSV output merely because a local manifest matches.
    a,b,c,f=[Path(getattr(args,x)).resolve() for x in ('step05a','step05b','step05c','step04f')]
    la,ra,na=B.verify_a(a);lb,rb,nb=C.verify_b(b);lc,rc,nc=D.verify_c(c);lf,rf,_,lr,nf=A.verify_review(f)
    print('Verified prior local artifacts:',na,nb,nc,nf,flush=True)
    cores={};candidates=[];top=[]
    for disease,cohorts in C.COHORTS.items():
        gene,_,_=A.load_scope(lf,disease+'_mRNA',rf[disease+'_mRNA'])
        mir,_,_=A.load_scope(lf,disease+'_miRNA',rf[disease+'_miRNA'])
        fam=C.assemble_family(disease,gene,la,ra,lb,rb)
        ev=next(r for r in rc if r['disease']==disease)
        res,overall=D.reconcile_c(lc/ev['evidence_file'],fam,cohorts)
        _,metrics,nodes=D.backbone(disease,fam,res,overall,rc)
        cores[disease]=nodes;top.extend(metrics)
        candidates.extend(D.crossmodal(disease,gene,mir,la,ra,lb,rb,nodes['positive',12]))
    prior_top=D.read_rows(reviewed['backbone_topology.csv'])
    require(len(top)==len(prior_top) and all(all(str(v)==s[k] for k,v in r.items()) for r,s in zip(top,prior_top)),'Step05D backbone topology not reproduced')
    require({str(k):len(cores['COPD']['positive',k]&cores['LUAD']['positive',k]) for k in (12,16)}==json.loads(reviewed['backbone_correspondence.json']),'Step05D shared identifiers not reproduced')
    links_raw=A.read_csv(lf/'expression_eligible_mature_precursor_links.csv')
    links={(r['copd_mature_accession'],r['luad_precursor_accession']) for r in links_raw}
    require(len(links)==len(links_raw)==lr['expression_eligible_links'] and all(r['correspondence']=='stable_unique_parent_locus_not_expression_identity' for r in links_raw),'Locus links differ')
    refdir,path,record,refs=D.refs_and_source(lf)
    require({r['filename']:r['sha256'] for r in refs}==expected['reference_hashes'],'Reference hashes differ from previous audit')
    print('Replaying exact archived source and auditing PMID formats',flush=True)
    old,new,detail,formats=scan(path,refdir,candidates,expected)
    old_rows=D.audit_rows(candidates,old,True);rows=D.audit_rows(candidates,new,True)
    compared=verify_prior(old_rows,D.read_rows(reviewed['crossmodal_evidence_summary.csv']))
    summary,locus,active=summaries(rows,old_rows,cores,links)
    for r in rows:r['gene_in_positive_backbone_80']=r['gene_id'] in cores[r['disease']]['positive',16]
    out=ROOT/'Results'/'Step05E'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    local=out/'LOCAL_ONLY';local.mkdir(parents=True,exist_ok=False)
    A.csvout(local/'crossmodal_candidate_evidence_corrected.csv',rows)
    fields=['disease','miRNA_id','gene_id','MTI_id','mature_accession','source_mature_name','source_gene_symbol','source_entrez','experiment','support','raw_PMID','old_PMIDs','corrected_PMIDs','PMID_format','reporter_functional_context']
    A.csvout(local/'matched_target_records_PMID_diagnostic.csv',[dict(zip(fields,t)) for t in sorted(detail)],fields)
    A.csvout(local/'locus_candidates.csv',active,['stability_count_min','tier','copd_mature_accession','luad_precursor_accession'])
    A.csvout(out/'crossmodal_evidence_comparison.csv',summary)
    A.csvout(out/'crossmodal_locus_coverage.csv',locus)
    A.jwrite(out/'PMID_format_audit.json',formats)
    A.jwrite(out/'config.json',dict(script_sha256=A.sha(__file__),step05d_review_sha256=PIN_D,step05d_script_sha256=D_SCRIPT,archived_source_sha256=expected['source']['source_sha256'],reference_hashes=expected['reference_hashes'],python=sys.version,parser_scope='Only exact integral decimal suffixes added; no threshold relaxation'))
    A.jwrite(out/'summary.json',dict(status='ARCHIVED_TARGET_PMID_DIAGNOSTIC_COMPLETE_REVIEW_REQUIRED',old_evidence_summary_rows_reproduced=compared,backbone_topology_reproduced=True,source_release_verified=False,external_miRNA_validation=False,regulatory_primary_edges_accepted=False,phase1_modified=False,community_detection=False))
    A.jwrite(local/'source_provenance.json',{'step05d_run':str(d),'step05a_run':str(a),'step05b_run':str(b),'step05c_run':str(c),'step04f_run':str(f),'archived_target_source':str(path)})
    A.jwrite(local/'local_artifact_sha256.json',{p.name:A.sha(p) for p in sorted(local.iterdir()) if p.is_file()})
    pub=sorted(p for p in out.iterdir() if p.is_file());A.jwrite(out/'output_sha256.json',{p.name:A.sha(p) for p in pub})
    with zipfile.ZipFile(out/'Step05E_review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in pub+[out/'output_sha256.json']:z.write(p,p.name)
    print('Previous Step05D evidence rows reproduced:',compared,'/ 8',flush=True)
    for r in summary:
        if r['stability_count_min']==12:
            print(r['disease'],r['sign'],'any',r['matched_any_edges'],'old strict',r['old_strict_edges'],'corrected strict',r['corrected_strict_edges'],'corrected strict + backbone',r['strict_incident_edges'],flush=True)
    print('Status: ARCHIVED_TARGET_PMID_DIAGNOSTIC_COMPLETE_REVIEW_REQUIRED')
    print('Review:',out/'Step05E_review_bundle.zip')
    print('Keep LOCAL_ONLY locally; do not upload.')
def main():
    p=argparse.ArgumentParser()
    for s in ('step05d','step05a','step05b','step05c','step04f'):p.add_argument('--'+s,required=True)
    run(p.parse_args())
if __name__=='__main__':main()
