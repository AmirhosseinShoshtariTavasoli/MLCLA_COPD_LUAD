import unittest,sys,tempfile,csv,json
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step05D as S
import MLCLA_P2_Step05C as C
import MLCLA_P2_Step05A as A
HEADER=['miRTarBase ID','miRNA','Species (miRNA)','Target Gene','Target Gene (Entrez Gene ID)','Species (Target Gene)','Experiments','Support Type','References (PMID)']
def candidate(disease,mid,g='HGNC:1',sign='negative'):
    return dict(disease=disease,miRNA_id=mid,gene_id=g,sign=sign,discovery_rho=-.7 if sign=='negative' else .7,stability_count=16,gene_in_positive_backbone=True,source_graph='fixture',source_index=0,parent_sha256='hash')
class Test(unittest.TestCase):
    def test_schema_and_evidence(self):
        self.assertEqual(len(S.schema(HEADER)),9);self.assertIsNone(S.schema(HEADER[:-1]))
        self.assertTrue(S.reporter_functional('Reporter assay//Western blot','Functional MTI',{'123'}))
        self.assertFalse(S.reporter_functional('CLIP-seq','Functional MTI',{'123'}))
        self.assertFalse(S.reporter_functional('Reporter assay','Functional MTI (Weak)',{'123'}))
        self.assertFalse(S.reporter_functional('Reporter assay','Functional MTI',set()))
        self.assertEqual(S.pmids('PMID: 123;456'),{'123','456'})
    def test_topology(self):
        rows=[dict(gene_a='HGNC:1',gene_b='HGNC:2'),dict(gene_a='HGNC:2',gene_b='HGNC:3'),dict(gene_a='HGNC:4',gene_b='HGNC:5')]
        r=S.topology(rows)
        self.assertEqual((r['nodes'],r['edges'],r['components'],r['largest_component_nodes']),(5,3,2,3))
        self.assertEqual(S.topology([])['nodes'],0)
    def test_archive_audit(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'miRTarBase_MTI.csv'
            rr=[['M1','hsa-miR-test','Homo sapiens','GENE','1','Homo sapiens','Reporter assay','Functional MTI','12345'],
                ['M1','hsa-miR-test','Homo sapiens','GENE','1','Homo sapiens','Reporter assay','Functional MTI','12345'],
                ['M2','hsa-miR-test','Homo sapiens','GENE','1','Mus musculus','Reporter assay','Functional MTI','54321'],
                ['M3','hsa-miR-test','human','GENE','1','human','CLIP-seq','Functional MTI (Weak)','77777']]
            with p.open('w',newline='',encoding='utf-8') as f:w=csv.writer(f);w.writerow(HEADER);w.writerows(rr)
            cs=[candidate('COPD','MIMAT1'),candidate('LUAD','MI1'),candidate('LUAD','MI2')]
            with patch.object(S,'mapper',return_value=(lambda sym,ent:'HGNC:1',lambda name:('MIMAT1','MI1'))):
                info,counts,s,e,m,d=S.audit_source(p,{'filename':p.name,'bytes':str(p.stat().st_size)},cs,Path(td),Path(td))
            self.assertEqual(info['status'],'ARCHIVED_SOURCE_AUDITED_RELEASE_UNVERIFIED')
            self.assertEqual(counts['human_human_rows'],3)
            self.assertEqual(len(d),4)
            rows=S.audit_rows(cs,m,True)
            self.assertEqual([r['archived_evidence_rows'] for r in rows],[2,2,0])
            self.assertEqual([r['archived_reporter_functional_PMIDs'] for r in rows],[1,1,0])
    def test_reconcile_backbone(self):
        fam=dict(gene_a=np.array(['HGNC:1','HGNC:1']),gene_b=np.array(['HGNC:2','HGNC:3']),sign=np.array([1,-1]),discovery_rho=np.array([.8,-.8]),stability_count=np.array([16,12]),source_graph=np.array(['pos','neg']),source_index=np.array([0,1]),parent_sha256=np.array(['h','h']))
        v=dict(measured=np.ones(2,bool),covered=np.ones(2,bool),rho=np.array([.8,-.8]),effect=np.ones(2,bool),pilot_p=np.array([.002,.002]),full=np.ones(2,bool),exceed=np.zeros(2,np.int32),p=np.full(2,1/(C.N_PERM+1)))
        res={'GSE32863':v};overall=C.combine(fam,res)
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'evidence.npz';np.savez(p,**fam,**overall,**{'GSE32863__'+k:x for k,x in v.items()})
            re,ov=S.reconcile_c(p,fam,['GSE32863'])
            review=[]
            for sign in ('positive','negative'):
                for cut in (12,16):
                    review.append(dict(disease='LUAD',sign=sign,scope='joint_required_cohorts',stability_subset='discovery_stable_60' if cut==12 else 'nested_stable_80',BY_supported=0 if sign=='negative' and cut==16 else 1))
            rows,metrics,nodes=S.backbone('LUAD',fam,re,ov,review)
            self.assertEqual(len(rows),2);self.assertEqual(nodes['positive',12],{'HGNC:1','HGNC:2'})
            self.assertEqual(nodes['negative',16],set())
            np.savez(p,**fam,**{**overall,'q_by':np.ones(2)},**{'GSE32863__'+k:x for k,x in v.items()})
            with self.assertRaises(ValueError):S.reconcile_c(p,fam,['GSE32863'])
    def test_mapper(self):
        genes={'HGNC:1':{'locus_group':'protein-coding gene'}}
        gi={'entrez':{'123':{'HGNC:1'}},'symbol':{'GENE':{'HGNC:1'},'OTHER':{'HGNC:2'}},'alias':{'OLD':{'HGNC:1'}},'previous':{}}
        v21={'mature':{'MIMAT1':{'hsa-miR-old'},'MIMAT2':{'hsa-miR-dup'}},'parents':{'MIMAT1':{'MI1'},'MIMAT2':{'MI2'}},'unresolved_parent_accessions':set()}
        v22={'mature':{'MIMAT1':{'hsa-miR-new'},'MIMAT2':{'hsa-miR-dup'},'MIMAT3':{'hsa-miR-dup'}},'parents':{'MIMAT1':{'MI1'},'MIMAT2':{'MI3'}},'unresolved_parent_accessions':set()}
        with patch.object(S.E,'parse_hgnc',return_value=(genes,gi)),patch.object(S.E,'parse_gff',side_effect=[v21,v22]):
            gene,mir=S.mapper(Path('.'))
        self.assertEqual(gene('GENE','123'),'HGNC:1');self.assertEqual(gene('OLD','123.0'),'HGNC:1');self.assertIsNone(gene('OTHER','123'))
        self.assertEqual(mir('hsa-miR-old'),('MIMAT1','MI1'));self.assertEqual(mir('hsa-miR-dup'),(None,None))
        self.assertEqual(mir('MIMAT2'),('MIMAT2',None))
    def test_recover_step04a_from_step04e_provenance(self):
        # Regression: Step04F wrote the last overlap dataset label, LUAD_mRNA,
        # into step04a_run. The historical Step04E provenance is valid.
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);a=root/'Step04A';e=root/'Step04E';f=root/'Step04F_LOCAL';refs=root/'refs';phase1=root/'phase1'
            for d in (a,e/'LOCAL_ONLY',f,refs,phase1):d.mkdir(parents=True)
            A.jwrite(f/'source_provenance.json',{'step04e_run':str(e),'step04a_run':'LUAD_mRNA'})
            ep=e/'LOCAL_ONLY'/'source_provenance.json'
            A.jwrite(ep,{'step04a':str(a),'reference_dir':str(refs)})
            A.jwrite(ep.parent/'local_artifact_sha256.json',{'source_provenance.json':A.sha(ep)})
            manifest=[]
            for name in ('hgnc_complete_set.txt','miRBase_v21_hsa.gff3','miRBase_v22_hsa.gff3'):
                p=refs/name;p.write_text(name);manifest.append({'filename':name,'sha256':A.sha(p)})
            target=phase1/'miRTarBase_MTI.csv';target.write_text('fixture')
            rel='miRTarBase_MTI.csv';cid='C'+A.digest((rel+'/').encode())[:16]
            pathrows=[dict(candidate_id=cid,relative_path=rel,zip_member='')]
            pathrows.extend(dict(candidate_id='fixture'+str(i),relative_path='unused',zip_member='') for i in range(8908))
            A.csvout(a/'LOCAL_ONLY_candidate_paths.csv',pathrows)
            A.jwrite(a/'LOCAL_ONLY_source_root.json',{'phase1_root':str(phase1)})
            cat=a/'catalog.csv';A.csvout(cat,[dict(candidate_id=cid,filename=rel,storage='file',bytes=target.stat().st_size)])
            def review(run,stem,pin):
                if stem=='Step04E':
                    self.assertEqual((run,pin),(e.resolve(),S.PIN_04E));return {'reference_manifest.json':json.dumps(manifest).encode()}
                self.assertEqual((run,stem,pin),(a.resolve(),'Step04A',S.PIN_04A));return {'candidates.csv':cat.read_bytes()}
            with patch.object(S,'verified_zip',side_effect=review),patch.object(S,'TARGET_ID',cid):
                refdir,path,record,rr=S.refs_and_source(f)
                self.assertEqual((refdir,path),(refs.resolve(),target.resolve()))
                self.assertEqual(rr,manifest);self.assertEqual(record['candidate_id'],cid)
                A.jwrite(ep,{'step04a':str(root/'wrong'),'reference_dir':str(refs)})
                with self.assertRaisesRegex(ValueError,'source provenance digest mismatch'):
                    S.refs_and_source(f)
    def test_packed_run_fixture(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);prior=root/'prior';prior.mkdir()
            A.csvout(prior/'expression_eligible_mature_precursor_links.csv',[dict(copd_mature_accession='MIMAT1',luad_precursor_accession='MI1',correspondence='stable_unique_parent_locus_not_expression_identity')])
            genes=np.array(['HGNC:1','HGNC:2']);fams={}
            all_review=[]
            for d in ('COPD','LUAD'):
                for sign in ('positive','negative'):
                    for subset in ('discovery_stable_60','nested_stable_80'):
                        all_review.append(dict(disease=d,sign=sign,scope='joint_required_cohorts',stability_subset=subset,BY_supported=int(sign=='positive'),evidence_file=d+'.npz'))
                fams[d]=dict(gene_a=genes[:1],gene_b=genes[1:],sign=np.array([1]),discovery_rho=np.array([.8]),stability_count=np.array([16]),source_graph=np.array([d+'_mRNA_positive']),source_index=np.array([0]),parent_sha256=np.array(['h']))
            v=dict(rho=np.array([.8]));overall=dict(by_hit=np.array([True]),joint_p=np.array([.001]),q_by=np.array([.002]))
            args=SimpleNamespace(step05a=str(prior),step05b=str(prior),step05c=str(prior),step04f=str(prior))
            with patch.object(S,'ROOT',root),patch.object(S.B,'verify_a',return_value=(prior,{},1)),patch.object(C,'verify_b',return_value=(prior,{},1)),patch.object(S,'verify_c',return_value=(prior,all_review,1)),patch.object(A,'verify_review',return_value=(prior,dict(COPD_mRNA={},COPD_miRNA={},LUAD_mRNA={},LUAD_miRNA={}),None,{'expression_eligible_links':1},1)),patch.object(A,'load_scope',return_value=(genes,None,None)),patch.object(C,'assemble_family',side_effect=lambda d,*x:fams[d]),patch.object(S,'reconcile_c',return_value=({'ext':v},overall)),patch.object(S,'crossmodal',side_effect=lambda d,*x:[candidate(d,'MIMAT1' if d=='COPD' else 'MI1')]),patch.object(S,'refs_and_source',return_value=(root,root/'missing.csv',{'filename':'missing.csv','bytes':'1'},[])):
                S.run(args)
            out=next((root/'Results'/'Step05D').iterdir())
            self.assertTrue((out/'Step05D_review_bundle.zip').is_file())
            self.assertEqual(A.jread(out/'backbone_correspondence.json'),{'12':2,'16':2})
            self.assertEqual(len(A.read_csv(out/'crossmodal_locus_coverage.csv')),6)
if __name__=='__main__':unittest.main(verbosity=2)
