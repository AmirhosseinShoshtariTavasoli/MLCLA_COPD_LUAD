import csv,json,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step05E as E
D=E.D
A=E.A
HEADER=['miRTarBase ID','miRNA','Species (miRNA)','Target Gene','Target Gene (Entrez ID)','Species (Target Gene)','Experiments','Support Type','References (PMID)']
def cand(d,m,g,sign='negative',cut=16):
    return dict(disease=d,miRNA_id=m,gene_id=g,sign=sign,stability_count=cut,gene_in_positive_backbone=True)
class Test(unittest.TestCase):
    def test_exact_pmid_parsing(self):
        for raw,expected in [('12345678.0',{'12345678'}),('PMID: 12345;456.000',{'12345','456'}),('0;123.1;1e7;foo123;nan;1234567890',set()),('PMID:123|456,789',{'123','456','789'}),('',set())]:
            with self.subTest(raw=raw):
                ids,fmt=E.parse_pmids(raw);self.assertEqual(ids,expected);self.assertLessEqual(D.pmids(raw),ids)
    def test_replay_and_correct(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'source.csv'
            rows=[
                ['M1','hsa-miR-X','Homo sapiens','GENE','1','Homo sapiens','Luciferase reporter assay//Western blot','Functional MTI','12345678.0'],
                ['M2','hsa-miR-X','human','GENE','1','human','CLIP-seq','Functional MTI (Weak)','23456'],
                ['M3','hsa-miR-X','human','GENE2','2','human','Reporter assay','Functional MTI','34567'],
                ['M4','hsa-miR-X','human','GENE','1','mouse','Reporter assay','Functional MTI','45678'],
                ['M5','hsa-miR-X','human','GENE','1','human','Reporter assay','Functional MTI (Weak)','56789.0'],
                ['M6','hsa-miR-X','human','GENE','1','human','Reporter assay','Functional MTI','67890.1']]
            with p.open('w',newline='',encoding='utf-8') as f:w=csv.writer(f);w.writerow(HEADER);w.writerows(rows)
            candidates=[cand('COPD','MIMAT1','HGNC:1'),cand('LUAD','MI1','HGNC:1'),cand('COPD','MIMAT1','HGNC:2')]
            with patch.object(D,'mapper',return_value=(lambda n,e:'HGNC:'+e,lambda n:('MIMAT1','MI1'))):
                info,counts,support,experiments,prior,_=D.audit_source(p,{'filename':p.name,'bytes':str(p.stat().st_size)},candidates,Path(td),Path(td))
                expected={'source':info,'counts':dict(counts),'human_support_type_counts':dict(support),'human_top_experiment_counts':dict(experiments)}
                old,new,detail,formats=E.scan(p,Path(td),candidates,expected)
                self.assertEqual(old,prior)
                self.assertEqual(formats['human_human']['strict_newly_recovered'],1)
                self.assertEqual(formats['human_human']['corrected_strict'],2)
                old_rows=D.audit_rows(candidates,old,True);updated=D.audit_rows(candidates,new,True)
                self.assertEqual([r['archived_reporter_functional_support'] for r in old_rows],[False,False,True])
                self.assertEqual([r['archived_reporter_functional_support'] for r in updated],[True,True,True])
                reported=[{k:str(v) for k,v in r.items()} for r in D.audit_summary(old_rows,True)]
                self.assertEqual(E.verify_prior(old_rows,reported),8)
                cores={'COPD':{('positive',12):{'HGNC:1','HGNC:2'},('positive',16):{'HGNC:2'}},'LUAD':{('positive',12):{'HGNC:1'},('positive',16):{'HGNC:1'}}}
                stats,locus,active=E.summaries(updated,old_rows,cores,{('MIMAT1','MI1')})
                r=next(r for r in stats if r['stability_count_min']==16 and r['disease']=='COPD' and r['sign']=='negative')
                self.assertEqual((r['candidate_edges'],r['old_strict_edges'],r['corrected_strict_edges'],r['strict_incident_edges']),(2,1,2,1))
                self.assertEqual(next(r for r in locus if r['stability_count_min']==16 and r['tier']=='reporter_context_and_same_tier_backbone')['observed_pairs'],1)
                reported[0]['candidate_edges']='99'
                with self.assertRaisesRegex(ValueError,'not reproduced'):E.verify_prior(old_rows,reported)
                p.write_text('tampered')
                with self.assertRaisesRegex(ValueError,'changed'):E.scan(p,Path(td),candidates,expected)
    def test_exact_bundle_and_script_hash(self):
        r=D.ROOT/'Data'/'Step05D_local_review.zip'
        self.assertEqual(A.sha(r),E.PIN_D)
        self.assertEqual(A.sha(D.__file__),E.D_SCRIPT)
if __name__=='__main__':unittest.main(verbosity=2)
