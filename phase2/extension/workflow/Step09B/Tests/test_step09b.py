import sys, unittest, tempfile, gzip, csv
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step09B as S

def meta(title,source,**kwargs):
    return {'sample_title':[title],'sample_source_name_ch1':[source],**{k:[v] for k,v in kwargs.items()}}
class Tests(unittest.TestCase):
    def test_strict_copd(self):
        r=S.label_sample('GSE47460','GSM1',meta('LT060406RL_COPD','Flash frozen whole lung',disease_state='Chronic Obstructive Lung Disease',smoker='2-Ever (>100)',age='76'))
        self.assertEqual((r['group'],r['code'],r['specimen']),('case','LT060406','LT060406RL'))
        self.assertEqual(r['key_basis'],'LTRC_tissue_label_candidate_not_verified_donor')
        ctl=S.label_sample('GSE47460','GSM2',meta('LT104535RL_CTRL','Flash frozen whole lung',disease_state='Control'))
        self.assertEqual(ctl['group'],'control')
        bad=S.label_sample('GSE47460','GSM3',meta('LT060406RL_COPD','Flash frozen whole lung',disease_state='Control'))
        self.assertEqual(bad['group'],'unresolved')
        repeated=S.label_sample('GSE47460','GSM4',meta('LT060406RU_COPD','Flash frozen whole lung',disease_state='Chronic Obstructive Lung Disease'))
        _,sel,_,amb,con=S.pairs_and_groups('GSE47460',[r,ctl,repeated])
        self.assertEqual((len(sel['case']),len(sel['control']),amb,con),(0,1,1,0))
    def test_pair_identity(self):
        r=S.label_sample('GSE10072','GSM1',meta('Lung Tumor_GT01100','Lung Tumor Tissue',gender='Male',age_at_diagnosis='65',cigarette_smoking_status='Current'))
        c=S.label_sample('GSE10072','GSM2',meta('Normal Lung_GT01100','Normal Lung Tissue',gender='Male',age_at_diagnosis='65',cigarette_smoking_status='Current'))
        _,sel,p,amb,con=S.pairs_and_groups('GSE10072',[r,c])
        self.assertEqual((len(p),len(sel['case']),amb,con),(1,1,0,0))
        c['sex']='Female'
        self.assertEqual(S.pairs_and_groups('GSE10072',[r,c])[-1],1)
        self.assertEqual(len(S.pairs_and_groups('GSE10072',[r,c])[2]),0)
    def test_coverage(self):
        genes=['a','b','c'];ids=['GSM1','GSM2','GSM3','GSM4'];x=np.array([[1,2,1,2],[1,1,1,2],[1,2,2,2]])
        selected={'case':[{'gsm':g} for g in ids[:2]],'control':[{'gsm':g} for g in ids[2:]]}
        gs,common=S.coverage(genes,x,ids,selected,{12:set(genes)})
        self.assertEqual(common,{'a'});self.assertEqual(gs['case'],{'a','c'})
        self.assertEqual(gs['control'],{'a','b'})
    def test_urls(self):
        self.assertTrue(S.matrix_url('GSE47460','GPL14550').endswith('/GSE47460-GPL14550_series_matrix.txt.gz'))
        self.assertTrue(S.matrix_url('GSE10072','GPL96').endswith('/GSE10072_series_matrix.txt.gz'))
    def test_gzip_schema(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'x.gz'
            with gzip.open(p,'wt',newline='') as f:
                w=csv.writer(f,delimiter='\t',lineterminator='\n')
                for r in [['!Series_geo_accession','GSE47460'],['!Sample_geo_accession','GSM1','GSM2'],['!Sample_platform_id','GPL14550','GPL14550'],['!Sample_organism_ch1','Homo sapiens','Homo sapiens'],['!series_matrix_table_begin'],['ID_REF','GSM1','GSM2']]:w.writerow(r)
                for i in range(10001):w.writerow([f'p{i}',i,i+1])
                w.writerow(['!series_matrix_table_end'])
            self.assertEqual(S.matrix_n(p),2)
            ids,meta,x,pc,qc=S.H.read_matrix(p,'GSE47460','GPL14550',2,{'p0':'HGNC:1','p1':'HGNC:1'})
            self.assertEqual(qc['features'],10001);self.assertEqual(pc['HGNC:1'],2)
            self.assertTrue(np.allclose(x['HGNC:1'],[.5,1.5]))
            with self.assertRaises(ValueError):S.H.read_matrix(p,'GSE47460','GPL6480',2,{'p0':'HGNC:1'})
    def test_report_pin(self):
        p=S.ROOT/'Data'/'Step09A_review_bundle.zip'
        self.assertEqual(S.B.sha(p),S.PIN09A)
        self.assertEqual(S.B.sha(S.ROOT/'Data'/'Step04C_review_bundle.zip'),S.PIN04C)
        self.assertEqual(S.B.sha(S.ROOT/'Data'/'Step07B_review_bundle.zip'),S.PIN07B)
if __name__=='__main__':unittest.main(verbosity=2)
