import sys,unittest,csv,tempfile,gzip,zipfile,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step09B_Fix1 as S
import MLCLA_P2_Step09B as OLD

def md(title,source,**kwargs):
    return {'sample_title':[title],'sample_source_name_ch1':[source],**{k:[v] for k,v in kwargs.items()}}

class TestFix(unittest.TestCase):
    def make_soft(self,p,platform,definitions,headers,rows):
        with p.open('w',encoding='utf-8',newline='') as f:
            f.write('^PLATFORM = '+platform+'\n')
            for k,v in definitions.items():f.write('#'+k+' = '+v+'\n')
            f.write('!platform_table_begin\n')
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(headers)
            w.writerows(rows);f.write('!platform_table_end\n')
    def test_gene_column(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'p.soft';rows=[['p'+str(i),str(i+1),'GENE'+str(i)] for i in range(10001)]
            self.make_soft(p,'GPL14550',{'GENE':'Entrez Gene ID','GENE_SYMBOL':'Gene Symbol'},['ID','GENE','GENE_SYMBOL'],rows)
            probes,desc=S.patched_read_platform(p,'GPL14550',True)
            self.assertEqual(probes['p0'],({'1'},{'GENE0'}))
            self.assertEqual(desc['entrez_header'],'GENE')
            self.make_soft(p,'GPL14550',{'GENE':'unrelated gene number'},['ID','GENE','GENE_SYMBOL'],rows)
            with self.assertRaises(ValueError):S.patched_read_platform(p,'GPL14550',True)
    def test_assignment(self):
        self.assertEqual(S.assignment_ids('NM_1 // ABC // name // 1q // 123 /// NM_2 // ABC // name // 1q // 123'),({'123'},{'ABC'}))
        self.assertEqual(S.assignment_ids('NM_1 // ABC // name // 1q // 123 /// NM_2 // DEF // name // 2q // 456'),({'123','456'},{'ABC','DEF'}))
        self.assertEqual(S.assignment_ids('NM_1 // ABC // name // 1q // ---'),(set(),set()))
        self.assertEqual(S.assignment_ids('a // b // c // 123'),(set(),set()))
    def test_multipart_source(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'p.soft'
            rows=[[str(i+1),'NM_1 // ABC // name // 1q // 123'] for i in range(10001)]
            self.make_soft(p,'GPL6244',{'gene_assignment':'Gene information for each assigned mRNA for mRNAs that corresponds to known genes (multipart).'},['ID','gene_assignment'],rows)
            probes,desc=S.patched_read_platform(p,'GPL6244',True)
            self.assertEqual(probes['1'],({'123'},{'ABC'}))
            self.assertEqual(desc['entrez_header'],'gene_assignment: field 5 (Entrez)')
    def test_luad_labels_and_pair(self):
        a=S.label_sample('GSE10072','GSM1',md('Lung Tumor_GT00006','Adenocarcinoma of the Lung',gender='Male',age_at_diagnosis='69',cigarette_smoking_status='Never Smoked'))
        b=S.label_sample('GSE10072','GSM2',md('Normal Lung_GT00006','Normal Lung Tissue',gender='Male',age_at_diagnosis='69',cigarette_smoking_status='Never Smoked'))
        self.assertEqual((a['group'],b['group']),('case','control'))
        self.assertEqual(len(S.pairs_and_groups('GSE10072',[a,b])[2]),1)
        self.assertEqual(S.label_sample('GSE10072','GSM3',md('Lung Tumor_GT00006','Normal Lung Tissue'))['group'],'unresolved')
    def test_new_candidate(self):
        a=S.label_sample('GSE43458','GSM1',md('Lung adenocarcinoma tissue from never-smoker_3','Never-smoker lung adenocarcinoma patient',tissue='Lung tumor',histology='Lung adenocarcinoma',smoking_status='Never-smoker'))
        b=S.label_sample('GSE43458','GSM2',md('Normal lung tissue_3','Never-smoker lung adenocarcinoma patient',tissue='Normal lung tissue',histology='Normal lung tissue',smoking_status='Never-smoker'))
        c=S.label_sample('GSE43458','GSM3',md('Lung adenocarcinoma tissue from smoker_41','Smoker lung adenocarcinoma patient',tissue='Lung tumor',histology='Lung adenocarcinoma',smoking_status='Smoker'))
        self.assertEqual((a['group'],b['group'],c['group']),('case','control','other'))
        _,sel,p,amb,con=S.pairs_and_groups('GSE43458',[a,b,c]);self.assertEqual((len(p),len(sel['case']),len(sel['control'])),(1,1,1))
        b['smoking']='Smoker';self.assertEqual(len(S.pairs_and_groups('GSE43458',[a,b,c])[2]),0)
    def test_previous_copd_unchanged(self):
        d=md('LT060406RL_COPD','Flash frozen whole lung',disease_state='Chronic Obstructive Lung Disease',smoker='2-Ever (>100)')
        self.assertEqual(S.label_sample('GSE47460','GSM1',d),OLD.label_sample('GSE47460','GSM1',d))
    def test_case_missing_or_unrecognized_is_not_selected(self):
        d=md('Normal lung tissue_3','Never-smoker lung adenocarcinoma patient',tissue='Normal lung tissue',histology='Normal lung tissue')
        self.assertEqual(S.label_sample('GSE43458','GSM1',d)['group'],'unresolved')
    def test_pins(self):
        self.assertEqual(S.B.sha(S.ROOT/'Data'/'Step09B_review_bundle.zip'),S.PIN09B)
        self.assertEqual(S.B.sha(S.ROOT/'Scripts'/'MLCLA_P2_Step09B.py'),S.PIN09B_SCRIPT)
        self.assertEqual(S.MIN_N,25);self.assertEqual(S.MIN_COVER,.8)
        with zipfile.ZipFile(S.ROOT/'Data'/'Step09B_review_bundle.zip') as z:
            m=json.loads(z.read('output_sha256.json'))
            self.assertEqual(len(m),14)
            self.assertTrue(all(S.B.digest(z.read(n))==h for n,h in m.items()))
if __name__=='__main__':unittest.main(verbosity=2)
