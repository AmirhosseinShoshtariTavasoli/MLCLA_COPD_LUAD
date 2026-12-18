"""Synthetic and reviewed archive checks; never opens held-out expression."""
import sys, unittest, zipfile, json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step07C as C
import numpy as np
from scipy.stats import spearmanr
class Tests(unittest.TestCase):
    def test_hashes(self):
        for name,pin in [('Step07A',C.H.PIN),('Step07B',C.PIN_B)]:
            p=C.ROOT/'Data'/(name+'_review_bundle.zip')
            self.assertEqual(C.B.sha(p),pin)
            with zipfile.ZipFile(p) as z:
                for n,h in json.loads(z.read('output_sha256.json')).items():self.assertEqual(C.B.digest(z.read(n)),h)
        self.assertEqual(C.B.sha(C.H.__file__),C.PIN_B_SCRIPT)
    def test_score_ties(self):
        x=np.array([[1,2,2,4,5],[2,4,4,8,9],[5,4,3,2,1],[3,4,1,7,0]])
        r=C.normalize_ranks(x)
        mat=spearmanr(x,axis=1).statistic
        self.assertAlmostEqual(C.score(r,np.arange(4)),mat[np.triu_indices(4,1)].mean(),places=12)
        with self.assertRaises(ValueError):C.normalize_ranks(np.ones((2,6)))
    def test_null_strata_determinism(self):
        x=np.random.default_rng(42).normal(size=(8,20))
        r=C.normalize_ranks(x)
        genes=list('abcdefgh');strata={g:'x' if i<4 else 'y' for i,g in enumerate(genes)}
        core={'a','b','f'}
        m,s,o,t=C.validate_core(r,genes,strata,core,19,100)
        m2,s2,o2,t2=C.validate_core(r,genes,strata,core,19,100)
        self.assertEqual(m,m2);self.assertEqual(t,t2)
        np.testing.assert_array_equal(s,s2);np.testing.assert_array_equal(o,o2)
        self.assertEqual([x['required'] for x in t],[2,1])
        self.assertAlmostEqual(m['expected_core_overlap'],1.25)
        self.assertAlmostEqual(m['empirical_p'],(1+sum(s>=m['observed']-C.TOL))/101)
        self.assertEqual(m['movable_slots'],3)
        f=C.validate_core(r,genes,strata,set(genes),19,20)[0]
        self.assertEqual(f['fixed_slots'],8);self.assertEqual(f['effective_p'],1.)
    def test_negative_direction(self):
        x=np.array([[1,2,3,4],[4,3,2,1],[1,1,2,2],[3,4,1,2]])
        r=C.normalize_ranks(x);g=list('abcd')
        m=C.validate_core(r,g,{i:'same' for i in g},{'a','b'},271,99)[0]
        self.assertLess(m['observed'],0)
        self.assertEqual(m['effective_p'],1.)
    def test_holm(self):
        self.assertEqual(C.holm({12:.01,28:.03,34:.04,64:1}),{12:.04,28:.09,34:.09,64:1.})
    def fixture(self,acc):
        rows=[];samples=[];n,ncase,_=C.EXPECTED[acc]
        for i in range(n):
            gsm=f'GSM{i+1}';samples.append(gsm)
            fields={'!Sample_geo_accession':gsm,'!Sample_platform_id':C.H.COHORTS[acc]['platform'],'!Sample_organism_ch1':'Homo sapiens'}
            if acc=='GSE103174':
                group='CS' if i<23 else 'FS' if i<37 else 'NS' if i<47 else 'S'
                fields.update({'!Sample_title':f'REPOC-{i+1}','!Sample_source_name_ch1':'fresh lung tissue','copd':'yes' if i<ncase else 'no','group':group})
            else:
                fields['!Sample_title']='KH%03d'%(i+1)
                if i<ncase:
                    st='IA' if i<114 else 'IB' if i<168 else 'II'
                    fields.update({'!Sample_source_name_ch1':'frozen tissue of primary lung tumors','tissue':'primary lung tumor','pathological stage':st,'pstage iorii':'II' if st=='II' else 'I'})
                else:fields.update({'!Sample_source_name_ch1':'Frozen normal lung tissue','tissue':'normal lung'})
            rows.extend({'gsm':gsm,'metadata_field':k,'value':v} for k,v in fields.items())
        return samples,rows
    def test_groups(self):
        for acc in C.COHORTS:
            s,m=self.fixture(acc);mask,rows,gr,st=C.select_disease(acc,s,m)
            self.assertEqual(int(mask.sum()),C.EXPECTED[acc][1])
            title=[r for r in m if r['metadata_field']=='!Sample_title']
            title[1]['value']=title[0]['value']
            with self.assertRaises(ValueError):C.select_disease(acc,s,m)
if __name__=='__main__':unittest.main(verbosity=2)
