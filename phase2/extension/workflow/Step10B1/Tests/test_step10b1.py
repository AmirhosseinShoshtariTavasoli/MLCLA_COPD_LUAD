import sys,tempfile,unittest,zipfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step10B1 as s

class Test(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.p=Path(self.temp.name)
        self.genes=['HGNC:1','HGNC:2','HGNC:3']
    def tearDown(self): self.temp.cleanup()
    def fixture(self,**change):
        d=dict(ids=np.array(self.genes),expression=np.array([[3,2,1,0],[1,1,4,0],[0,2,1,9]],float),
               groups=np.array(['case','case','case','control']),primary_samples=np.array([True,True,True,False]),
               primary_eligible=np.array([True,True,True]))
        d.update(change);path=self.p/'x.npz';np.savez(path,**d);return path
    def test_pins(self):
        for k in s.PINS: self.assertEqual(len(s.verify_review(k)),s.COUNTS[k])
    def test_discovery_only_rank(self):
        a=s.select_matrix(self.fixture(),self.genes,'case',3)
        np.testing.assert_array_equal(a,[[3,1.5,1],[2,1.5,3],[1,3,2]])
    def test_wrong_mask(self):
        with self.assertRaises(ValueError):s.select_matrix(self.fixture(primary_samples=np.array([True,True,False,True])),self.genes,'case',3)
    def test_missing_gene(self):
        with self.assertRaises(ValueError):s.select_matrix(self.fixture(),self.genes+['HGNC:4'],'case',3)
    def test_ineligible(self):
        with self.assertRaises(ValueError):s.select_matrix(self.fixture(primary_eligible=np.array([True,False,True])),self.genes,'case',3)
    def test_constant_gene(self):
        with self.assertRaises(ValueError):s.select_matrix(self.fixture(expression=np.ones((3,4))),self.genes,'case',3)
    def test_membership_order(self):
        f=self.p/'m.csv';f.write_text('gene,module\nHGNC:2,1\nHGNC:1,0\nHGNC:3,2\n')
        with self.assertRaises(ValueError):s.read_membership(f,self.genes)
    def test_membership_invalid_and_complete(self):
        f=self.p/'m.csv';f.write_text('gene,module\nHGNC:1,0\nHGNC:2,2\nHGNC:3,2\n')
        self.assertEqual(s.read_membership(f,self.genes),dict(zip(self.genes,[0,2,2])))
        f.write_text('gene,module\nHGNC:1,-1\nHGNC:2,2\nHGNC:3,2\n')
        with self.assertRaises(ValueError):s.read_membership(f,self.genes)
    def test_overlap(self):
        size,pair,best=s.summarize(dict(zip(self.genes,[0,1,1])),{12:set(self.genes[:2])},12)
        self.assertEqual(best[0]['jaccard'],1/3);self.assertEqual(best[0]['grey'],1);self.assertEqual(best[0]['overlap'],1)
        self.assertEqual(len(pair),1)
    def test_all_grey(self):
        _,pairs,best=s.summarize(dict(zip(self.genes,[0,0,0])),{12:set(self.genes[:2])},12)
        self.assertFalse(pairs);self.assertEqual(best[0]['best_module'],'');self.assertEqual(best[0]['jaccard'],0)
    def test_tie_break(self):
        _,_,best=s.summarize(dict(zip(self.genes,[4,2,0])),{12:set(self.genes[:2])},12)
        self.assertEqual(best[0]['best_module'],2)
    def test_public_allowlist(self):
        (self.p/'one.csv').write_text('aggregate\n1\n')
        local=self.p/'LOCAL_ONLY';local.mkdir();(local/'private.tsv').write_text('PRIVATE')
        s.public_bundle(self.p,['one.csv'])
        with zipfile.ZipFile(self.p/'Step10B1_review_bundle.zip') as z:
            self.assertEqual(set(z.namelist()),{'one.csv','output_sha256.json'})
            self.assertNotIn(b'PRIVATE',b''.join(z.read(n) for n in z.namelist()))
        with self.assertRaises(ValueError):s.public_bundle(self.p,['LOCAL_ONLY/private.tsv'])
if __name__=='__main__':unittest.main(verbosity=2)
