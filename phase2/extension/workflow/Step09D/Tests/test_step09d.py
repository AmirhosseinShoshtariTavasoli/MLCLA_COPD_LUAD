import sys,unittest,zipfile,json
from pathlib import Path
import numpy as np
from scipy.stats import rankdata,spearmanr
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step09D as D
class Tests(unittest.TestCase):
    def setUp(self):
        r=np.random.default_rng(42)
        self.x=r.integers(0,20,size=(16,31)).astype(float);self.y=r.normal(size=(16,31));self.ix=[np.arange(i*4,i*4+4) for i in range(4)]
    def test_pins(self):
        p=D.ROOT/'Data'/'Step09C_review_bundle.zip'
        self.assertEqual(D.B.sha(p),D.PIN)
        self.assertEqual(D.B.sha(D.C.__file__),D.SCRIPT_PIN)
        with zipfile.ZipFile(p) as z:
            m=json.loads(z.read('output_sha256.json'));self.assertEqual(len(m),8)
            for k,v in m.items():self.assertEqual(D.B.digest(z.read(k)),v)
    def test_contrib(self):
        a=rankdata(self.x,axis=1);r=spearmanr(self.x.T).statistic
        np.testing.assert_allclose(D.contrib(a),(r.sum(axis=1)-1)/15,atol=1e-14)
    def test_loo(self):
        r=rankdata(self.x,axis=1);s=rankdata(self.y,axis=1)
        v=D.contrib(r)-D.contrib(s)
        a=[D.contrib(np.delete(r,i,axis=0)).mean()-D.contrib(np.delete(s,i,axis=0)).mean() for i in range(len(r))]
        np.testing.assert_allclose(D.loo_genes(v),a,atol=1e-14)
    def test_constant(self):
        self.x[0]=1;self.assertIsNone(D.contrib(rankdata(self.x,axis=1)))
    def test_paired_deletion(self):
        rows=D.deletion_summary(self.x,self.x,self.ix,True)
        self.assertTrue(all(r['total_deleted_units']==31 and r['max_absolute_shift']==0 and r['all_deletions_same_sign'] for r in rows))
    def test_unpaired_deletion(self):
        z=D.deletion_summary(self.x,self.y[:,:25],self.ix,False)
        self.assertTrue(all(r['total_deleted_units']==56 and r['valid_deleted_units']==56 for r in z))
    def test_adjusted_decomp(self):
        r=np.random.default_rng(101);c=np.column_stack([r.uniform(40,70,31),np.tile([0,1],16)[:31],np.tile([0,0,1,1],8)[:31]])
        _,a=D.C.sensitivity_scores(self.x,c,self.ix)
        res=D.rank_resid(self.x,c)
        np.testing.assert_allclose([D.contrib(res[ix]).mean() for ix in self.ix],a,atol=1e-14)
    def test_gene_table(self):
        gg=['HGNC:'+str(i) for i in range(16)];mods={k:[gg[i] for i in ix] for k,ix in zip(D.C.CORE,self.ix)}
        bg={g:dict(approved_symbol='G'+str(i)) for i,g in enumerate(gg)}
        rows,s=D.gene_rows('synthetic','primary',rankdata(self.x,axis=1),rankdata(self.y,axis=1),mods,self.ix,bg,{},D.C.observed(self.x,self.ix)-D.C.observed(self.y,self.ix))
        self.assertEqual(len(rows),16);self.assertEqual(len(s),4)
        for v in s:
            close=sum(r['additive_contribution'] for r in rows if r['community']==v['community'])
            self.assertAlmostEqual(close,v['observed_delta'])
if __name__=='__main__':unittest.main(verbosity=2)
