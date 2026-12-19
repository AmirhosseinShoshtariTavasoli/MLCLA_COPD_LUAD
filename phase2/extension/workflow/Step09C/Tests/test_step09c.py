import sys, unittest, tempfile, zipfile, json
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step09C as S

class Tests(unittest.TestCase):
    def setUp(self):
        r=np.random.default_rng(42)
        self.x=r.integers(0,20,size=(10,31)).astype(float)
        self.y=r.normal(size=(10,31))
        self.ix=[np.arange(5),np.arange(5,10)]
    def test_pinned_zip(self):
        p=S.ROOT/'Data'/'Step09B_Fix1_review_bundle.zip'
        self.assertEqual(S.B.sha(p),S.PIN)
        with zipfile.ZipFile(p) as z:
            m=json.loads(z.read('output_sha256.json'))
            self.assertEqual(len(m),16)
            for k,v in m.items():self.assertEqual(S.B.digest(z.read(k)),v)
        self.assertEqual(S.B.sha(S.F.__file__),S.SCRIPT_PIN)
    def test_rank_mean(self):
        expected=[]
        for i in self.ix:
            c=spearmanr(self.x[i].T,axis=0).statistic
            expected.append(c[np.triu_indices(len(i),1)].mean())
        np.testing.assert_allclose(S.observed(self.x,self.ix),expected,atol=1e-14)
    def test_batch(self):
        inds=np.random.default_rng(9).integers(31,size=(5,31))
        exp=np.stack([S.observed(self.x[:,i],self.ix) for i in inds])
        np.testing.assert_allclose(S.batch_scores(self.x,inds,self.ix),exp,atol=1e-14)
    def test_paired(self):
        boo=S.boot_primary(self.x,self.x,self.ix,True,60,8)
        np.testing.assert_allclose(boo,0,atol=1e-14)
        a=S.boot_primary(self.x,self.y,self.ix,True,60,8)
        b=S.boot_primary(self.y,self.x,self.ix,True,60,8)
        np.testing.assert_allclose(a,-b,atol=1e-14)
    def test_reproducibility(self):
        np.testing.assert_array_equal(S.boot_primary(self.x,self.y,self.ix,False,60,12,batch=10),S.boot_primary(self.x,self.y,self.ix,False,60,12,batch=10))
        a=S.boot_primary(self.x,self.y[:,:25],self.ix,False,60,12)
        self.assertEqual(a.shape,(60,2))
    def test_constant(self):
        x=self.x.copy();x[0]=1
        self.assertTrue(np.isnan(S.observed(x,self.ix)[0]))
        self.assertTrue(np.isfinite(S.observed(x,self.ix)[1]))
        self.assertIsNone(S.inference(0.,np.full(100,np.nan))['p_centered'])
        self.assertIsNone(S.inference(0.,np.r_[np.zeros(98),np.nan,np.nan])['p_centered'])
        self.assertEqual(S.inference(0.,np.zeros(100))['p_centered'],1)
    def test_holm(self):
        np.testing.assert_allclose(S.holm([.05,.001,None,.02]),[.10,.004,1.,.06])
    def test_sensitivity(self):
        r=np.random.default_rng(2)
        c=np.column_stack([r.uniform(40,70,31),np.tile([0,1],16)[:31],np.tile([0,0,1,1],8)[:31]])
        raw,adj=S.sensitivity_scores(self.x,c,self.ix)
        np.testing.assert_allclose(raw,S.observed(self.x,self.ix),atol=1e-14)
        from scipy.stats import rankdata
        d=S.design(c); ranks=rankdata(self.x,axis=1)
        res=ranks-(d@np.linalg.lstsq(d,ranks.T,rcond=None)[0]).T
        expected=[np.corrcoef(res[i])[np.triu_indices(len(i),1)].mean() for i in self.ix]
        np.testing.assert_allclose(adj,expected,atol=1e-14)
        obs,boot=S.sensitivity(self.x,self.x,c,c,self.ix,30,9)
        self.assertTrue(np.allclose(obs,0))
        self.assertEqual(boot.shape,(30,2,2))
    def test_covariate_parser(self):
        self.assertEqual(S.covariates({'age':'55','sex':'2 Female','smoking':'ever smoker'}),[55.,0.,1.])
        self.assertTrue(np.isnan(S.covariates({'age':'unknown','sex':'unknown','smoking':''})).all())
        rs=[dict(age=str(45+i%12),sex=('Female','Male')[i%2],smoking=('never smoker','ever smoker')[(i//2)%2]) for i in range(32)]
        ii,cs,inf=S.sensitivity_gate([rs,rs])
        self.assertEqual(inf['status'],'ELIGIBLE')
        self.assertEqual(len(ii[0]),32)
        self.assertEqual(S.sensitivity_gate([rs,rs[:5]])[2]['status'],'COVARIATE_SUPPORT_GATE_NOT_MET')

if __name__=='__main__':unittest.main(verbosity=2)
