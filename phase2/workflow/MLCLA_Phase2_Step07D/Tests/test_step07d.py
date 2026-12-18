"""Synthetic and pinned archive validation, no local patient expression."""
import sys, unittest, tempfile, shutil, zipfile, json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step07D as D
import numpy as np
from scipy.stats import rankdata

class Tests(unittest.TestCase):
    def metadata(self,acc,age=True):
        n=37 if acc=='GSE103174' else 226
        ids=[f'GSM{i+1}' for i in range(n)]
        rows=[]
        for i,g in enumerate(ids):
            if acc=='GSE103174':f={'Sex':'female' if i%2 else 'male','smoking':'yes' if i%3 else 'no'}
            else:f={'gender':'female' if i%2 else 'male','smoking status':'Ever-smoker' if i%3 else 'Never-smoker','pathological stage':['IA','IB','II'][i%3]}
            if age:f['age']=str(45+i%31)
            rows.extend(dict(gsm=g,metadata_field=k,value=v) for k,v in f.items())
        return ids,rows
    def test_hashes(self):
        for name,pin in [('Step07A',D.H.PIN),('Step07B',D.C.PIN_B),('Step07C',D.PIN_C)]:
            p=D.ROOT/'Data'/(name+'_review_bundle.zip')
            self.assertEqual(D.B.sha(p),pin)
            with zipfile.ZipFile(p) as z:
                self.assertEqual(z.testzip(),None)
                for n,h in json.loads(z.read('output_sha256.json')).items():self.assertEqual(D.B.digest(z.read(n)),h)
        self.assertEqual(D.B.sha(D.C.__file__),D.PIN_C_SCRIPT)
    def test_adjusted_projection(self):
        ids,rows=self.metadata('GSE103174')
        U,d=D.design_matrix('GSE103174',ids,rows)
        self.assertEqual(d['design_rank'],4)
        self.assertEqual(d['age_status'],'included_age')
        x=np.random.default_rng(42).normal(size=(6,len(ids)))
        x[0]=[int(i%2==0) for i in range(len(ids))]
        rr,keep=D.residual_ranks(x,U)
        self.assertFalse(keep[0])
        self.assertTrue(np.all(keep[1:]))
        self.assertLess(float(np.max(np.abs(rr@U))),1e-10)
        np.testing.assert_allclose(np.linalg.norm(rr,axis=1),1.,atol=1e-12)
        z=rankdata(x[1:],axis=1)
        manual=np.corrcoef(z-(z@U)@U.T)
        np.testing.assert_allclose(rr@rr.T,manual,atol=1e-12)
    def test_age_missing_and_invalid(self):
        ids,rows=self.metadata('GSE103174',False)
        U,d=D.design_matrix('GSE103174',ids,rows)
        self.assertEqual(d['age_status'],'no_supported_age_field')
        rows.append(dict(gsm=ids[0],metadata_field='age',value='unknown'))
        U,d=D.design_matrix('GSE103174',ids,rows)
        self.assertEqual(d['age_status'],'not_included_incomplete_invalid_or_constant')
    def test_luad_stage_and_collinearity(self):
        ids,rows=self.metadata('GSE31210')
        U,d=D.design_matrix('GSE31210',ids,rows)
        self.assertTrue(any(x.startswith('pathological stage=') for x in d['design_columns']))
        self.assertLess(d['design_rank'],len(d['design_columns'])) # deliberately aliased smoking/stage
        np.testing.assert_allclose(U.T@U,np.eye(U.shape[1]),atol=1e-12)
        rows=[r for r in rows if not(r['gsm']==ids[0] and r['metadata_field']=='gender')]
        with self.assertRaises(ValueError):D.design_matrix('GSE31210',ids,rows)
    def test_downsample(self):
        x=np.array([[1,1,2,3],[2,2,4,0],[4,2,1,5]])
        d=D.downsample_scores(x,[np.array([0,1]),np.array([1,2,3])])
        self.assertIsNone(d[0])
        self.assertAlmostEqual(d[1],D.C.score(D.C.normalize_ranks(x[:,1:]),np.arange(3)))
    def test_separate_joints(self):
        r=[dict(cohort=a,community=k,effective_p=p if a==D.C.COHORTS[0] else .001) for a in D.C.COHORTS for k,p in zip(D.C.MODULES,[.0001,.02,.1,1.])]
        j=D.joint_table(r,'adjusted_disease')
        self.assertAlmostEqual(j[0]['holm_p'],.004)
        self.assertFalse(j[1]['passes'])
    def test_null_small(self):
        x=np.random.default_rng(0).normal(size=(6,30))
        genes=list('abcdef');st={g:'one' for g in genes}
        U=np.ones((30,1))/np.sqrt(30);r,keep=D.residual_ranks(x,U)
        met,ns,ol,st=D.C.validate_core(r,genes,st,{'a','c','e'},20261318,draws=99)
        self.assertEqual(len(ns),99);self.assertEqual(met['draws'],99)
        self.assertAlmostEqual(met['empirical_p'],(1+sum(ns>=met['observed']-D.TOL))/100)
if __name__=='__main__':unittest.main(verbosity=2)
