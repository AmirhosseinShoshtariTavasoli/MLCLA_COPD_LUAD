import sys, tempfile, unittest, json, zipfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step05B as B
import MLCLA_P2_Step05A as A
from types import SimpleNamespace
class Tests(unittest.TestCase):
    def setUp(self):
        rng=np.random.default_rng(413)
        self.g=rng.normal(size=(12,17));self.m=rng.normal(size=(5,17))
        self.g[1]=self.g[0];self.m[0]=-self.g[0]
        self.gr=A.unit_ranks(self.g);self.mr=A.unit_ranks(self.m)
        self.base=B.reselect(self.gr,self.mr,4)
    def test_constant(self):
        ranks,n=B.safe_ranks(np.vstack([np.ones(17),self.g]))
        self.assertEqual(n,1);self.assertTrue(np.all(ranks[0]==0))
        c=B.reselect(ranks,self.mr,4)
        for k,r in c.items():
            if k.startswith('mRNA'):self.assertTrue(np.all(r['src_idx']!=0))
            self.assertTrue(np.all(r['dst_idx']!=0))
    def test_identity_reselection(self):
        for k,c in self.base.items():
            for r in B.RULE_ORDER:
                self.assertTrue(np.array_equal(c[r],B.compare(c,c,len(self.g),r)))
    def test_null_replays_and_changes(self):
        x=B.reselect_null(self.gr,self.mr,B.rng_for('COPD','null',0),4)
        y=B.reselect_null(self.gr,self.mr,B.rng_for('COPD','null',0),5)
        for k in x:
            for field in x[k]:
                self.assertTrue(np.array_equal(x[k][field],y[k][field]))
        self.assertNotEqual(B.stats(x['mRNA_positive'],'primary',True)['weight_sum'],B.stats(self.base['mRNA_positive'],'primary',True)['weight_sum'])
    def test_checkpoint_roundtrip(self):
        rows,masks=B.make_draw('COPD','subsample',0,self.g,self.m,self.gr,self.mr,self.base,4)
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'draw.npz';ident=dict(disease='COPD',mode='subsample',draw=0,config_sha256='test')
            B.checkpoint(p,ident,rows,masks);rows2,unpacked=B.read_checkpoint(p,ident,self.base)
            self.assertEqual(rows,rows2)
            for k,v in masks.items():
                suffix=k.split('__')[0]
                self.assertTrue(np.array_equal(np.unpackbits(v,count=len(self.base[suffix]['rho'])),unpacked[k]))
            with self.assertRaises(ValueError):B.read_checkpoint(p,{**ident,'draw':1},self.base)
    def test_full_fixture(self):
        data={};rng=np.random.default_rng(62)
        for dis,n in [('COPD',17),('LUAD',21)]:
            samples=np.array(['s'+str(i) for i in range(n)])
            gx=rng.normal(size=(12,n));mx=rng.normal(size=(5,n))
            mx[0]=-gx[0];gx[1]=gx[0]
            data[dis+'_mRNA']=(np.array(['HGNC:'+str(i+1) for i in range(12)]),gx,samples)
            data[dis+'_miRNA']=(np.array([('MIMAT' if dis=='COPD' else 'MI')+str(i+1) for i in range(5)]),mx,samples)
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);prior=root/'prior';prior.mkdir()
            rows=A.construct(data,prior,block=4,verbose=False)
            reports={}
            for r in rows:reports.setdefault(r['graph'],{})[r['rule']]=r
            args=SimpleNamespace(step05a=str(prior),step04f=str(root/'expression'),block=4,resume=None)
            with patch.object(B,'ROOT',root),patch.object(B,'N_SUB',3),patch.object(B,'N_NULL',2),patch.object(B,'N_EQUAL',1),patch.object(B,'verify_a',return_value=(prior,reports,8)),patch.object(A,'verify_review',return_value=(root,dict.fromkeys(data,{}),None,None,7)),patch.object(A,'load_scope',side_effect=lambda loc,s,r:data[s]):
                B.run(args)
            out=next((root/'Results'/'Step05B').iterdir())
            self.assertEqual(len(A.read_csv(out/'stability_null_summary.csv')),24)
            self.assertEqual(len(A.read_csv(out/'draw_summary.csv')),11*12)
            self.assertEqual(len(list((out/'LOCAL_ONLY'/'draws').glob('*.npz'))),11)
            with zipfile.ZipFile(out/'Step05B_review_bundle.zip') as z:
                self.assertIsNone(z.testzip())
                for name,h in json.loads(z.read('output_sha256.json')).items():self.assertEqual(A.digest(z.read(name)),h)
            for p in (out/'LOCAL_ONLY').glob('*_stability.npz'):
                with np.load(p,allow_pickle=False) as z:
                    for rule in B.RULE_ORDER:self.assertTrue(np.all(z['count_'+rule]<=3))
if __name__=='__main__':unittest.main(verbosity=2)
