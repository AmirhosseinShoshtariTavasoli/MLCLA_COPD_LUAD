import sys, tempfile, unittest
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step05A as s

class TestCandidate(unittest.TestCase):
    def setUp(self):
        self.x=np.array([[1,2,2,4,5,6],[1,2,2,4,5,6],[6,5,4,2,2,1],[1,3,2,4,6,5],[2,4,1,6,3,5],[6,4,5,2,1,3]],float)
    def reference(self,a,b,k,thr,symmetric,sign):
        result={}
        for i in range(len(a)):
            values=[]
            for j in range(len(b)):
                if symmetric and i==j:continue
                v=round(float(spearmanr(a[i],b[j]).statistic),12)*(1 if sign=='positive' else -1)
                if v>=thr:values.append((j,v))
            for rank,(j,v) in enumerate(sorted(values,key=lambda x:(-x[1],x[0]))[:k],1):
                result[i,j]=(rank,v)
        return result
    def asdict(self,z):return {(int(i),int(j)):(int(r),float(v)) for i,j,r,v in zip(*z)}
    def test_symmetric_ranking(self):
        z=s.unit_ranks(self.x)
        for block in (1,2,7):
            got=s.block_tops(z,z,2,.3,True,block)
            for sign in got:
                self.assertEqual(self.asdict(got[sign]),self.reference(self.x,self.x,2,.3,True,sign))
                self.assertTrue(all(i!=j for i,j in zip(*got[sign][:2])))
    def test_crossmodal_and_mutual(self):
        a,b=self.x[:3],self.x[1:]
        az,bz=s.unit_ranks(a),s.unit_ranks(b)
        rules={'lenient':(.3,4,2),'primary':(.4,2,1),'strict':(.5,1,1)}
        forward=s.block_tops(az,bz,4,.3,False,2)
        backward=s.block_tops(bz,az,2,.3,False,3)
        for sign in forward:
            f=self.reference(a,b,4,.3,False,sign);rev=self.reference(b,a,2,.3,False,sign)
            self.assertEqual(self.asdict(forward[sign]),f)
            self.assertEqual(self.asdict(backward[sign]),rev)
            out=s.mutual(forward[sign],backward[sign],len(b),sign,rules)
            pairs=set(zip(out['src_idx'],out['dst_idx']))
            self.assertEqual(pairs,{(i,j) for i,j in f if (j,i) in rev})
            for name,(r,ks,kt) in rules.items():
                expected={(i,j) for i,j in pairs if f[i,j][1]>=r and f[i,j][0]<=ks and rev[j,i][0]<=kt}
                self.assertEqual(set(zip(out['src_idx'][out[name]],out['dst_idx'][out[name]])),expected)
    def test_empty_and_ties(self):
        score=np.array([[.4,.4,.4,.4],[.2,.1,.0,-.2]])
        a,b,r,v=s.extract_top(score,2,.3)
        self.assertEqual(list(zip(a,b,r)),[(0,0,1),(0,1,2)])
        zero=s.extract_top(np.zeros((2,2)),2,.3)
        self.assertEqual(len(s.mutual(zero,zero,2,'positive',s.RULES['mRNA'],True)['rho']),0)
    def test_guardrails(self):
        with self.assertRaises(ValueError):s.unit_ranks(np.ones((2,6)))
        with self.assertRaises(ValueError):s.aligned(np.array(['a','b']),np.array(['b','a']))
    def test_graph_package_fixture(self):
        ids=np.array(['HGNC:'+str(i+1) for i in range(6)])
        sam=np.array(['s'+str(i) for i in range(6)])
        data={}
        for dis,prefix in [('COPD','MIMAT'),('LUAD','MI')]:
            data[dis+'_mRNA']=(ids,self.x,sam)
            data[dis+'_miRNA']=(np.array([prefix+str(i) for i in range(3)]),self.x[:3],sam)
        with tempfile.TemporaryDirectory() as td:
            rows=s.construct(data,Path(td),block=2,verbose=False)
            self.assertEqual(len(rows),24)
            self.assertEqual(len(list(Path(td).glob('*.npz'))),8)
            for r in rows:self.assertEqual(s.sha(Path(td)/r['candidate_file']),r['candidate_sha256'])
            for p in Path(td).glob('*.npz'):
                with np.load(p,allow_pickle=False) as z:
                    self.assertTrue(np.all(~z['strict']|z['primary']))
                    self.assertTrue(np.all(~z['primary']|z['lenient']))
                    if '_mRNA_' in p.name:self.assertTrue(np.all(z['src_idx']<z['dst_idx']))
if __name__=='__main__':unittest.main(verbosity=2)
