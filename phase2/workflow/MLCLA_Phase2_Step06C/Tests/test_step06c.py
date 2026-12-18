import sys,unittest,random,zipfile,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step06C as S
B=S.B

def fixture(lam=.1):
    return S.Graph([0]*5+[1]*6,[(0,1,.6),(1,2,.8),(2,3,.4),(3,4,.93),(0,4,.7),(5,6,.55),(6,7,.71),(7,8,.95),(8,9,.42),(9,10,.88),(5,10,.9)],[(0,5),(1,7),(2,8),(3,10),(4,6)],lam)
class Tests(unittest.TestCase):
    def test_exact_weighted_Q(self):
        g=fixture();z=[0,0,1,1,0,0,1,1,0,2,2]
        r=g.evaluate(z)
        q0=B.modularity(5,[e for e in g.edges if e[0]<5],z[:5])
        q1=B.modularity(6,[(u-5,v-5,w) for u,v,w in g.edges if u>=5],z[5:])
        self.assertAlmostEqual(r['Q_COPD'],q0);self.assertAlmostEqual(r['Q_LUAD'],q1)
        self.assertAlmostEqual(r['F'],(q0+q1)/2+.1*r['alignment'])
    def test_all_move_deltas(self):
        for lam in (0.,.05,.1,.25,.5):
            g=fixture(lam);r=random.Random(42)
            for _ in range(10):
                st=S.State(g,[r.randrange(5) for i in range(g.n)])
                old=g.evaluate(st.z)['F']
                for i in range(g.n):
                    for k,gain in st.gains(i).items():
                        z=st.z.copy();z[i]=k
                        self.assertAlmostEqual(g.evaluate(z)['F']-old,gain,places=11)
    def test_all_merge_deltas(self):
        g=fixture(.25);r=random.Random(11)
        for _ in range(20):
            st=S.State(g,[r.randrange(6) for i in range(g.n)]);old=g.evaluate(st.z)['F']
            for gain,a,b in st.merge_candidates():
                z=[a if k==b else k for k in st.z]
                self.assertAlmostEqual(g.evaluate(z)['F']-old,gain,places=11)
    def test_optimizer_monotonic_and_repeat(self):
        g=fixture();start=S.identity_start(g);f=g.evaluate(start)['F']
        for policy in ('greedy','uniform','adaptive'):
            z,t,d=S.optimize(g,start,42,policy)
            zz,tt,dd=S.optimize(g,start,42,policy)
            self.assertEqual(z,zz);self.assertEqual(t,tt)
            self.assertGreaterEqual(g.evaluate(z)['F']+1e-12,f)
            self.assertTrue(all(r['observed_gain']>=-1e-12 for r in t))
    def test_module_score(self):
        g=fixture();r=S.module_scores(g,[0]*g.n)
        self.assertEqual(len(r),1);self.assertEqual(r[0]['overlap'],5);self.assertEqual(r[0]['ranking_score'],0.)
    def test_probability_update(self):
        p=S.adapt_probs([-1,1,2],None);q=S.update(p,1,True);r=S.update(q,1,False)
        self.assertAlmostEqual(sum(q.values()),1.);self.assertAlmostEqual(sum(r.values()),1.)
        self.assertGreater(q[1],p[1]);self.assertLess(r[1],q[1]);self.assertTrue(all(x>0 for x in S.adapt_probs([-1,1,9],q).values()))
    def test_immutable_inputs(self):
        path=S.ROOT/'Data'/'Step06B_review_bundle.zip';self.assertEqual(B.sha(path),S.PIN_B)
        self.assertEqual(B.sha(B.__file__),S.PIN_B_SCRIPT)
        with zipfile.ZipFile(path) as z:
            m=json.loads(z.read('output_sha256.json'));self.assertEqual(len(m),7)
            self.assertTrue(all(B.digest(z.read(n))==h for n,h in m.items()))
    def test_shared_baseline_replay(self):
        nr=[dict(layer='COPD',hgnc_id='HGNC:1'),dict(layer='COPD',hgnc_id='HGNC:2'),dict(layer='LUAD',hgnc_id='HGNC:1'),dict(layer='LUAD',hgnc_id='HGNC:3')]
        ids={'COPD':[0,1],'LUAD':[2,3]};genes={'COPD':{'HGNC:1':0,'HGNC:2':1},'LUAD':{'HGNC:1':0,'HGNC:3':1}}
        z={i:(r['layer'],r['hgnc_id'],0,0) for i,r in enumerate(nr)}
        rev=dict(Q_COPD=0.,Q_LUAD=0.,maximum_one_to_one_aligned_identities=1,shared_partition_ARI=1.)
        self.assertEqual(S.check_start(nr,ids,{'COPD':[(0,1,.5)],'LUAD':[(0,1,.8)]},genes,['HGNC:1'],z,rev),[0]*4)
if __name__=='__main__':unittest.main(verbosity=2)
