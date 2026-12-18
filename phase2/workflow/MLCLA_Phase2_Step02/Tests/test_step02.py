"""Standard-library correctness tests. Run with py -3.12 Tests/test_step02.py."""
import math
import random
import sys
import unittest
from itertools import combinations
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step02 as step


class ObjectiveTests(unittest.TestCase):
    def setUp(self):
        names=[f'{l}_{i}' for l in range(3) for i in range(5)]
        layer=[l for l in range(3) for i in range(5)]
        edges=[(l*5+a,l*5+b) for l in range(3)
               for a,b in [(0,1),(1,2),(2,3),(3,4),(0,4),(1,4)]]
        ids=[(0,5,10),(1,6,11)]
        links=[p for t in ids for p in combinations(t,2)]+[(3,8)]
        self.g=step.Graph(names,layer,edges,ids,links)

    def test_move_deltas_exhaustive(self):
        rng=random.Random(900)
        for _ in range(50):
            st=step.State(self.g,[rng.randrange(6) for _ in range(self.g.n)])
            f=self.g.evaluate(st.labels)['objective']
            for i in range(self.g.n):
                gains=st.gains(i)
                for k,v in gains.items():
                    lab=st.labels.copy()
                    lab[i]=k
                    self.assertAlmostEqual(v,self.g.evaluate(lab)['objective']-f,places=12)
                for k in set(st.labels)|{st.next}:
                    if k==st.labels[i]:
                        continue
                    lab=st.labels.copy()
                    lab[i]=k
                    delta=self.g.evaluate(lab)['objective']-f
                    self.assertLessEqual(delta,max(gains.values())+1e-12)

    def test_merge_deltas_exhaustive(self):
        rng=random.Random(901)
        for _ in range(50):
            st=step.State(self.g,[rng.randrange(6) for _ in range(self.g.n)])
            f=self.g.evaluate(st.labels)['objective']
            score={(a,b):v for v,a,b in st.merge_candidates()}
            for a,b in combinations(sorted(st.members),2):
                new=[a if k==b else k for k in st.labels]
                v=self.g.evaluate(new)['objective']-f
                if v>step.EPS:
                    self.assertIn((a,b),score)
                    self.assertAlmostEqual(v,score[a,b],places=12)
                else:
                    self.assertNotIn((a,b),score)

    def test_objective_and_monotonicity(self):
        g=self.g
        self.assertAlmostEqual(g.evaluate([0]*g.n)['objective'],step.COUPLING)
        singleton=list(range(g.n))
        expected=-sum((d/(2*g.m[g.layers[i]]))**2 for i,d in enumerate(g.degree))/3
        self.assertAlmostEqual(g.evaluate(singleton)['objective'],expected)
        labels,trace,res=step.optimize(g,singleton)
        seq=[g.evaluate(singleton)['objective']]+[r['objective'] for r in trace]
        self.assertTrue(all(b>=a-1e-12 for a,b in zip(seq,seq[1:])))
        self.assertEqual(step.optimize(g,singleton)[0],labels)
        self.assertEqual(res['improvable_nodes'],0)
        self.assertEqual(res['profitable_merges'],0)

    def test_pilot_truth_and_matching(self):
        for design in ('aligned','negative'):
            g,truth,seed=step.generate(.1,design,1)
            met=step.metrics(g,truth,truth,design)
            self.assertEqual(met['layer_ARI'],1.)
            if design=='aligned':
                self.assertEqual(met['matched_J50'],4)
            else:
                self.assertEqual(met['matched_J50'],'')
                self.assertEqual(met['qualifying'],0)
            g2,t2,_=step.generate(.1,design,1)
            self.assertEqual(g.edges,g2.edges)
            self.assertEqual(truth,t2)

if __name__=='__main__':
    unittest.main(verbosity=2)
