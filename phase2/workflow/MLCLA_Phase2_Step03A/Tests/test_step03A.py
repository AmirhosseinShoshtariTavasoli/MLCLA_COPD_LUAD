"""Standard-library correctness tests. Run using Python 3.12."""
import math
import random
import sys
import unittest
from pathlib import Path
from collections import Counter
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step03A as x

class Step03Tests(unittest.TestCase):
    def test_action_learning(self):
        p={1:.2,2:.3,-1:.5}
        r=x.update(p,2,True)
        self.assertAlmostEqual(r[2],.475)
        self.assertAlmostEqual(r[1],.15)
        self.assertAlmostEqual(r[-1],.375)
        self.assertAlmostEqual(sum(r.values()),1.)
        s=x.update(p,2,False)
        self.assertAlmostEqual(s[2],.285)
        self.assertAlmostEqual(s[1],.215)
        self.assertAlmostEqual(s[-1],.5)
        self.assertAlmostEqual(sum(s.values()),1.)
        self.assertEqual(x.update({5:1.},5,False),{5:1.})
        k,p=x.propose([-1,1,7],{1:.6,2:.4},random.Random(8),'adaptive')
        self.assertEqual(set(p),{-1,1,7})
        self.assertAlmostEqual(sum(p.values()),1.)
        self.assertGreater(p[7],0)
        self.assertIn(k,p)

    def test_graph_designs(self):
        for d in ('aligned','partial','negative'):
            g,t,m=x.generate(d,.15,1)
            g2,t2,m2=x.generate(d,.15,1)
            self.assertEqual(m,m2)
            self.assertEqual(t,t2)
            self.assertEqual(g.edges,g2.edges)
            self.assertEqual(Counter(g.layers),{0:312,1:180,2:213})
            self.assertEqual(len(g.coupling),192)
            self.assertEqual(len(g.links),240)
            self.assertEqual(len(g.ids),64)
            a=x.evaluate(g,t,t,d)
            self.assertAlmostEqual(a['layer_ARI'],1.)
            if d=='negative':
                self.assertEqual(a['qualifying'],0)
                self.assertEqual(a['matched_J50'],'')
                self.assertEqual(a['full_ARI'],'')
            else:
                self.assertEqual(a['qualifying'],4)
                self.assertEqual(a['matched_J50'],4)
                self.assertAlmostEqual(a['full_ARI'],1.)

    def test_monotonic_methods_and_common_start(self):
        # Use the small negative pilot from Step 02, only for software testing.
        g,t,_=x.step.generate(.30,'negative',1)
        start=x.step.identity_start(g)
        F=g.evaluate(start)['objective']
        for policy in x.POLICIES:
            for merge in (False,True):
                lab,trace,d=x.optimize(g,start,11,policy,merge)
                vals=[F]+[r['objective'] for r in trace]
                self.assertTrue(all(b>=a-x.step.EPS for a,b in zip(vals,vals[1:])))
                self.assertAlmostEqual(vals[-1],g.evaluate(lab)['objective'])
                self.assertLessEqual(d['node_visits'],g.n*x.SWEEPS)
                self.assertEqual(d['positive_move_available']-d['positive_move_missed'],d['accepted_moves'])
                if policy=='greedy':
                    self.assertEqual(d['positive_move_missed'],0)
                else:
                    self.assertEqual(len(trace),x.SWEEPS)
                if not merge:self.assertEqual(d['merge_count'],0)
                self.assertEqual(start,x.step.identity_start(g))

if __name__=='__main__':unittest.main(verbosity=2)
