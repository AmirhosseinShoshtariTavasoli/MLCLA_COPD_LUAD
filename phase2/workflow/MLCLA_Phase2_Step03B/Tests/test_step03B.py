"""Standard-library correctness tests. Run using Python 3.12."""
import math
import sys
import unittest
from itertools import combinations
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step03B as x

class CalibrationTests(unittest.TestCase):
    def test_exact_tail_against_exhaustive_set_enumeration(self):
        for n in range(3,8):
            for a in range(1,n+1):
                for b in range(1,n+1):
                    for c in range(1,n+1):
                        A=set(range(a))
                        counts={}
                        total=0
                        for bb in combinations(range(n),b):
                            for cc in combinations(range(n),c):
                                k=len(A&set(bb)&set(cc))
                                counts[k]=counts.get(k,0)+1
                                total+=1
                        for k in range(min(a,b,c)+1):
                            expected=sum(v for j,v in counts.items() if j>=k)/total
                            # Some lower/upper combinations have no overlap of k? All k <= minimum
                            # are possible under unconstrained independent uniform subsets.
                            self.assertAlmostEqual(x.overlap_tail(n,a,b,c,k),expected,places=13)

    def test_conditional_permutation_invariants(self):
        g,truth,_=x.bench.generate('partial',.35,101)
        slots=x.identity_slots(g)
        strata,bins=x.strata(g,slots)
        self.assertEqual(len(slots),112)
        self.assertEqual(sum(len(s)==3 for s in slots),64)
        for seed in range(10):
            new=x.randomize(g,slots,strata,bins,seed)
            self.assertEqual(new,x.randomize(g,slots,strata,bins,seed))
            self.assertNotEqual(new,slots)
            self.assertEqual({i for t in new for i in t},{i for t in slots for i in t})
            for arm in x.ARMS:
                h=x.make_graph(g,new,arm)
                self.assertEqual(g.edges,h.edges)
                self.assertEqual(g.degree,h.degree)
                self.assertEqual(len(h.links),240)
                self.assertEqual(len(h.ids),64)
                self.assertEqual(len(h.coupling),192 if arm=='all3_only' else 240)
                self.assertAlmostEqual(h.w*len(h.coupling),.1)
                self.assertAlmostEqual(h.evaluate([0]*h.n)['objective'],.1)

    def test_fit_and_scores(self):
        g,truth,_=x.bench.generate('aligned',.15,101)
        slots=x.identity_slots(g)
        for arm in x.ARMS:
            h=x.make_graph(g,slots,arm)
            lab,mods,m=x.fit(h)
            self.assertAlmostEqual(h.evaluate(lab)['objective'],m['objective'])
            self.assertEqual(m['qualifying'],len(mods))
            self.assertAlmostEqual(m['maximum_score'],max((r['score'] for r in mods),default=0.))
            # Direct objective with the correct coupling normalizer.
            align=sum(lab[a]==lab[b] for a,b in h.coupling)/len(h.coupling)
            self.assertAlmostEqual(m['mean_Q']+.1*align,m['objective'])
            self.assertAlmostEqual(m['pair_alignment'],align)
        self.assertEqual(x.permutation_p(3.,[1.]*49),.02)
        self.assertEqual(x.permutation_p(3.,[1.]*48+[3.]),.04)
        self.assertEqual(x.permutation_p(3.,[1.]*47+[3.,4.]),.06)
        self.assertEqual(x.permutation_p(0.,[0.]*49),1.)

if __name__=='__main__':unittest.main(verbosity=2)
