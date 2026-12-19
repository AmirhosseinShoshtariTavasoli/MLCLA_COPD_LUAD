"""Synthetic and actual public archive tests (no empirical expression inputs)."""
from pathlib import Path
import sys, unittest, tempfile
import numpy as np
from scipy.stats import hypergeom
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step09A as S

class TestComparators(unittest.TestCase):
    def test_intersections_against_reviewed_solver(self):
        for seed in range(10):
            rng=np.random.default_rng(seed)
            a=rng.integers(0,8,size=300)
            b=rng.integers(0,9,size=300)
            # Original solver canonicalizes labels according to layer ordering.
            a=S.B.canonical(a); b=S.B.canonical(b)
            genes=[str(k) for k in range(len(a))]
            _,_,stats,old,mem=S.B.aligned_pair(a,b,np.arange(len(a)),np.arange(len(b)),genes)
            new,members=S.pair_scores(a,b,genes)
            self.assertAlmostEqual(stats['max_ranking_score'],S.mx(new),places=10)
            om={(r['copd_community'],r['luad_community']):r for r in old}
            self.assertEqual(len(om),len(new))
            for r in new:
                k=(r['copd_community'],r['luad_community'])
                self.assertAlmostEqual(r['ranking_score'],om[k]['ranking_score'],places=10)
                self.assertEqual(r['overlap'],len(members[r['pair_id']]))
                self.assertEqual(r['overlap'],om[k]['overlap'])
    def test_empty(self):
        a=np.arange(20);b=a[::-1]
        rows,mem=S.pair_scores(a,b)
        self.assertEqual(rows,[]);self.assertEqual(mem,{})
        self.assertEqual(S.mx(rows),0.)
    def test_matching_with_lost_coverage(self):
        base={12:set('ABCDE'),28:set('FGHIJ')}
        nested={'a':set('ABCDX'),'b':set('FGHIJ')}
        universe=set('ABCDFGHIJX')
        rows=S.remap_frozen(base,nested,universe)
        self.assertAlmostEqual(rows[0]['observable_fraction'],.8)
        self.assertAlmostEqual(rows[0]['conditional_jaccard'],.8)
        self.assertAlmostEqual(rows[0]['full_jaccard'],4/6)
        self.assertEqual(rows[1]['full_jaccard'],1.)
        self.assertEqual(S.remap_frozen(base,{},universe)[0]['matched_candidate'],'')
        self.assertEqual(S.remap_frozen(base,nested,set('FGHIJ'))[0]['conditional_jaccard'],None)
    def test_one_to_one(self):
        rows=S.remap_frozen({1:set('AB'),2:set('CD')},{'one':set('ABC')},set('ABCD'))
        self.assertEqual(sum(bool(x['matched_candidate']) for x in rows),1)
    def test_pmax(self):
        self.assertEqual(S.pmax(6,[1,2,3,4,5]),1/6)
        self.assertEqual(S.pmax(3,[1,2,3,4,5]),4/6)
    def test_prior_public_archives(self):
        for step,pin in [('Step06C',S.D.PIN_C),('Step06D',S.E.PIN_D),('Step06E',S.A.PIN_E),('Step07C',S.PIN_VZIP)]:
            self.assertTrue(S.reviewed_zip(step,pin))
        self.assertEqual(S.B.sha(S.V.__file__),S.PIN_V)
    def test_small_heldout_coherence(self):
        rng=np.random.default_rng(42)
        ys=rng.normal(size=16);x=np.vstack([ys+rng.normal(scale=.03,size=16) for _ in range(6)]+[rng.normal(size=16) for _ in range(20)])
        genes=[str(k) for k in range(26)];strata={k:'one' for k in genes}
        m,vals,*_=S.V.validate_core(S.V.normalize_ranks(x),genes,strata,set(genes[:6]),17,draws=99)
        self.assertEqual(len(vals),99)
        self.assertGreater(m['observed'],.9)
        self.assertLessEqual(m['effective_p'],.05)
if __name__=='__main__':unittest.main(verbosity=2)
