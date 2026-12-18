"""Standard-library correctness tests. Run using Python 3.12."""
import json
import random
import sys
import tempfile
import unittest
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step03C as x

class RealCalibrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        x.verify_inputs()
        x.init_worker()
        cls.base,cls.slots,cls.strata,cls.bins=x.STATE

    def test_graph_representation_and_identity_preservation(self):
        g=self.base
        a=x.graph_for(g,self.slots,'all3_only')
        b=x.graph_for(g,self.slots,'all_explicit')
        self.assertEqual(a.edges,g.edges)
        self.assertEqual(a.degree,g.degree)
        self.assertEqual(a.links,g.links)
        self.assertEqual(b.links,g.links)
        self.assertEqual(a.coupling,g.coupling)
        self.assertEqual(b.coupling,g.links)
        self.assertEqual(len(a.ids),150)
        self.assertEqual(len(a.coupling),450)
        self.assertEqual(len(b.coupling),2319)
        self.assertAlmostEqual(a.w*len(a.coupling),.1)
        self.assertAlmostEqual(b.w*len(b.coupling),.1)
        rng=random.Random(907)
        lab=[rng.randrange(7) for _ in range(g.n)]
        self.assertEqual(a.evaluate(lab),g.evaluate(lab))
        self.assertAlmostEqual(b.evaluate(lab)['mean_Q'],a.evaluate(lab)['mean_Q'])
        self.assertAlmostEqual(b.evaluate([0]*g.n)['objective'],.1)
        shuffled=x.cal.randomize(g,self.slots,self.strata,self.bins,x.NULL_SEED+1)
        c=x.graph_for(g,shuffled,'all_explicit')
        self.assertNotEqual(c.links,g.links)
        self.assertEqual(set(i for t in c.ids for i in t),set(i for t in g.ids for i in t))
        self.assertEqual(c.edges,g.edges)
        self.assertEqual(c.degree,g.degree)

    def test_checkpoints_and_ties(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'draw_001.json'
            cfg={'mode':'full'}
            result={'draw':1,'slots':[(1,2)],'rows':[{'v':0.1}]}
            x.save_checkpoint(p,cfg,result)
            self.assertEqual(x.load_checkpoint(p,cfg,1)['slots'],[[1,2]])
            tampered=json.loads(p.read_text());tampered['result']['rows'][0]['v']=0.2
            p.write_text(json.dumps(tampered))
            with self.assertRaises(ValueError):x.load_checkpoint(p,cfg,1)
        self.assertEqual(x.cal.permutation_p(3.,[2.]*99),.01)
        self.assertEqual(x.cal.permutation_p(3.,[2.]*94+[3.]*5),.06)

    def test_module_membership(self):
        g=self.base
        lab=[0]*g.n
        nodes,ids=x.module_sets(g,lab,0)
        self.assertEqual(len(nodes),g.n)
        self.assertEqual(len(ids),150)
        mods=x.cal.module_stats(g,lab)
        self.assertEqual(mods[0]['strict_ids'],150)
        self.assertAlmostEqual(mods[0]['score'],0.)

if __name__=='__main__':unittest.main(verbosity=2)
