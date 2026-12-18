import sys,tempfile,unittest,zipfile,json,multiprocessing,concurrent.futures
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step06D as S
C=S.C;B=S.B
def fixture():
    layers=[0]*6+[1]*6
    edges=[(i,i+1,.5+.05*i) for i in range(5)]+[(i,i+1,.7) for i in range(6,11)]+[(0,5,.9),(6,11,.8)]
    links=[(i,i+6) for i in range(6)]
    g=C.Graph(layers,edges,links,.10)
    groups,*_=S.strata_for(links,[len(a) for a in g.intra])
    p=dict(layers=layers,edges=edges,links=links,groups=groups,shared=['HGNC:'+str(i+1) for i in range(6)],ids={'COPD':list(range(6)),'LUAD':list(range(6,12))},local_a={i:i for i in range(6)},local_b={i+6:i for i in range(6)},independent_a=[0,0,0,1,1,1],independent_b=[0,0,1,1,1,0])
    return g,p
class Tests(unittest.TestCase):
    def test_strata_ties_and_permutation(self):
        c,b=S.tertile([1,1,1,2,2,5]);self.assertEqual(c,[1,2]);self.assertEqual(b,[0,0,0,1,1,2])
        g,p=fixture();self.assertEqual(S.shuffled(g.links,p['groups'],0),g.links)
        seen=set()
        for d in range(1,20):
            links=S.shuffled(g.links,p['groups'],d);self.assertEqual(links,S.shuffled(g.links,p['groups'],d))
            self.assertEqual(sorted(v for u,v in links),sorted(v for u,v in g.links));seen.add(tuple(links))
            for ix in p['groups'].values():self.assertEqual(sorted(links[i][1] for i in ix),sorted(g.links[i][1] for i in ix))
        self.assertGreater(len(seen),1)
    def test_rematch_and_refit(self):
        g,p=fixture()
        for d in (0,1,2):
            r=S.fit_draw(p,d);links=S.shuffled(g.links,p['groups'],d)
            self.assertEqual(r['partner_nodes'],[v for u,v in links])
            gg=C.Graph(g.layers,g.edges,links,.1);m=gg.evaluate(r['partition'])
            self.assertAlmostEqual(m['F'],r['metrics']['F']);self.assertGreaterEqual(m['F']+1e-12,r['metrics']['initial_F'])
            self.assertEqual(S.fit_draw(p,d)['partition'],r['partition'])
    def test_plus_one_and_ties(self):
        self.assertEqual(S.calibrated_p(4,[1,2,3]),.25)
        self.assertEqual(S.calibrated_p(3,[1,2,3]),.5)
        self.assertEqual(S.calibrated_p(0,[1,2,3]),1.)
    def test_checkpoint_roundtrip(self):
        g,p=fixture()
        with tempfile.TemporaryDirectory() as td:
            loc=Path(td);r=S.fit_draw(p,3);S.checkpoint(loc,'hash',3,r);self.assertEqual(S.load_checkpoint(loc,'hash',3,p),r)
            with self.assertRaises(ValueError):S.load_checkpoint(loc,'wrong',3,p)
            x=B.jread(loc/'draw_0003.json');x['result']['partition'][0]=999;B.jwrite(loc/'draw_0003.json',x)
            with self.assertRaises(ValueError):S.load_checkpoint(loc,'hash',3,p)
    def test_recurrence(self):
        g,p=fixture();z=[0]*12
        r=S.recurrence(g,z,{11:[7]*12})
        self.assertEqual(len(r),1);self.assertEqual(r[0]['strict_identity_jaccard'],1.);self.assertTrue(r[0]['strict_J75'])
    def test_spawn_workers(self):
        g,p=fixture()
        with concurrent.futures.ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context("spawn"),initializer=S.init_worker,initargs=(p,)) as pool:
            res=list(pool.map(S.work,[1,2]))
        self.assertEqual([x["metrics"]["draw"] for x in res],[1,2])
        self.assertEqual(res[0]["partition"],S.fit_draw(p,1)["partition"])
    def test_pinned_review(self):
        path=S.ROOT/'Data'/'Step06C_review_bundle.zip'
        self.assertEqual(B.sha(path),S.PIN_C);self.assertEqual(B.sha(C.__file__),S.PIN_C_SCRIPT)
        with zipfile.ZipFile(path) as z:
            m=json.loads(z.read('output_sha256.json'));self.assertEqual(len(m),8);self.assertTrue(all(B.digest(z.read(n))==v for n,v in m.items()))
if __name__=='__main__':unittest.main(verbosity=2)
