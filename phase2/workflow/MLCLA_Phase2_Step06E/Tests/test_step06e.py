import sys,unittest,zipfile,tempfile,json,concurrent.futures,multiprocessing
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step06E as E
D=E.D;C=E.C;B=E.B
def fixture():
    # Identical shared identity presence in two layers. Core modules have known sizes.
    n=194; cs=[(12,50),(28,66),(34,39),(64,39)]
    labels=[]; edges=[]; shared=['HGNC:'+str(i+1) for i in range(n)]
    for d in range(2):
        j=d*n
        for k,m in cs:
            labels += [k]*m
            for i in range(j,j+m-1):edges.append((i,i+1,.7))
            j+=m
    links=[(i,i+n) for i in range(n)]
    g=C.Graph([0]*n+[1]*n,edges,links,.10)
    nr=[dict(hgnc_id=shared[i%n],degree=len(g.intra[i])) for i in range(2*n)]
    tests=[dict(community=k,overlap=m,max_null_adjusted_p=.002) for k,m in cs]
    return g,nr,labels,shared,tests
class Tests(unittest.TestCase):
    def test_components_and_cutpoints(self):
        g,nr,z,shared,t=fixture();lab,sz=E.components(g)
        self.assertEqual(len(set(lab)),8)
        self.assertEqual([E.size_bin(x) for x in (2,9,10,49,50,199,200,5000)],[0,0,1,1,2,2,3,3])
        self.assertEqual(int(sz[0]),50)
        self.assertEqual(int(sz[50]),66)
    def test_refined_permutation(self):
        g,nr,z,shared,t=fixture();lab,sz=E.components(g);groups,*_=E.refined_strata(g,[r['degree'] for r in nr],sz)
        for draw in range(1,8):
            links=D.shuffled(g.links,groups,draw)
            self.assertEqual(sorted(v for u,v in links),sorted(v for u,v in g.links))
            self.assertTrue(all(E.size_bin(sz[v])==E.size_bin(sz[orig]) and u==a for (u,v),(a,orig) in zip(links,g.links)))
        self.assertNotEqual(D.shuffled(g.links,groups,1),g.links)
    def test_inventory(self):
        g,nr,z,shared,t=fixture();lab,sz=E.components(g)
        inv,nodes,edges,genes=E.core_inventory(g,nr,z,shared,lab,sz,t)
        self.assertEqual((len(inv),len(nodes),len(edges),len(genes)),(4,388,380,194))
        self.assertEqual(sum(r['exact_shared_core_edges'] for r in inv),190)
        self.assertTrue(all(r['strict_core'] for r in nodes))
    def test_refit_spawn(self):
        g,nr,z,shared,t=fixture();lab,sz=E.components(g);groups,*_=E.refined_strata(g,[r['degree'] for r in nr],sz);n=len(shared)
        p=dict(layers=g.layers,edges=g.edges,links=g.links,groups=groups,shared=shared,ids={'COPD':list(range(n)),'LUAD':list(range(n,2*n))},local_a={i:i for i in range(n)},local_b={i+n:i for i in range(n)},independent_a=z[:n],independent_b=z[n:])
        with concurrent.futures.ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn'),initializer=D.init_worker,initargs=(p,)) as pool:
            res=list(pool.map(D.work,[0,1]))
        self.assertEqual(C.canon(res[0]['partition']),C.canon(z))
        self.assertEqual(res[1]['partition'],D.fit_draw(p,1)['partition'])
        self.assertTrue(all(r['metrics']['F']>=r['metrics']['initial_F']-1e-12 for r in res))
    def test_pins(self):
        self.assertEqual(B.sha(D.__file__),E.PIN_D_SCRIPT)
        p=E.ROOT/'Data'/'Step06D_review_bundle.zip'
        self.assertEqual(B.sha(p),E.PIN_D)
        with zipfile.ZipFile(p) as z:
            m=json.loads(z.read('output_sha256.json'))
            self.assertEqual(len(m),8);self.assertTrue(all(B.digest(z.read(n))==h for n,h in m.items()))
if __name__=='__main__':unittest.main(verbosity=2)
