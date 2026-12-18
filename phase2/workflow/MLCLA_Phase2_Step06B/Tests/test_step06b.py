import sys,tempfile,unittest,zipfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step06B as S
class Tests(unittest.TestCase):
    def test_weighted_modularity(self):
        edges=[(0,1,.8),(2,3,.8)]
        self.assertAlmostEqual(S.modularity(4,edges,[0,0,1,1]),.5)
        self.assertAlmostEqual(S.modularity(4,edges,[0,0,0,0]),0.)
        self.assertAlmostEqual(S.modularity(4,edges,[0,1,2,3]),-.25)
        self.assertEqual(S.disconnected_communities(4,edges,np.array([0,0,0,0])),1)
        self.assertEqual(S.disconnected_communities(4,edges,np.array([0,0,1,1])),0)
    def test_matching_optimum_and_partition_invariance(self):
        a=np.array([3]*6+[8]*5+[90]);b=np.array([12]*6+[4]*5+[80])
        x,y,m,s,mem=S.aligned_pair(a,b,list(range(11)),list(range(11)),['g'+str(i) for i in range(11)])
        self.assertEqual(m['maximum_one_to_one_aligned_identities'],11)
        self.assertEqual(m['shared_partition_ARI'],1)
        self.assertEqual(m['qualifying_module_pairs'],2)
        self.assertEqual(len(mem),11);self.assertNotEqual(x[-1],y[-1])
        self.assertEqual(S.adjusted_rand_score(a,x),1);self.assertEqual(S.adjusted_rand_score(b,y),1)
    def test_split_matching_and_min_size(self):
        a=np.array([0]*10);b=np.array([0]*6+[1]*4)
        x,y,m,s,mem=S.aligned_pair(a,b,list(range(10)),list(range(10)),list(map(str,range(10))))
        self.assertEqual(m['maximum_one_to_one_aligned_identities'],6)
        self.assertEqual(m['qualifying_module_pairs'],1)
        self.assertEqual(len(mem),6)
        self.assertEqual(m['max_ranking_score'],0)
    def test_stable_large_tail(self):
        a=np.array([0]*798+[1]*798);b=a.copy()
        _,_,m,s,_=S.aligned_pair(a,b,list(range(1596)),list(range(1596)),list(map(str,range(1596))))
        self.assertTrue(np.isfinite(m['max_ranking_score']))
        self.assertGreater(m['max_ranking_score'],300)
    def test_real_review_public_hashes(self):
        p=S.ROOT/'Data'/'Step06A_review_bundle.zip'
        self.assertEqual(S.sha(p),S.PIN)
        with zipfile.ZipFile(p) as z:
            m=__import__('json').loads(z.read('output_sha256.json'))
            self.assertEqual(len(m),5)
            self.assertTrue(all(S.digest(z.read(n))==v for n,v in m.items()))
    def test_graph_loader(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);name='positive_60';nodes=[
                dict(node_id=0,layer='COPD',hgnc_id='HGNC:1',degree=1,signed_strength=.8,shared_identity=True),
                dict(node_id=1,layer='COPD',hgnc_id='HGNC:2',degree=1,signed_strength=.8,shared_identity=False),
                dict(node_id=2,layer='LUAD',hgnc_id='HGNC:1',degree=1,signed_strength=.6,shared_identity=True),
                dict(node_id=3,layer='LUAD',hgnc_id='HGNC:3',degree=1,signed_strength=.6,shared_identity=False)]
            edges=[dict(edge_id=i,layer=d,node_a=u,node_b=v,gene_a=nodes[u]['hgnc_id'],gene_b=nodes[v]['hgnc_id'],signed_discovery_rho=w,sign='positive',stability_count=12,min_external_directional_rho=.4,q_by=.02) for i,(d,u,v,w) in enumerate([('COPD',0,1,.8),('LUAD',2,3,.6)])]
            link=[dict(identity_id=0,copd_node=0,luad_node=2,hgnc_id='HGNC:1',relation='exact_HGNC_identity')]
            S.csvwrite(p/(name+'_nodes.csv'),nodes);S.csvwrite(p/(name+'_intralayer_edges.csv'),edges);S.csvwrite(p/(name+'_identity_links.csv'),link)
            met=dict(copd_nodes=2,luad_nodes=2,copd_edges=1,luad_edges=1,identity_links=1,intralayer_edges=2)
            _,_,_,ed,sh=S.load_graph(p,name,met);self.assertEqual(sh,['HGNC:1']);self.assertEqual(ed['LUAD'],[(0,1,.6)])
            link[0]['luad_node']=3;S.csvwrite(p/(name+'_identity_links.csv'),link)
            with self.assertRaisesRegex(ValueError,'False identity'):S.load_graph(p,name,met)
    def test_fit_plan(self):
        self.assertEqual(len(set(S.SEEDS)),20)
        self.assertEqual(2*2*2*len(S.SEEDS),160)
        self.assertIn(S.LAMBDA_PRIMARY,S.LAMBDA_GRID)
if __name__=='__main__':unittest.main(verbosity=2)
