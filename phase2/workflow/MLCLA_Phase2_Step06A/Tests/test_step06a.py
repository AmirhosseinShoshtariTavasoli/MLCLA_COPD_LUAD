import sys,tempfile,shutil,unittest,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step06A as S

def edge(d,a,b,sign='positive',count=16):
    return dict(disease=d,sign=sign,gene_a='HGNC:'+str(a),gene_b='HGNC:'+str(b),signed_discovery_rho=.8 if sign=='positive' else -.8,min_external_directional_rho=.6,stability_count=count,joint_p=.001,q_by=.03,source_graph=d+'_mRNA_'+sign,source_index=0,parent_sha256='0'*64)

class Tests(unittest.TestCase):
    def setUp(self):
        self.rows={'COPD':[edge('COPD',1,2),edge('COPD',2,3,count=12),edge('COPD',1,4,'negative')],
                   'LUAD':[edge('LUAD',1,2),edge('LUAD',2,4,count=12),edge('LUAD',1,5,'negative')]}
    def test_explicit_membership(self):
        n,e,i=S.build_variant(self.rows,'positive',12)
        self.assertEqual(len(n),6);self.assertEqual(len(e),4);self.assertEqual(len(i),2)
        self.assertEqual({r['hgnc_id'] for r in i},{'HGNC:1','HGNC:2'})
        m=S.metrics('positive_60','positive',12,n,e,i)
        self.assertEqual((m['unique_hgnc_ids'],m['exact_shared_gene_pairs'],m['edge_jaccard_conditional_on_shared_gene_endpoints']),(4,1,1.0))
        self.assertEqual((m['disconnected_components_without_identity'],m['components_with_identity_for_connectivity_only']),(2,1))
        self.assertEqual(m['largest_component_with_identity_for_connectivity_only'],6)
        self.assertEqual([r['node_id'] for r in n],list(range(6)))
        for r in e:self.assertTrue(r['signed_discovery_rho']>0)
    def test_nested_and_negative(self):
        n,e,i=S.build_variant(self.rows,'positive',16)
        self.assertEqual((len(n),len(e),len(i)),(4,2,2))
        n,e,i=S.build_variant(self.rows,'negative',12)
        self.assertEqual((len(n),len(e),len(i)),(4,2,1))
        self.assertTrue(all(r['signed_discovery_rho']<0 for r in e))
        self.assertEqual(S.metrics('negative_60','negative',12,n,e,i)['status'],'NEGATIVE_ASSOCIATION_DIAGNOSTIC_ONLY')
    def test_reject_duplicate_and_false_identity(self):
        n,e,i=S.build_variant(self.rows,'positive',12)
        i[0]['luad_node']=i[1]['luad_node']
        with self.assertRaises(ValueError):S.validate_graph(n,e,i,'positive',12)
        self.rows['COPD'].append(self.rows['COPD'][0])
        with self.assertRaises(ValueError):S.build_variant(self.rows,'positive',12)
    def test_invalid_rho_and_q(self):
        self.rows['COPD'][0]['signed_discovery_rho']=-.8
        with self.assertRaises(ValueError):S.build_variant(self.rows,'positive',12)
        self.rows['COPD'][0]['signed_discovery_rho']=.8
        self.rows['COPD'][0]['q_by']=.051
        with self.assertRaises(ValueError):S.build_variant(self.rows,'positive',12)
    def test_empty_variant(self):
        n,e,i=S.build_variant({'COPD':[],'LUAD':[]},'positive',12)
        m=S.metrics('positive_60','positive',12,n,e,i)
        self.assertEqual(m['node_layer_objects'],0);self.assertIsNone(m['edge_jaccard_conditional_on_shared_gene_endpoints'])
    def test_pinned_report_bytes(self):
        folder=S.ROOT/'Data'/'Step05E_review'
        with tempfile.TemporaryDirectory() as td:
            run=Path(td)/'run';shutil.copytree(folder,run)
            cfg=S.verify_e(run);self.assertEqual(cfg['script_sha256'],S.PIN_E_SCRIPT)
            (run/'summary.json').write_text('{}')
            with self.assertRaisesRegex(ValueError,'report changed'):S.verify_e(run)
if __name__=='__main__':unittest.main(verbosity=2)
