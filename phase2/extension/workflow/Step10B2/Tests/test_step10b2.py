import sys, tempfile, unittest, zipfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step10B2 as s

class Test(unittest.TestCase):
    def setUp(self):
        self.genes=[f'HGNC:{n}' for n in range(1,7)]
        rng=np.random.default_rng(42)
        self.x=rng.normal(size=(6,30))
        self.r=s.V.normalize_ranks(self.x)
        self.sets={'M12':set(self.genes[:3]),'W12_1':set(self.genes[2:5]),'W6_1':set(self.genes[1:4])}
    def report(self,acc='GSE103174'):
        out=[]
        for k,gs in self.sets.items():
            idx=[self.genes.index(g) for g in gs]
            rho=s.V.score(self.r,idx)
            out.append(dict(cohort=acc,module=k,method=s.module_type(k)[0],coverage=1.,status='tested',observed=rho,delta_vs_null_median=rho-.01,edge_pattern_pearson=.4,effective_p=.01))
        return out
    def test_pinned_reviews_and_sources(self):
        b=s.read_review('Step10B1',s.PIN_B1,7)
        self.assertEqual(len(b['all_core_module_overlaps.csv']),148)
        self.assertEqual(s.W.sha(s.W.__file__),b['frozen_config.json']['wrapper_sha256'])
        self.assertEqual(s.W.sha(s.ROOT/'Scripts'/'fit_consensus.R'),b['frozen_config.json']['r_script_sha256'])
        c=s.read_review('Step07C',s.PIN_C,8)
        self.assertEqual(len(c['null_draws.csv']),79992)
        self.assertEqual(s.W.sha(s.V.__file__),s.PIN_C_SCRIPT)
    def test_report_replay(self):
        s.same_report([dict(id=1,a=.25,b=True)],[dict(id='1',a='0.25',b='True')],('id',))
        with self.assertRaises(ValueError):s.same_report([dict(id=1,a=.3)],[dict(id='1',a='0.25')],('id',))
    def test_report_inventory_reject(self):
        with self.assertRaises(ValueError):s.same_report([dict(id=1,a=2),dict(id=1,a=2)],[],('id',))
    def test_same_edge_pattern(self):
        result=s.edge_pattern(self.r,[0,1,2,3],self.r,[0,1,2,3])
        self.assertAlmostEqual(result['edge_pattern_pearson'],1.)
        self.assertAlmostEqual(result['test_minus_reference'],0.)
        self.assertEqual(result['edge_sign_agreement'],1.)
        self.assertEqual(result['pairs'],6)
    def test_aligned_gene_order(self):
        permutation=[2,5,0,3,1,4];reordered=self.r[permutation]
        result=s.edge_pattern(self.r,[1,2,4,5],reordered,[permutation.index(i) for i in [1,2,4,5]])
        self.assertAlmostEqual(result['edge_pattern_pearson'],1.)
    def test_constant_edge_pattern(self):
        r=np.tile(self.r[0],(3,1))
        self.assertIsNone(s.edge_pattern(r,[0,1,2],r,[0,1,2])['edge_pattern_pearson'])
    def test_prior_core_replay(self):
        gs=self.sets['M12']; strata={g:'s' for g in self.genes}
        x=self.x.copy();x[:3]=x[0]+.01*x[:3];r=s.V.normalize_ranks(x)
        stat,vals,overlaps,_=s.V.validate_core(r,self.genes,strata,gs,seed=8,draws=99)
        stat['covered']=len(gs)
        draws=[(i+1,x,y) for i,(x,y) in enumerate(zip(vals,overlaps))]
        # Replay requires positive original effective p and observed coherence.
        self.assertTrue(stat['observed']>0)
        reconstructed,_,_=s.replay_core_result(r,self.genes,gs,stat,draws)
        self.assertAlmostEqual(reconstructed['observed'],stat['observed'])
        with self.assertRaises(ValueError):s.replay_core_result(r,self.genes,gs,{**stat,'observed':stat['observed']+.1},draws)
    def test_comparator_gate(self):
        row,ns,ol=s.module_result('GSE103174',0,'W12_1',set(self.genes),self.genes[:3],self.r[:3],{g:'s' for g in self.genes},self.r,self.genes,{}, {})
        self.assertEqual(row['status'],'coverage_gate_failed');self.assertEqual(row['effective_p'],1.)
        self.assertIsNone(ns);self.assertIsNone(ol)
    def test_comparator_null(self):
        with patch.object(s,'DRAWS',49):
            row,ns,ol=s.module_result('GSE103174',0,'W12_1',self.sets['W12_1'],self.genes,self.r,{g:'s' for g in self.genes},self.r,self.genes,{}, {})
        self.assertEqual(len(ns),49);self.assertEqual(len(ol),49)
        self.assertAlmostEqual(row['observed'],row['test_mean_rho'])
        self.assertEqual(row['null_source'],'Step10B2_same_stratified_algorithm')
    def test_joint_families(self):
        a,b=s.COHORTS;rows=self.report(a)+self.report(b)
        for r in rows:
            if r['cohort']==b and r['module']=='W12_1':r['effective_p']=.04
        f=s.family(rows,self.sets,12);g=s.family(rows,self.sets,6)
        self.assertEqual({r['module'] for r in f},{'M12','W12_1'})
        self.assertEqual({r['module'] for r in g},{'M12','W6_1'})
        self.assertEqual(next(r for r in f if r['module']=='W12_1')['conjunction_p'],.04)
    def test_bootstrap_paired_identical(self):
        self.sets['W12_1']=self.sets['M12'].copy()
        rows=self.report()
        out,private=s.bootstrap_pairs(self.x,self.genes,self.sets,[('M12','W12_1')],rows,'GSE103174',77,draws=99)
        self.assertEqual(out[0]['status'],'descriptive_interval')
        self.assertEqual(out[0]['pointwise_percentile_lower'],0.)
        self.assertEqual(out[0]['pointwise_percentile_upper'],0.)
        self.assertTrue(np.all(private['M12__W12_1']==0.))
    def test_bootstrap_reproducibility(self):
        args=(self.x,self.genes,self.sets,[('M12','W12_1'),('M12','W6_1')],self.report(),'GSE103174',77)
        a,b=s.bootstrap_pairs(*args,draws=101);c,d=s.bootstrap_pairs(*args,draws=101)
        self.assertEqual(a,c)
        for k in b:np.testing.assert_equal(b[k],d[k])
    def test_bootstrap_insufficient_variable_draws(self):
        x=np.ones((6,30))
        out,_=s.bootstrap_pairs(x,self.genes,self.sets,[('M12','W12_1')],self.report(),'GSE103174',77,draws=19)
        self.assertEqual(out[0]['status'],'bootstrap_support_gate_failed')
        self.assertEqual(out[0]['bootstrap_valid'],0)
    def test_bootstrap_gate_retained(self):
        rows=self.report()
        rows[1]['status']='coverage_gate_failed'
        out,_=s.bootstrap_pairs(self.x,self.genes,self.sets,[('M12','W12_1')],rows,'GSE103174',77,draws=19)
        self.assertEqual(out[0]['status'],'coverage_or_null_gate_failed')
        self.assertEqual(out[0]['bootstrap_valid'],0)
if __name__=='__main__':unittest.main(verbosity=2)
