import sys, tempfile, unittest, itertools, json, zipfile
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
import numpy as np
from scipy.stats import spearmanr, false_discovery_control
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step05C as C
import MLCLA_P2_Step05A as A
import MLCLA_P2_Step05B as B
class Tests(unittest.TestCase):
    def test_exact_conditional_null_and_tails(self):
        x=np.array([[1,1,2,4,5],[2,4,4,2,8],[5,4,3,2,1]],float)
        z,patterns,inv=C.ranks_patterns(x)
        perms=np.asarray(list(itertools.permutations(range(5))))
        r=C.paired_rho(z,np.array([0,0]),np.array([1,2]))
        np.testing.assert_allclose(r,[spearmanr(x[0],x[1]).statistic,spearmanr(x[0],x[2]).statistic],atol=1e-12)
        for j in (1,2):
            a,b=sorted([inv[0],inv[j]])
            null=C.null_values(patterns[a],patterns[b],perms)
            direct=np.round([spearmanr(x[0],x[j,p]).statistic for p in perms],12)
            np.testing.assert_allclose(np.sort(null),np.sort(direct),atol=1e-12)
            r=C.paired_rho(z,np.array([0]),np.array([j]))[0]
            cnt=C.tail_counts(null,np.array([r,-r]),np.array([1,-1]))
            self.assertEqual(list(cnt),[int((direct>=r).sum()),int((direct<=r).sum())])
    def test_fdr(self):
        p=np.array([.0001,.004,.03,.8,1,.004])
        bh,by=C.fdr(p)
        np.testing.assert_allclose(bh,false_discovery_control(p,method='bh'))
        np.testing.assert_allclose(by,false_discovery_control(p,method='by'))
    def test_missing_and_effect_screen(self):
        rng=np.random.default_rng(42);n=65
        q=rng.normal(size=n)
        x=np.vstack([q,q,-q,rng.normal(size=n)])
        ids=np.array(['HGNC:1','HGNC:2','HGNC:3','HGNC:4'])
        fam=dict(gene_a=np.array(['HGNC:1']*5),gene_b=np.array(['HGNC:2','HGNC:3','HGNC:4','HGNC:5','HGNC:6']),sign=np.array([1,-1,1,1,1]))
        with patch.object(C,'N_PERM',999),patch.object(C,'N_PILOT',99):
            v=C.test_external(fam,np.append(ids,'HGNC:5'),ids,x,'GSE76925',False)
            w=C.test_external(fam,np.append(ids,'HGNC:5'),ids,x,'GSE76925',False)
        self.assertEqual(list(v['measured']),[True,True,True,True,False])
        self.assertEqual(list(v['covered']),[True,True,True,False,False])
        self.assertTrue(v['full'][:2].all())
        self.assertTrue((v['p'][3:]==1).all())
        self.assertTrue(np.all(v['p'][v['full']]==(v['exceed'][v['full']]+1)/1000))
        np.testing.assert_array_equal(v['p'],w['p'])
        o=C.combine(fam,{'a':v,'b':{**v,'p':np.ones(5)}})
        self.assertTrue((o['joint_p']==1).all() and not o['by_hit'].any())
    def test_load_scope_and_stability(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'matrix.npz'
            ids=np.array(['HGNC:2','HGNC:1','HGNC:3'])
            x=np.arange(18,dtype=float).reshape(3,6)
            groups=np.array(['case']*4+['control']*2);elig=np.array([True,True,False])
            np.savez(p,ids=ids,expression=x,sample_aliases=np.array(['s'+str(i) for i in range(6)]),groups=groups,primary_samples=groups=='case',primary_eligible=elig)
            r=dict(primary_group='case',canonical_rows='3',samples_total='6',primary_samples='4',primary_eligible='2')
            all_ids,eligible,z=C.load_external(p,r,'fixture');self.assertEqual(list(eligible),['HGNC:1','HGNC:2'])
            np.testing.assert_array_equal(z,x[[1,0],:4])
            with self.assertRaises(ValueError):C.load_external(p,{**r,'primary_group':'control'},'fixture')
            base=dict(src_idx=np.array([0,0]),dst_idx=np.array([1,2]),rho=np.array([.9,.7]),lenient=np.array([True,True]),primary=np.array([True,True]),strict=np.array([True,False]))
            counts={'lenient':np.array([18,14]),'primary':np.array([16,12]),'strict':np.array([12,0])}
            rows={k:dict(observed_edges=int(base[k].sum()),stable_ge_06=int((counts[k]>=12).sum()),stable_ge_08=int((counts[k]>=16).sum())) for k in B.RULE_ORDER}
            q=Path(td)/'stability.npz';np.savez(q,candidate_sha256='hash',n_subsamples=20,**base,**{'count_'+k:v for k,v in counts.items()})
            np.testing.assert_array_equal(C.stability_counts(q,base,rows,'hash'),counts['primary'])
            with self.assertRaises(ValueError):C.stability_counts(q,base,rows,'other')
    def test_full_fixture(self):
        rng=np.random.default_rng(100)
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);loc=root/'prior';loc.mkdir()
            ids=np.array(['HGNC:1','HGNC:2','HGNC:3','HGNC:4'])
            fam=dict(gene_a=np.array(['HGNC:1','HGNC:1','HGNC:2']),gene_b=np.array(['HGNC:2','HGNC:3','HGNC:4']),sign=np.array([1,-1,1]),discovery_rho=np.array([.9,-.9,.8]),
                stability_count=np.array([20,16,12]),source_index=np.arange(3),source_graph=np.array(['pos','neg','pos']),parent_sha256=np.array(['h']*3))
            reports={}
            for cohort in ('GSE76925','GSE57148','GSE32863'):
                n=60;q=rng.normal(size=n);x=np.vstack([q,q,-q,q]);group=np.array(['case']*n)
                np.savez(loc/(cohort+'_processed.npz'),ids=ids,expression=x,sample_aliases=np.array(['s'+str(i) for i in range(n)]),groups=group,primary_samples=np.ones(n,bool),primary_eligible=np.ones(len(ids),bool))
                reports[cohort]=dict(primary_group='case',canonical_rows='4',samples_total=str(n),primary_samples=str(n),primary_eligible='4')
            reports.update(COPD_mRNA={},LUAD_mRNA={})
            args=SimpleNamespace(step05a=str(loc),step05b=str(loc),step04f=str(loc))
            with patch.object(C,'ROOT',root),patch.object(C,'N_PERM',999),patch.object(C,'N_PILOT',99),patch.object(B,'verify_a',return_value=(loc,{},1)),patch.object(C,'verify_b',return_value=(loc,{},1)),patch.object(A,'verify_review',return_value=(loc,reports,None,None,1)),patch.object(A,'load_scope',return_value=(ids,None,None)),patch.object(C,'assemble_family',return_value=fam):
                C.run(args)
            out=next((root/'Results'/'Step05C').iterdir())
            rows=A.read_csv(out/'external_replication_summary.csv')
            self.assertEqual(len(rows),30)
            self.assertEqual(len(list((out/'LOCAL_ONLY').glob('*_external_edge_evidence.npz'))),2)
            with zipfile.ZipFile(out/'Step05C_review_bundle.zip') as z:
                self.assertIsNone(z.testzip())
                for k,v in json.loads(z.read('output_sha256.json')).items():self.assertEqual(A.digest(z.read(k)),v)
if __name__=='__main__':unittest.main(verbosity=2)
