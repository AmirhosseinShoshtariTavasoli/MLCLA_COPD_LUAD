import sys,unittest,tempfile,itertools,zipfile,json,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step07A as S
import numpy as np
from scipy.stats import hypergeom
class Tests(unittest.TestCase):
    def test_exact_single_stratum(self):
        for h in range(5):
            p,e=S.exact_tail([(20,5,4)],h)
            self.assertAlmostEqual(p,hypergeom.sf(h-1,20,5,4),places=13)
            self.assertEqual(e,1.)
    def test_exact_enumeration(self):
        xs=list(itertools.combinations(range(5),2));ys=list(itertools.combinations(range(4),2))
        h=[len(set(x)&{0,1})+len(set(y)&{0,1,2}) for x,y in itertools.product(xs,ys)]
        for k in range(5):
            p,e=S.exact_tail([(5,2,2),(4,3,2)],k)
            self.assertAlmostEqual(p,sum(v>=k for v in h)/len(h),places=13)
            self.assertAlmostEqual(e,np.mean(h))
    def test_degenerate_strata(self):
        self.assertAlmostEqual(S.exact_tail([(1,1,1),(3,0,2),(7,5,0)],1)[0],1.)
        self.assertEqual(S.exact_tail([(1,0,1)],0),(1.,0.))
    def test_multiple_test_adjustment(self):
        p=[.04,.001,.02,.02,1.]
        bh=S.adjust(p,'BH');by=S.adjust(p,'BY')
        self.assertTrue(np.allclose(bh,[.05,.005,1/30,1/30,1.]))
        self.assertTrue(np.all(by>=bh));self.assertTrue(np.all(by<=1))
    def test_hgnc_mapping(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'hgnc.tsv'
            p.write_text('hgnc_id\tsymbol\tstatus\tentrez_id\tlocus_group\nHGNC:1\tA\tApproved\t1\tprotein-coding gene\nHGNC:2\tB\tApproved\t2\tprotein-coding gene\nHGNC:3\tC\tApproved\t2\tprotein-coding gene\nHGNC:4\tD\tApproved\t\tRNA\nHGNC:5\tE\tApproved\t3|4\tRNA\nHGNC:6\tF\tApproved\t4\tRNA\nHGNC:7\tG\tWithdrawn\t1\tRNA\n')
            rows,mapping,status=S.parse_hgnc(p,6)
            self.assertEqual(mapping,{'HGNC:1':'1'});self.assertEqual(status['HGNC:2'],'ambiguous_entrez');self.assertEqual(status['HGNC:4'],'missing_entrez')
    def test_gmt_schema(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'test.gmt';p.write_text('HALLMARK_TEST\turl\t1\t2\t2\n')
            self.assertEqual(S.parse_gmt(p,'Hallmark',False),{'HALLMARK_TEST':{'1','2'}})
            with self.assertRaises(ValueError):S.parse_gmt(p,'Reactome',False)
            p.write_text('HALLMARK_TEST\turl\t1\tABC\n')
            with self.assertRaises(ValueError):S.parse_gmt(p,'Hallmark',False)
    def test_complete_family(self):
        universe={str(x) for x in range(1,101)}
        strata={str(i):i%2 for i in range(1,101)}
        core={12:{str(i) for i in range(1,21)},28:{str(i) for i in range(21,41)}}
        c={'Hallmark':{'HALLMARK_A':{str(i) for i in range(1,21)},'HALLMARK_TOO_SMALL':{'1'}},'Reactome':{'REACTOME_B':{str(i) for i in range(61,81)}}}
        r,o,inv=S.analyze(core,universe,strata,c)
        self.assertEqual(len(r),4);self.assertEqual(len(inv),3);self.assertEqual(len(o),20)
        hit=[x for x in r if x['community']==12 and x['term']=='HALLMARK_A'][0]
        self.assertEqual(hit['overlap'],20);self.assertTrue(hit['passes_BY'])
        self.assertEqual(sum(x['overlap']==0 for x in r),3)
    def test_pins(self):
        self.assertEqual(S.B.sha(S.E.__file__),S.PIN_E_SCRIPT)
        for f,pin in [('Step06E_review_bundle.zip',S.PIN_E),('Step04E_review_bundle.zip',S.PIN_04E),('Step06A_review_bundle.zip',S.B.PIN)]:
            p=S.ROOT/'Data'/f;self.assertEqual(S.B.sha(p),pin)
            with zipfile.ZipFile(p) as z:
                m=json.loads(z.read('output_sha256.json'));self.assertTrue(all(S.B.digest(z.read(n))==h for n,h in m.items()))
if __name__=='__main__':unittest.main(verbosity=2)
