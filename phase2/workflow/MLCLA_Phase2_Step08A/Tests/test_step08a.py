import sys,tempfile,unittest,zipfile,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step08A as A
class Test(unittest.TestCase):
    def make_archive(self,root,stage,skip=False):
        p=root/('MLCLA_Phase2_'+stage)/'Results'/stage/'test_run'
        p.mkdir(parents=True)
        a=b'aggregate report';m={'one.csv':A.digest(a)}
        if skip:m['omitted.csv']=A.digest(b'local comparison')
        z=p/(stage+'_review_bundle.zip')
        with zipfile.ZipFile(z,'w') as f:f.writestr('one.csv',a);f.writestr('output_sha256.json',json.dumps(m))
        return z,{'sha256':A.sha(z),'reports':len(m),'omitted_archive_members':['omitted.csv'] if skip else []}
    def test_pins(self):
        p=A.jread(A.ROOT/'Data'/'review_pins.json')
        self.assertEqual(len(p),25);self.assertEqual(sum(r['reports'] for r in p.values()),200)
        self.assertEqual(p['Step01']['omitted_archive_members'],['seed42_comparison.csv'])
    def test_verify_omission(self):
        with tempfile.TemporaryDirectory() as td:
            p,pin=self.make_archive(Path(td),'Step01',True)
            d,n,r,u=A.verify_archive(p,pin);self.assertEqual((n,r,u),(1,[],['omitted.csv']))
            (p.parent/'omitted.csv').write_bytes(b'local comparison')
            d,n,r,u=A.verify_archive(p,pin);self.assertEqual((n,r,u),(1,['omitted.csv'],[]))
            (p.parent/'omitted.csv').write_bytes(b'wrong')
            with self.assertRaises(ValueError):A.verify_archive(p,pin)
    def test_result_discovery(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);p,pin=self.make_archive(root,'Step03A')
            wrong=root/'Data';wrong.mkdir();(wrong/p.name).write_bytes(p.read_bytes())
            by,e=A.candidates(root,{'Step03A':pin});self.assertEqual(by['Step03A'],[p])
            p.write_bytes(b'wrong')
            with self.assertRaises(ValueError):A.verify_archive(p,pin)
    def test_index(self):
        with self.assertRaises(ValueError):A.unique_index([{'a':'1'},{'a':'1'}],('a',))
    def test_counter(self):
        from collections import Counter
        self.assertEqual(Counter(A.MODULES),Counter([k for k,n in A.MODULES.items() for i in range(n)]))
if __name__=='__main__':unittest.main(verbosity=2)
