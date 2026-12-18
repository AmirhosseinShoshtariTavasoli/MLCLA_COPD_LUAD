import sys,unittest,io,tempfile,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04F as f
def gene(x,g,group='protein-coding gene'):
 return dict(feature_id=x,canonical_id=g,status='mapped',approved_symbol=g,locus_group=group)
class Tests(unittest.TestCase):
 def test_matrix_read(self):
  ids,c,x=f.matrix_read(io.StringIO('!series_matrix_table_begin\nID_REF\tA\tB\nfoo\t1\t2\nbar\tNA\t5\n!series_matrix_table_end\n'),True)
  self.assertEqual(ids,['foo','bar']);self.assertTrue(np.isnan(x[1,0]))
 def test_duplicate_rows(self):
  with self.assertRaises(ValueError):f.matrix_read(io.StringIO('id\tA\nx\t2\nx\t3\n'))
 def test_count_scale(self):
  a=np.array([[5.,10.],[15.,10.]]);cpm,libs=f.count_scale(a);np.testing.assert_equal(libs,[20,20]);np.testing.assert_allclose(cpm.sum(axis=0),1e6)
 def test_invalid_count(self):
  with self.assertRaises(ValueError):f.count_scale(np.array([[.5,2.]]))
 def test_probe_aggregation(self):
  ids=['p1','p2','p3','p4'];x=np.array([[1.,2.,3.],[3.,4.,5.],[1.,2.,np.nan],[3.,2.,1.]])
  m={p:gene(p,'HGNC:1' if p!='p4' else 'HGNC:2') for p in ids}
  z,meta,missing=f.array_aggregate(x,ids,m,np.array([True,True,True]));np.testing.assert_equal(z[0],[2.,3.,4.]);self.assertEqual(missing,1);self.assertEqual(meta[0]['probe_concordance_pass'],1)
 def test_negative_probe_concordance(self):
  ids=['p1','p2'];m={p:gene(p,'HGNC:1') for p in ids};z,meta,_=f.array_aggregate(np.array([[1.,2.,3.],[3.,2.,1.]]),ids,m,np.ones(3,bool));self.assertEqual(meta[0]['probe_concordance_pass'],0)
 def test_primary_vs_broad(self):
  metas=[dict(locus_group='protein-coding gene',probe_concordance_pass=1),dict(locus_group='non-coding RNA',probe_concordance_pass=1),dict(locus_group='protein-coding gene',probe_concordance_pass=1)]
  z=np.array([[1,2,3],[2,4,8],[5,5,7]],float)
  p,b,c,v=f.eligible_masks(z,metas,np.array([True,True,False]),np.ones(3,bool),True);np.testing.assert_equal(p,[True,False,False]);np.testing.assert_equal(b,[True,True,False])
 def test_composition_scale(self):
  a=np.tile(np.array([[5.,10.,20.]]),(60,1));libs=a.sum(axis=0);norm,eff,k=f.composition_scale(a,libs);self.assertEqual(k,60);np.testing.assert_allclose(norm[:,0],norm[:,1]);np.testing.assert_allclose(norm[:,1],norm[:,2])
 def test_count_collision(self):
  ids=['a','b','c'];m={x:gene(x,'HGNC:1' if x!='c' else 'HGNC:2') for x in ids};v,meta,n=f.count_aggregate(np.array([[1.,2.],[3.,4.],[5.,6.]]),ids,m);self.assertEqual(n,2);np.testing.assert_equal(v,[[5.,6.]])
 def test_luad_filter_and_full_denominator(self):
  ids=['p','q','r'];m={'p':gene('p','HGNC:1'),'q':gene('q','HGNC:2'),'r':{'status':'unmapped'}}
  x=np.array([[10.,20.,30.],[0,1,0],[90.,80.,70.]])
  with tempfile.TemporaryDirectory() as d:
   r,p,b,path=f.prep('LUAD_mRNA',ids,['s1','s2','s3'],x,m,['tumor']*3,Path(d));self.assertEqual(p,{'HGNC:1'})
   with np.load(path,allow_pickle=False) as t:np.testing.assert_allclose(t['expression'][0],np.log2(1+1e6*x[0]/x.sum(axis=0)))
if __name__=='__main__':unittest.main(verbosity=2)
