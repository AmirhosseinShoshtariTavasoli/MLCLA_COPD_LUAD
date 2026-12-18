import sys,unittest,io,tempfile,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04E as e
HGNC='hgnc_id\tsymbol\tstatus\talias_symbol\tprev_symbol\tentrez_id\tensembl_gene_id\tlocus_group\tlocus_type\nHGNC:1\tAAA\tApproved\tOLD|BBB\tPREV\t1\tENSG0001\tprotein-coding gene\tgene with protein product\nHGNC:2\tBBB\tApproved\tOLD\t\t2\tENSG0002\tnon-coding RNA\tRNA, long non-coding\n'
def gff(v):
 return f'##gff-version 3\n# microRNAs: miRBase v{v}\nchr1\t.\tmiRNA_primary_transcript\t10\t40\t.\t+\t.\tID=MI0001;Alias=MI0001;Name=hsa-mir-1\nchr1\t.\tmiRNA_primary_transcript\t100\t130\t.\t+\t.\tID=MI0002;Alias=MI0002;Name=hsa-mir-2\nchr1\t.\tmiRNA\t12\t20\t.\t+\t.\tID=MIMAT0001;Alias=MIMAT0001;Name=hsa-miR-1-5p;Derives_from=MI0001\nchr1\t.\tmiRNA\t102\t110\t.\t+\t.\tID=MIMAT0001_1;Alias=MIMAT0001;Name=hsa-miR-1-5p;Derives_from=MI0002\nchr1\t.\tmiRNA\t23\t30\t.\t+\t.\tID=MIMAT0002;Alias=MIMAT0002;Name=hsa-miR-1-3p;Derives_from=MI0001\n'
class Tests(unittest.TestCase):
 def setUp(self):
  self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)
  p=self.root/'hgnc';p.write_text(HGNC);self.genes,self.idx=e.parse_hgnc(p,minimum=2)
  self.refs=[]
  for v in [21,22]:
   p=self.root/str(v);p.write_text(gff(v));self.refs.append(e.parse_gff(p,v,minimum=2))
 def tearDown(self):self.temp.cleanup()
 def map(self,symbols,entrez=set(),**kw):return e.candidate_gene('x',symbols,entrez,self.genes,self.idx,**kw)
 def test_ensembl_version(self):self.assertEqual(self.map(set(),ensembl='ENSG0001.13')['canonical_id'],'HGNC:1')
 def test_approved(self):self.assertEqual(self.map({'AAA'},{'1'})['canonical_id'],'HGNC:1')
 def test_conflict(self):self.assertEqual(self.map({'AAA'},{'2'})['status'],'symbol_entrez_conflict')
 def test_legacy_collision(self):self.assertEqual(self.map({'BBB'})['status'],'historical_symbol_collision');self.assertEqual(self.map({'BBB'},{'2'})['canonical_id'],'HGNC:2')
 def test_ambiguous_alias(self):self.assertEqual(self.map({'OLD'})['status'],'legacy_symbol_ambiguous')
 def test_unique_previous(self):self.assertEqual(self.map({'PREV'})['canonical_id'],'HGNC:1')
 def test_multi(self):self.assertEqual(self.map({'AAA','BBB'})['status'],'multiple_source_targets')
 def test_gpl_headerless(self):
  row=['1','3','2','p','p','FALSE','','','1','AAA']+['']*11+['1']
  a,m=e.gpl4133_parse(io.StringIO('\t'.join(row)+'\n'),['1'],True)
  self.assertEqual(m,'documented_headerless_layout');self.assertEqual(a['1'],({'AAA'},{'1'},False))
 def test_gff_duplicate_id(self):self.assertEqual(self.refs[0]['parents']['MIMAT0001'],{'MI0001','MI0002'})
 def test_mirna_multiparent(self):
  r=e.map_copd_mir('1',{'hsa-miR-1-5p'},{'MIMAT0001'},*self.refs)
  self.assertEqual(r['status'],'mapped');self.assertEqual(r['stable_unique_parent'],'')
 def test_mirna_distinct_measurements(self):
  r=e.map_copd_mir('2',{'hsa-miR-1-3p'},{'MIMAT0002'},*self.refs);t=e.map_luad_mir('hsa-mir-1',*self.refs)
  self.assertEqual(r['canonical_id'],'MIMAT0002');self.assertEqual(t['canonical_id'],'MI0001')
  self.assertEqual(len(e.links_between([r],[t])),1)
 def test_no_case_guess(self):self.assertEqual(e.map_luad_mir('hsa-miR-1',*self.refs)['status'],'v21_precursor_name_absent_or_ambiguous')
 def test_wrong_version(self):
  with self.assertRaises(ValueError):e.parse_gff(self.root/'21',22,minimum=2)
if __name__=='__main__':unittest.main(verbosity=2)
