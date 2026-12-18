import sys,unittest,io,tempfile,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04D as d
class Tests(unittest.TestCase):
 def test_geo_table(self):
  ids,stats=d.matrix_features(io.StringIO('!Series_title\tx\n!series_matrix_table_begin\nID_REF\tGSM1\na\t4\nb\t5\n!series_matrix_table_end\n'),True)
  self.assertEqual(ids,['a','b']);self.assertEqual(stats['sample_columns'],1)
 def test_gene_annotation(self):
  m,a,e,s,h=d.annotation_table(io.StringIO('ID\tGene Symbol\tGene ID\np1\tTP53\t7157\np2\tA /// B\t1 /// 2\np3\tTP53\t7157\np4\tA\t1\np4\tB\t2\n'),'platform_gene')
  rows,ct=d.evaluate(['p1','p2','p3','p4','x'],m,a,e,'COPD_mRNA','platform_gene')
  self.assertEqual(ct['single_symbol_candidate'],2);self.assertEqual(ct['multiple_targets'],2);self.assertEqual(ct['unmapped'],1);self.assertEqual(ct['targets_with_multiple_features'],1)
 def test_mirna_soft(self):
  txt='^PLATFORM = GPL7723\n!platform_table_begin\nID\tmiRNA_ID_LIST\tAccession\n1\thsa-miR-21\tMIMAT0000076\n2\thsa-miR-21/mmu-miR-21\tMIMAT0000076/MIMAT0000530\n3\tmmu-miR-21\tMIMAT0000530\n4\thsa-miR-22\tMI0000078\n!platform_table_end\n^SAMPLE = GSM1\n'
  m,a,e,s,h=d.annotation_table(io.StringIO(txt),'platform_mirna',True)
  r,c=d.evaluate(['1','2','3','4'],m,a,e,'COPD_miRNA','platform_mirna')
  self.assertEqual(c['single_human_label_mature_accession'],1);self.assertEqual(c['multiple_targets'],1);self.assertEqual(c['nonhuman_or_non_mirna_target'],1);self.assertEqual(c['human_label_accession_unverified'],1)
 def test_version_collision(self):
  rows,c=d.evaluate(['ENSG0001.2','ENSG0002.1','ENSG0009'],{'ENSG0001.1':{'A'},'ENSG0001.3':{'B'},'ENSG0002':{'C'}},{},{},'LUAD_mRNA','historical_gene')
  self.assertEqual(c['ambiguous_source_id'],1);self.assertEqual(c['version_stripped'],1);self.assertEqual(c['unmapped'],1)
 def test_schema_refuses_guess(self):
  with self.assertRaises(ValueError):d.annotation_table(io.StringIO('foo,bar\nx,y\n'),'historical_gene')
 def test_gse76925(self):
  r=[{'title':'cont7','accession':'GSM1','attrs':{'copd':{'cont'},'id':{'a'}}},{'title':'case1','accession':'GSM2','attrs':{'copd':{'case'},'id':{'b'}}},{'title':'cont1','accession':'GSM3','attrs':{'copd':{'case'},'id':{'c'}}}]
  self.assertEqual([x['group'] for x in d.gse76925(r)],['control','case','unknown'])
 def test_histology(self):
  r=[{'accession':'GSM1','attrs':{'histology':{'adenocarcinoma'}}},{'accession':'GSM2','attrs':{'diagnosis':{'lung cancer'}}}]
  self.assertEqual([a['histology_status'] for a in d.histology19804(r,[{'tumor':'GSM1'},{'tumor':'GSM2'}])],['adenocarcinoma','unverified'])
 def test_stage_bundle(self):
  s,q=d.verified_bundle(d.ROOT/'Data'/'Step04C_local_review.zip',d.PIN_C);self.assertEqual(s['copd_subject_matches'],25);self.assertEqual(len(q),4)
if __name__=='__main__':unittest.main(verbosity=2)
