import csv, io, json, pathlib, sys, tempfile, unittest, zipfile, hashlib, gzip
sys.dont_write_bytecode=True
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04B as m
class Tests(unittest.TestCase):
 def test_pins(self):self.assertEqual(len(m.pin_inputs()),132)
 def test_matrix(self):
  txt='gene_id,gene_symbol,TCGA-AA-1234-01A,TCGA-AA-1234-11A,TCGA-BB-1234,TCGA-AA-1234-01A\nENSG1,A,1,2,-3,1\nENSG1,A,1,NA,3,x\nENSG2,B,4,5,6,7\n'
  st,ids,patients=m.read_matrix(io.StringIO(txt));self.assertEqual(st['features'],3);self.assertEqual(st['candidate_sample_columns'],4);self.assertEqual(st['duplicate_candidate_headers'],1);self.assertEqual(st['duplicate_feature_ids'],1);self.assertEqual(st['tcga_patients_with_both_01_11'],1);self.assertEqual(st['negative_preview_n'],1);self.assertEqual(st['nonnumeric_preview_n'],1);self.assertEqual(st['missing_preview_n'],1);self.assertEqual(len(patients),2)
 def test_geo(self):
  geo='!Sample_title\t"title_A"\t"title_B"\n!Sample_geo_accession\t"GSM123"\t"GSM456"\n!Sample_characteristics_ch1\t"disease state: COPD"\t"disease state: control"\n!Sample_characteristics_ch1\t"subject id: A"\t"subject id: B"\n!series_matrix_table_begin\n"ID_REF"\t"GSM123"\t"GSM456"\n"xyz"\t1.2\t3.4\n!series_matrix_table_end\n'
  mat,ids,p,obs,aset,gmap,subj,acc,title,gvec=m.geo_audit(io.StringIO(geo),'GSE38974');self.assertEqual(obs['identified_case'],1);self.assertEqual(obs['identified_control'],1);self.assertEqual(obs['matrix_headers_matching_GSM'],2);self.assertEqual(obs['subject_fields'],'subject_id');self.assertTrue(mat['geo_table_end_present']);self.assertEqual(mat['features'],1);self.assertEqual(m.unique_link(subj['subject_id'],acc)[0],{'a':'gsm123','b':'gsm456'});self.assertNotIn('GSM123',json.dumps(obs));self.assertEqual(m.group('smoker','GSE38974'),'unknown')
 def test_meta(self):
  txt='sample_id,patient_id,group\nTCGA-AA-1234-01A,TCGA-AA-1234,Tumor\nTCGA-AA-1234-11A,TCGA-AA-1234,Solid Tissue Normal\n';rows,index,pairs=m.metadata_audit(io.StringIO(txt),'TCGA-LUAD');self.assertEqual(rows[0]['identified_tumor'],1);self.assertEqual(rows[0]['identified_normal'],1);self.assertEqual(rows[1]['conflicting_group'],1);self.assertEqual(rows[0]['tcga_patient_both_groups_or_types'],1);self.assertNotIn('TCGA-AA-1234',json.dumps(rows));self.assertEqual(m.group('non-COPD','GSE38974'),'control')
 def test_zip_reader(self):
  with tempfile.TemporaryDirectory() as d:
   p=pathlib.Path(d).resolve();rec={'relative_path':'source.zip','zip_member':'x.tsv.gz'}
   with zipfile.ZipFile(p/'source.zip','w') as z:z.writestr(rec['zip_member'],gzip.compress(b'gene_id\tGSM123\nA\t3\n'))
   with m.text_open(p,rec,'x.tsv.gz') as t:st,ids,patients=m.read_matrix(t)
   self.assertEqual(st['features'],1);self.assertEqual(ids,{'gsm123'})
if __name__=='__main__':unittest.main(verbosity=2)
