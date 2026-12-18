"""Exercise the complete reporting pipeline using artificial files, not research data."""
import argparse, csv, hashlib, io, json, pathlib, sys, tempfile, unittest, zipfile
from unittest.mock import patch
sys.dont_write_bytecode=True
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04B as m
class Integration(unittest.TestCase):
 def test_end_to_end(self):
  with tempfile.TemporaryDirectory() as d:
   root=pathlib.Path(d);source=root/'source';source.mkdir();package=root/'package';package.mkdir()
   entries=[];idx={}
   def add(n,data,ds,mod,kind,gen):
    p=source/n;p.write_text(data,encoding='utf-8');cid='C'+hashlib.sha256((n+'/').encode()).hexdigest()[:16];idx[cid]=dict(relative_path=n,zip_member='');entries.append(dict(candidate_id=cid,filename=n,bytes=p.stat().st_size,dataset=ds,modality=mod,kind=kind,generation=gen,expected_sha256=''))
   geo=lambda a,b:'!Sample_geo_accession\t'+a+'\t'+b+'\n!Sample_title\tprivateTitle1\tprivateTitle2\n!Sample_characteristics_ch1\t"subject id: hiddenSubject1"\t"subject id: hiddenSubject2"\n!Sample_characteristics_ch1\t"disease state: COPD"\t"disease state: control"\n!series_matrix_table_begin\nID_REF\t'+a+'\t'+b+'\nx\t1\t2\n!series_matrix_table_end\n'
   add('mRNA.geo.txt',geo('GSM123456','GSM123457'),'GSE38974','mRNA','geo_series','source');add('mirna.geo.txt',geo('GSM223456','GSM223457'),'GSE38974','miRNA','geo_series','source');add('v1.csv','gene,GSM123456,GSM123457\nA,2,3\n','GSE38974','mRNA','matrix','historical');add('v2.csv','gene,GSM123456,GSM123457\nA,2,3\n','GSE38974','mRNA','matrix','historical');add('map.csv','left,right\nGSM123456,GSM223456\nGSM123457,GSM223457\n','GSE38974','both','suggested_pairs','unverified');add('meta.csv','sample_id,group\nGSM123456,COPD\nGSM123457,control\n','GSE38974','mRNA','metadata','historical')
   before={p.name:m.sha(p) for p in source.iterdir()}
   with patch.object(m,'ROOT',package),patch.object(m,'pin_inputs',return_value=entries),patch.object(m,'load_index',return_value=(source,idx)):
    m.run(argparse.Namespace(step04a=str(root)))
   review=next(package.rglob('Step04B_review_bundle.zip'))
   with zipfile.ZipFile(review) as z:
    s=json.loads(z.read('summary.json'));self.assertEqual(s['review_errors'],0);self.assertEqual(s['duplicate_occurrences'],1);self.assertEqual(s['matrix_audits'],3);self.assertGreater(s['copd_subject_link_candidates'],0);self.assertGreater(s['copd_suggested_mapping_checks'],0)
    for n,h in json.loads(z.read('output_sha256.json')).items():self.assertEqual(hashlib.sha256(z.read(n)).hexdigest(),h)
    for n in z.namelist():
     b=z.read(n);self.assertNotIn(b'GSM123456',b);self.assertNotIn(b'privateTitle1',b);self.assertNotIn(b'hiddenSubject1',b)
   self.assertEqual(before,{p.name:m.sha(p) for p in source.iterdir()})
if __name__=='__main__':unittest.main(verbosity=2)
