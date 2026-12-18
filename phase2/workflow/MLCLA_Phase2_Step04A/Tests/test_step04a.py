import csv, io, json, pathlib, sys, tempfile, unittest, zipfile
sys.dont_write_bytecode=True
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04A as m
class Tests(unittest.TestCase):
 def test_archive(self):
  m.verify_archives();ls,ts,es=m.graph_audit();self.assertEqual([x['unique_edges'] for x in ls],[138838,3886,42629]);self.assertEqual([x['edges_with_numeric_weight'] for x in ls],[0,360,42629]);self.assertEqual(sum(r['count'] for r in ts if r['layer']=='miRNA' and r['identifier_pattern'].startswith('hsa_')),264);self.assertEqual(next(r['count'] for r in es if r['layer']=='miRNA' and r['endpoint_pattern']=='one_hsa_prefix'),3886)
 def test_source_scan(self):
  with tempfile.TemporaryDirectory() as d:
   p=pathlib.Path(d);(p/'GSE38974').mkdir();(p/'GSE38974'/'expression.csv').write_text('gene,GSM123456,SENSITIVE_SUBJECT\nABC,0,1\n');(p/'GSE38974'/'sample_metadata.csv').write_text('sample_id,condition,smoking\nSECRET,case,yes\n');(p/'GSE38974'/'passwords.csv').write_text('password\n123');(p/'GSE38974'/'rebuild.py').write_text('raise RuntimeError("never execute")')
   with zipfile.ZipFile(p/'raw_sources.zip','w') as z:
    z.writestr('TCGA-LUAD/TCGA-LUAD_mRNA_expression_CPM_log2_with_symbols.csv','gene_symbol,TCGA-AA-1234\nABC,2\n');z.writestr('GSE19804/phenotype.tsv','sample_id\tcondition\nX\tnormal');z.writestr('another.zip','not a zip')
   before={str(f):m.sha_file(f) for f in p.rglob('*') if f.is_file()};results,local,counts,issues,matched=m.scan(p);self.assertEqual(len(results),5);self.assertEqual(counts['nested_archives_not_scanned'],1);self.assertEqual(len(issues),0);self.assertEqual(matched['TCGA-LUAD_mRNA_expression_CPM_log2_with_symbols.csv'][0][1],'DIFFERENT_BYTES');self.assertEqual(len(local),len(results));self.assertNotIn('SENSITIVE_SUBJECT',json.dumps(results));self.assertNotIn('GSM123456',json.dumps(results));self.assertNotIn('SECRET',json.dumps(results));self.assertEqual(before,{str(f):m.sha_file(f) for f in p.rglob('*') if f.is_file()})
 def test_names_and_headers(self):
  self.assertEqual(m.kind('MIR99AHG'),'other_identifier');self.assertEqual(m.kind('hsa-miR-21*'),'hsa_legacy_star');self.assertEqual(m.kind('hsa-miR-21/mmu-miR-21'),'hsa_composite');self.assertEqual(m.kind('1-Mar'),'date_like');self.assertEqual(m.header_info(io.BytesIO(b'gene,TCGA-AA-1234\nA,7\n'),'.csv'),('preview_only',2,'gene'));self.assertNotIn('TCGA-AA-1234',m.safe_name('TCGA-AA-1234.csv'))
if __name__=='__main__':unittest.main(verbosity=2)
