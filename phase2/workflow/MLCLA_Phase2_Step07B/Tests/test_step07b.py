import sys,unittest,tempfile,gzip,zipfile,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step07B as S
import numpy as np
class Tests(unittest.TestCase):
    def test_geo_urls(self):
        self.assertTrue(S.source_url('GSE103174','matrix').endswith('/GSE103nnn/GSE103174/matrix/GSE103174_series_matrix.txt.gz'))
        self.assertTrue(S.source_url('GPL570','annotation').endswith('/GPLnnn/GPL570/annot/GPL570.annot.gz'))
    def test_pins(self):
        self.assertEqual(S.B.sha(S.A.__file__),S.PIN_SCRIPT)
        p=S.ROOT/'Data'/'Step07A_review_bundle.zip'
        self.assertEqual(S.B.sha(p),S.PIN)
        with zipfile.ZipFile(p) as z:
            m=json.loads(z.read('output_sha256.json'));self.assertEqual(len(m),8);self.assertTrue(all(S.B.digest(z.read(n))==h for n,h in m.items()))
    def test_annot_and_soft(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'p.gz'
            for soft in (False,True):
                with gzip.open(p,'wt',encoding='utf-8') as f:
                    if soft:f.write('^PLATFORM = GPL1\n!platform_table_begin\n')
                    else:f.write('#ID = probe\n')
                    f.write('ID\tGene Symbol\tGene ID\n')
                    for i in range(10001):f.write(f'p{i}\tSYM{i}\t{i+1}\n')
                    f.write('p1\tOTHER\t99\n')
                    if soft:f.write('!platform_table_end\n')
                mp,desc=S.read_platform(p,'GPL1',soft)
                self.assertEqual(len(mp),10001);self.assertEqual(mp['p1'],(set(),set()));self.assertEqual(desc['duplicate_probe_ids'],1)
                self.assertEqual(mp['p0'],({'1'},{'SYM0'}))
    def test_map_strict(self):
        p={'a':({'1'},{'A'}),'b':({'1','2'},{'A'}),'c':({'1'},{'B'}),'d':({'2'},{'B'}),'e':({'6'},set())}
        m,c=S.map_probes(p,{'1':'HGNC:1','2':'HGNC:2'},{'A':'HGNC:1','B':'HGNC:2'},{'HGNC:1'})
        self.assertEqual(m,{'a':'HGNC:1'});self.assertEqual(c['conflicting_approved_symbol'],1);self.assertEqual(c['outside_frozen_background'],1)
    def test_matrix_preprocessing(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'m.gz'
            with gzip.open(p,'wt',encoding='utf-8') as f:
                f.write('!Series_geo_accession\t"GSE1"\n!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"\n!Sample_platform_id\t"GPL1"\t"GPL1"\t"GPL1"\n!Sample_organism_ch1\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"\n!Sample_characteristics_ch1\t"disease: case"\t"disease: case"\t"disease: control"\n!series_matrix_table_begin\n"ID_REF"\t"GSM1"\t"GSM2"\t"GSM3"\n')
                f.write('a\t1\t2\t3\nb\t3\t4\t5\nc\t4\t4\t4\nd\tNaN\t2\t3\n')
                for i in range(10001):f.write(f'p{i}\t1\t2\t3\n')
                f.write('!series_matrix_table_end\n')
            ids,meta,x,pc,qc=S.read_matrix(p,'GSE1','GPL1',3,{'a':'HGNC:1','b':'HGNC:1','c':'HGNC:2','d':'HGNC:3'})
            self.assertEqual(list(x),['HGNC:1']);self.assertTrue(np.array_equal(x['HGNC:1'],[2,3,4]))
            self.assertEqual(pc['HGNC:1'],2);self.assertEqual(qc['constant_gene_all_arrays'],1);self.assertEqual(qc['mapped_probes_nonfinite'],1)
            lm,cm=S.metadata_table('GSE1',ids,meta)
            self.assertEqual(sorted((r['value'],r['arrays']) for r in cm if r['field']=='disease'),[('case',2),('control',1)])
    def test_sample_order_fails(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'m.gz'
            with gzip.open(p,'wt',encoding='utf-8') as f:f.write('!Series_geo_accession\tGSE1\n!Sample_geo_accession\tGSM2\tGSM1\n!series_matrix_table_begin\nID_REF\tGSM1\tGSM2\n')
            with self.assertRaises(ValueError):S.read_matrix(p,'GSE1','GPL1',2,{})
if __name__=='__main__':unittest.main(verbosity=2)
