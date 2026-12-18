import csv,io,pathlib,sys,tempfile,unittest
sys.dont_write_bytecode=True
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04C as m
class Tests(unittest.TestCase):
 def test_pins(self):self.assertEqual(len(m.read_plan()),18)
 def test_copd(self):
  def r(a,sub,mod,g):return {'accession':a,'title':('COPD' if g=='case' else 'Normal/Smoker')+f' [{sub}_{mod}]','attrs':{'diagnosis':{'copd' if g=='case' else 'normal'}}}
  a=[r('GSM1','100','mRNA','case'),r('GSM2','101','mRNA','control'),r('GSM3','102','mRNA','case')];b=[r('GSM4','101','miRNA','control'),r('GSM5','100','miRNA','case'),r('GSM6','999','miRNA','case')];pairs,c=m.resolve_copd(a,b);self.assertEqual(len(pairs),2);self.assertEqual(pairs[0]['mrna'],'GSM1');self.assertEqual(pairs[0]['mirna'],'GSM5');self.assertEqual(c['unmatched_subject'],2)
  b.append(r('GSM7','100','miRNA','case'));self.assertEqual(len(m.resolve_copd(a,b)[0]),1)
 def test_geo_metadata(self):
  t=io.StringIO('!Sample_geo_accession\tGSM1\tGSM2\n!Sample_title\t"COPD [5_mRNA]"\t"Normal/Smoker [2_mRNA]"\n!Sample_characteristics_ch1\t"diagnosis: COPD"\t"diagnosis: Normal"\n!series_matrix_table_begin\nID_REF\tGSM1\tGSM2\nabc\t2\t3\n!series_matrix_table_end\n');r,h=m.geo_metadata(t);self.assertEqual(m.copd_subject(r[0],'mRNA'),(('5','case'),'ok'));self.assertEqual(h[1:],['GSM1','GSM2'])
 def test_external(self):
  rr=[{'accession':'GSM1','title':'Lung adenocarcinoma 05L1_T (expression)','attrs':{'subject':{'a'}}},{'accession':'GSM2','title':'Adjacent non-tumor lung tissue 05L1_N (expression)','attrs':{'subject':{'a'}}},{'accession':'GSM3','title':'Adjacent non-tumor lung tissue 05L2_N (expression)','attrs':{'subject':{'b'}}}];cl,p,st=m.paired_external(rr,'GSE32863');self.assertEqual(st['paired_tumor_normal'],1);self.assertEqual(st['unpaired_or_ambiguous_subjects'],1)
  r=[{'accession':'GSM4','title':'Lung Cancer 2T','attrs':{}},{'accession':'GSM5','title':'Lung Normal 2N','attrs':{}}];self.assertEqual(m.paired_external(r,'GSE19804')[2]['paired_tumor_normal'],1)
  r=[{'accession':'GSM5','title':'case63','attrs':{'copd':{'case'},'id':{'2'}}}];self.assertEqual(m.paired_external(r,'GSE76925')[2]['case'],1)
  r=[{'title':'Normal lung tissue 1017-NOR','accession':'GSM1','status':'ok','group':'control'}];self.assertEqual(m.fpkm_links(['gene','X1017.NOR'],r)[0][0]['accession'],'GSM1')
 def test_tcga(self):
  a=['gene','TCGA-AA-1234-01A','TCGA-BB-1234-01A','TCGA-CC-1234-01A'];b=['mirna','TCGA-AA-1234-01A','TCGA-BB-1234-01A','TCGA-BB-1234-01A','TCGA-CC-1234-01B'];mg={m.prev.id_norm(x):{'tumor'} for x in a[1:]};ig={m.prev.id_norm(x):{'tumor'} for x in b[1:]};p,ma,ia,as_,bs,d=m.resolve_tcga(a,b,mg,ig);self.assertEqual(len(p),1);self.assertEqual(bs['ambiguous_patient_type_groups'],1);self.assertEqual(d,1)
 def test_lineage(self):
  u='aaaaaaaa-aaaa-aaaa-aaaa-aaaaaaaaaaaa';v='bbbbbbbb-bbbb-bbbb-bbbb-bbbbbbbbbbbb';p='TCGA-AA-1234';q='TCGA-BB-1234';man=[{'file_uuid':u,'patient_id':p},{'source_path':v+'/file','patient_id':q}];gdc=[{'id':u,'cases_0_submitter_id':p,'cases_0_samples_0_sample_type':'Primary Tumor'},{'id':v,'cases_0_submitter_id':q,'cases_0_samples_0_sample_type':'Solid Tissue Normal'}];stats,ok=m.lineage(man,gdc,['gene',p,q]);self.assertEqual(ok,{p});self.assertEqual(stats['manifest_rows_primary_verified'],1)
 def test_qc(self):
  with tempfile.TemporaryDirectory() as d:
   p=pathlib.Path(d)/'data.tsv';s=m.qc_write(iter([['a','1','2'],['b','3','4']]),['gene','s1','s2'],[(2,'P1')],p,'counts');self.assertEqual(s['full_numeric_qc_pass'],1);self.assertEqual(p.read_text().splitlines(),['feature_id\tP1','a\t2','b\t4']);s=m.qc_write(iter([['a','-1','2.3']]),['gene','s1','s2'],[(2,'P1')],p,'counts');self.assertEqual(s['full_numeric_qc_pass'],0)
if __name__=='__main__':unittest.main(verbosity=2)
