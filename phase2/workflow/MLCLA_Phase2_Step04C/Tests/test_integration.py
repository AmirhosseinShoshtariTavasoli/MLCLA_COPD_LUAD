import argparse,csv,hashlib,io,json,pathlib,sys,tempfile,unittest,zipfile
from unittest.mock import patch
sys.dont_write_bytecode=True
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04C as m
class Integration(unittest.TestCase):
 def test_full_fixture(self):
  with tempfile.TemporaryDirectory() as d:
   root=pathlib.Path(d);source=root/'source';source.mkdir();package=root/'package';package.mkdir();plan={};idx={}
   def add(role,text):
    n=role+'.txt';p=source/n;p.write_text(text,encoding='utf-8');cid='C'+hashlib.sha256((n+'/').encode()).hexdigest()[:16];idx[cid]={'relative_path':n,'zip_member':''};plan[role]={'candidate_id':cid,'filename':n,'sha256':m.prev.sha(p),'expected_bytes':str(p.stat().st_size)}
   def geo(ac,tt,cc,vals=True):
    line=lambda a,x:'\t'.join([a]+['"'+s+'"' for s in x])+'\n';s=line('!Sample_geo_accession',ac)+line('!Sample_title',tt)+''.join(line('!Sample_characteristics_ch1',x) for x in cc)+ '!series_matrix_table_begin\n'+line('ID_REF',ac)
    if vals:s+='probe1\t'+'\t'.join(['1.25']*len(ac))+'\n'
    return s+'!series_matrix_table_end\n'
   add('copd_mrna',geo(['GSM123456','GSM123457'],['COPD [999_mRNA]','Normal/Smoker [100_mRNA]'],[['diagnosis: COPD','diagnosis: Normal']]))
   add('copd_mirna',geo(['GSM223456','GSM223457'],['Normal/Smoker [100_miRNA]','COPD [999_miRNA]'],[['diagnosis: Normal','diagnosis: COPD']]))
   add('old_copd_map','mirna,mrna\nGSM223456,GSM123457\nGSM223457,GSM123456\n')
   sample='TCGA-AA-1234-01A';patient='TCGA-AA-1234';u='aaaaaaaa-aaaa-aaaa-aaaa-aaaaaaaaaaaa';v='bbbbbbbb-bbbb-bbbb-bbbb-bbbbbbbbbbbb'
   for mod,uuid in [('mrna',u),('mirna',v)]:
    add('luad_'+mod+'_counts','gene\t'+sample+'\nABC\t3\nDEF\t4\n');add('luad_'+mod+'_pheno','sample\tgroup\n'+sample+'\tTumor\n');add('expanded_'+mod,'gene\t'+patient+'\nABC\t4\n');add('expanded_'+mod+'_manifest','patient_id,file_id\n'+patient+','+uuid+'\n');add('gdc_'+mod,'id\tcases.0.submitter_id\tcases.0.samples.0.sample_type\n'+uuid+'\t'+patient+'\tPrimary Tumor\n')
   add('gse32863',geo(['GSM328630','GSM328631'],['Adjacent non-tumor lung tissue 05L1_N (expression)','Lung adenocarcinoma 05L1_T (expression)'],[['subject: test1','subject: test1']]))
   add('gse19804',geo(['GSM198040','GSM198041'],['Lung Cancer 2T','Lung Normal 2N'],[]));add('gse76925',geo(['GSM769250','GSM769251'],['case1','control2'],[['copd: case','copd: control']]))
   add('gse57148_meta',geo(['GSM571480','GSM571481'],['Normal lung tissue 1017-NOR','COPD lung tissue 2020-COPD'],[['disease state: Normal','disease state: COPD']],False));add('gse57148_fpkm','gene\t1017-NOR\t2020-COPD\nABC\t1.2\t3.4\n')
   before={p.name:m.prev.sha(p) for p in source.iterdir()}
   with patch.object(m,'ROOT',package),patch.object(m,'read_plan',return_value=plan),patch.object(m.prev,'load_index',return_value=(source,idx)):m.run(argparse.Namespace(step04a=str(root)))
   review=next(package.rglob('Step04C_review_bundle.zip'))
   with zipfile.ZipFile(review) as z:
    s=json.loads(z.read('summary.json'));self.assertEqual(s['sources_verified'],18);self.assertEqual(s['copd_subject_matches'],2);self.assertEqual(s['historical_luad_primary_matches'],1);self.assertEqual(s['full_discovery_matrix_qc_pass'],4);self.assertTrue(s['external_fpkm_all_columns_linked']);self.assertEqual(json.loads(z.read('expanded_luad_summary.json'))['patients_with_unique_primary_file_evidence_in_both_modalities'],1)
    for n,h in json.loads(z.read('output_sha256.json')).items():self.assertEqual(hashlib.sha256(z.read(n)).hexdigest(),h)
    for n in z.namelist():
     self.assertNotIn('LOCAL_ONLY',n);self.assertNotIn(b'GSM123456',z.read(n));self.assertNotIn(b'TCGA-AA-1234',z.read(n))
   self.assertEqual(before,{p.name:m.prev.sha(p) for p in source.iterdir()})
if __name__=='__main__':unittest.main(verbosity=2)
