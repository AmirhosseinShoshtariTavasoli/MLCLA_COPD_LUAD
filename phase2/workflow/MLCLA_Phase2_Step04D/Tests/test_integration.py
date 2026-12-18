import csv,hashlib,io,json,sys,tempfile,unittest,zipfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04D as d
class Integration(unittest.TestCase):
 def test_full_fixture(self):
  with tempfile.TemporaryDirectory() as tmp:
   root=Path(tmp);source=root/'source';source.mkdir();local=root/'local';local.mkdir();package=root/'package';package.mkdir();(package/'Data').mkdir()
   (package/'Data'/'Step04C_local_review.zip').write_bytes((d.ROOT/'Data'/'Step04C_local_review.zip').read_bytes())
   plan={};idx={};catalog=[]
   def add(n,text,role=None,annotation=False):
    p=source/n;p.write_text(text,encoding='utf-8');cid='C'+hashlib.sha256((n+'/').encode()).hexdigest()[:16]
    idx[cid]={'relative_path':n,'zip_member':''}
    if role:plan[role]={'candidate_id':cid,'filename':n,'sha256':d.B.sha(p)}
    if annotation:catalog.append({'candidate_id':cid,'filename':n})
   def geo(ac,tt,cc):
    line=lambda a,x:'\t'.join([a]+['"'+s+'"' for s in x])+'\n'
    return line('!Sample_geo_accession',ac)+line('!Sample_title',tt)+''.join(line('!Sample_characteristics_ch1',x) for x in cc)+'!series_matrix_table_begin\n'+line('ID_REF',ac)+'p1\t'+'\t'.join(['1.25']*len(ac))+'\n!series_matrix_table_end\n'
   for scope,n in d.STAGED.items():(local/n).write_text('feature_id\tPRIVATE_ALIAS\np1\t3\n')
   (local/'GSE57148_FPKM_column_links.csv').write_text('accession\nGSM999999\n')
   add('gse32863.txt',geo(['GSM123456','GSM123457'],['N','T'],[]),'gse32863')
   ac=[f'GSM{i+900000}' for i in range(120)];tt=[f'Lung {g} {j}{s}' for j in range(1,61) for g,s in [('Cancer','T'),('Normal','N')]]
   add('gse19804.txt',geo(ac,tt,[['histology: adenocarcinoma']*120]),'gse19804')
   add('gse76925.txt',geo(['GSM769251','GSM769252'],['case1','cont1'],[['copd: case','copd: cont'],['id: 55','id: 66']]),'gse76925')
   add('fpkm.txt','gene\tPRIVATE_ALIAS\np1\t5\n','gse57148_fpkm')
   add('GPL4133-tbl-1.txt','ID\tGene Symbol\np1\tTP53\n',annotation=True)
   add('GPL7723-tbl-1.txt','ID\tmiRNA_ID_LIST\tAccession\np1\thsa-miR-21\tMIMAT0000076\n',annotation=True)
   inv=root/'catalog.zip';buf=io.StringIO();w=csv.DictWriter(buf,fieldnames=['candidate_id','filename']);w.writeheader();w.writerows(catalog)
   with zipfile.ZipFile(inv,'w') as z:z.writestr('candidates.csv',buf.getvalue())
   before={p.name:d.B.sha(p) for p in source.iterdir()}
   with patch.object(d,'ROOT',package),patch.object(d,'verify_stage',return_value=(local,4)),patch.object(d.B,'load_index',return_value=(source,idx)),patch.object(d.B,'INVENTORY',inv),patch.dict(d.B.PINS,{inv:'fixture'}),patch.object(d.C,'read_plan',return_value=plan),patch.object(sys,'argv',['test','--step04a',str(root),'--step04c',str(root)]):d.main()
   with zipfile.ZipFile(next(package.rglob('Step04D_review_bundle.zip'))) as z:
    s=json.loads(z.read('summary.json'));self.assertEqual(s['feature_sets_audited'],8);self.assertEqual(s['annotation_tables_audited'],2);self.assertTrue(s['external_eligibility']['GSE76925']['all_resolved']);self.assertEqual(s['external_eligibility']['GSE19804']['adenocarcinoma'],60)
    for n,h in json.loads(z.read('output_sha256.json')).items():self.assertEqual(hashlib.sha256(z.read(n)).hexdigest(),h)
    for n in z.namelist():self.assertNotIn('LOCAL_ONLY',n);self.assertNotIn(b'PRIVATE_ALIAS',z.read(n));self.assertNotIn(b'GSM123456',z.read(n))
   self.assertEqual(before,{p.name:d.B.sha(p) for p in source.iterdir()})
if __name__=='__main__':unittest.main(verbosity=2)
