import argparse,csv,hashlib,io,json,sys,tempfile,unittest,zipfile
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
sys.path.insert(0,str(Path(__file__).resolve().parent))
import MLCLA_P2_Step04E as e
from test_step04e import HGNC,gff
class Integration(unittest.TestCase):
 def test_full_fixture(self):
  with tempfile.TemporaryDirectory() as tmp:
   root=Path(tmp);source=root/'source';source.mkdir();local=root/'local';local.mkdir();package=root/'package';package.mkdir();(package/'Data').mkdir();refs=package/'References';refs.mkdir()
   (package/'Data'/'Step04D_local_review.zip').write_bytes((e.ROOT/'Data'/'Step04D_local_review.zip').read_bytes())
   (refs/'hgnc_complete_set.txt').write_text(HGNC)
   for v in [21,22]:(refs/f'miRBase_v{v}_hsa.gff3').write_text(gff(v))
   ids={'COPD_mRNA':'1','COPD_miRNA':'2','LUAD_mRNA':'ENSG0001.1','LUAD_miRNA':'hsa-mir-1','GSE32863':'probe','GSE19804':'probe','GSE76925':'probe','GSE57148':'AAA'}
   for scope,n in e.A.STAGED.items():(local/n).write_text('feature_id\tPRIVATE_ALIAS\n'+ids[scope]+'\t3\n')
   plan={};idx={};audit={}
   def add(n,text,k=None,role=None):
    p=source/n;p.write_text(text,encoding='utf-8');cid=k or 'C'+hashlib.sha256((n+'/').encode()).hexdigest()[:16]
    idx[cid]={'relative_path':n,'zip_member':''};r={'candidate_id':cid,'filename':n,'sha256':e.B.sha(p)}
    if role:plan[role]=r
    else:audit[cid]=r
   def geo(x):return '!series_matrix_table_begin\nID_REF\tGSM123456\n'+x+'\t5\n!series_matrix_table_end\n'
   for scope,role in e.A.EXT.items():add(role+'.txt',geo(ids[scope]) if scope!='GSE57148' else 'gene\tPRIVATE_ALIAS\nAAA\t5\n',role=role)
   rawrow=['1','3','2','p','p','FALSE','','','1','AAA']+['']*11+['1']
   add('GPL4133-tbl-1.txt','\t'.join(rawrow)+'\n',e.PLATFORMS['COPD_mRNA'])
   add('historical.csv','probe,gene_symbol\n1,AAA\n','C41971d56a83d3b2a')
   add('GPL7723_family.soft','^PLATFORM = GPL7723\n!platform_table_begin\nID\tmiRNA_ID_LIST\tAccession\n2\thsa-miR-1-3p\tMIMAT0002\n!platform_table_end\n',e.PLATFORMS['COPD_miRNA'])
   for scope in ['GSE32863','GSE19804','GSE76925']:add(scope+'.txt','ID\tGene Symbol\tGene ID\nprobe\tAAA\t1\n',e.PLATFORMS[scope])
   profiles={scope:{'unique_features':1} for scope in ids}
   before={p.name:e.B.sha(p) for p in source.iterdir()}
   gh=e.parse_hgnc;gf=e.parse_gff;gp=e.gpl4133_parse
   with patch.object(e,'ROOT',package),patch.object(e,'reviewed',return_value=(audit,profiles,5)),patch.object(e.A,'verify_stage',return_value=(local,4)),patch.object(e.B,'load_index',return_value=(source,idx)),patch.object(e.C,'read_plan',return_value=plan),patch.object(e,'parse_hgnc',side_effect=lambda p,minimum=30000:gh(p,minimum=2)),patch.object(e,'parse_gff',side_effect=lambda p,v,minimum=1000:gf(p,v,minimum=2)),patch.object(e,'gpl4133_parse',side_effect=lambda t,ids:gp(t,ids,True)):
    e.run(argparse.Namespace(step04a=str(root),step04c=str(root),step04d=str(root),reference_dir=str(refs),offline=True))
   with zipfile.ZipFile(next(package.rglob('Step04E_review_bundle.zip'))) as z:
    s=json.loads(z.read('summary.json'));self.assertEqual(s['feature_sets_mapped'],8);self.assertEqual(s['miRNA_locus_correspondence']['candidate_links'],1)
    mp=list(csv.DictReader(io.StringIO(z.read('mapping_summary.csv').decode('utf-8-sig'))));self.assertTrue(all(int(x['mapped_features'])==1 for x in mp))
    for n,h in json.loads(z.read('output_sha256.json')).items():self.assertEqual(hashlib.sha256(z.read(n)).hexdigest(),h)
    for n in z.namelist():self.assertNotIn('LOCAL_ONLY',n);self.assertNotIn(b'PRIVATE_ALIAS',z.read(n));self.assertNotIn(b'GSM123456',z.read(n))
   self.assertEqual(before,{p.name:e.B.sha(p) for p in source.iterdir()})
if __name__=='__main__':unittest.main(verbosity=2)
