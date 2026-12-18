import argparse,csv,hashlib,io,json,sys,tempfile,unittest,zipfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step04F as f
class Integration(unittest.TestCase):
 def test_full_fixture(self):
  with tempfile.TemporaryDirectory() as tmp:
   root=Path(tmp);source=root/'source';source.mkdir();local=root/'local';local.mkdir();elocal=root/'elocal';elocal.mkdir();package=root/'package';package.mkdir();(package/'Data').mkdir()
   (package/'Data'/'Step04E_local_review.zip').write_bytes((f.ROOT/'Data'/'Step04E_local_review.zip').read_bytes())
   ids={'COPD_mRNA':'p1','COPD_miRNA':'p2','LUAD_mRNA':'ENSG001','LUAD_miRNA':'hsa-mir-1','GSE32863':'probe','GSE76925':'probe','GSE57148':'AAA'}
   canon={'COPD_mRNA':'HGNC:1','COPD_miRNA':'MIMAT0001','LUAD_mRNA':'HGNC:1','LUAD_miRNA':'MI0001','GSE32863':'HGNC:1','GSE76925':'HGNC:1','GSE57148':'HGNC:1'}
   report={};plan={};idx={}
   def put_csv(p,rows):
    with p.open('w',newline='') as h:w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
   copd=[dict(analysis_subject=f'PRIVATE_COPD_{i}',group='case' if i<17 else 'control') for i in range(25)]
   luad=[dict(analysis_subject=f'PRIVATE_LUAD_{i}',group='tumor') for i in range(117)]
   put_csv(local/'copd_subject_map.csv',copd);put_csv(local/'luad_historical_tumor_subject_map.csv',luad)
   for scope,n in f.A.STAGED.items():
    sm=copd if scope.startswith('COPD') else luad
    names=[r['analysis_subject'] for r in sm];vals=[str(i+10) for i in range(len(names))]
    # A second unmapped row keeps count-sum CPM from being constant.
    (local/n).write_text('feature_id\t'+'\t'.join(names)+'\n'+ids[scope]+'\t'+'\t'.join(vals)+'\nunmapped\t'+'\t'.join(['100']*len(names))+'\n')
   def add(n,text,role):
    p=source/n;p.write_text(text,encoding='utf-8');cid='C'+hashlib.sha256((n+'/').encode()).hexdigest()[:16]
    idx[cid]={'relative_path':n,'zip_member':''};plan[role]={'candidate_id':cid,'filename':n,'sha256':f.B.sha(p)}
   def geo(ac,tt,cc,feature,rows=True):
    line=lambda a,x:'\t'.join([a]+['"'+s+'"' for s in x])+'\n'
    s=line('!Sample_geo_accession',ac)+line('!Sample_title',tt)+''.join(line('!Sample_characteristics_ch1',x) for x in cc)+'!series_matrix_table_begin\n'+line('ID_REF',ac)
    if rows:s+=feature+'\t'+'\t'.join(str(i+1) for i in range(len(ac)))+'\n'
    return s+'!series_matrix_table_end\n'
   ac=[f'GSM{i+328630}' for i in range(114)];tt=[f'{g} S{i}_{s} (expression)' for i in range(57) for g,s in [('Lung adenocarcinoma','T'),('Adjacent non-tumor lung tissue','N')]]
   add('gse32863.txt',geo(ac,tt,[],'probe'),'gse32863')
   ac=[f'GSM{i+769250}' for i in range(151)];tt=[f'case{i}' if i<111 else f'cont{i}' for i in range(151)]
   add('gse76925.txt',geo(ac,tt,[['copd: '+('case' if i<111 else 'cont') for i in range(151)],['id: '+str(i) for i in range(151)]],'probe'),'gse76925')
   ac=[f'GSM{i+571480}' for i in range(186)];codes=[f'{1000+i}-COPD' if i<95 else f'{1000+i}-NOR' for i in range(186)]
   tt=['COPD lung tissue '+c if i<95 else 'Normal lung tissue '+c for i,c in enumerate(codes)]
   add('gse57148_meta.txt',geo(ac,tt,[['disease state: '+('COPD' if i<95 else 'Normal') for i in range(186)]],'AAA',False),'gse57148_meta')
   add('gse57148_fpkm.txt','gene\t'+'\t'.join(codes+['unknownA','unknownB','unknownC'])+'\nAAA\t'+'\t'.join(str(i+1) for i in range(189))+'\n','gse57148_fpkm')
   for s,x in ids.items():
    isgene=s.endswith('mRNA') or s.startswith('GSE')
    rr=[dict(feature_id=x,canonical_id=canon[s],status='mapped',approved_symbol='AAA' if isgene else '',reference_name='' if isgene else 'mir',locus_group='protein-coding gene' if isgene else '')]
    if s in f.A.STAGED:rr.append(dict(feature_id='unmapped',canonical_id='',status='unmapped',approved_symbol='',reference_name='',locus_group=''))
    put_csv(elocal/(s+'_canonical_map.csv'),rr)
    report[s]=dict(features=len(rr),mapped_features=1,unique_canonical_ids=1,canonical_ids_with_multiple_features=0,protein_coding_unique_ids=int(isgene))
   put_csv(elocal/'mature_precursor_locus_correspondence.csv',[dict(copd_mature_accession='MIMAT0001',luad_precursor_accession='MI0001',copd_probe='p2',luad_feature='hsa-mir-1',correspondence='stable_unique_parent_locus_not_expression_identity')])
   prov={'step04a':str(root),'step04c':str(root),'step04d':str(root)}
   before={p.name:f.B.sha(p) for p in source.iterdir()}
   with patch.object(f,'ROOT',package),patch.object(f,'verify_e',return_value=(elocal,prov,report,{'candidate_links':1,'distinct_mature_accessions':1,'distinct_precursor_loci':1},4)),patch.object(f.E,'reviewed',return_value=({}, {},6)),patch.object(f.A,'verify_stage',return_value=(local,4)),patch.object(f.B,'load_index',return_value=(source,idx)),patch.object(f.C,'read_plan',return_value=plan):f.run(argparse.Namespace(step04e=str(root)))
   with zipfile.ZipFile(next(package.rglob('Step04F_review_bundle.zip'))) as z:
    s=json.loads(z.read('summary.json'));self.assertEqual(s['prepared_datasets'],7);self.assertEqual(s['miRNA_locus_link_eligibility']['expression_eligible_links'],1)
    mp=list(csv.DictReader(io.StringIO(z.read('expression_preprocessing_summary.csv').decode('utf-8-sig'))));self.assertTrue(all(int(x['primary_eligible'])==1 for x in mp))
    for n,h in json.loads(z.read('output_sha256.json')).items():self.assertEqual(hashlib.sha256(z.read(n)).hexdigest(),h)
    for n in z.namelist():self.assertNotIn('LOCAL_ONLY',n);self.assertNotIn(b'PRIVATE_COPD',z.read(n));self.assertNotIn(b'GSM328630',z.read(n))
   self.assertEqual(before,{p.name:f.B.sha(p) for p in source.iterdir()})
if __name__=='__main__':unittest.main(verbosity=2)
