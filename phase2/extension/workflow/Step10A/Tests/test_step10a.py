import sys,tempfile,unittest,io,tarfile,zipfile,json,contextlib
from types import SimpleNamespace
from unittest.mock import patch
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step10A as A
def row(gsm,group,tissue):return dict(gsm=gsm,group=group,specimen=tissue)
def ref(tissue,donor,group,source='meta'):return dict(tissue=tissue,donor=donor,diagnosis=group,source=source)
def pair(n):return dict(pair_code=f'MDACC_{n}',case_gsm=f'GSM{n}',control_gsm=f'GSM{n+100}')
def desc(gsm,value):return dict(gsm=gsm,metadata_field='sample_description',value=value)
class TestIdentityAudit(unittest.TestCase):
    def audit(self,rows,refs):return A.summarize_copd(A.audit_copd(rows,A.index_lgrc(refs)))
    def test_pinned_public_reviews(self):
        for n in A.PINS:self.assertIn('frozen_config.json',A.checked_review(n))
        self.assertEqual(A.checked_review('Step09C')['frozen_config.json']['step09b_fix1_sha256'],A.PINS['Step09B_Fix1'])
    def test_exact_full_tissue(self):
        r=self.audit([row('GSM1','case','LT000001RU')],[ref('LT000001LU','123','case')])
        self.assertEqual(r['matched_case'],0)
        self.assertEqual(r['status_counts'],{'missing_tissue':1})
    def test_distinct_full_mapping(self):
        a,b=row('GSM1','case','LT000001RU'),row('GSM2','control','LT000002LU')
        r=self.audit([a,b],[ref(a['specimen'],'123','case'),ref(b['specimen'],'987','control')])
        self.assertTrue(r['full_mapping']);self.assertEqual(r['status'],'FULL_PUBLIC_CROSSWALK_DISTINCT_DONORS_REVIEW_REQUIRED')
    def test_partial_not_promoted(self):
        a,b=row('GSM1','case','LT000001RU'),row('GSM2','control','LT000002LU')
        r=self.audit([a,b],[ref(a['specimen'],'123','case')])
        self.assertEqual(r['status'],'PARTIAL_PUBLIC_CROSSWALK_REVIEW_REQUIRED');self.assertFalse(r['full_mapping'])
    def test_repeated_donor_distinct_tissue(self):
        a,b=row('GSM1','case','LT000001RU'),row('GSM2','case','LT000002LU')
        r=self.audit([a,b],[ref(a['specimen'],'123','case'),ref(b['specimen'],'123','case')])
        self.assertEqual(r['repeated_mapped_donors'],1);self.assertEqual(r['distinct_case_donors'],1)
        self.assertEqual(r['status'],'CONFLICT_OR_REPEATED_DONOR_REVIEW_REQUIRED')
    def test_cross_group_donor(self):
        a,b=row('GSM1','case','LT000001RU'),row('GSM2','control','LT000002LU')
        r=self.audit([a,b],[ref(a['specimen'],'123','case'),ref(b['specimen'],'123','control')])
        self.assertEqual(r['cross_group_mapped_donors'],1)
    def test_source_disagreement(self):
        a=row('GSM1','case','LT000001RU')
        r=self.audit([a],[ref(a['specimen'],'123','case'),ref(a['specimen'],'124','case','expr.meta')])
        self.assertEqual(r['status_counts'],{'source_conflict':1})
    def test_disease_conflict(self):
        a=row('GSM1','case','LT000001RU')
        r=self.audit([a],[ref(a['specimen'],'123','control')])
        self.assertEqual(r['status_counts'],{'diagnosis_conflict':1});self.assertEqual(r['matched_case'],0)
    def test_missing_donor(self):
        a=row('GSM1','case','LT000001RU')
        r=self.audit([a],[ref(a['specimen'],'','case')])
        self.assertEqual(r['status_counts'],{'missing_donor':1})
    def test_same_source_repetition_not_donor_repetition(self):
        a=row('GSM1','case','LT000001RU')
        r=self.audit([a],[ref(a['specimen'],'123','case'),ref(a['specimen'],'123','case','expr.meta')])
        self.assertEqual(r['repeated_mapped_donors'],0);self.assertEqual(r['matched_case'],1)
    def test_luad_generic_normal_description(self):
        p=pair(1);m=[desc('GSM1','Gene expression of lung adenocarcinoma isolated from never-smoker patient 1'),desc('GSM101','Gene expression of normal lung tissue paired to never-smoker patient')]
        s=A.summarize_luad(A.audit_luad([p],m),False)
        self.assertEqual(s['case_description_counts'],{'number_concordant':1})
        self.assertEqual(s['control_description_counts'],{'generic_description':1})
        self.assertEqual(s['status'],'TITLE_PAIRING_ONLY_NO_INDEPENDENT_CROSSWALK')
    def test_luad_description_conflict(self):
        s=A.summarize_luad(A.audit_luad([pair(1)],[desc('GSM1','Gene expression of lung adenocarcinoma isolated from never-smoker patient 2')]),False)
        self.assertEqual(s['status'],'PAIR_CONFLICT_REVIEW_REQUIRED')
    def test_luad_independent_mapping(self):
        s=A.summarize_luad(A.audit_luad([pair(1)],[],{'GSM1':'A','GSM101':'A'}),True)
        self.assertEqual(s['status'],'PROVIDED_CROSSWALK_CONSISTENT_AUTHOR_REVIEW_REQUIRED')
    def test_luad_reused_donor(self):
        s=A.summarize_luad(A.audit_luad([pair(1),pair(2)],[],{'GSM1':'A','GSM101':'A','GSM2':'A','GSM102':'A'}),True)
        self.assertEqual(s['donors_reused_across_pairs'],1);self.assertEqual(s['status'],'PAIR_CONFLICT_REVIEW_REQUIRED')
    def test_luad_incorrect_pair(self):
        s=A.summarize_luad(A.audit_luad([pair(1)],[],{'GSM1':'A','GSM101':'B'}),True)
        self.assertEqual(s['status'],'PAIR_CONFLICT_REVIEW_REQUIRED')
    def test_provenance_note_required(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'m.csv';p.write_text('gsm,donor_id\nGSM1,A\n')
            with self.assertRaises(ValueError):A.provided_crosswalk(p,None,{'GSM1'})
            note=Path(td)/'provenance.txt';note.write_text('Synthetic provenance test')
            self.assertEqual(A.provided_crosswalk(p,note,{'GSM1'}),{'GSM1':'A'})
    def test_metadata_archive_extraction_schema_mock(self):
        class FakeFrame:
            columns=['tissueid','newid','diagmaj']
            def __init__(self,n):self.n=n
            def __len__(self):return self.n
            def iterrows(self):
                for i in range(self.n):
                    yield i,dict(tissueid=f'LT{i+1:06}RU',newid=i+1,diagmaj='2-COPD/Emphysema')
        def read_r(path):
            return {'expr.meta':FakeFrame(229)} if 'expr.meta' in path else {'meta':FakeFrame(254)}
        with tempfile.TemporaryDirectory() as td:
            td=Path(td);archive=td/'source.tar.gz';local=td/'local';local.mkdir()
            with tarfile.open(archive,'w:gz') as t:
                for name,raw in [('DESCRIPTION',f'Package: {A.PKG}\nVersion: {A.VERSION}\n'.encode()),('data/lgrc.meta.rda',b'meta'),('data/lgrc.expr.meta.rda',b'exprmeta')]:
                    info=tarfile.TarInfo(f'{A.PKG}/{name}');info.size=len(raw);t.addfile(info,io.BytesIO(raw))
            with patch.dict(sys.modules,{'pyreadr':SimpleNamespace(read_r=read_r)}):
                rows,manifest=A.extract_source(archive,local)
            self.assertEqual(len(rows),483);self.assertEqual(manifest['row_counts'],{'meta':254,'expr.meta':229})
            self.assertTrue(all(r['donor'] for r in rows))
    def test_partial_run_public_bundle_privacy(self):
        p=pair(1)
        co=[row('GSM987654321','case','LT999999RU'),row('GSM987654322','control','LT999998RU')]
        lc=[row('GSM1','case',''),row('GSM101','control','')]
        data={A.CO:(co,co,[],[]),A.SEC:(co,co,[],[]),A.LU:(lc,lc,[p],[])}
        with tempfile.TemporaryDirectory() as td:
            with patch.object(A,'ROOT',Path(td)),patch.object(A,'pinned_inputs',return_value=(data,{})),contextlib.redirect_stdout(io.StringIO()):
                A.main(['--step09b',td,'--skip-lgrc-download'])
            bundles=list(Path(td).glob('Results/Step10A/*/Step10A_review_bundle.zip'))
            self.assertEqual(len(bundles),1)
            with zipfile.ZipFile(bundles[0]) as z:
                self.assertEqual(set(z.namelist()),{'source_manifest.json','summary.json','local_artifact_sha256.json','frozen_config.json','output_sha256.json'})
                self.assertTrue(all(b'GSM987654321' not in z.read(n) and b'LT999999RU' not in z.read(n) for n in z.namelist()))
                s=json.loads(z.read('summary.json'))
                self.assertEqual(s['status'],'IDENTITY_AUDIT_PARTIAL_SOURCE_REVIEW_REQUIRED')
                self.assertFalse(s['biological_effects_computed'])
    def test_diagnosis_only_documented_labels(self):
        self.assertEqual(A.diagnosis('2-COPD/Emphysema'),'case');self.assertEqual(A.diagnosis('3-Control'),'control')
        self.assertEqual(A.diagnosis('unknown'),'unclassified')
if __name__=='__main__':unittest.main(verbosity=2)
