import sys,json,zipfile,tempfile,unittest,contextlib,io
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Scripts'))
import MLCLA_P2_Step10A1 as S
def make_groups(sizes=(30,30),mapped=(25,25)):
    r=np.random.default_rng(42);mats=[r.normal(size=(sum(S.COUNTS.values()),n)) for n in sizes]
    samples=[];details=[];cursor=0
    for group,n,m in zip(('case','control'),sizes,mapped):
        q=[]
        for i in range(n):
            cursor+=1;gsm='GSM'+str(90000000+cursor);specimen=f'LT{cursor:06}RU'
            row=dict(gsm=gsm,group=group,specimen=specimen,age='unknown',sex='unknown',smoking='')
            q.append(row)
            details.append(dict(gsm=gsm,group=group,specimen=specimen,donor=str(cursor) if i<m else '',status='matched' if i<m else 'missing_tissue'))
        samples.append(q)
    modules={};ixs=[];start=0
    for k,n in S.COUNTS.items():
        ixs.append(np.arange(start,start+n));modules[k]=[f'HGNC:{j+1}' for j in range(start,start+n)];start+=n
    return mats,samples,details,modules,ixs
class Tests(unittest.TestCase):
    def test_pinned_public_bundle(self):
        p=S.ROOT/'Data'/'Step10A_review_bundle.zip'
        self.assertEqual(S.A.sha(p),S.PIN10A)
        self.assertEqual(S.A.sha(S.A.__file__),S.PIN10A_SCRIPT)
        self.assertEqual(S.A.sha(S.C.__file__),S.D.SCRIPT_PIN)
        self.assertEqual(S.A.sha(S.D.__file__),S.PIN09D_SCRIPT)
        with zipfile.ZipFile(p) as z:
            mm=json.loads(z.read('output_sha256.json'))
            self.assertEqual(len(mm),4)
            self.assertTrue(all(S.A.digest(z.read(n))==h for n,h in mm.items()))
            self.assertEqual(json.loads(z.read('source_manifest.json'))['archive_sha256'],S.PKG_HASH)
    def test_description_alias(self):
        p=[dict(pair_code='MDACC_1',case_gsm='GSM1',control_gsm='GSM2')]
        m=[dict(gsm='GSM1',metadata_field='!Sample_description',value='Gene expression of lung adenocarcinoma isolated from never-smoker patient 1'),
           dict(gsm='GSM2',metadata_field='!Sample_description',value='Gene expression of normal lung tissue paired to never-smoker patient')]
        _,corr=S.recheck_description(p,m)
        self.assertEqual(corr['renamed_description_field_rows'],2)
        self.assertEqual(corr['original']['case_description_counts'],{'missing_or_unrecognized_description':1})
        self.assertEqual(corr['corrected']['case_description_counts'],{'number_concordant':1})
        self.assertEqual(corr['corrected']['control_description_counts'],{'generic_description':1})
        self.assertFalse(corr['independent_crosswalk_verified'])
        self.assertEqual(m[0]['metadata_field'],'!Sample_description')
    def test_description_conflict(self):
        p=[dict(pair_code='MDACC_1',case_gsm='GSM1',control_gsm='GSM2')]
        m=[dict(gsm='GSM1',metadata_field='!Sample_description',value='Gene expression of lung adenocarcinoma isolated from never-smoker patient 2')]
        _,corr=S.recheck_description(p,m);self.assertEqual(corr['corrected']['description_conflicting_pairs'],1)
        self.assertEqual(corr['corrected']['status'],'PAIR_CONFLICT_REVIEW_REQUIRED')
    def test_subset_fixed_order(self):
        mats,samples,details,_,_=make_groups()
        sub,selected,omitted=S.restrict_groups(mats,samples,details,(25,25))
        np.testing.assert_array_equal(sub[0],mats[0][:,:25])
        self.assertEqual([len(x) for x in selected],[25,25]);self.assertEqual([len(x) for x in omitted],[5,5])
    def test_duplicate_donor_stops(self):
        mats,samples,details,_,_=make_groups();details[30]['donor']=details[0]['donor']
        with self.assertRaises(ValueError):S.restrict_groups(mats,samples,details,(25,25))
    def test_unexpected_identity_conflict_stops(self):
        mats,samples,details,_,_=make_groups();details[29]['status']='diagnosis_conflict'
        with self.assertRaises(ValueError):S.restrict_groups(mats,samples,details,(25,25))
    def test_missing_selected_member_stops(self):
        mats,samples,details,_,_=make_groups()
        with self.assertRaises(ValueError):S.restrict_groups(mats,samples,details[:-1],(25,25))
    def test_no_gene_deletion(self):
        mats,_,_,mods,idxs=make_groups()
        mats[0][idxs[0][0]]=1
        g=S.coverage_rows(*mats,mods,idxs)
        self.assertEqual(g[0]['fixed_tested_genes'],41);self.assertEqual(g[0]['common_variable_genes'],40)
        self.assertFalse(g[0]['fixed_panel_eligible']);self.assertTrue(all(x['fixed_panel_eligible'] for x in g[1:]))
    def test_covariate_availability(self):
        mats,samples,details,_,_=make_groups();samples[0][0].update(age='55',sex='female',smoking='ever smoker')
        _,a,b=S.restrict_groups(mats,samples,details,(25,25))
        r=S.covariate_selection(a,b)
        self.assertEqual(len(r),4);self.assertEqual(r[0]['age_mean'],55.)
        self.assertEqual(r[0]['age_available'],1);self.assertEqual(r[0]['female'],1);self.assertEqual(r[0]['ever_smoking'],1)
        self.assertEqual(r[1]['age_available'],0)
    def test_membership_gate(self):
        _,_,_,mods,_=make_groups()
        with tempfile.TemporaryDirectory() as td:
            td=Path(td)
            rows=[dict(cohort=S.KEY,community=k,hgnc_id=g) for k,gg in mods.items() for g in gg]
            S.B.csvwrite(td/'tested_gene_coverage.csv',rows)
            S.verify_membership(td,mods)
            rows[0]['hgnc_id']='INVALID';S.B.csvwrite(td/'tested_gene_coverage.csv',rows)
            with self.assertRaises(ValueError):S.verify_membership(td,mods)
    def test_all_four_holm_with_constant(self):
        (x,y),_,_,mods,idxs=make_groups();x[0]=1
        pm={(S.KEY,k):dict(estimate=.01,holm_p=.1) for k in S.CORE}
        draws=S.C.boot_primary(x,y,idxs,False,100,91)
        rows=S.effect_rows(x,y,idxs,mods,pm,draws)
        self.assertEqual(len(rows),4);self.assertIsNone(rows[0]['p_centered'])
        self.assertEqual(rows[0]['exploratory_holm_p'],1.)
        np.testing.assert_allclose([r['exploratory_holm_p'] for r in rows],S.C.holm([r['p_centered'] for r in rows]))
    def test_synthetic_end_to_end_and_zip_privacy(self):
        mats,samples,details,mods,idxs=make_groups(S.FULL,S.MAPPED)
        a,b=[S.C.observed(x,idxs) for x in mats]
        pm={(S.KEY,k):dict(case_coherence=str(a[j]),control_coherence=str(b[j]),estimate=str(a[j]-b[j]),holm_p='0.8') for j,k in enumerate(S.CORE)}
        with tempfile.TemporaryDirectory() as td:
            td=Path(td);args=SimpleNamespace(step10a=td,step09b=td,step09c=td,step07a=td,reference_dir=td)
            S.B.csvwrite(td/'tested_gene_coverage.csv',[dict(cohort=S.KEY,community=k,hgnc_id=g) for k,gg in mods.items() for g in gg])
            corr=dict(corrected=dict(case_description_counts={'number_concordant':30},control_description_counts={'generic_description':30},description_conflicting_pairs=0))
            with patch.object(S,'ROOT',td),patch.object(S,'DRAWS',100),patch.object(S,'check_review',return_value=({},td)),patch.object(S,'replay_source',return_value=(details,corr,{})),patch.object(S.C.H,'verify_a',return_value=({},{})),patch.object(S.C,'verify',return_value=(td,{},{})),patch.object(S.D,'verify',return_value=(pm,{},{})),patch.object(S.C,'load_cohort',return_value=(mats,samples,mods,idxs)),contextlib.redirect_stdout(io.StringIO()):
                S.run(args)
            paths=list(td.glob('Results/Step10A1/*/Step10A1_review_bundle.zip'));self.assertEqual(len(paths),1)
            with zipfile.ZipFile(paths[0]) as z:
                s=json.loads(z.read('summary.json'))
                self.assertEqual(s['family'],4);self.assertFalse(s['independent_replication'])
                self.assertTrue(all('LOCAL_ONLY' not in n and b'GSM90000001' not in z.read(n) and b'LT000001RU' not in z.read(n) for n in z.namelist()))
                m=json.loads(z.read('output_sha256.json'));self.assertTrue(all(S.A.digest(z.read(n))==h for n,h in m.items()))
if __name__=='__main__':unittest.main(verbosity=2)
