"""Read-only validation of the additive Phase II release candidate."""
from pathlib import Path
import ast, csv, hashlib, json, math, sys

BASE = Path(__file__).resolve().parent
def need(test, message):
    if not test:
        raise RuntimeError(message)
def readjson(p):
    return json.loads(p.read_bytes())
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with p.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))
def indexed(stage, name):
    phase = stage[4:6]
    return BASE / "Supplementary" / "Supplementary_Data" / f"Step{phase}_Extension" / stage / name
def close(a,b):
    return math.isclose(float(a),float(b),rel_tol=0,abs_tol=1e-10)
def validate():
    ledger = readjson(BASE / "extension_sha256.json")
    actual = {p.relative_to(BASE).as_posix() for p in BASE.rglob("*") if p.is_file()} - {"extension_sha256.json"}
    need(actual == set(ledger), f"Unexpected/missing extension files: {sorted(actual ^ set(ledger))[:10]}")
    for name,h in ledger.items():
        p=BASE/name
        need(not p.is_symlink() and sha(p)==h, f"Changed file: {name}")
        need(not any(part.lower() in {"local_only","references","data","results","__pycache__"} for part in Path(name).parts), f"Non-public directory: {name}")
        need(p.suffix.lower() not in {".npz",".rda",".rds",".rdata",".zip",".docx",".pyc"},f"Non-public file: {name}")
        if p.suffix==".py": ast.parse(p.read_bytes(),filename=name)
    audit=rows(BASE/"provenance/executed_script_audit.csv")
    need(len(audit)==9,f"Stage inventory: {len(audit)}")
    for a in audit:
        need(a["status"]=="MATCH" and sha(BASE/a["repository_path"])==a["executed_sha256"],"Executed source mismatch: "+a["stage"])
    pins=rows(BASE/"provenance/all_recorded_script_pins.csv")
    for a in pins:
        need(sha(BASE/a["repository_path"])==a["expected_sha256"],"Recorded helper mismatch: "+a["repository_path"])
    provenance=readjson(BASE/"provenance/original_review_archives.json")
    report_count=0
    for stage,d in provenance.items():
        orig=indexed(stage,"review_output_sha256_original.json")
        need(sha(orig)==d["original_manifest_sha256"],"Original report manifest mismatch: "+stage)
        original=readjson(orig)
        need(set(original)==set(d["published_reports"])|set(d["excluded_reports"]),"Incomplete original report accounting: "+stage)
        for f,h in d["published_reports"].items():
            need(original[f]==h and sha(indexed(stage,f))==h,f"Changed original report: {stage}/{f}")
            report_count+=1
        for f in d["excluded_reports"]:
            need(not indexed(stage,f).exists(),f"Excluded original artefact present: {stage}/{f}")
    for phase in ["09","10"]:
        led=readjson(BASE/"Supplementary"/"Supplementary_Data"/f"Step{phase}_Extension"/"Included_Review_Outputs_SHA256.json")
        need(led=={s:d["published_reports"] for s,d in provenance.items() if s.startswith("Step"+phase)},"Stage ledger mismatch")
    for n,h in readjson(BASE/"Source_Data/SHA256SUMS.json").items():
        need(sha(BASE/n)==h,"Figure input mismatch: "+n)
    s9=readjson(indexed("Step09A","summary.json"))
    need(s9["frozen_primary_unchanged"] and s9["methods"]["louvain"]["structural_and_coherence_pass"]==8 and s9["methods"]["leiden"]["structural_and_coherence_pass"]==6,"Conventional comparison checkpoint")
    c=rows(indexed("Step09C","primary_differential_coherence.csv"))
    need(len(c)==8 and sum(x["passes_holm"]=="True" for x in c)==3,"Eight-test family checkpoint")
    primary = {(x["cohort"], x["community"]):x for x in c}
    a=rows(indexed("Step10A1","donor_mapped_differential_coherence.csv"))
    need(len(a)==4 and all(x["n_case"]=="111" and x["n_control"]=="56" and x["same_direction"]=="True" for x in a),"Mapped subset checkpoint")
    need(all(close(x["original_full_delta"],primary[(x["cohort"],x["community"])]["estimate"]) for x in a),"Full effect replay")
    m12=next(x for x in a if x["community"]=="12")
    need(close(m12["estimate"],.1054535731317306) and close(m12["exploratory_holm_p"],.014) and sum(x["passes_exploratory_holm"]=="True" for x in a)==1,"M12 checkpoint")
    summary=readjson(indexed("Step10A1","summary.json"))
    need(summary["covariate_sensitivity_status"]=="COVARIATE_SUPPORT_GATE_NOT_MET" and not summary["luad_independence_verified"],"Donor/covariate scope checkpoint")
    w=rows(indexed("Step10B1","wgcna_module_sizes.csv"))
    non_grey={power:sum(x["power"]==power and x["grey"].lower()=="false" for x in w) for power in ("12","6")}
    need(non_grey=={"12":20,"6":17},"WGCNA counts: "+str(non_grey))
    matches=rows(indexed("Step10B1","best_core_module_overlaps.csv"))
    need(len(matches)==8 and all(close(x["jaccard"],int(x["overlap"])/(int(x["mlcla_genes"])+int(x["best_module_size"])-int(x["overlap"]))) for x in matches),"Jaccard replay")
    m=rows(indexed("Step10B2","frozen_match_contrasts.csv"))
    need(len(m)==16,"Matched contrasts")
    signs=[(float(x["pointwise_percentile_lower"]),float(x["pointwise_percentile_upper"])) for x in m]
    need([sum(l>0 for l,u in signs),sum(l<=0<=u for l,u in signs),sum(u<0 for l,u in signs)]==[6,8,2],"Pointwise interval checkpoint")
    j=readjson(indexed("Step10B2","summary.json"))
    need(j["fixed_modules"]==41 and j["cohort_tests_estimated"]==77 and not j["superiority_established"],"Comparative cohort/module checkpoint")
    for pow,num,size in [("12",17,20),("6",15,17)]:
        need(j["joint_support"][pow]["WGCNA"]=={"supported":num,"total":size} and j["joint_support"][pow]["MLCLA"]=={"supported":4,"total":4},"Joint support checkpoint")
    for directory,num in [("Main_Figures",9),("Supplementary/Supplementary_Figures",6)]:
        need(len(list((BASE/directory).glob("*.png")))==num and len(list((BASE/directory).glob("*.pdf")))==num,"Artwork inventory: "+directory)
    tests=rows(BASE/"provenance/stage_unit_tests.csv")
    need(len(tests)==9 and all(x["exit_code"]=="0" for x in tests) and sum(int(x["tests_run"]) for x in tests)==95,"Recorded tests")
    print(f"Extension file hashes: {len(ledger)}/{len(ledger)} PASS")
    print(f"Executed script hashes: {len(audit)}/{len(audit)}; recorded script/helper pins: {len(pins)}/{len(pins)} PASS")
    print(f"Original included report hashes: {report_count}/{report_count} PASS")
    print("Scientific checkpoints and 9 main / 6 supplementary figure inventory: PASS")
    print("Author build: 95/95 stage unit tests PASS (recorded, not rerun by this verifier)")
    print("EXTENSION_VALIDATION_PASS_AUTHOR_REVIEW_REQUIRED")
    return len(ledger)
if __name__=="__main__":
    try: validate()
    except Exception as exc:
        print("EXTENSION_VALIDATION_FAILED:",exc,file=sys.stderr);sys.exit(1)
