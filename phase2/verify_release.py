"""Check the staged Phase 2 publication candidate without running new analyses."""
from pathlib import Path
import ast, csv, hashlib, io, json, zipfile
base=Path(__file__).resolve().parent
def sha(data): return hashlib.sha256(data).hexdigest()
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
manifest=json.loads((base/'release_sha256.json').read_text())
for name,digest in manifest.items():
    p=base/name
    require(p.is_file() and sha(p.read_bytes())==digest,'Missing or changed: '+name)
for p in (base/'workflow').rglob('*.py'):
    ast.parse(p.read_bytes(),filename=str(p))
for p in (base/'reproduction').glob('*.py'):
    ast.parse(p.read_bytes(),filename=str(p))
with (base/'provenance/executed_script_audit.csv').open(newline='',encoding='utf-8') as f:
    audit=list(csv.DictReader(f))
require(len(audit)==26,'Expected 26 stage entries (25 reviewed prior stages plus the freeze)')
for a in audit:
    require(sha((base/a['repository_path']).read_bytes())==a['packaged_sha256'],'Script bytes changed: '+a['step'])
    if a['reviewed_executed_sha256']:
        require(a['packaged_sha256']==a['reviewed_executed_sha256'],'Wrong executed script: '+a['step'])
zf=base/'frozen/Step08A_review_bundle.zip'
require(sha(zf.read_bytes())=='a4922a9f6756db432546ab3b93da83599673580b0a31d3e90cb6a1b8ebcb60d6','Wrong frozen archive')
with zipfile.ZipFile(zf) as z:
    m=json.loads(z.read('output_sha256.json'))
    require(len(m)==44 and set(z.namelist())==set(m)|{'output_sha256.json'},'Unexpected frozen archive inventory')
    for n,h in m.items():require(sha(z.read(n))==h,'Frozen member changed: '+n)
    for n,count in [('frozen_core_gene_inventory.csv',194),('frozen_module_nodes.csv',926),('frozen_module_edges_with_replication.csv',1560),('BY_significant_pathway_genes.csv',202),('Aggregate_Results/Step07A_all_pathway_tests.csv',1212)]:
        records=list(csv.DictReader(io.StringIO(z.read(n).decode('utf-8-sig'))))
        require(len(records)==count,'Wrong row count: '+n)
print('Packaged file hashes:',len(manifest),'PASS')
print('Stage scripts:',sum(a['status']=='MATCH' for a in audit),'executed digests match;',sum(not a['reviewed_executed_sha256'] for a in audit),'without independently recorded executed digest')
print('Frozen archive: 44/44 internal hashes PASS; evidence counts PASS')
print('PHASE2_LOCAL_RELEASE_VALIDATION_PASS_AUTHOR_REVIEW_REQUIRED')
