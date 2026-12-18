"""Optional cross-check of the saved synthetic runs. Requires SciPy and scikit-learn.
Run with Python assertions enabled. Uses a separate component implementation.
"""
if not __debug__:
 raise RuntimeError("Run without -O to enable assertions")
import os,sys,io,csv,json,pathlib,zipfile,hashlib,statistics,collections
import numpy as np
from sklearn.metrics import adjusted_rand_score
from scipy.optimize import linear_sum_assignment
p=pathlib.Path(__file__).resolve().parents[1]
o=sorted((p/'Results'/'Step01').glob('*/runs.csv'))[-1].parent
def read(f):return list(csv.DictReader(io.StringIO(f.decode('utf-8-sig'))))
runs=read((o/'runs.csv').read_bytes()); prev={(r['task'],r['coupling'],r['version']):r for r in runs}
z=zipfile.ZipFile(p/'Data'/'Step01_reference.zip')
def linked(L,cols,copy):
 # Independent implementation with numeric blocks and component sets.
 blocks=collections.defaultdict(list)
 for x,c in zip(L,cols):blocks[(L[x],c)].append(x)
 which={n:i for i,k in enumerate(blocks) for n in blocks[k]}
 layer=[k[0] for k in blocks]
 h=[hashlib.sha256(json.dumps(sorted(a),separators=(',',':')).encode()).hexdigest() for a in blocks.values()]
 d=collections.Counter()
 for ns in copy:
  a,b,c=sorted(which[n] for n in ns)
  d[a,b]+=1;d[b,c]+=1;d[a,c]+=1
 components=[frozenset([i]) for i in range(len(h))]
 for i,j in sorted(d,key=lambda ij:(-d[ij],sorted([h[ij[0]],h[ij[1]]]))):
  merged=components[i]|components[j]
  if len({layer[k] for k in merged})==len(merged):
   for k in merged:components[k]=merged
 lab=[min(components[which[x]]) for x in L]
 def score(arr):
  lut=dict(zip(L,arr))
  return sum((lut[a]==lut[b])+(lut[a]==lut[c])+(lut[b]==lut[c]) for a,b,c in copy)
 return lab if score(lab)>score(cols) else cols
def qualified(labs,copy,items):
 lab=dict(zip(items,labs))
 return {x for x,v in collections.Counter(lab[a] for a,b,c in copy if lab[a]==lab[b]==lab[c]).items() if v>=5}
n=0
for m in z.namelist():
 if not m.endswith('ground_truth.csv'):continue
 task=m.split('/')[2];gd=read(z.read(m))
 L={r['node']:r['layer'] for r in gd};actual=[r['truth_community'] for r in gd]
 ids=collections.defaultdict(list)
 for r in gd:ids[r['base_id']].append(r['node'])
 ids=[v for v in ids.values() if len(v)==3]
 gt=sorted(qualified(actual,ids,L));assert len(gt)==6
 truth=[{i for i,l in enumerate(actual) if l==k} for k in gt]
 for lam in ['0.1','0.25','0.5','1.0']:
  path=('base/tasks/'+task if lam=='0.1' else 'sweep/tasks/'+task+'_lambda'+lam.replace('.','p'))+'/MLCLA_assignment.csv'
  raw={r['node']:r['community'] for r in read(z.read(path))}
  orig=[raw[x] for x in L]
  for tag,pred in [('original',orig),('exploratory',linked(L,orig,ids))]:
   row=prev[task,lam,tag]
   assert abs(adjusted_rand_score(actual,pred)-float(row['full_ARI']))<1e-10
   q=qualified(pred,ids,L)
   assert len(q)==int(row['predicted_n'])
   if q:
    preds=[{i for i,l in enumerate(pred) if l==k} for k in sorted(q)]
    a=np.array([[len(v&t)/len(v|t) for t in truth] for v in preds])
    ix=linear_sum_assignment(a,maximize=True)
    assert abs(a[ix].sum()-float(row['sum_jaccard']))<1e-10
    for t in [25,50,75]:assert sum(a[ix]>=t/100)==int(row['J'+str(t)])
   n+=1
print('Validated with sklearn ARI plus SciPy assignment and independent linkage implementation:',n)
