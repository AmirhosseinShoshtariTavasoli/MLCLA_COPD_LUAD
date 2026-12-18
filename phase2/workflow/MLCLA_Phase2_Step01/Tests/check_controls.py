"""Small standard-library regression tests for Step 01 and Step 01B."""
import sys
import random
import zipfile
import unittest
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"Scripts"))
import MLCLA_P2_Step01 as a
import MLCLA_P2_Step01B as b

class Controls(unittest.TestCase):
    def test_strict_triplets(self):
        ids={g:(g,g+5,g+10) for g in range(5)}
        lab={n:0 for n in range(15)}
        self.assertEqual(len(a.qualifies(a.strict(lab,ids))),1)
        lab[14]=1
        self.assertEqual(len(a.qualifies(a.strict(lab,ids))),0)
        self.assertAlmostEqual(a.agreement(lab,ids),13/15)

    def test_two_predictions_cannot_share_one_match(self):
        gt={"g":set(range(30))}
        pred={"p":set(range(15)),"q":set(range(15,30))}
        m=a.compare(gt,gt,pred,pred)
        self.assertEqual(sum(r["node_jaccard"] for r in m),0.5)

    def test_fixed_layers(self):
        ids={i:(i,i+10,i+20) for i in range(10)}
        layer={i:i//10 for i in range(30)}
        lab={i:2*layer[i]+(i%10>=5) for i in layer}
        ctrl=a.relink(lab,layer,ids)
        self.assertEqual(a.agreement(lab,ids),0)
        self.assertEqual(a.agreement(ctrl,ids),1)
        self.assertEqual(len(a.qualifies(a.strict(ctrl,ids))),2)
        for nodes in a.groups(layer).values():
            self.assertEqual(a.ari(lab,ctrl,nodes),1)
        self.assertEqual(a.relink(ctrl,layer,ids),ctrl)

    def test_fast_shuffle_against_direct(self):
        rng=random.Random(b.SEED)
        with zipfile.ZipFile(a.REFERENCE) as z:
            genes=sorted(r['Gene'] for r in a.rows(z,'real/MLCLA_corrected_150_shared_genes.csv'))
            for seed in [1,2,7,19,42]:
                state,_=b.prepare(z,seed,genes)
                lab={r['node']:r['community'] for r in a.rows(z,f'seeds/seed_{seed:02d}/assignments.csv')}
                layer={n:n.split('_',1)[0] for n in lab}
                for _ in range(6):
                    p,q=list(range(150)),list(range(150))
                    rng.shuffle(p);rng.shuffle(q)
                    ids={g:tuple(l+'_'+genes[k] for l,k in zip(b.LAYERS,(i,p[i],q[i]))) for i,g in enumerate(genes)}
                    new=a.relink(lab,layer,ids)
                    v=a.strict(new,ids)
                    self.assertEqual((round(a.agreement(new,ids)*450),max(map(len,v.values()),default=0),
                                      len(a.qualifies(v))),b.stats(state,p,q))
if __name__=="__main__":
    unittest.main()
