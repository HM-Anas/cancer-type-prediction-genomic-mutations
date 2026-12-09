"""Label-permutation test of configuration C (Table 5.14, Section 5.7.5).

The cancer-type labels are permuted 1,000 times (permutation i uses seed 1000 + i) and
configuration C is refitted on the same coordinate-grouped folds. The run can be stopped and
restarted: finished permutations are kept in perm.json. The thesis values are in perm_1000.json
(the original run was split into three chunks with the same seeds, so the values are identical).
p = (1 + number of permuted accuracies >= observed) / (1 + 1000).
"""
import json, os
from models import *
from joblib import Parallel, delayed

N = 1000
d = load(); sp = splits(d, 'coord'); f = CONFIGS['C']

def one(i):
    rng = np.random.RandomState(1000 + i)
    yp = pd.Series(rng.permutation(d.Cancer_type.values))
    return evaluate(d, gb, f, sp, y=yp)['acc']

res = json.load(open('perm.json')) if os.path.exists('perm.json') else []
while len(res) < N:
    b = len(res)
    res += Parallel(n_jobs=-1)(delayed(one)(i) for i in range(b, min(b + 20, N)))
    json.dump(res, open('perm.json', 'w')); print(len(res), flush=True)

obs = evaluate(d, gb, f, sp)['acc']
x = np.array(res)
print(f'observed {obs:.4f}; permuted mean {x.mean():.4f} (SD {x.std(ddof=1):.4f}, max {x.max():.4f}); '
      f'p = {(1 + (x >= obs).sum()) / (1 + N):.4f}')
