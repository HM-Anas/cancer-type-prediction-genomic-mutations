"""Permutation feature importance of gradient boosting, configuration C, on the
coordinate-grouped validation folds (each feature shuffled 20 times per fold)."""
from models import *
d=load(); y=d.Cancer_type; F=CONFIGS['C']; sp=splits(d,'coord'); rng=np.random.RandomState(42)
drops={f:[] for f in F}; base=[]
for tr,te in sp:
    m=gb(F).fit(d.iloc[tr][F],y.iloc[tr]); Xte=d.iloc[te][F].copy(); yte=y.iloc[te]
    a0=accuracy_score(yte,m.predict(Xte)); base.append(a0)
    for f in F:
        for _ in range(20):
            Xp=Xte.copy(); Xp[f]=rng.permutation(Xp[f].values); drops[f].append(a0-accuracy_score(yte,m.predict(Xp)))
print('mean fold acc',np.mean(base))
for f in F: print(f'{f:24} {100*np.mean(drops[f]):6.2f} ± {100*np.std(drops[f],ddof=1)/np.sqrt(len(drops[f])):.2f}')
