"""Corrected resampled t-test (Nadeau and Bengio, 2003) on the 10 x 10 repeated
coordinate-grouped CV produced by repcv.py (Table 5.14, Section 5.7.5)."""
import pickle, numpy as np
from scipy import stats
r=pickle.load(open('repcv.pkl','rb')); F={k:np.array(v) for k,v in r['folds'].items()}
ratio=np.mean(np.array(r['nte'])/np.array(r['ntr'])); k=len(r['ntr'])
def test(a,b):
    d=F[a]-F[b]; s2=d.var(ddof=1)
    t=d.mean()/np.sqrt((1/k+ratio)*s2)           # corrected variance
    t0=d.mean()/np.sqrt(s2/k)                     # uncorrected, for comparison
    return d.mean(), t, 2*stats.t.sf(abs(t),k-1), 2*stats.t.sf(abs(t0),k-1)
pairs=[('GB-C','GB-A'),('GB-C','Gene lookup'),('GB-A','Gene lookup')]+[('GB-C',f'{m}-C') for m in
       ['Logistic regression','Random forest','XGBoost','SVM (RBF)','k-nearest neighbours (k=5)']]
for a,b in pairs:
    m,t,p,p0=test(a,b); print(f'{a} vs {b}: diff {100*m:+.2f} points, t = {t:.2f}, corrected p = {p:.4f} (uncorrected {p0:.2g})')
