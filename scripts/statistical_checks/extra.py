from models import *
import pickle, sys
from joblib import Parallel, delayed
from scipy.stats import wilcoxon
d=load(); y=d.Cancer_type; out={}
# 1. repeated coordinate-grouped CV, 10 seeds, all configs
rep={}
for cf,f in CONFIGS.items():
    rep[cf]=Parallel(n_jobs=-1)(delayed(lambda s:evaluate(d,lambda ff:gb(ff),f,splits(d,'coord',seed=s))['acc'])(s) for s in range(10))
    print('repeat',cf,np.round(np.mean(rep[cf])*100,2),np.round(np.std(rep[cf],ddof=1)*100,2),flush=True)
gl=[]
for s in range(10):
    sp=splits(d,'coord',seed=s); gl.append(rules(d,sp)['Gene lookup']['acc'])
rep['gene_lookup']=gl; print('repeat gene lookup',np.mean(gl)*100,np.std(gl,ddof=1)*100)
out['repeat']=rep
# 2. region-grouped (1 Mb) CV
sp=splits(d,'region'); out['region']={cf:evaluate(d,gb,f,sp) for cf,f in CONFIGS.items()}
out['region_rules']=rules(d,sp)
grp=(d.Chromosome+':'+(d.Start_0based//1_000_000).astype(str)); out['n_regions']=grp.nunique()
print('region groups',grp.nunique(),{k:round(v['acc'],4) for k,v in out['region'].items()}, {k:round(v['acc'],4) for k,v in out['region_rules'].items()},flush=True)
# 3. nested CV: choose config inside training folds by inner 5-fold coordinate-grouped CV
outer=splits(d,'coord'); preds=np.empty(len(d),dtype=object); chosen=[]
def inner_score(tr,cf):
    dt=d.iloc[tr].reset_index(drop=True)
    isp=list(StratifiedGroupKFold(5,shuffle=True,random_state=42).split(dt,dt.Cancer_type,groups=dt._coord))
    return evaluate(dt,gb,CONFIGS[cf],isp)['acc']
for k,(tr,te) in enumerate(outer):
    sc=dict(zip(CONFIGS,Parallel(n_jobs=-1)(delayed(inner_score)(tr,cf) for cf in CONFIGS)))
    best=max(sc,key=sc.get); chosen.append(best)
    m=gb(CONFIGS[best]).fit(d.iloc[tr][CONFIGS[best]],y.iloc[tr]); preds[te]=m.predict(d.iloc[te][CONFIGS[best]])
cls=sorted(y.unique())
out['nested']=dict(acc=accuracy_score(y,preds),bal=balanced_accuracy_score(y,preds),f1=f1_score(y,preds,labels=cls,average='macro',zero_division=0),chosen=chosen)
print('nested',out['nested'],flush=True)
pickle.dump(out,open('res_extra.pkl','wb'))
