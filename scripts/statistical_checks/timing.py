import time, numpy as np, json
from prep import *; from models import MODELS
d=load(); sp=splits(d,'coord'); f=CONFIGS['C']; y=d.Cancer_type
out={}
for name,mk in MODELS.items():
    ft=[];pt=[]
    for rep in range(3):
        for tr,te in sp:
            m=mk(f); t0=time.perf_counter(); m.fit(d.iloc[tr][f],y.iloc[tr]); t1=time.perf_counter(); m.predict_proba(d.iloc[te][f]); t2=time.perf_counter()
            ft.append(t1-t0); pt.append((t2-t1)/len(te))
    out[name]=(np.mean(ft),np.std(ft,ddof=1),np.mean(pt)*1000)
    print(name, '%.3f s fit (sd %.3f), %.3f ms/record predict'%out[name], flush=True)
# full-run times for config C gb, whole 10-fold CV
t0=time.perf_counter(); evaluate(d,gb,f,sp); print('GB 10-fold CV total %.2f s'%(time.perf_counter()-t0))
json.dump(out,open('timing.json','w'))
