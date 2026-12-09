from models import *
import json, time
d=load(); res={}
for des in ['coord','gene','strat']:
    sp=splits(d,des)
    for r,v in rules(d,sp).items(): res[(des,r,'-')]=v
    for mn,mk in MODELS.items():
        for cf in ['A','C','E']:
            t=time.time(); v=evaluate(d,mk,CONFIGS[cf],sp); v['time']=time.time()-t; res[(des,mn,cf)]=v
            print(des,mn,cf,'acc %.4f bal %.4f f1 %.4f auc %.4f  %.1fs'%(v['acc'],v['bal'],v['f1'],v['auc'],v['time']),flush=True)
import pickle; pickle.dump(res,open('res_models.pkl','wb'))
