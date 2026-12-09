from models import *
import pickle
d=load(); y=d.Cancer_type; out={'folds':{}, 'ntr':[], 'nte':[]}
names=[('GB','A'),('GB','C')]+[(m,'C') for m in ['Logistic regression','Random forest','XGBoost','SVM (RBF)','k-nearest neighbours (k=5)']]
for s in range(10):
    sp=splits(d,'coord',seed=s)
    out['ntr']+= [len(tr) for tr,te in sp]; out['nte']+=[len(te) for tr,te in sp]
    out['folds'].setdefault('Gene lookup',[]).extend(rules(d,sp)['Gene lookup']['folds'])
    for m,cf in names:
        mk = gb if m=='GB' else MODELS[m]
        out['folds'].setdefault(f'{m}-{cf}',[]).extend(evaluate(d,mk,CONFIGS[cf],sp)['folds'])
    print('seed',s,flush=True); pickle.dump(out,open('repcv.pkl','wb'))
print('done')
