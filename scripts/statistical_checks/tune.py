from models import *
import pickle, itertools, random
from sklearn.utils.class_weight import compute_sample_weight
d=load(); y=d.Cancer_type; F=CONFIGS['C']; cls=sorted(y.unique())
N_CAND=12
SPACES={
 'Gradient boosting': dict(n_estimators=[50,100,200,300], learning_rate=[0.01,0.03,0.05,0.1], max_depth=[2,3,4], subsample=[0.8,1.0], weight=[None,'balanced']),
 'Logistic regression': dict(C=[0.01,0.1,0.3,1,3,10,30], weight=[None,'balanced']),
 'Random forest': dict(n_estimators=[200,500], max_depth=[None,5,10,20], min_samples_leaf=[1,2,4], max_features=['sqrt',0.5], weight=[None,'balanced']),
 'XGBoost': dict(n_estimators=[100,200,400], learning_rate=[0.03,0.05,0.1], max_depth=[2,3,4,6], subsample=[0.8,1.0], colsample_bytree=[0.7,0.9,1.0], weight=[None,'balanced']),
 'SVM (RBF)': dict(C=[0.1,0.3,1,3,10,30], gamma=['scale',0.01,0.03,0.1,0.3], weight=[None,'balanced']),
 'k-nearest neighbours': dict(n_neighbors=[1,3,5,7,9,15], weights=['uniform','distance']),
}
def candidates(name):
    sp=SPACES[name]; grid=[dict(zip(sp,v)) for v in itertools.product(*sp.values())]
    if len(grid)<=N_CAND: return grid
    return random.Random(42).sample(grid,N_CAND)
def make(name,p):
    w=p.get('weight'); q={k:v for k,v in p.items() if k!='weight'}
    if name=='Gradient boosting': est=GradientBoostingClassifier(random_state=42,**q)
    elif name=='Logistic regression': est=LogisticRegression(max_iter=5000,class_weight=w,**q)
    elif name=='Random forest': est=RandomForestClassifier(random_state=42,n_jobs=1,class_weight=w,**q)
    elif name=='XGBoost': est=LE(XGBClassifier(random_state=42,n_jobs=1,verbosity=0,**q))
    elif name=='SVM (RBF)': est=SVC(kernel='rbf',probability=True,random_state=42,class_weight=w,**q)
    else: est=KNeighborsClassifier(**q)
    return Pipeline([('preprocess',prep_transformer(F)),('classifier',est)])
def fit(name,p,X,yy):
    m=make(name,p)
    if name in ('Gradient boosting','XGBoost') and p.get('weight')=='balanced':
        m.fit(X,yy,classifier__sample_weight=compute_sample_weight('balanced',yy))
    else: m.fit(X,yy)
    return m
outer=splits(d,'coord')
import os
res=pickle.load(open('tune.pkl','rb')) if os.path.exists('tune.pkl') else {}
for name in SPACES:
    if name in res: continue
    cands=candidates(name); oof=np.empty(len(y),dtype=object); P=np.zeros((len(y),len(cls))); chosen=[]
    for k,(tr,te) in enumerate(outer):
        dt=d.iloc[tr].reset_index(drop=True)
        inner=list(StratifiedGroupKFold(5,shuffle=True,random_state=42).split(dt,dt.Cancer_type,groups=dt._coord))
        best=None
        for p in cands:
            sc=np.mean([accuracy_score(dt.Cancer_type.iloc[ite], fit(name,p,dt.iloc[itr][F],dt.Cancer_type.iloc[itr]).predict(dt.iloc[ite][F])) for itr,ite in inner])
            if best is None or sc>best[0]: best=(sc,p)
        chosen.append(best[1]); m=fit(name,best[1],d.iloc[tr][F],y.iloc[tr])
        oof[te]=m.predict(d.iloc[te][F]); pr=m.predict_proba(d.iloc[te][F])
        for j,c in enumerate(m.classes_): P[te,cls.index(c)]=pr[:,j]
        print(name,'fold',k,best,flush=True)
    res[name]=dict(acc=accuracy_score(y,oof),bal=balanced_accuracy_score(y,oof),f1=f1_score(y,oof,labels=cls,average='macro',zero_division=0),
        auc=roc_auc_score(y,P,labels=cls,multi_class='ovr',average='macro'),chosen=chosen,oof=oof)
    print('RESULT',name,{k:round(v,4) for k,v in res[name].items() if k in('acc','bal','f1','auc')},flush=True)
    pickle.dump(res,open('tune.pkl','wb'))
# class weighting check: GB with the fixed thesis settings, balanced sample weights, primary folds
oof=np.empty(len(y),dtype=object)
for tr,te in outer:
    m=gb(F); m.fit(d.iloc[tr][F],y.iloc[tr],classifier__sample_weight=compute_sample_weight('balanced',y.iloc[tr])); oof[te]=m.predict(d.iloc[te][F])
from sklearn.metrics import recall_score
res['GB balanced (fixed settings)']=dict(acc=accuracy_score(y,oof),bal=balanced_accuracy_score(y,oof),f1=f1_score(y,oof,labels=cls,average='macro',zero_division=0),
    recall=dict(zip(cls,recall_score(y,oof,labels=cls,average=None,zero_division=0))),oof=oof)
print('RESULT GB balanced',res['GB balanced (fixed settings)'],flush=True)
pickle.dump(res,open('tune.pkl','wb')); print('done')
