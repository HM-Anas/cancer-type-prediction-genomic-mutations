from prep import *
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.neighbors import KNeighborsClassifier
from sklearn.base import BaseEstimator, ClassifierMixin, clone
from sklearn.preprocessing import LabelEncoder
from xgboost import XGBClassifier
class LE(BaseEstimator, ClassifierMixin):
    def __init__(self, est): self.est=est
    def fit(self,X,y,sample_weight=None):
        self.le_=LabelEncoder().fit(y); self.m_=clone(self.est).fit(X,self.le_.transform(y),sample_weight=sample_weight); self.classes_=self.le_.classes_; return self
    def predict(self,X): return self.le_.inverse_transform(self.m_.predict(X))
    def predict_proba(self,X): return self.m_.predict_proba(X)
def P(est): return lambda f: Pipeline([('preprocess',prep_transformer(f)),('classifier',est)])
MODELS={
 'Gradient boosting': gb,
 'Logistic regression': P(LogisticRegression(max_iter=5000,C=1.0)),
 'Random forest': P(RandomForestClassifier(n_estimators=500,random_state=42,n_jobs=-1)),
 'XGBoost': P(LE(XGBClassifier(n_estimators=200,learning_rate=0.05,max_depth=3,subsample=0.9,colsample_bytree=0.9,random_state=42,n_jobs=4,verbosity=0))),
 'SVM (RBF)': P(SVC(kernel='rbf',C=1.0,probability=True,random_state=42)),
 'k-nearest neighbours (k=5)': P(KNeighborsClassifier(n_neighbors=5)),
}
def rules(d, sp):
    y=d.Cancer_type; cls=sorted(y.unique()); out={}
    for name in ['Majority class','Gene lookup']:
        pred=pd.Series(index=d.index,dtype=object); fa=[]
        for tr,te in sp:
            t=d.iloc[tr]; maj=t.Cancer_type.mode()[0]
            if name=='Majority class': p=pd.Series(maj,index=d.index[te])
            else:
                lk=t.groupby('Gene').Cancer_type.agg(lambda s:s.mode()[0]); p=d.iloc[te].Gene.map(lk).fillna(maj)
            pred.iloc[te]=p.values; fa.append(accuracy_score(y.iloc[te],p))
        out[name]=dict(acc=accuracy_score(y,pred),bal=balanced_accuracy_score(y,pred),f1=f1_score(y,pred,labels=cls,average='macro',zero_division=0),auc=np.nan,fold_mean=np.mean(fa),fold_sd=np.std(fa,ddof=1),folds=fa)
    return out
