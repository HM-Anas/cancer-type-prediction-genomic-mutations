import pandas as pd, numpy as np, warnings
warnings.filterwarnings('ignore')
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score, roc_auc_score

import os
_HERE = os.path.dirname(os.path.abspath(__file__))
_CANDIDATES = [os.path.join(_HERE, 'genomic_mutation_annotations.csv'),
               os.path.join(_HERE, '..', '..', 'references', 'genomic_mutation_annotations.csv')]
DEFAULT_CSV = os.environ.get('ANNOTATED_CSV') or next((p for p in _CANDIDATES if os.path.exists(p)), _CANDIDATES[0])

def load(path=None):
    """Load the CSV exported by the annotation tool ("Export annotated CSV", 397 records).
    Default: the ANNOTATED_CSV environment variable, else genomic_mutation_annotations.csv next to this script or in references/."""
    path = path or DEFAULT_CSV
    if not os.path.exists(path):
        raise FileNotFoundError(f'Annotated CSV not found: {path}. Export it from the annotation tool or set ANNOTATED_CSV.')
    d=pd.read_csv(path)
    d=d[~d.Candidate_match.astype(str).str.upper().isin({'NO','FALSE','0'})].copy()
    d['Cancer_type']=d.Cancer_type.astype(str).str.strip()
    nm={'YES':1,'Y':1,'TRUE':1,'1':1,'NO':0,'N':0,'FALSE':0,'0':0,'NONE':0}
    for a,b in [('Common_RBP_overlap','RBP_overlap_ml'),('RegulomeDB_overlap','RegulomeDB_overlap_ml'),('TSS_overlap','TSS_overlap_ml')]:
        d[b]=d[a].astype(str).str.strip().str.upper().map(nm)
    d['TSS_count']=pd.to_numeric(d.TSS_count,errors='coerce')
    d['Chromosome']=d.Chromosome.astype(str).map(lambda c:c if c.lower().startswith('chr') else 'chr'+c)
    d['Gene']=d.Gene.fillna('').astype(str).str.strip().str.replace(r'\s*\(from overlapping TSS BED\)$','',regex=True,case=False).str.strip()
    cs=lambda v:0 if pd.isna(v) or not str(v).strip() else sum(1 for i in str(v).split(';') if i.strip())
    d['RBP_site_count']=d.Common_RBP_details.map(cs).astype(float)
    d['RegulomeDB_site_count']=d.RegulomeDB_details.map(cs).astype(float)
    d['_coord']=d.Chromosome+':'+d.Start_0based.astype(int).astype(str)+'-'+d.End_0based.astype(int).astype(str)
    u=d.groupby('Cancer_type')['_coord'].nunique(); d=d[d.Cancer_type.isin(u[u>=10].index)]
    d=d.sort_values(['Gene','Cancer_type'],kind='mergesort').reset_index(drop=True)
    return d

BASE=['Chromosome','Gene','Start_0based']; RBP=['RBP_overlap_ml','RBP_site_count']; REG=['RegulomeDB_overlap_ml','RegulomeDB_site_count']; TSS=['TSS_overlap_ml','TSS_count']
CONFIGS={'A':BASE,'B':BASE+RBP,'C':BASE+REG,'D':BASE+RBP+REG,'E':BASE+RBP+REG+TSS}

def prep_transformer(feats, scale=True):
    cat=[c for c in ['Chromosome','Gene'] if c in feats]; num=[c for c in feats if c not in cat]
    t=[]
    if cat: t.append(('cat',Pipeline([('imputer',SimpleImputer(strategy='most_frequent')),('onehot',OneHotEncoder(handle_unknown='ignore'))]),cat))
    if num: t.append(('num',Pipeline([('imputer',SimpleImputer(strategy='median'))]+([('scaler',StandardScaler())] if scale else [])),num))
    return ColumnTransformer(t,remainder='drop')

def gb(feats, seed=42):
    return Pipeline([('preprocess',prep_transformer(feats)),('classifier',GradientBoostingClassifier(n_estimators=100,learning_rate=0.03,max_depth=3,random_state=seed))])

def splits(d, design, seed=42):
    y=d.Cancer_type
    if design=='strat': return list(StratifiedKFold(10,shuffle=True,random_state=seed).split(d,y))
    g={'coord':d._coord,'gene':d.Gene.str.upper(),'region':d.Chromosome+':'+(d.Start_0based//1_000_000).astype(str)}[design]
    return list(StratifiedGroupKFold(10,shuffle=True,random_state=seed).split(d,y,groups=g))

def evaluate(d, make_model, feats, sp, y=None):
    y=d.Cancer_type if y is None else y
    cls=sorted(y.unique()); oof=np.empty(len(y),dtype=object); P=np.zeros((len(y),len(cls))); fa=[]
    for tr,te in sp:
        m=make_model(feats).fit(d.iloc[tr][feats],y.iloc[tr]); p=m.predict(d.iloc[te][feats]); oof[te]=p
        fa.append(accuracy_score(y.iloc[te],p))
        if hasattr(m,'predict_proba'):
            pr=m.predict_proba(d.iloc[te][feats])
            for j,c in enumerate(m.classes_): P[te,cls.index(c)]=pr[:,j]
    try: auc=roc_auc_score(y,P,labels=cls,multi_class='ovr',average='macro')
    except Exception: auc=np.nan
    return dict(acc=accuracy_score(y,oof),bal=balanced_accuracy_score(y,oof),f1=f1_score(y,oof,labels=cls,average='macro',zero_division=0),auc=auc,fold_mean=np.mean(fa),fold_sd=np.std(fa,ddof=1),folds=fa,oof=oof)
