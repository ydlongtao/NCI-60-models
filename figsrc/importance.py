from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.impute import SimpleImputer
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.inspection import permutation_importance
from chem import NAMES

p=Path('results/fig1')
data=pd.read_csv(p/'cohorts.csv.gz')
keep=data.split=='train'
X=np.load(p/'X.npy')[keep]
y=data.label[keep].to_numpy()
folds=list(StratifiedGroupKFold(5,shuffle=True,random_state=314159).split(X,y,data.scaffold[keep]))

def evaluate(fold):
    train,test=folds[fold]
    imp=SimpleImputer(strategy='median').fit(X[train])
    model=ExtraTreesClassifier(n_estimators=256,max_features='sqrt',min_samples_leaf=2,
                               random_state=314159,n_jobs=1)
    model.fit(imp.transform(X[train]),y[train])
    result=permutation_importance(model,imp.transform(X[test]),y[test],scoring='roc_auc',
                                  n_repeats=1,random_state=314159+fold,n_jobs=1)
    return pd.DataFrame(dict(feature=NAMES,fold=fold+1,delta_auc=result.importances_mean))

if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:
        pd.concat(pool.map(evaluate,range(5))).to_csv(p/'importance.csv',index=False)
