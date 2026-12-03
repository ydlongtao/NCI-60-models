from concurrent.futures import ProcessPoolExecutor
import joblib
import numpy as np
import pandas as pd
import rdkit,sklearn
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from chem import Chem,NAMES,GEN,descriptors

def features(s):
    return descriptors(Chem.MolFromSmiles(s))

if __name__=='__main__':
    a=pd.read_csv('data/cohort.csv.gz')
    t=a.loc[a.split=='train'].reset_index(drop=True)
    with ProcessPoolExecutor(8) as pool:
        X=np.stack(list(pool.map(features,t.smiles,chunksize=40)))
    model=make_pipeline(SimpleImputer(strategy='median'),ExtraTreesClassifier(
        n_estimators=256,min_samples_leaf=2,max_features='sqrt',random_state=314159,n_jobs=8))
    model.fit(X,t.label)
    fps=[GEN.GetFingerprint(Chem.MolFromSmiles(s)) for s in t.smiles]
    joblib.dump(dict(model=model,features=NAMES,fps=fps,labels=t.label.to_numpy(),
                     ids=t.compound_id.tolist(),rdkit=rdkit.__version__,
                     sklearn=sklearn.__version__), 'models/extra_trees.joblib',compress=3)
    print('Model frozen',len(t),len(NAMES))
