import argparse,os
from pathlib import Path
import joblib
import pandas as pd
import numpy as np
import rdkit,sklearn
from chem import Chem,DataStructs,NAMES,GEN,parent,scaffold,descriptors

def screen(input_path,output_path,model_path):
    a=pd.read_csv(input_path,dtype=str,keep_default_na=False)
    if not {'compound_id','smiles'}<=set(a):
        raise ValueError('CSV requires compound_id,smiles')
    b=joblib.load(model_path)
    if (b['features'],b['rdkit'],b['sklearn'])!=(NAMES,rdkit.__version__,sklearn.__version__):
        raise ValueError('model/descriptor environment mismatch')
    act=np.flatnonzero(b['labels']==1)
    records=[]
    unique={}
    vectors=[]
    for i,(cid,raw) in enumerate(a[['compound_id','smiles']].itertuples(index=False,name=None),1):
        row=dict(input_row=i,compound_id=cid,smiles=raw)
        records.append(row)
        try:
            if not cid.strip():
                raise ValueError('missing_id')
            key=parent(raw)
            row['canonical_smiles']=key
            if key not in unique:
                m=Chem.MolFromSmiles(key)
                vector=descriptors(m)
                sims=np.asarray(DataStructs.BulkTanimotoSimilarity(GEN.GetFingerprint(m),b['fps']))
                near=int(sims.argmax())
                unique[key]=dict(representative_row=i,representative_id=cid,scaffold=scaffold(m),
                                 nearest_train_id=b['ids'][near],nearest_similarity=sims[near],
                                 active_similarity=sims[act].max())
                vectors.append(vector)
                row['status']='scored'
            else:
                row['status']='duplicate'
        except Exception as exc:
            row['status']='error'
            row['reason']=str(exc)
    if unique:
        scores=b['model'].predict_proba(np.stack(vectors))[:,1]
        for item,score in zip(unique.values(),scores):
            item['score']=score
        for rank,key in enumerate(sorted(unique,key=lambda k:(-unique[k]['score'],k)),1):
            unique[key]['rank']=rank
    for row in records:
        if row['status']!='error':
            row.update(unique[row['canonical_smiles']])
    columns='rank compound_id smiles canonical_smiles score nearest_train_id nearest_similarity active_similarity scaffold status representative_id representative_row input_row reason'.split()
    out=pd.DataFrame(records).reindex(columns=columns).sort_values(['rank','input_row'])
    dest=Path(output_path)
    import tempfile
    with tempfile.NamedTemporaryFile(dir=dest.parent,delete=False,mode='w',suffix='.csv') as f:
        out.to_csv(f,index=False)
    os.replace(f.name,dest)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('input')
    p.add_argument('output')
    p.add_argument('--model',default='models/extra_trees.joblib')
    args=p.parse_args()
    screen(args.input,args.output,args.model)
