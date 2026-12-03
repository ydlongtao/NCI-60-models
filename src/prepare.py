from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold
from chem import Chem,parent,scaffold

PANEL = ['LOX IMVI','M14','MALME-3M','SK-MEL-2','SK-MEL-28','SK-MEL-5','UACC-257','UACC-62']
def normalize(s):
    try:
        smi=parent(s)
        return smi,scaffold(Chem.MolFromSmiles(smi)),'ok'
    except Exception as e:
        return '', '', str(e)

def main():
    parts=[]
    for block in pd.read_csv('raw/GI50.zip',chunksize=250000,dtype={'EXPID':str}):
        b=block.loc[(block.PANEL_CODE=='MEL') & block.CELL_NAME.isin(PANEL) &
                    (block.CONCENTRATION_UNIT=='M') & (block.COUNT==1)].copy()
        year=b.EXPID.str[:2].astype(int)
        parts.append(b.loc[(year>=80)|(year<=19)])
    r=pd.concat(parts).dropna(subset=['AVERAGE','LOG_HI_CONCENTRATION'])
    r=r[r.AVERAGE<=r.LOG_HI_CONCENTRATION+0.00005].copy()
    dose=10**(6+r.AVERAGE)
    at_top=np.isclose(r.AVERAGE,r.LOG_HI_CONCENTRATION,rtol=0,atol=0.00005)
    # Low concentration is absent in the endpoint file. Bound all sub-maximum
    # readings conservatively, including potential left-censored measurements.
    r['low']=np.where(at_top,dose,0)
    r['high']=np.where(at_top,np.inf,dose)
    r['observed_uM']=dose
    r.to_csv('data/measurements.csv.gz',index=False)
    cells=r.groupby(['NSC','CELL_NAME'])[['low','high','observed_uM']].median()
    n=cells.groupby(level=0).median()
    n['lines']=cells.groupby(level=0).size()
    n['label']=np.select([n.high<=10,n.low>=32],[1,0],default=-1)
    n.to_csv('data/label_audit.csv')
    n=n[(n.lines==len(PANEL)) & (n.label>=0)].reset_index()
    mapping=pd.read_csv('raw/nsc_smiles.csv').dropna().drop_duplicates()
    mapping=mapping[~mapping.NSC.duplicated(keep=False)]
    n=n.merge(mapping,how='left',on='NSC')
    with ProcessPoolExecutor(8) as pool:
        cols=list(pool.map(normalize,n.SMILES.fillna(''),chunksize=64))
    n[['smiles','scaffold','status']]=cols
    n['compound_id']='NSC-'+n.NSC.astype(str)
    valid=n[n.status=='ok'].copy()
    conflict=valid.groupby('smiles').label.nunique()
    n.loc[n.smiles.isin(conflict[conflict>1].index),'status']='conflicting_structure_labels'
    n.to_csv('data/structure_audit.csv.gz',index=False)
    a=n[n.status=='ok'].sort_values('NSC').drop_duplicates('smiles').reset_index(drop=True)
    cv=StratifiedGroupKFold(5,shuffle=True,random_state=314159)
    train,test=next(cv.split(a,a.label,a.scaffold))
    assert not set(a.scaffold.iloc[train]) & set(a.scaffold.iloc[test])
    a['split']='train'
    a.loc[test,'split']='test'
    a.to_csv('data/cohort.csv.gz',index=False)
    a.loc[test,['compound_id','smiles']].to_csv('data/blind.csv',index=False)
    print(a.groupby('split').label.agg(['size','sum']),flush=True)

if __name__=='__main__':
    main()
