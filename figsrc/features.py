from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from train import features
from prepare import PANEL,normalize

out=Path('results/fig1')
out.mkdir(exist_ok=True)
a=pd.read_csv('data/cohort.csv.gz')
old=set(pd.read_csv('data/label_audit.csv').NSC)
parts=[]
for b in pd.read_csv('raw/GI50.zip',chunksize=250000,dtype={'EXPID':str}):
    yy=b.EXPID.str[:2].astype(int)
    is_panel=b.CELL_NAME.isin(PANEL) & b.PANEL_CODE.eq('MEL')
    old.update(b.loc[is_panel & ((yy<=19)|(yy>=80)),'NSC'])
    parts.append(b.loc[is_panel & yy.between(20,22) & b.CONCENTRATION_UNIT.eq('M') & b.COUNT.eq(1)])
b=pd.concat(parts).dropna(subset=['LOG_HI_CONCENTRATION','AVERAGE'])
b=b.loc[~b.NSC.isin(old) & (b.AVERAGE<=b.LOG_HI_CONCENTRATION+0.00005)].copy()
at_top=np.isclose(b.AVERAGE,b.LOG_HI_CONCENTRATION,atol=0.00005,rtol=0)
dose=10**(6+b.AVERAGE)
b['low']=np.where(at_top,dose,0)
b['high']=np.where(at_top,np.inf,dose)
cells=b.groupby(['NSC','CELL_NAME'])[['low','high']].median()
r=cells.groupby(level=0).median()
r['label']=np.select([r.high<=10,r.low>=32],[1,0],default=-1)
r=r.loc[(cells.groupby(level=0).size()==len(PANEL)) & (r.label>=0)].reset_index()
mapping=pd.read_csv('raw/nsc_smiles.csv').dropna().drop_duplicates()
r=r.merge(mapping[~mapping.NSC.duplicated(keep=False)],on='NSC')
r[['smiles','scaffold','status']]=[normalize(s) for s in r.SMILES]
r=r.loc[r.status.eq('ok') & ~r.smiles.isin(a.smiles)].copy()
r=r.loc[r.groupby('smiles').label.transform('nunique')==1].sort_values('NSC').drop_duplicates('smiles')
r['split']='temporal'
r['compound_id']='NSC-'+r.NSC.astype(str)
data=pd.concat([a,r],ignore_index=True)[['compound_id','smiles','scaffold','label','split']]
assert not data.compound_id.duplicated().any() and not data.smiles.duplicated().any()
data.to_csv(out/'cohorts.csv.gz',index=False)
with ProcessPoolExecutor(8) as pool:
    X=np.stack(list(pool.map(features,data.smiles,chunksize=48)))
np.save(out/'X.npy',X)
print(data.groupby('split').label.agg(['size','sum']),flush=True)
