import tempfile
from pathlib import Path
import pandas as pd
from screen import screen

with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)
    a=pd.DataFrame(dict(compound_id=['base','salt','invalid','same','empty'],
                        smiles=['CCN','CC[NH3+].[Cl-]','??','NCC','']))
    a.to_csv(p/'input.csv',index=False)
    screen(p/'input.csv',p/'scored.csv','models/extra_trees.joblib')
    r=pd.read_csv(p/'scored.csv').sort_values('input_row')
    assert len(r)==len(a)
    assert r.status.tolist()==['scored','duplicate','error','duplicate','error']
    assert r.score.dropna().nunique()==r['rank'].dropna().nunique()==1
    assert r.loc[r.status=='error','reason'].notna().all()
    blind=pd.read_csv('data/blind.csv').sample(50,random_state=12)
    blind.to_csv(p/'blind.csv',index=False)
    screen(p/'blind.csv',p/'output.csv','models/extra_trees.joblib')
    c=pd.read_csv(p/'output.csv').merge(pd.read_csv('results/ranking.csv'),on='compound_id',validate='1:1')
    assert len(c)==50 and (c.score_x-c.score_y).abs().max()<1e-12
    print('PASS: salt, duplicate, invalid, empty and repeat scoring (50 blind structures)')
