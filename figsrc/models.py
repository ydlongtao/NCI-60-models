from pathlib import Path
import copy
import joblib
import numpy as np
import pandas as pd
import torch
from torch import nn
from sklearn.ensemble import RandomForestClassifier,BaggingClassifier
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score
from lightgbm import LGBMClassifier
from xgboost import XGBClassifier

p=Path('results/fig1')
a=pd.read_csv(p/'cohorts.csv.gz')
x=np.load(p/'X.npy')
tr=a.split.eq('train').to_numpy()
y=a.label.to_numpy()
b=a.loc[~tr,['compound_id','split','label']].copy()
frozen=joblib.load('models/extra_trees.joblib')['model']
b['Extra Trees']=frozen.predict_proba(x[~tr])[:,1]
im=SimpleImputer(strategy='median').fit(x[tr])
z=im.transform(x)
models={'Random Forest':RandomForestClassifier(n_estimators=256,min_samples_leaf=2),
        'LightGBM':LGBMClassifier(n_estimators=200,learning_rate=.05,verbosity=-1),
        'XGBoost':XGBClassifier(n_estimators=200,max_depth=5,learning_rate=.05),
        'Bagging':BaggingClassifier(n_estimators=100)}
for name,model in models.items():
    model.set_params(n_jobs=6,random_state=314159)
    model.fit(z[tr],y[tr])
    b[name]=model.predict_proba(z[~tr])[:,1]
torch.set_num_threads(2)
torch.manual_seed(314159)
cv=StratifiedGroupKFold(5,shuffle=True,random_state=1701)
t,v=next(cv.split(x[tr],y[tr],a.scaffold[tr]))
ids=np.flatnonzero(tr)
t,v=ids[t],ids[v]
im=SimpleImputer(strategy='median').fit(x[t])
scaler=StandardScaler().fit(im.transform(x[t]))
xx=torch.tensor(scaler.transform(im.transform(x)),dtype=torch.float32)
yy=torch.tensor(y,dtype=torch.float32)
net=nn.Sequential(nn.Linear(xx.shape[1],32),nn.ReLU(),nn.Dropout(.40),
                  nn.Linear(32,8),nn.ReLU(),nn.Dropout(.25),nn.Linear(8,1))
opt=torch.optim.Adam(net.parameters(),lr=.0001)
criterion=nn.BCEWithLogitsLoss()
hist=[]
best=float('inf')
def loss(i):
    logits=net(xx[i]).ravel()
    penalty=.001*(net[0].weight.square().sum()+net[3].weight.square().sum())
    return criterion(logits,yy[i])+penalty, logits

for epoch in range(1,501):
    net.train()
    for ix in torch.randperm(len(t)).split(32):
        opt.zero_grad()
        loss(t[ix.numpy()])[0].backward()
        opt.step()
    net.eval()
    with torch.no_grad():
        lt,st=loss(t)
        lv,sv=loss(v)
        hist.append((epoch,float(lt),float(lv),roc_auc_score(y[t],st),roc_auc_score(y[v],sv)))
        if float(lv)<best:
            best=float(lv)
            chosen=epoch
            weights=copy.deepcopy(net.state_dict())
        if epoch-chosen>=25:
            break
net.load_state_dict(weights)
net.eval()
with torch.no_grad():
    b['DNN']=net(xx[~tr]).ravel().sigmoid().numpy()
pd.DataFrame(hist,columns=['epoch','train_loss','val_loss','train_auc','val_auc']).to_csv(p/'history.csv',index=False)
b.to_csv(p/'predictions.csv',index=False)
ref=pd.read_csv('results/ranking.csv').set_index('compound_id')
test=b[b.split=='test'].set_index('compound_id')
np.testing.assert_allclose(test['Extra Trees'],ref.loc[test.index,'score'],atol=1e-12)
print('best epoch',chosen,'stop',epoch,'DNN train/val',len(t),len(v),flush=True)
