import json
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

def metrics(y,s):
    order=np.argsort(-s,kind='stable')
    out={'AP':average_precision_score(y,s)}
    for pc in [5,10]:
        k=int(np.ceil(len(y)*pc/100))
        hits=int(y[order[:k]].sum())
        out.update({f'k{pc}':k,f'hits{pc}':hits,f'random{pc}':k*y.mean(),
                    f'EF{pc}':hits/(k*y.mean())})
    return out

if __name__=='__main__':
    ranks=pd.read_csv('results/ranking.csv')
    cohort=pd.read_csv('data/cohort.csv.gz')
    test=cohort[cohort.split=='test']
    assert len(ranks)==len(test) and ranks.status.eq('scored').all()
    a=test[['compound_id','label']].merge(ranks,on='compound_id',validate='1:1').sort_values('canonical_smiles')
    assert len(a)==len(test)
    y=a.label.to_numpy()
    groups=list(a.reset_index(drop=True).groupby('scaffold').indices.values())
    rng=np.random.default_rng(314159)
    res={'train':len(cohort)-len(a),'test':len(a),'positives':int(y.sum()),'scaffolds':len(groups)}
    for column in ['score','active_similarity']:
        s=a[column].to_numpy()
        res[column]=metrics(y,s)
    draws={k:[] for k in ['score','active_similarity']}
    for it in range(1000):
        ix=np.concatenate([groups[i] for i in rng.integers(0,len(groups),len(groups))])
        if len(np.unique(y[ix]))<2:
            continue
        ix.sort()
        for col in draws:
            draws[col].append(metrics(y[ix],a[col].to_numpy()[ix]))
    for col in draws:
        for key in ['AP','EF5','EF10']:
            res[col][key+'_CI']=np.percentile([m[key] for m in draws[col]],[2.5,97.5]).tolist()
    with open('results/metrics.json','w') as f:
        json.dump(res,f,indent=2)
    a.sort_values('rank').to_csv('results/ranking_revealed.csv',index=False)
    print(json.dumps(res,indent=2))
