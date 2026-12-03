from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve,roc_auc_score

p=Path('results/fig1')
pred=pd.read_csv(p/'predictions.csv')
h=pd.read_csv(p/'history.csv')
imp=pd.read_csv(p/'importance.csv')
colors={'Extra Trees':'#df743c','Random Forest':'#39a779','LightGBM':'#cb6483',
        'XGBoost':'#f2a316','Bagging':'#85bce3','DNN':'#277ab7'}
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.titleweight':'medium',
                     'axes.linewidth':.8,'pdf.fonttype':42,'font.family':'DejaVu Sans'})
fig=plt.figure(figsize=(12,8.3),layout='constrained')
grid=fig.add_gridspec(2,12,height_ratios=[1.12,1],hspace=.13)
axes=[fig.add_subplot(grid[0,:6]),fig.add_subplot(grid[0,6:]),
      fig.add_subplot(grid[1,:3]),fig.add_subplot(grid[1,3:6]),fig.add_subplot(grid[1,6:])]
stats=[]
for ax,split,title in zip(axes[:2],['test','temporal'],['Locked internal test','Temporal validation, 2020–2022']):
    df=pred[pred.split==split]
    ax.set_title(f'{title}\n{len(df):,} compounds · {int(df.label.sum()):,} active',pad=8)
    for name,color in colors.items():
        fpr,tpr,_=roc_curve(df.label,df[name])
        auc=roc_auc_score(df.label,df[name])
        stats.append((split,name,auc))
        ax.plot(fpr,tpr,color=color,lw=1.45,label=f'{name}  {auc:.3f}')
    ax.plot([0,1],[0,1],'--',color='#aaa',lw=.8,label='Chance')
    ax.set(xlim=(0,1),ylim=(0,1.01),xlabel='False-positive rate',ylabel='True-positive rate',aspect='equal')
    ax.legend(loc='lower right',frameon=False,fontsize=8,title='ROC AUC',title_fontsize=8)
best=int(h.loc[h.val_loss.idxmin(),'epoch'])
for ax,key,title,ylabel in zip(axes[2:4],['loss','auc'],['DNN learning curves','DNN learning curves'],['Loss (BCE + L2)','ROC AUC']):
    for prefix,label,color in [('train','Training','#247bb6'),('val','Validation','#e27842')]:
        ax.plot(h.epoch,h[prefix+'_'+key],color=color,lw=1.3,label=label)
    ax.axvline(best,ls='--',color='#36a979',lw=1,label=f'Best epoch {best}')
    ax.set(xlabel='Epoch',ylabel=ylabel,title=title)
    ax.legend(frameon=False,fontsize=8)
ax=axes[-1]
order=imp.groupby('feature').delta_auc.mean().nlargest(10).index[::-1]
for y,name in enumerate(order):
    vals=imp.loc[imp.feature==name,'delta_auc']
    mu=vals.mean()
    ax.barh(y,mu,height=.53,color='#f2d3cf')
    ax.errorbar(mu,y,xerr=vals.std(),fmt='none',ecolor='#73777b',capsize=2,lw=.85)
    ax.scatter(vals,y+np.linspace(-.105,.105,len(vals)),s=18,color='#79aecb',edgecolors='white',linewidths=.25,zorder=3)
ax.axvline(0,color='#999',lw=.7)
ax.set(yticks=range(10),yticklabels=order,xlabel='Decrease in held-out ROC AUC',title='Training-only permutation importance')
for ax,letter in zip(axes,'BCDEF'):
    ax.annotate(letter,(0,1),xytext=(-23,18),xycoords='axes fraction',textcoords='offset points',weight='bold',fontsize=15)
    ax.tick_params(labelsize=8)
fig.savefig(p/'Fig1B-F.pdf',bbox_inches='tight')
fig.savefig(p/'Fig1B-F.png',dpi=230,bbox_inches='tight')
pd.DataFrame(stats,columns=['split','model','roc_auc']).to_csv(p/'auc.csv',index=False)
caption=f"""## 图 1B–F　六种模型的区分能力、训练轨迹与特征贡献

![图 1B–F，六种分类器在两个队列上的 ROC、DNN 学习曲线和 Extra Trees 置换重要性](fig1/Fig1B-F.png)

**B｜锁定内部测试。** 使用原项目的 4,711 个留出化合物。六条 ROC 均由逐化合物连续得分计算，图例给出 AUC。Extra Trees 沿用冻结模型，逐项核对了原榜单得分。

**C｜同来源时间验证。** 用 2020–2022 年 NCI/DTP 数据构建时间留出集，沿用八株面板和 GI₅₀ 标签规则，排除早年面板已出现的 NSC 及与建模队列相同的标准化结构。共 1,542 个化合物，其中 1,487 个阳性、55 个阴性。该队列可与开发集共享骨架，阴性数较少，结果对少量阴性样本敏感；论文此处使用独立的 NExT SAR 队列。

**D、E｜DNN 学习曲线。** 在原训练集内按骨架划出早停验证集，使用 153→32→8→1 全连接网络。蓝线为训练集、橙线为验证集；D 为二元交叉熵加 L2 正则项，E 为 ROC AUC。绿色虚线标出验证损失最低的第 {best} 轮，训练于第 {len(h)} 轮结束，B、C 使用最佳轮权重。

**F｜描述符置换重要性。** 仅用原训练集，按骨架分层分组做五折。每折重新训练 Extra Trees，在该折留出数据上逐列置换一次，以 ROC AUC 的下降量衡量贡献。按五折平均值选前十项。蓝点为各折结果，浅粉条为均值，灰色误差线为折间标准差。特征名对应本项目 RDKit 描述符。

本图沿用参考论文的面板安排和近似配色，使用本项目数据重新计算。补充的比较模型仅用于这组图，内部库筛选继续调用原冻结模型。
"""
(p/'caption.md').write_text(caption)
