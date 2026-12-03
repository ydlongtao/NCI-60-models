import json
from pathlib import Path
import pandas as pd
from chem import NAMES
m=json.loads(Path('results/metrics.json').read_text())
a=pd.read_csv('data/cohort.csv.gz')
m0=m['score']
def interval(v):
    return f'{v[0]:.2f}–{v[1]:.2f}'
supported=m0['EF5_CI'][0]>1
text=f"""# NCI-60 黑色素瘤药筛验证报告

简体中文 · [English](validation.en.md)

按预先约定的 EF@5% 判据，本次结果为**{'支持用模型优先筛选' if supported else '排序能力待验证'}**。前 {m0['k5']} 个独立结构实际命中 {m0['hits5']} 个，随机期望 {m0['random5']:.1f} 个，相差 {m0['hits5']-m0['random5']:+.1f} 个。

基于 NCI/DTP 公开数据重建，作者补充矩阵未取得。使用 {len(NAMES)} 个 RDKit 二维描述符。训练集 {m['train']:,} 个结构（阳性 {int(a.loc[a.split=='train','label'].sum()):,} 个），锁定集 {m['test']:,} 个（阳性 {m['positives']:,} 个，占 {m['positives']/m['test']:.1%}），覆盖 {m['scaffolds']:,} 个测试骨架组，与训练集骨架交集为零。公开测试库用内部库同一筛选入口打分后揭盲。

| 方法 | 预算 | 命中／入选 | 随机期望 | 富集倍数（95% 区间） |
|---|---:|---:|---:|---:|
"""
for name,key in [('Extra Trees','score'),('Morgan 相似度','active_similarity')]:
    b=m[key]
    for pc in [5,10]:
        text+=f"| {name} | 前 {pc}% | {b[f'hits{pc}']}/{b[f'k{pc}']} | {b[f'random{pc}']:.1f} | {b[f'EF{pc}']:.2f}（{interval(b[f'EF{pc}_CI'])}） |\n"
    text+='\n' if key=='active_similarity' else ''
for name,key in [('Extra Trees','score'),('Morgan 相似度','active_similarity')]:
    b=m[key]
    text+=f"{name} 全排名平均精确率 AP 为 {b['AP']:.3f}（95% 区间 {interval(b['AP_CI'])}）。\n\n"
text+=f"""前 5% 相比相似度基线，Extra Trees 的实际命中数差为 {m0['hits5']-m['active_similarity']['hits5']:+d}。这是同一批测试分子的点估计。

适用范围为面板齐全、标签界限明确且可标准化的单分子。八株面板、时间窗和保守的检测限处理详见 README。实际内部库的活性比例与化学空间可能不同，绝对命中率需用实验验证。

完整排序见 ranking.csv，揭盲结果见 ranking_revealed.csv，指标和区间见 metrics.json。
"""
text += "\n## 冻结药筛模型的锁定测试表现\n\n![冻结模型与相似度基线的 ROC、精确率–召回率及前列命中数](fig1/frozen-performance.png)\n\nA、B 使用同一批留出化合物的连续得分。C 按唯一结构计数，灰柱为同等预算下随机挑选的期望命中数。\n"
caption = Path('results/fig1/caption.md')
if caption.exists():
    text += '\n' + caption.read_text()
Path('results/验证报告.md').write_text(text)
