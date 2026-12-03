"""Plot the frozen model's existing blind-test predictions; no fitting."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve

root = Path(__file__).resolve().parents[1] / "results"
data = pd.read_csv(root / "ranking_revealed.csv")
metrics = json.loads((root / "metrics.json").read_text())
labels = data.label
assert (len(data), int(labels.sum())) == (metrics["test"], metrics["positives"])
plt.rcParams.update({"font.family": ["DejaVu Sans", "Droid Sans Fallback"], "font.size": 10,
                     "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
fig, (roc, pr, hits) = plt.subplots(1, 3, figsize=(12.7, 4.3), layout="constrained")
fig.suptitle(f"黑色素瘤药筛模型｜锁定测试集 {len(data):,} 个化合物，阳性 {labels.sum():,} 个", fontsize=15)
colors = ["#c55c27", "#397e9c", "#aeb4b8"]
budgets = [5, 10]
for i, (key, name) in enumerate([("score", "Extra Trees"), ("active_similarity", "Morgan 相似度")]):
    scores = data[key]
    x, y, _ = roc_curve(labels, scores)
    roc.plot(x, y, color=colors[i], lw=1.7, label=f"{name}  {roc_auc_score(labels, scores):.3f}")
    prec, recall, _ = precision_recall_curve(labels, scores)
    ap = average_precision_score(labels, scores)
    assert np.isclose(ap, metrics[key]["AP"])
    pr.step(recall, prec, where="post", color=colors[i], lw=1.6, label=f"{name}  {ap:.3f}")
    ranked = data.sort_values([key, "canonical_smiles"], ascending=[False, True])
    counts = [int(ranked.label.iloc[:metrics[key][f"k{b}"]].sum()) for b in budgets]
    assert counts == [metrics[key][f"hits{b}"] for b in budgets]
    bars = hits.bar(np.arange(2) + (i-1)*.235, counts, width=.21, color=colors[i], label=name)
    hits.bar_label(bars, padding=3, fontsize=9)
roc.plot([0,1],[0,1], "--", color=colors[2], lw=1)
pr.axhline(labels.mean(), ls="--", color="#858c90", lw=1, label=f"阳性比例  {labels.mean():.1%}")
random = [metrics["score"][f"random{b}"] for b in budgets]
bars = hits.bar(np.arange(2)+.235, random, width=.21, color=colors[2],label="随机期望")
hits.bar_label(bars, fmt="%.1f", padding=3, fontsize=9)
for ax, title, xlabel, ylabel in [(roc,"A　总体区分能力","假阳性率","真阳性率"),
                                  (pr,"B　阳性检出表现","召回率","精确率"),
                                  (hits,"C　固定筛选预算的命中数","按得分排名选取","命中活性化合物数")]:
    ax.set_title(title,loc="left",fontsize=12,pad=10)
    ax.set(xlabel=xlabel,ylabel=ylabel)
    ax.grid(axis="y",alpha=.14)
    ax.set_axisbelow(True)
for ax, title,loc in [(roc,"ROC AUC","lower right"),(pr,"平均精确率 AP","lower left")]:
    ax.set(xlim=(0,1),ylim=(0,1.02))
    ax.legend(title=title,loc=loc,frameon=False,fontsize=8)
hits.set_xticks([0,1],[f"前 {b}%（{metrics['score'][f'k{b}']} 个）" for b in budgets])
hits.set_ylim(0, max(counts)*1.24)
hits.legend(loc="upper left",frameon=False,fontsize=8)
for extension in ["png","pdf"]:
    fig.savefig(root / "fig1" / f"frozen-performance.{extension}",dpi=220)
