"""Plot the frozen model's existing blind-test predictions; no fitting."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve

parser = argparse.ArgumentParser()
parser.add_argument("--language", choices=("zh", "en"), default="zh")
language = parser.parse_args().language

def label(chinese, english):
    return english if language == "en" else chinese

root = Path(__file__).resolve().parents[1] / "results"
data = pd.read_csv(root / "ranking_revealed.csv")
metrics = json.loads((root / "metrics.json").read_text())
labels = data.label
assert (len(data), int(labels.sum())) == (metrics["test"], metrics["positives"])
plt.rcParams.update({"font.family": ["DejaVu Sans", "Droid Sans Fallback"], "font.size": 10,
                     "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
fig, (roc, pr, hits) = plt.subplots(1, 3, figsize=(12.7, 4.3), layout="constrained")
fig.suptitle(label(f"黑色素瘤药筛模型｜锁定测试集 {len(data):,} 个化合物，阳性 {labels.sum():,} 个", f"Melanoma screening | Locked test set: {len(data):,} compounds, {labels.sum():,} active"), fontsize=15)
colors = ["#c55c27", "#397e9c", "#aeb4b8"]
budgets = [5, 10]
for i, (key, name) in enumerate([("score", "Extra Trees"), ("active_similarity", label("Morgan 相似度", "Morgan similarity"))]):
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
pr.axhline(labels.mean(), ls="--", color="#858c90", lw=1, label=label(f"阳性比例  {labels.mean():.1%}", f"Prevalence  {labels.mean():.1%}"))
random = [metrics["score"][f"random{b}"] for b in budgets]
bars = hits.bar(np.arange(2)+.235, random, width=.21, color=colors[2],label=label("随机期望", "Random expectation"))
hits.bar_label(bars, fmt="%.1f", padding=3, fontsize=9)
for ax, title, xlabel, ylabel in [(roc,label("A　总体区分能力", "A   Discrimination"),label("假阳性率", "False-positive rate"),label("真阳性率", "True-positive rate")),
                                  (pr,label("B　阳性检出表现", "B   Precision and recall"),label("召回率", "Recall"),label("精确率", "Precision")),
                                  (hits,label("C　固定筛选预算的命中数", "C   Hits at fixed budgets"),label("按得分排名选取", "Fraction of ranked library"),label("命中活性化合物数", "Active compounds recovered"))]:
    ax.set_title(title,loc="left",fontsize=12,pad=10)
    ax.set(xlabel=xlabel,ylabel=ylabel)
    ax.grid(axis="y",alpha=.14)
    ax.set_axisbelow(True)
for ax, title,loc in [(roc,"ROC AUC","lower right"),(pr,label("平均精确率 AP", "Average precision"),"lower left")]:
    ax.set(xlim=(0,1),ylim=(0,1.02))
    ax.legend(title=title,loc=loc,frameon=False,fontsize=8)
hits.set_xticks([0,1],[label(f"前 {b}%（{metrics['score'][f'k{b}']} 个）", f"Top {b}% (n={metrics['score'][f'k{b}']})") for b in budgets])
hits.set_ylim(0, max(counts)*1.24)
hits.legend(loc="upper left",frameon=False,fontsize=8)
stem = label("frozen-performance", "frozen-performance.en")
for extension in ["png","pdf"]:
    fig.savefig(root / "fig1" / f"{stem}.{extension}",dpi=220)
