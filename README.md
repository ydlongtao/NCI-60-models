# NCI-60 黑色素瘤表型药筛

简体中文 · [English](README.en.md)

根据化合物结构，对黑色素瘤细胞系的生长抑制活性进行排序。项目用 NCI/DTP 公开数据重建训练队列，并提供冻结的 Extra Trees 模型、Morgan 相似度基线、逐化合物测试榜单和复现实验代码。

> [!IMPORTANT]
> **就优先筛选候选分子而言，当前 AI 模型与传统 Morgan 相似度方法表现基本相当，尚未显示出突破传统方法的优势。** 在锁定测试集排名前 5% 的 236 个分子中，Extra Trees 命中 233 个，Morgan 基线命中 232 个，仅相差 1 个。两者相对随机筛选均有约 2.13 倍富集。全榜指标上 Extra Trees 的点估计更高；本次结果不足以断言其在新化合物库中稳定优于相似度基线。

## 实际测试表现

18,847 个结构用于训练，4,711 个结构用于锁定测试，两组骨架互斥。测试集中有 2,179 个阳性，约占 46.3%。同一批测试分子分别按模型得分和与训练集阳性分子的最高 Morgan/Tanimoto 相似度排序。

| 指标 | Extra Trees | Morgan 相似度 | 随机期望 |
|---|---:|---:|---:|
| 前 5% 命中数（236 个） | 233 | 232 | 109.2 |
| 前 10% 命中数（472 个） | 463 | 454 | 218.3 |
| 全排名平均精确率 AP | 0.898 | 0.816 | — |

![冻结模型与 Morgan 基线的锁定测试结果](results/fig1/frozen-performance.png)

模型在后续年份 NCI 时间留出队列中的 ROC AUC 为 0.728，低于内部测试的 0.904。内部库的化学空间、阳性比例和实际实验命中率需另行验证。[完整报告](results/验证报告.md) · [测试榜单与标签](results/ranking_revealed.csv) · [Fig. 1B–F](results/fig1/Fig1B-F.pdf)

## 使用冻结模型

在 Linux、Python 3.12 环境下运行。以下示例用公开测试库演示。自己的 CSV 使用 UTF-8 编码，包含两列 `compound_id,smiles`。

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum -c models/SHA256SUMS
./run screen data/blind.csv example-ranking.csv
```

输出按唯一标准化结构排名，包含模型得分、最近训练结构及其相似度、骨架、重复条目映射和无法处理的原因。模型得分未经概率校准。

## 方法与复现

用固定八株面板的 GI₅₀ 中位数定义表型活性，≤10 µM 为活性，≥32 µM 为非活性。仅纳入覆盖完整且考虑测量边界后仍能定类的结构。模型读取 153 个 RDKit 二维描述符。Morgan 基线采用半径 2、2048 位指纹。

```bash
# 从 NCI 取得本项目使用的固定原始快照
tail -n +2 raw/SOURCES.tsv | while read -r file url; do
  curl -fL --retry 3 "$url" -o "raw/$file" || exit 1
done
sha256sum -c raw/SHA256SUMS
./run train
./run validate
```

原始数据由美国国家癌症研究所 Developmental Therapeutics Program 提供，化合物用 NSC 编号追溯。仓库包含公开队列、数据校验和及冻结模型。完整的标签边界与结构去重规则见[建模方法](docs/建模方法.md)。训练、拆分和数据清洗见 [prepare.py](src/prepare.py)，补充模型、图表和版本见 [figsrc](figsrc)。[NCI/DTP 数据入口](https://dctd.cancer.gov/data-tools-biospecimens/data/bulk-data-downloads)

## 参考论文与附件许可

Xiao Li 等，*AI-Driven Discovery of Nodakenin as a Novel Molecular Glue Targeting the TRIM28-NR4A1-LCN2 Axis to Induce Ferroptosis in Melanoma*，Advanced Science，2026，e78734。© 2026 The Authors，Wiley-VCH GmbH 出版。仓库收录用户提供的原始 PDF，未作修改。论文按 Creative Commons Attribution 4.0 International 许可分发。本项目基于公开数据独立实施。[论文 PDF](papers/ADVS-9999-e78734.pdf) · [原文 DOI](https://doi.org/10.1002/advs.78734) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
