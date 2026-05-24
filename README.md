# bio-plot

**Zero-dependency bioinformatics plotting templates.** 26 categories, 100+ publication-quality figure templates — pure Python (matplotlib + numpy/scipy) with companion R (ggplot2) versions.

## Installation

```bash
pip install pandas numpy matplotlib scipy seaborn scikit-learn
```

就这 6 个包，没有其他依赖。

---

## 使用方式

### 方式 A：Claude Code 技能（推荐）

把 `bio-plot/` 文件夹放到项目的 `.claude/skills/` 目录下：

```
你的项目/
  .claude/
    skills/
      bio-plot/              ← 整个文件夹放这里
        SKILL.md
        references/plot-types.md
```

然后直接在 Claude Code 对话框里用自然语言描述需求，例如：

> "用 DEG_results.csv 画火山图，x轴是 logFC 列，y轴是 -log10(padj)，标注 top10 基因"
> "画一个分组箱线图，expression.csv，基因 TP53 按 tumor_stage 分组"
> "做个 PCA 图， metabolomics.csv， 第2到第50列是代谢物"

Claude 会自动识别你的意图，加载对应模板，读取你的数据，生成代码并运行出图。

**支持的中文触发词：** 作图、画图、生信图、火山图、热图、PCA图、箱线图、小提琴图、气泡图、韦恩图、曼哈顿图、KM曲线、ROC曲线、桑基图、弦图、网络图、单细胞图、系统发育树、序列logo、剂量反应、IC50、SHAP图、质谱图、色谱图……（完整列表见 SKILL.md 第 3 行）

---

### 方式 B：直接复制模板运行

如果你不用 Claude Code，打开 `references/plot-types.md`，搜索你需要的图，复制 Python 代码块，改一下文件路径和列名，直接 `python xxx.py` 运行。

**举例：画火山图**

1. 在 `plot-types.md` 里搜索 `### Volcano Plot`
2. 复制 Python 代码块到 `my_volcano.py`
3. 改两处：
   - `pd.read_csv("degs.csv")` → 你的文件路径
   - `df["log2FoldChange"]` / `df["padj"]` → 你的列名
4. 运行 `python my_volcano.py`，得到 `volcano.png`

```python
# 以火山图为例，从 plot-types.md 复制并改列名：
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

df = pd.read_csv("your_degs.csv")          # ← 改成你的文件
fc_col, p_col = "log2FoldChange", "padj"    # ← 改成你的列名

df["-log10_p"] = -np.log10(df[p_col])
up = df[(df[fc_col] > 1) & (df[p_col] < 0.05)]
down = df[(df[fc_col] < -1) & (df[p_col] < 0.05)]

fig, ax = plt.subplots(figsize=(8, 7))
ax.scatter(df[fc_col], df["-log10_p"], s=5, c="grey", alpha=0.5)
ax.scatter(up[fc_col], up["-log10_p"], s=15, c="#E64B35", label=f"Up ({len(up)})")
ax.scatter(down[fc_col], down["-log10_p"], s=15, c="#4DBBD5", label=f"Down ({len(down)})")
ax.axhline(-np.log10(0.05), ls="--", color="grey", lw=0.8)
ax.axvline(-1, ls="--", color="grey", lw=0.8); ax.axvline(1, ls="--", color="grey", lw=0.8)
ax.set_xlabel("log2 Fold Change"); ax.set_ylabel("-log10(p-value)")
ax.legend(); ax.set_title("Volcano Plot")
plt.tight_layout(); plt.savefig("volcano.png", dpi=300)
```

模板文件里有 100+ 个这样的可运行例子，每个都有 Python 版和 R 版。

---

## Why bio-plot?

- **Zero additional dependencies.** All 100+ templates rewritten to avoid niche packages (lifelines, networkx, plotly, adjustText, shap, etc.). Just numpy + matplotlib.
- **Self-contained templates.** Each code block is a complete, runnable script. Copy, adjust column names, execute.
- **Python + R.** Every plot type has both Python and R implementations side by side.
- **Publication-ready defaults.** 300 DPI, colorblind-friendly palettes (E64B35 / 4DBBD5 / 00A087), tight layouts.
- **Claude Code skill.** Drop `bio-plot/` into your project and Claude Code can generate any figure from your CSV/Excel data automatically.

## 26 Plot Categories (100+ Templates)

| # | Category | Count |
|---|----------|-------|
| 1 | Differential Expression | Volcano, MA, Heatmap, Correlation heatmap |
| 2 | Group Comparison | Boxplot, Violin, PCA, t-SNE/UMAP |
| 3 | Enrichment Analysis | Bubble, GO bar, Enrichment network, Ridge |
| 4 | General Statistics | Bar, Scatter+reg, Line, Venn, Pie, Histogram |
| 5 | Genomics & Variants | Manhattan, QQ, Lollipop, Waterfall/OncoPrint |
| 6 | Clinical & Survival | KM curve, ROC, Forest plot |
| 7 | Network & Advanced | PPI network, Chord, Sankey, Radar |
| 8 | Expression & Multi-sample | Raincloud, Pairwise, Trend, Stacked bar, Beeswarm |
| 9 | Quality Control | Dispersion, GC content, Saturation |
| 10 | Single-Cell | UMAP, Feature, Dotplot, Proportion, Pseudotime, Communication, Violin, Density |
| 11 | Genomics Tracks | Coverage, ATAC-seq, ChIP-seq metaplot, Hi-C, CNV, Methylation |
| 12 | Sequence & Phylogenetics | Tree, Sequence logo, Motif, Nucleotide comp, Alignment dot |
| 13 | Multi-Omics & Statistics | Correlation matrix, Parallel coords, Hexbin, Bland-Altman, Dumbbell, Swimmer, Waterfall, Donut, Ternary, Polar, 3D scatter |
| 14 | Splicing & Transcripts | Sashimi, Exon-intron, Isoform, Junction |
| 15 | Spatial Transcriptomics | Feature, Scatter pie, Neighborhood graph, Heatmap |
| 16 | Microbiome | Rarefaction, PCoA, Taxonomy, Co-occurrence |
| 17 | Drug Discovery | Dose-response, IC50, Sensitivity, Synergy, Drug-target |
| 18 | ML Model Evaluation | Confusion matrix, PR curve, Feature importance, SHAP, CV, Learning curve, Residuals |
| 19 | RNA Biology | RNA structure, Editing, miRNA-target, CLIP-seq |
| 20 | Population Genetics | PCA, Admixture, Fst scan, SFS, Tajima's D, LD heatmap |
| 21 | Protein Structure | Ramachandran, Contact map, RMSD, RMSF, SS timeline, MD PCA |
| 22 | Proteomics | Volcano, PSM, Coverage, Mass spectrum, PTM |
| 23 | Metabolomics | PCA scores, VIP, Pathway impact, TIC, Cloud |
| 24 | Immunology | V(D)J usage, CDR3, Clonotype, Spectratype, Diversity |
| 25 | Single-Cell Expanded | RNA velocity, Cell cycle, Regulon, Multi-omics, Ligand-receptor |
| 26 | Comparative Genomics | Synteny, Ka/Ks, Ks, Gene family, Pan-genome, WGA dot, Karyotype |

## Dependencies

**Python (guaranteed):** `pandas` `numpy` `matplotlib` `scipy` `seaborn` `scikit-learn`

That's it. No lifelines, no networkx, no plotly, no adjustText, no Bio — all replaced with pure numpy/matplotlib implementations:

- **Force-directed layout** (replaces networkx) — Fruchterman-Reingold algorithm in pure numpy
- **Sankey bezier flows** (replaces plotly) — matplotlib PathPatch cubic bezier
- **Venn diagrams** (replaces matplotlib_venn) — matplotlib Circle patches
- **Kaplan-Meier estimator** (replaces lifelines) — pure numpy survival computation
- **Sequence logo** (replaces logomaker) — matplotlib stacked bar
- **Phylogenetic tree** (replaces Bio.Phylo) — scipy dendrogram
- **PCoA** (replaces skbio) — numpy double-centering eigendecomposition
- **Ternary plot** (replaces python_ternary) — manual barycentric coordinate conversion
- **SHAP summary** (replaces shap) — reads precomputed values, matplotlib barh

## Project Structure

```
bio-plot/
  SKILL.md                  # Claude Code skill definition
  references/
    plot-types.md           # 100+ self-contained code templates (Python + R)
  tests/
    test_templates.py       # CI smoke tests (venn, sankey, network, KM, PCoA, etc.)
  .github/workflows/
    test.yml                # Auto-check: forbidden imports + template smoke tests
  README.md
  LICENSE
  .gitignore
```

## License

MIT — see [LICENSE](LICENSE)
