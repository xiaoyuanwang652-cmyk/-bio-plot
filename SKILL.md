---
name: bio-plot
description: This skill should be used when the user asks to generate bioinformatics plots — "作图", "画图", "生信图", "火山图", "热图", "PCA图", "箱线图", "小提琴图", "富集分析图", "气泡图", "韦恩图", "MA图", "散点图", "柱状图", "折线图", "饼图", "聚类图", "t-SNE图", "UMAP图", "GO图", "KEGG图", "表达量图", "曼哈顿图", "QQ图", "生存曲线", "KM曲线", "ROC曲线", "森林图", "弦图", "桑基图", "网络图", "雷达图", "棒棒糖图", "突变景观", "瀑布图", "Raincloud图", "云雨图", "配对散点图", "相关矩阵图", "时序表达图", "堆叠柱状图", "Alluvial图", "冲积图", "QC图", "质控图", "单细胞图", "Dotplot", "Feature图", "轨迹图", "拟时序图", "细胞通讯图", "基因组track", "覆盖度图", "ATAC-seq图", "ChIP-seq图", "Hi-C图", "CNV图", "圈图", "甲基化图", "系统发育树", "进化树", "序列logo", "motif图", "Sashimi图", "剪接图", "转录本结构", "多组学图", "hexbin图", "Bland-Altman图", "dumbbell图", "swimmer图", "泳道图", "donut图", "环形图", "三元图", "极坐标图", "平行坐标图", "3D散点图", "空间转录组", "空间表达图", "空间散点饼图", "微生物组图", "菌群图", "多样性图", "稀释曲线", "PCoA图", "NMDS图", "LEfSe图", "分类组成图", "进化分支图", "剂量反应", "IC50曲线", "量效曲线", "EC50图", "药物敏感性", "协同作用", "耐药图", "混淆矩阵", "Precision-Recall曲线", "特征重要性", "SHAP图", "交叉验证图", "学习曲线", "RNA结构", "RNA二级结构", "Ramachandran图", "蛋白接触图", "RMSD图", "B-factor图", "Fst图", "STRUCTURE图", "Admixture图", "群体结构", "SFS图", "等位基因频谱", "蛋白结构", "蛋白接触图", "Ramachandran", "拉氏图", "RMSF", "B因子", "氢键网络", "SASA图", "二级结构", "蛋白质组", "蛋白覆盖度", "质谱图", "PSM分布", "PTM位点", "iBAQ强度", "LFQ强度", "代谢组", "PLS-DA", "VIP图", "代谢通路", "色谱图", "TIC图", "免疫组库", "VDJ使用", "CDR3", "克隆频率", "Spectratype", "TCR", "BCR", "RNAvelocity", "scATAC-seq", "细胞周期", "SCENIC", "调控子", "基因调控网络", "synteny", "共线性图", "Ks分布", "Ka分布", "dN/dS", "泛基因组", "core-pan基因", "基因组共线性". Also triggers on: "plot", "figure", "chart", "visualization", "visualize" combined with bioinformatics context (gene, expression, DEG, enrichment, pathway, GWAS, survival, mutation, single-cell, scRNA-seq, ATAC-seq, ChIP-seq, epigenomics, phylogenetics, splicing, spatial, 空间转录组, microbiome, 微生物, 菌群, drug, 药物, IC50, dose-response, 剂量, ML, 模型, 机器学习, RNA, 群体遗传, population genetics, protein, proteomics, metabolomics, immune, immunology, TCR, BCR, synteny, etc.).
version: 1.0.0
tools: Read, Write, Bash, Edit, Glob, Grep
---

# Bioinformatics Plotting Skill

Generate publication-quality bioinformatics figures from user-provided data files. Support both Python (matplotlib, seaborn) and R (ggplot2 ecosystem). Input formats: CSV, TSV, Excel (.xlsx/.xls). All Python templates use only the guaranteed stack: pandas, numpy, matplotlib, scipy, seaborn, sklearn. Zero additional dependencies.

## Workflow

When invoked, follow this sequence:

0. **Pre-flight — Verify dependencies before writing code:**
   - Run `pip list` and check that the required packages exist. If a package referenced in the template is missing:
     - **Prefer rewriting with pure numpy/matplotlib/scipy** over `pip install`. Do NOT rely on these (all templates have been rewritten to avoid them): `lifelines`, `ptitprince`, `adjustText`, `chord`, `Bio.Phylo`, `logomaker`, `ternary`, `python_ternary`, `skbio`, `networkx`, `plotly`, `matplotlib_venn`, `shap`. The only guaranteed packages are `pandas numpy matplotlib scipy seaborn sklearn`.
     - Every plot type in plot-types.md is now implemented with **zero additional dependencies**. No pip install step is needed.
   - For matplotlib API calls, always pass array-like values as **keyword arguments** with explicit `float()` casts to avoid ndarray unpacking bugs:
     ```python
     # WRONG — ndarray may be unpacked as multiple positional args:
     Ellipse(mean, width, height, angle, ...)
     # RIGHT:
     Ellipse(xy=(float(mean[0]), float(mean[1])), width=float(width), height=float(height), angle=float(angle), ...)
     ```

1. **Identify the data file** — ask the user for the file path if not provided
2. **Read and inspect the data** — load with pandas (Python) or readr/readxl (R), show the user column names and first few rows
3. **Confirm the plot intent** — which columns map to x, y, color, fill, facet? Clarify if ambiguous
4. **Choose the tool** — default to the user's preference; ask if unclear. Use Python when the user is in a Python project, R when in an R project
5. **Generate the figure** — write the code, run it, show the output
6. **Save** — always save to a file (PNG at 300 DPI, or PDF for vector output)

## Tool Selection

**Default to Python** unless:
- The user explicitly asks for R/ggplot2
- The working directory has `.R` or `.Rmd` files
- The user mentions Bioconductor packages

**Python stack:** pandas + matplotlib + seaborn (all templates use only this guaranteed set: pandas, numpy, matplotlib, scipy, seaborn, sklearn).
**R stack:** ggplot2 + ggrepel + ggpubr. For heatmaps: pheatmap or ComplexHeatmap.

## Data Loading

### Python
```python
import pandas as pd
df = pd.read_csv("file.csv")           # or pd.read_csv("file.tsv", sep="\t")
df = pd.read_excel("file.xlsx")        # Excel
print(df.head())
print(df.columns.tolist())
```

### R
```r
library(readr); library(readxl)
df <- read_csv("file.csv")             # or read_tsv("file.tsv")
df <- read_excel("file.xlsx")
head(df); colnames(df)
```

## Plot Types

See `references/plot-types.md` for detailed templates. Below is the quick-reference catalog.

### 1. Differential Expression Plots

| Plot | Python | R |
|------|--------|---|
| **Volcano plot** | matplotlib (annotate, no adjustText) | ggplot2 + ggrepel |
| **MA plot** | matplotlib scatter | ggplot2 + geom_point |
| **Heatmap** | seaborn.clustermap | pheatmap / ComplexHeatmap |
| **Correlation heatmap** | seaborn.heatmap | corrplot / pheatmap |

### 2. Group Comparison Plots

| Plot | Python | R |
|------|--------|---|
| **Boxplot** | seaborn.boxplot | ggplot2 + geom_boxplot |
| **Violin plot** | seaborn.violinplot | ggplot2 + geom_violin |
| **PCA** | sklearn.PCA + matplotlib | prcomp + factoextra::fviz_pca |
| **t-SNE / UMAP** | sklearn.manifold + matplotlib | Rtsne / umap + ggplot2 |

### 3. Enrichment Analysis Plots

| Plot | Python | R |
|------|--------|---|
| **Bubble/dot plot** | matplotlib scatter (size+color) | clusterProfiler::dotplot / ggplot2 |
| **Bar plot (GO/KEGG)** | matplotlib barh | ggplot2 + geom_col/bar |
| **Enrichment network** | matplotlib (pure layout) | enrichplot::cnetplot |
| **Ridge plot** | — | ggridges / enrichplot::ridgeplot |

### 4. General Statistical Plots

| Plot | Python | R |
|------|--------|---|
| **Bar chart** | seaborn.barplot / matplotlib | ggplot2 + geom_bar/col |
| **Scatter plot** | matplotlib.scatter / seaborn | ggplot2 + geom_point |
| **Line plot** | matplotlib.plot / seaborn.lineplot | ggplot2 + geom_line |
| **Venn diagram** | matplotlib (pure circles) | ggvenn / VennDiagram |
| **UpSet plot** | upsetplot | UpSetR / ComplexUpset |
| **Pie chart** | matplotlib.pie | ggplot2 + coord_polar |
| **Histogram / Density** | matplotlib.hist / seaborn.histplot | ggplot2 + geom_histogram/density |

### 5. Genomics & Variant Plots

| Plot | Python | R |
|------|--------|---|
| **Manhattan plot** | matplotlib scatter | qqman / CMplot |
| **QQ plot** | scipy.stats + matplotlib | qqman / ggplot2 + stat_qq |
| **Lollipop plot** | matplotlib hlines + scatter | g3lollipop / trackViewer |
| **Waterfall / OncoPrint** | matplotlib barh | maftools::oncoplot / ComplexHeatmap |
| **Ideogram / Karyotype** | — | ggbio / karyoploteR |

### 6. Clinical & Survival Plots

| Plot | Python | R |
|------|--------|---|
| **Kaplan-Meier curve** | matplotlib (manual KM, no lifelines) | survminer::ggsurvplot |
| **ROC curve** | sklearn.metrics.roc_curve | pROC + ggplot2 |
| **Forest plot** | matplotlib scatter + errorbar | forestplot / metafor |
| **Nomogram** | — | rms |

### 7. Network & Advanced Visualization

| Plot | Python | R |
|------|--------|---|
| **PPI / Network graph** | matplotlib (pure spring layout) | igraph + ggraph |
| **Chord diagram** | matplotlib polar (no chord pkg) | circlize::chordDiagram |
| **Sankey / Alluvial plot** | matplotlib (pure bezier) | ggalluvial / networkD3 |
| **Radar / Spider plot** | matplotlib radar | fmsb::radarchart / ggradar |

### 8. Expression & Multi-Sample Plots

| Plot | Python | R |
|------|--------|---|
| **Raincloud plot** | matplotlib (violin+box+strip) | ggdist + gghalves |
| **Pairwise scatter matrix** | seaborn.pairplot / pandas.plotting | GGally::ggpairs |
| **Gene expression trend** | seaborn.lineplot | ggplot2 + geom_smooth |
| **Stacked bar (composition)** | matplotlib bar (stacked) | ggplot2 + geom_bar(position="fill") |
| **Beeswarm / Sina plot** | seaborn.swarmplot | ggbeeswarm |

### 9. Quality Control Plots

| Plot | Python | R |
|------|--------|---|
| **Dispersion plot** | matplotlib scatter | DESeq2::plotDispEsts |
| **Read distribution** | matplotlib hist | ggplot2 + geom_density |
| **GC content plot** | matplotlib hist | ggplot2 + geom_histogram |
| **Saturation plot** | matplotlib step | preseqR / custom |
| **Insert size distribution** | matplotlib hist + kde | ggplot2 + geom_density |

### 10. Single-Cell Plots

| Plot | Python | R |
|------|--------|---|
| **UMAP/t-SNE clusters** | matplotlib scatter (per cluster) | Seurat::DimPlot / ggplot2 |
| **Feature/gene on UMAP** | matplotlib scatter (color by expression) | Seurat::FeaturePlot / Nebulosa |
| **Dot plot (markers)** | matplotlib scatter (size+color) | Seurat::DotPlot |
| **Cell proportion bar** | matplotlib bar (stacked) | ggplot2 + geom_bar(position="fill") |
| **Pseudotime trajectory** | matplotlib scatter + line | monocle3 / slingshot + ggplot2 |
| **Cell-cell communication** | matplotlib (scatter+bubble) | CellChat / NicheNet |
| **Violin per cluster** | seaborn.violinplot (split) | Seurat::VlnPlot |
| **Density on UMAP** | matplotlib hexbin / kde | Nebulosa::plot_density |

### 11. Genomics Tracks & Epigenomics

| Plot | Python | R |
|------|--------|---|
| **Coverage / read pileup** | matplotlib fill_between | Gviz / ggbio |
| **ATAC-seq peak annotation** | matplotlib pie/bar | ChIPseeker::plotAnnoPie |
| **ChIP-seq metaplot** | matplotlib (average signal) | ChIPseeker / EnrichedHeatmap |
| **Hi-C contact map** | matplotlib imshow (triangle) | hicExplorer / HiCPlotter |
| **CNV profile** | matplotlib fill_between | DNAcopy / CNVkit |
| **Circos (whole-genome)** | — | circlize |
| **Methylation level** | matplotlib scatter/line | ggplot2 + bsseq |
| **Genome browser track** | matplotlib fill_between multi-panel | Gviz::plotTracks |

### 12. Sequence & Phylogenetics

| Plot | Python | R |
|------|--------|---|
| **Phylogenetic tree** | scipy dendrogram / matplotlib | ggtree / ape::plot.phylo |
| **Sequence logo** | matplotlib (stacked bar) | ggseqlogo |
| **Motif enrichment** | matplotlib barh | universalmotif + ggplot2 |
| **Nucleotide composition** | matplotlib bar/heatmap | ggplot2 + geom_tile |
| **Alignment dot plot** | matplotlib scatter / imshow | dotplot / ggplot2 |

### 13. Multi-Omics & Advanced Statistics

| Plot | Python | R |
|------|--------|---|
| **Correlation matrix (annotated)** | seaborn.heatmap + text | corrplot / ggcorrplot |
| **Parallel coordinates** | pandas.plotting.parallel_coordinates | GGally::ggparcoord |
| **Hexbin / 2D density** | matplotlib.hexbin / seaborn.kdeplot | ggplot2 + geom_hex / geom_density_2d |
| **Bland-Altman plot** | matplotlib scatter + hlines | blandr / ggpubr |
| **Dumbbell plot** | matplotlib hlines + scatter | ggplot2 + geom_segment + geom_point |
| **Swimmer plot** | matplotlib barh + scatter overlay | ggplot2 + geom_segment (custom) |
| **Waterfall (Δ baseline)** | matplotlib bar (sorted) | ggplot2 + geom_bar |
| **Donut chart** | matplotlib pie + Circle | ggplot2 + geom_bar + coord_polar |
| **Ternary plot** | matplotlib (manual conversion) | ggtern |
| **Polar bar chart** | matplotlib bar (polar) | ggplot2 + coord_polar |
| **3D scatter** | matplotlib Axes3D | plotly / rgl |

### 14. Splicing & Transcript Structure

| Plot | Python | R |
|------|--------|---|
| **Sashimi plot** | matplotlib fill_between (custom) | ggsashimi / Gviz |
| **Exon-intron structure** | matplotlib Rectangle patches | Gviz::GeneRegionTrack / gggenes |
| **Isoform comparison** | matplotlib horizontal rectangles | gggenes::geom_gene_arrow |
| **Junction count plot** | matplotlib bar/line | ggplot2 + geom_linerange |

### 15. Spatial Transcriptomics

| Plot | Python | R |
|------|--------|---|
| **Spatial feature plot** | matplotlib scatter (color by expr) | Seurat::SpatialFeaturePlot |
| **Spatial scatter pie** | matplotlib pie over scatter positions | ggplot2 + scatterpie |
| **Spatial neighborhood graph** | matplotlib (pure LineCollection) | Giotto / BayesSpace |
| **Spatial heatmap overlay** | matplotlib imshow + scatter | ggplot2 + annotation_custom |
| **Tissue region annotation** | matplotlib fill for regions | Giotto::spatPlot |

### 16. Microbiome & Metagenomics

| Plot | Python | R |
|------|--------|---|
| **Alpha diversity rarefaction** | matplotlib step (custom) | vegan::rarecurve / phyloseq |
| **Beta diversity PCoA/NMDS** | matplotlib (numpy PCoA, no skbio) | phyloseq::plot_ordination |
| **Taxonomic composition bar** | matplotlib bar (stacked, colors) | phyloseq::plot_bar / ggplot2 |
| **Phylogenetic tree + abundance** | — | ggtree + geom_facet / metacoder |
| **LEfSe / Cladogram** | — | lefser + ggtree / microbiomeViz |
| **Heatmap with taxonomy** | seaborn.clustermap + row_colors | phyloseq::plot_heatmap / ComplexHeatmap |
| **Co-occurrence network** | matplotlib (pure spring layout) | SpiecEasi + igraph |
| **Venn diagram (shared taxa)** | matplotlib (pure circles) | ggvenn / VennDiagram |

### 17. Drug Discovery & Dose-Response

| Plot | Python | R |
|------|--------|---|
| **Dose-response curve** | scipy.optimize.curve_fit + matplotlib | drc::drm + ggplot2 |
| **IC50 / EC50 bar chart** | matplotlib barh | ggplot2 + geom_col |
| **Drug sensitivity heatmap** | seaborn.clustermap | pheatmap / ComplexHeatmap |
| **Synergy / combination plot** | matplotlib contour / heatmap | synergyfinder |
| **Drug-target network** | matplotlib (pure spring layout) | igraph + ggraph |

### 18. Model Evaluation & ML Diagnostics

| Plot | Python | R |
|------|--------|---|
| **Confusion matrix heatmap** | seaborn.heatmap + annotations | caret::confusionMatrix + ggplot2 |
| **Precision-Recall curve** | sklearn.metrics.precision_recall_curve | PRROC |
| **ROC with multiple models** | sklearn + matplotlib (overlay) | pROC + ggplot2 |
| **Feature importance bar** | sklearn/lgbm.feature_importances_ | caret::varImp + ggplot2 |
| **SHAP summary plot** | matplotlib barh (precomputed) | shapper / fastshap + ggplot2 |
| **Cross-validation scores** | matplotlib boxplot per fold | ggplot2 + geom_boxplot |
| **Learning curve** | sklearn.model_selection.learning_curve | caret::learning_curve_dat + ggplot2 |
| **Residuals / calibration curve** | matplotlib scatter + lowess | ggplot2 + geom_smooth |

### 19. RNA Biology & Modifications

| Plot | Python | R |
|------|--------|---|
| **RNA secondary structure** | forgi / matplotlib custom | R4RNA / RNAstructure |
| **RNA editing / modification** | matplotlib bar/heatmap | ggplot2 + geom_tile |
| **miRNA-target network** | matplotlib (pure spring layout) | igraph + ggraph / multiMiR |
| **CLIP-seq binding profile** | matplotlib fill_between metaplot | Gviz / ggplot2 metagene |

### 20. Population Genetics

| Plot | Python | R |
|------|--------|---|
| **PCA (population structure)** | sklearn.PCA + scatter by pop | adegenet / ggplot2 |
| **Admixture / STRUCTURE bar** | matplotlib bar (stacked, colored) | pophelper / ggplot2 |
| **Fst along chromosome** | matplotlib scatter/line | qqman / ggplot2 |
| **Site frequency spectrum (SFS)** | matplotlib bar/hist | popgen.abc / ggplot2 |
| **Tajima's D / diversity scan** | matplotlib line | PopGenome / ggplot2 |
| **LD heatmap** | matplotlib imshow | LDheatmap / gaston |
| **Phylogenetic tree + metadata** | — | ggtree + geom_tippoint + heatmap |

### 21. Protein Structure & Biophysics

| Plot | Python | R |
|------|--------|---|
| **Ramachandran plot** | matplotlib hexbin / custom | ggRamachandran / bio3d |
| **Protein contact map** | matplotlib imshow | ggplot2 + geom_tile / bio3d |
| **RMSD time series (MD)** | matplotlib plot | ggplot2 + geom_line / bio3d |
| **RMSF / B-factor per residue** | matplotlib bar/scatter | ggplot2 + geom_line / bio3d |
| **Hydrogen bond network** | matplotlib (pure spring layout) | igraph / bio3d |
| **Secondary structure timeline** | matplotlib fill_between | ggplot2 + geom_rect |
| **SASA (solvent accessibility)** | matplotlib plot | ggplot2 + geom_line / bio3d |
| **PCA of MD trajectory** | sklearn.PCA + matplotlib | bio3d::pca + ggplot2 |

### 22. Proteomics

| Plot | Python | R |
|------|--------|---|
| **Protein volcano plot** | matplotlib (as standard volcano) | ggplot2 + ggrepel |
| **PSM / peptide distribution** | matplotlib bar/hist | ggplot2 + geom_histogram |
| **Protein sequence coverage** | matplotlib Rectangle patches | ggplot2 + geom_rect (custom) |
| **Mass spectrum (MS2)** | matplotlib stem / bar | ggplot2 + geom_segment |
| **PTM site distribution** | matplotlib bar | ggplot2 + geom_col |
| **iBAQ/LFQ intensity boxplot** | seaborn.boxplot | ggplot2 + geom_boxplot |
| **Protein-protein interaction** | matplotlib (pure spring layout) | igraph + ggraph |

### 23. Metabolomics

| Plot | Python | R |
|------|--------|---|
| **PCA / PLS-DA scores** | sklearn + matplotlib scatter+ellipse | mixOmics / ropls + ggplot2 |
| **VIP scores bar chart** | matplotlib barh | ggplot2 + geom_col |
| **Pathway impact bubble** | matplotlib scatter (custom) | MetaboAnalystR / ggplot2 |
| **MS chromatogram / TIC** | matplotlib plot | ggplot2 + geom_line |
| **Metabolite heatmap** | seaborn.clustermap | pheatmap / ComplexHeatmap |
| **Cloud plot (m/z x RT)** | matplotlib scatter (density) | ggplot2 + geom_point (density) |
| **Volcano (metabolite)** | matplotlib scatter | ggplot2 + ggrepel |

### 24. Immunology & Immune Repertoire

| Plot | Python | R |
|------|--------|---|
| **V(D)J usage bar chart** | matplotlib bar (grouped) | Immunarch::vis(geneUsage) / ggplot2 |
| **CDR3 length distribution** | matplotlib hist | Immunarch / ggplot2 |
| **Clonotype frequency rank** | matplotlib loglog scatter | Immunarch / ggplot2 |
| **Spectratype plot** | matplotlib bar/line per V gene | Immunarch / ggplot2 |
| **Repertoire overlap (circos)** | — | circlize / Immunarch |
| **Diversity (Hill curve)** | matplotlib line | alakazam / ggplot2 |
| **Clonotype tracking (alluvial)** | matplotlib sankey (pure) | ggalluvial |

### 25. Single-Cell Expanded

| Plot | Python | R |
|------|--------|---|
| **RNA velocity stream** | scvelo.pl.velocity_embedding_stream | velocyto.R + ggplot2 |
| **scATAC-seq peak heatmap** | matplotlib imshow / seaborn | Signac + ComplexHeatmap |
| **Cell cycle phase (PCA)** | matplotlib scatter by phase | Seurat::DimPlot (group.by = Phase) |
| **SCENIC / regulon activity** | matplotlib heatmap (AUC scores) | SCENIC / AUCell + pheatmap |
| **Gene regulatory network** | matplotlib (pure spring layout) | SCENIC + igraph |
| **Multi-omics integration UMAP** | matplotlib scatter by modality | Seurat::DimPlot (WNN) / MOFA |
| **Ligand-receptor dot (multi-group)** | matplotlib scatter (faceted) | CellChat / NicheNet |
| **Coverage / insertion (scATAC)** | matplotlib fill_between around TSS | Signac::CoveragePlot |

### 26. Comparative Genomics & Synteny

| Plot | Python | R |
|------|--------|---|
| **Synteny / collinearity plot** | matplotlib segment + scatter | ggbio / circlize::genoPlot |
| **Ka/Ks (dN/dS) distribution** | matplotlib hist/kde | ggplot2 + geom_histogram / KaKs_Calculator |
| **Ks distribution (WGD)** | matplotlib hist + kde | ggplot2 + geom_density |
| **Gene family expansion** | matplotlib bar (sorted) | ggplot2 + geom_col |
| **Pan-genome accumulation** | matplotlib step (core/pan) | micropan / ggplot2 |
| **Whole genome alignment dot** | matplotlib imshow / scatter | ggplot2 + geom_tile |
| **Karyotype comparison** | — | ggbio::layout_circle / circlize |

## Publication-Quality Defaults

Apply these to every figure unless the user overrides:

- **DPI:** 300 for PNG output
- **Font:** Arial or Helvetica, size 10–14
- **Figure size:** 8×6 inches default, adjust for multi-panel
- **Color palette:** Use colorblind-friendly palettes:
  - Python: `seaborn.color_palette("colorblind")` or `["#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4"]` (Nature Reviews Cancer palette)
  - R: `ggsci::pal_npg()` or `RColorBrewer::brewer.pal(8, "Set2")`
- **Transparency:** Use `dpi=300, bbox_inches="tight"` (Python) or `ggsave(dpi=300)` (R)
- **Theme:** Clean minimal style — `seaborn.set_style("ticks")` or `theme_bw()` / `theme_minimal()`

## After Generating

- Display the saved figure path to the user
- If the user wants adjustments (colors, labels, size), iterate on the existing code rather than rewriting
- For multi-panel figures, ask whether the user wants separate files or a combined layout

## Common Pitfalls

- **Chinese character rendering:** Set font to a CJK-capable font (e.g., SimHei, Noto Sans CJK) if labels contain Chinese
- **Excel multi-sheet:** Always list sheet names first with `pd.ExcelFile` or `excel_sheets()`
- **Large datasets:** Use rasterized scatter for >10k points: `ax.scatter(..., rasterized=True)`
- **Missing values:** Drop or impute before plotting; warn the user
- **Deprecated packages:** All templates have been rewritten to avoid these 13 packages: `lifelines`, `adjustText`, `ptitprince`, `chord`, `Bio.Phylo`, `logomaker`, `ternary`/`python_ternary`, `skbio`, `networkx`, `plotly`, `matplotlib_venn`, `shap`. The old code that imported them is gone — all 100+ plots now use only `pandas numpy matplotlib scipy seaborn sklearn` with zero additional dependencies.
- **matplotlib `Ellipse` with numpy arrays:** Always pass `xy`, `width`, `height`, `angle` as keyword arguments with explicit `float()` casts. Positional array arguments can be unpacked on some matplotlib versions.
- **Dependency policy:** Prefer rewriting with standard library over `pip install`-ing niche packages. Only `numpy`, `pandas`, `matplotlib`, `seaborn`, `scipy`, `sklearn` are guaranteed available.
