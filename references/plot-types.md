# Plot Type Reference — Code Templates

Each section provides minimal working templates. Adapt column names and parameters to the user's data.

---

## Differential Expression Plots

### Volcano Plot

**Python:**
```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

df = pd.read_csv("deg_results.csv")
log2fc_col = "log2FoldChange"   # adjust to actual column
pval_col = "padj"               # adjust to actual column
df["neg_log10_p"] = -np.log10(df[pval_col])

# Thresholds
fc_thresh = 1.0
p_thresh = 0.05

df["sig"] = "NS"
df.loc[(df[log2fc_col] >= fc_thresh) & (df[pval_col] < p_thresh), "sig"] = "Up"
df.loc[(df[log2fc_col] <= -fc_thresh) & (df[pval_col] < p_thresh), "sig"] = "Down"

colors = {"NS": "grey", "Up": "#E64B35", "Down": "#4DBBD5"}

fig, ax = plt.subplots(figsize=(8, 6))
for sig, color in colors.items():
    subset = df[df["sig"] == sig]
    ax.scatter(subset[log2fc_col], subset["neg_log10_p"], c=color, s=8, label=sig, rasterized=True)

# Label top genes — use annotate (no extra dependency)
top = df[df["sig"] != "NS"].nlargest(10, "neg_log10_p")
for _, r in top.iterrows():
    ax.annotate(r.get("symbol", ""), (r[log2fc_col], r["neg_log10_p"]),
                fontsize=7, arrowprops=dict(arrowstyle="-", color="grey", lw=0.5))

ax.axhline(-np.log10(p_thresh), ls="--", color="grey", lw=0.8)
ax.axvline(fc_thresh, ls="--", color="grey", lw=0.8)
ax.axvline(-fc_thresh, ls="--", color="grey", lw=0.8)
ax.set_xlabel("log2 Fold Change"); ax.set_ylabel("-log10(padj)")
ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig("volcano.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggplot2); library(ggrepel); library(dplyr)

df <- read_csv("deg_results.csv")
df <- df %>% mutate(
  neg_log10_p = -log10(padj),
  sig = case_when(
    log2FoldChange >= 1 & padj < 0.05 ~ "Up",
    log2FoldChange <= -1 & padj < 0.05 ~ "Down",
    TRUE ~ "NS"
  ))

ggplot(df, aes(log2FoldChange, neg_log10_p, color = sig)) +
  geom_point(size = 1.5) +
  scale_color_manual(values = c("Up" = "#E64B35", "Down" = "#4DBBD5", "NS" = "grey70")) +
  geom_text_repel(data = df %>% filter(sig != "NS") %>% top_n(10, neg_log10_p),
                  aes(label = symbol), size = 3, max.overlaps = 20) +
  geom_vline(xintercept = c(-1, 1), lty = 2, color = "grey50") +
  geom_hline(yintercept = -log10(0.05), lty = 2, color = "grey50") +
  theme_bw() + theme(legend.position = "top")

ggsave("volcano.png", width = 8, height = 6, dpi = 300)
```

### Heatmap (from expression matrix)

**Python:**
```python
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

mat = pd.read_csv("expression_matrix.csv", index_col=0)

# Z-score normalization (row-wise)
mat_z = mat.subtract(mat.mean(axis=1), axis=0).div(mat.std(axis=1), axis=0)

g = sns.clustermap(mat_z, cmap="RdBu_r", center=0, figsize=(10, 8),
                   row_cluster=True, col_cluster=True,
                   xticklabels=True, yticklabels=True,
                   linewidths=0, cbar_kws={"label": "Z-score"})
g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), fontsize=6)
g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=6)
plt.savefig("heatmap.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(pheatmap)

mat <- read_csv("expression_matrix.csv") %>% column_to_rownames("gene") %>% as.matrix()
# Z-score row-wise
mat_z <- t(scale(t(mat)))

pheatmap(mat_z, color = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdBu")))(100),
         scale = "none", border_color = NA,
         fontsize_row = 6, fontsize_col = 6,
         filename = "heatmap.png")
```

---

## Group Comparison Plots

### Boxplot / Violin Plot

**Python:**
```python
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

df = pd.read_csv("expression_data.csv")  # columns: gene, group, expression

fig, ax = plt.subplots(figsize=(8, 6))
sns.boxplot(data=df, x="group", y="expression", palette="colorblind", width=0.6, ax=ax)
sns.stripplot(data=df, x="group", y="expression", color="black", size=2, alpha=0.3, ax=ax)
# For violin: sns.violinplot(data=df, x="group", y="expression", palette="colorblind", ax=ax)

ax.set_xlabel("Group"); ax.set_ylabel("Expression")
plt.tight_layout(); plt.savefig("boxplot.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggplot2)

df <- read_csv("expression_data.csv")

ggplot(df, aes(group, expression, fill = group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.3) +
  # For violin: geom_violin(trim = TRUE) + geom_boxplot(width = 0.15, outlier.shape = NA)
  scale_fill_brewer(palette = "Set2") +
  theme_bw() + theme(legend.position = "none")

ggsave("boxplot.png", width = 8, height = 6, dpi = 300)
```

### PCA Plot

**Python:**
```python
import pandas as pd
import numpy as np
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import matplotlib.pyplot as plt

mat = pd.read_csv("expression_matrix.csv", index_col=0)  # rows=genes, cols=samples
meta = pd.read_csv("metadata.csv", index_col=0)            # sample annotations

X = StandardScaler().fit_transform(mat.T)  # samples × genes
pca = PCA(n_components=2)
coords = pca.fit_transform(X)
var = pca.explained_variance_ratio_ * 100

df_plot = pd.DataFrame({"PC1": coords[:, 0], "PC2": coords[:, 1]}, index=mat.columns)
df_plot["group"] = meta.loc[df_plot.index, "group"]

fig, ax = plt.subplots(figsize=(7, 6))
for g, grp in df_plot.groupby("group"):
    ax.scatter(grp["PC1"], grp["PC2"], label=g, s=50)
ax.set_xlabel(f"PC1 ({var[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({var[1]:.1f}%)")
ax.legend(); plt.tight_layout(); plt.savefig("pca.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(factoextra)

mat <- read_csv("expression_matrix.csv") %>% column_to_rownames("gene")
meta <- read_csv("metadata.csv") %>% column_to_rownames("sample")

pca_res <- prcomp(t(mat), scale = TRUE)

fviz_pca_ind(pca_res, habillage = meta$group, addEllipses = TRUE,
             pointsize = 3, palette = "npg", repel = TRUE) +
  theme_bw()
ggsave("pca.png", width = 7, height = 6, dpi = 300)
```

---

## Enrichment Analysis Plots

### GO/KEGG Bubble Plot

**Python:**
```python
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

df = pd.read_csv("enrichment.csv")  # columns: Term, Count, pvalue, Category (BP/CC/MF)

df["neg_log10_p"] = -np.log10(df["pvalue"])
df = df.nsmallest(20, "pvalue").sort_values("neg_log10_p")

fig, ax = plt.subplots(figsize=(10, 8))
scatter = ax.scatter(df["neg_log10_p"], df["Term"], s=df["Count"] * 20,
                     c=df["neg_log10_p"], cmap="viridis", edgecolors="grey", lw=0.5)
ax.set_xlabel("-log10(p-value)")
cbar = plt.colorbar(scatter, ax=ax, label="-log10(p-value)")
# Legend for size
for s in [10, 20, 50]:
    ax.scatter([], [], s=s * 20, c="grey", label=str(s), edgecolors="grey", lw=0.5)
ax.legend(title="Gene count", loc="lower right")
plt.tight_layout(); plt.savefig("bubble.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(clusterProfiler); library(enrichplot)

# If using clusterProfiler result:
dotplot(ego_result, showCategory = 20) +
  theme_bw() + scale_color_viridis_c()
ggsave("bubble.png", width = 10, height = 8, dpi = 300)
```

### GO Bar Plot

**Python:**
```python
df = pd.read_csv("enrichment.csv")
df = df.nsmallest(15, "pvalue")
df["neg_log10_p"] = -np.log10(df["pvalue"])

fig, ax = plt.subplots(figsize=(8, 6))
colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(df)))
ax.barh(df["Term"], df["neg_log10_p"], color=colors, edgecolor="white")
ax.set_xlabel("-log10(p-value)")
ax.set_ylabel("")
ax.invert_yaxis()
plt.tight_layout(); plt.savefig("go_bar.png", dpi=300, bbox_inches="tight")
```

---

## General Statistical Plots

### Bar Chart (with error bars)

**Python:**
```python
import seaborn as sns
df = pd.read_csv("data.csv")
fig, ax = plt.subplots(figsize=(8, 6))
sns.barplot(data=df, x="group", y="value", palette="colorblind", ci="sd", ax=ax)
plt.tight_layout(); plt.savefig("bar.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
df <- read_csv("data.csv")
ggplot(df, aes(group, value, fill = group)) +
  stat_summary(geom = "bar", fun = mean, position = "dodge") +
  stat_summary(geom = "errorbar", fun.data = mean_sdl, width = 0.2) +
  theme_bw()
ggsave("bar.png", width = 8, height = 6, dpi = 300)
```

### Venn Diagram (2–3 sets)

**Python:**
```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

def venn_pure(sets, labels, colors=None, alpha=0.5, ax=None):
    """Draw a 2-set or 3-set Venn diagram using pure matplotlib."""
    if colors is None:
        colors = ["#E64B35", "#4DBBD5", "#00A087"][:len(sets)]
    if ax is None:
        ax = plt.gca()
    if len(sets) == 2:
        _venn2(sets, labels, colors, alpha, ax)
    else:
        _venn3(sets, labels, colors, alpha, ax)

def _venn2(sets, labels, colors, alpha, ax):
    a, b = sets
    a_only, b_only, ab = len(a - b), len(b - a), len(a & b)
    ax.add_patch(Circle((-0.35, 0), 0.6, facecolor=colors[0], alpha=alpha, edgecolor="grey", lw=1.5))
    ax.add_patch(Circle((0.35, 0), 0.6, facecolor=colors[1], alpha=alpha, edgecolor="grey", lw=1.5))
    ax.text(-0.45, 0, str(a_only), ha="center", va="center", fontsize=14, fontweight="bold")
    ax.text(0.45, 0, str(b_only), ha="center", va="center", fontsize=14, fontweight="bold")
    ax.text(0, 0, str(ab), ha="center", va="center", fontsize=14, fontweight="bold")
    ax.text(-0.35, 0.78, labels[0], ha="center", va="center", fontsize=12, fontweight="bold")
    ax.text(0.35, 0.78, labels[1], ha="center", va="center", fontsize=12, fontweight="bold")
    ax.set_xlim(-1.2, 1.2); ax.set_ylim(-0.8, 1.1)
    ax.set_aspect("equal"); ax.axis("off")

def _venn3(sets, labels, colors, alpha, ax):
    a, b, c = sets
    a_only = len(a - b - c)
    b_only = len(b - a - c)
    c_only = len(c - a - b)
    ab_only = len((a & b) - c)
    ac_only = len((a & c) - b)
    bc_only = len((b & c) - a)
    abc_all = len(a & b & c)
    # 3 circles in triangular layout
    ax.add_patch(Circle((-0.3, -0.2), 0.5, facecolor=colors[0], alpha=alpha, edgecolor="grey", lw=1.2))
    ax.add_patch(Circle((0.3, -0.2), 0.5, facecolor=colors[1], alpha=alpha, edgecolor="grey", lw=1.2))
    ax.add_patch(Circle((0, 0.35), 0.5, facecolor=colors[2], alpha=alpha, edgecolor="grey", lw=1.2))
    ax.text(-0.5, -0.45, str(a_only), ha="center", va="center", fontsize=12, fontweight="bold")
    ax.text(0.5, -0.45, str(b_only), ha="center", va="center", fontsize=12, fontweight="bold")
    ax.text(0, 0.7, str(c_only), ha="center", va="center", fontsize=12, fontweight="bold")
    ax.text(0, -0.3, str(ab_only), ha="center", va="center", fontsize=10)
    ax.text(-0.2, 0.15, str(ac_only), ha="center", va="center", fontsize=10)
    ax.text(0.2, 0.15, str(bc_only), ha="center", va="center", fontsize=10)
    ax.text(0, -0.02, str(abc_all), ha="center", va="center", fontsize=10, fontweight="bold")
    ax.text(-0.3, -0.85, labels[0], ha="center", fontsize=12, fontweight="bold")
    ax.text(0.3, -0.85, labels[1], ha="center", fontsize=12, fontweight="bold")
    ax.text(0, 1.0, labels[2], ha="center", fontsize=12, fontweight="bold")
    ax.set_xlim(-1.1, 1.1); ax.set_ylim(-1.1, 1.3)
    ax.set_aspect("equal"); ax.axis("off")

set1 = set(pd.read_csv("list1.csv").iloc[:, 0])
set2 = set(pd.read_csv("list2.csv").iloc[:, 0])
set3 = set(pd.read_csv("list3.csv").iloc[:, 0])

fig, ax = plt.subplots(figsize=(7, 7))
venn_pure([set1, set2, set3], labels=("Group A", "Group B", "Group C"))
plt.savefig("venn.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggvenn)
ggvenn(list(A = list1$gene, B = list2$gene), fill_color = c("#E64B35", "#4DBBD5"))
ggsave("venn.png", width = 6, height = 6, dpi = 300)
```

### Scatter Plot with Regression

**Python:**
```python
import seaborn as sns
fig, ax = plt.subplots(figsize=(7, 6))
sns.regplot(data=df, x="x_col", y="y_col", scatter_kws={"s": 20, "alpha": 0.5},
            line_kws={"color": "red"}, ax=ax)
# Add correlation text
r, p = stats.pearsonr(df["x_col"], df["y_col"])
ax.text(0.05, 0.95, f"r = {r:.3f}, p = {p:.2e}", transform=ax.transAxes, verticalalignment="top")
plt.tight_layout(); plt.savefig("scatter.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggpubr)
ggscatter(df, "x_col", "y_col", add = "reg.line", add.params = list(color = "red"),
          conf.int = TRUE, cor.coef = TRUE) + theme_bw()
ggsave("scatter.png", width = 7, height = 6, dpi = 300)
```

### Histogram / Density

**Python:**
```python
fig, ax = plt.subplots(figsize=(7, 5))
df["value"].hist(bins=30, density=True, alpha=0.7, color="#4DBBD5", edgecolor="white", ax=ax)
df["value"].plot.kde(ax=ax, color="#E64B35", lw=2)
ax.set_xlabel("Value"); ax.set_ylabel("Density")
plt.tight_layout(); plt.savefig("density.png", dpi=300, bbox_inches="tight")
```

---

## Chinese/CJK Font Setup

When column names or labels contain Chinese characters:

**Python:**
```python
import matplotlib
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["SimHei", "Noto Sans CJK SC", "Microsoft YaHei", "Arial"]
matplotlib.rcParams["axes.unicode_minus"] = False  # prevent minus sign rendering issue
```

**R:**
```r
# Use showtext package for CJK support
library(showtext)
showtext_auto()
font_add("heiti", "simhei.ttf")  # or "NotoSansCJKsc-Regular.otf"
```

---

## Genomics & Variant Plots

### Manhattan Plot (GWAS)

**Python:**
```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

gwas = pd.read_csv("gwas_results.csv")  # columns: CHR, BP, P

gwas["neg_log10_p"] = -np.log10(gwas["P"])
gwas["CHR"] = gwas["CHR"].astype(int)
gwas = gwas.sort_values(["CHR", "BP"])

# Build cumulative position
gwas["pos_cum"] = 0
chrom_offsets = {}
cum_pos = 0
for chrom in sorted(gwas["CHR"].unique()):
    chrom_offsets[chrom] = cum_pos
    gwas.loc[gwas["CHR"] == chrom, "pos_cum"] = gwas.loc[gwas["CHR"] == chrom, "BP"] + cum_pos
    cum_pos += gwas.loc[gwas["CHR"] == chrom, "BP"].max()

chrom_colors = ["#276FBF", "#183059"]  # alternating per chromosome
gwas["color"] = gwas["CHR"].apply(lambda c: chrom_colors[c % 2])

fig, ax = plt.subplots(figsize=(14, 5))
for chrom, grp in gwas.groupby("CHR"):
    ax.scatter(grp["pos_cum"], grp["neg_log10_p"], c=grp["color"], s=2, rasterized=True)

# Significance threshold
sig_line = -np.log10(5e-8)
ax.axhline(sig_line, ls="--", color="red", lw=1)

# Chromosome labels at midpoints
ticks = []
labels = []
for chrom in sorted(gwas["CHR"].unique()):
    mid = gwas.loc[gwas["CHR"] == chrom, "pos_cum"].mean()
    ticks.append(mid)
    labels.append(str(chrom))
ax.set_xticks(ticks); ax.set_xticklabels(labels, fontsize=8)
ax.set_xlabel("Chromosome"); ax.set_ylabel("-log10(p)")
plt.tight_layout(); plt.savefig("manhattan.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(qqman)

gwas <- read_csv("gwas_results.csv")
# qqman expects columns: SNP, CHR, BP, P
manhattan(gwas, chr = "CHR", bp = "BP", p = "P", snp = "SNP",
          col = c("#276FBF", "#183059"), suggestiveline = -log10(1e-5),
          genomewideline = -log10(5e-8), chrlabs = NULL)
# Save with: png("manhattan.png", width = 14, height = 5, units = "in", res = 300); manhattan(...); dev.off()
```

### QQ Plot (P-value Distribution)

**Python:**
```python
import numpy as np
import scipy.stats as stats
import matplotlib.pyplot as plt

pvals = pd.read_csv("gwas_results.csv")["P"].dropna()
observed = -np.log10(np.sort(pvals))
expected = -np.log10(np.linspace(1/len(pvals), 1, len(pvals)))

fig, ax = plt.subplots(figsize=(6, 6))
ax.scatter(expected, observed, s=3, color="#276FBF", rasterized=True)
ax.plot([0, max(expected)], [0, max(expected)], "r--", lw=1)
ax.set_xlabel("Expected -log10(p)"); ax.set_ylabel("Observed -log10(p)")
ax.set_aspect("equal")
plt.tight_layout(); plt.savefig("qqplot.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(qqman)
qq(gwas$P, col = "#276FBF")
```

### Lollipop Plot (Mutation Positions on Protein)

**Python:**
```python
mutations = pd.read_csv("mutations.csv")  # columns: position, count, type

fig, ax = plt.subplots(figsize=(12, 4))
colors = {"missense": "#E64B35", "nonsense": "#000000", "frameshift": "#4DBBD5"}
for _, row in mutations.iterrows():
    ax.plot([row["position"], row["position"]], [0, row["count"]],
            color=colors.get(row.get("type", "missense"), "grey"), lw=2, zorder=1)
    ax.scatter(row["position"], row["count"], s=60,
               color=colors.get(row.get("type", "missense"), "grey"),
               edgecolors="white", lw=0.5, zorder=2)

ax.set_xlabel("Amino acid position"); ax.set_ylabel("Mutation count")
ax.set_xlim(0, mutations["position"].max() + 50)
# Add domain annotations if provided
plt.tight_layout(); plt.savefig("lollipop.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(g3lollipop)
# g3lollipop(mutations, gene_name = "TP53", refseq = "NM_000546",
#            domain_data = domain_info, mutation_column = "mutation_type")
```

### Waterfall / OncoPrint (Mutational Landscape)

**Python:**
```python
# Waterfall plot: sorted bar chart of mutation counts per gene/sample
mut_counts = pd.read_csv("mutation_counts.csv")  # columns: gene, count, variant_type
mut_counts = mut_counts.sort_values("count", ascending=True)

fig, ax = plt.subplots(figsize=(8, 10))
colors = {"Missense": "#4DBBD5", "Nonsense": "#000000", "Frameshift": "#E64B35",
          "Splice": "#F39B7F", "In_Frame": "#00A087"}
bottom = np.zeros(len(mut_counts))
for vtype, color in colors.items():
    mask = mut_counts["variant_type"] == vtype
    if mask.any():
        ax.barh(mut_counts.loc[mask, "gene"], mut_counts.loc[mask, "count"],
                left=bottom[mask.values], color=color, label=vtype, edgecolor="white", lw=0.3)
        bottom += mut_counts["count"] * (mut_counts["variant_type"] == vtype).values

ax.set_xlabel("Mutation count"); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig("waterfall.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(maftools)
# maf <- read.maf("mutations.maf")
# oncoplot(maf, top = 20, colors = c("#4DBBD5", "#000000", "#E64B35", "#F39B7F", "#00A087"))
```

---

## Clinical & Survival Plots

### Kaplan-Meier Survival Curve

**Python:**
```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

def kaplan_meier(times, events):
    """Manual KM estimator — no external dependency needed."""
    order = np.argsort(times)
    t_sorted = times[order]
    e_sorted = events[order]
    n_at_risk = len(t_sorted) - np.arange(len(t_sorted))
    unique_t = np.unique(t_sorted)
    n_deaths = np.bincount(np.searchsorted(unique_t, t_sorted), weights=e_sorted, minlength=len(unique_t))
    survival = np.ones(len(unique_t) + 1)
    for i in range(len(unique_t)):
        survival[i + 1] = survival[i] * (1 - n_deaths[i] / n_at_risk[np.searchsorted(t_sorted, unique_t[i])])
    return unique_t, survival

surv = pd.read_csv("survival.csv")  # columns: time, event(0/1), group

fig, ax = plt.subplots(figsize=(8, 6))
colors = ["#E64B35", "#4DBBD5", "#00A087"]
for i, (name, grp) in enumerate(surv.groupby("group")):
    t, s = kaplan_meier(grp["time"].values, grp["event"].values)
    t_plot = np.concatenate([[0], t])
    s_plot = np.concatenate([[1], s[1:]])
    ax.step(t_plot, s_plot, where="post", color=colors[i % len(colors)], lw=2, label=name)

ax.set_xlabel("Time"); ax.set_ylabel("Survival probability")
ax.set_ylim(0, 1.05); ax.legend()
plt.tight_layout(); plt.savefig("km_curve.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(survival); library(survminer)

surv <- read_csv("survival.csv")
fit <- survfit(Surv(time, event) ~ group, data = surv)

ggsurvplot(fit, data = surv, pval = TRUE, palette = "npg",
           risk.table = TRUE, ggtheme = theme_bw())
ggsave("km_curve.png", width = 8, height = 6, dpi = 300)
```

### ROC Curve

**Python:**
```python
from sklearn.metrics import roc_curve, auc

pred = pd.read_csv("predictions.csv")  # columns: true_label, score

fpr, tpr, thresholds = roc_curve(pred["true_label"], pred["score"])
roc_auc = auc(fpr, tpr)

fig, ax = plt.subplots(figsize=(6, 6))
ax.plot(fpr, tpr, color="#E64B35", lw=2, label=f"AUC = {roc_auc:.3f}")
ax.plot([0, 1], [0, 1], "k--", lw=1)
ax.set_xlabel("False Positive Rate"); ax.set_ylabel("True Positive Rate")
ax.set_aspect("equal"); ax.legend()
plt.tight_layout(); plt.savefig("roc.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(pROC)

pred <- read_csv("predictions.csv")
roc_obj <- roc(pred$true_label, pred$score)
png("roc.png", width = 6, height = 6, units = "in", res = 300)
plot(roc_obj, col = "#E64B35", lwd = 2, print.auc = TRUE)
dev.off()
```

### Forest Plot (Hazard Ratios / Meta-Analysis)

**Python:**
```python
forest = pd.read_csv("forest_data.csv")  # columns: term, HR, lower, upper, pvalue

fig, ax = plt.subplots(figsize=(8, 2 + len(forest) * 0.4))
for i, (_, row) in enumerate(forest.iterrows()):
    ax.errorbar(row["HR"], i, xerr=[[row["HR"] - row["lower"]], [row["upper"] - row["HR"]]],
                fmt="o", color="#276FBF" if row["pvalue"] < 0.05 else "grey",
                capsize=3, markersize=6, elinewidth=2)

ax.axvline(1, ls="--", color="grey", lw=1)
ax.set_yticks(range(len(forest))); ax.set_yticklabels(forest["term"])
ax.set_xlabel("Hazard Ratio (95% CI)")
ax.invert_yaxis()
plt.tight_layout(); plt.savefig("forest.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(forestplot)
# forestplot(mean = forest$HR, lower = forest$lower, upper = forest$upper,
#            labeltext = forest$term, is.summary = FALSE,
#            col = fpColors(box = "#276FBF", line = "darkblue"))
```

---

## Network & Advanced Visualization

### PPI / Network Graph

**Python:**
```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

def _spring_layout(edges_df, k=2.0, steps=50, seed=42):
    """Force-directed layout (Fruchterman-Reingold) using pure numpy."""
    nodes = sorted(set(edges_df.iloc[:, 0].tolist() + edges_df.iloc[:, 1].tolist()))
    n = len(nodes); idx = {name: i for i, name in enumerate(nodes)}
    rng = np.random.default_rng(seed); pos = rng.uniform(-1, 1, (n, 2))
    adj = np.zeros((n, n))
    for _, row in edges_df.iterrows():
        i, j = idx.get(row.iloc[0]), idx.get(row.iloc[1])
        if i is not None and j is not None:
            adj[i, j] = adj[j, i] = 1
    t = 1.0
    for _ in range(steps):
        delta = pos[:, None, :] - pos[None, :, :]
        dist = np.maximum(np.sqrt((delta**2).sum(axis=-1)), 0.01)
        rep = (k**2 / dist)[:, :, None] * (delta / dist[:, :, None])
        rep = np.nan_to_num(rep).sum(axis=1)
        att = np.zeros((n, 2))
        for a, b in zip(*np.where(adj)):
            d = pos[a] - pos[b]; nm = max(np.linalg.norm(d), 0.01)
            att[a] -= (d / nm) * (nm**2 / k)
        disp = rep + att
        nd = np.maximum(np.linalg.norm(disp, axis=1), 0.01)
        pos += disp / nd[:, None] * np.minimum(nd, t)[:, None]
        t -= t / steps
    return {nodes[i]: pos[i] for i in range(n)}

edges = pd.read_csv("network_edges.csv")  # source, target, weight
nodes_df = pd.read_csv("network_nodes.csv")   # id, label, group, size

pos = _spring_layout(edges, k=2, steps=50, seed=42)

fig, ax = plt.subplots(figsize=(10, 10))
# Edges
edge_segs = [[pos[r["source"]], pos[r["target"]]] for _, r in edges.iterrows()
             if r["source"] in pos and r["target"] in pos]
ax.add_collection(LineCollection(edge_segs, colors="grey", alpha=0.3, linewidths=0.5))

# Nodes by group
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488"]
group_map = nodes_df.set_index("id")["group"].to_dict()
size_map = nodes_df.set_index("id")["size"].to_dict()
node_ids = [n for n in pos if n in group_map]
node_xy = np.array([pos[n] for n in node_ids])
node_c = [colors[group_map.get(n, 0) % len(colors)] for n in node_ids]
node_s = [size_map.get(n, 10) * 30 for n in node_ids]
ax.scatter(node_xy[:, 0], node_xy[:, 1], c=node_c, s=node_s, alpha=0.9,
           edgecolors="white", linewidth=0.5, zorder=3)

# Labels
for nid, (x, y) in pos.items():
    if nid in group_map:
        ax.annotate(nid, (x, y), fontsize=6, ha="center", va="center",
                    xytext=(0, 4), textcoords="offset points")

ax.axis("off")
plt.tight_layout(); plt.savefig("network.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(igraph); library(ggraph)

edges <- read_csv("network_edges.csv")
nodes <- read_csv("network_nodes.csv")
g <- graph_from_data_frame(edges, vertices = nodes)

ggraph(g, layout = "fr") +
  geom_edge_link(alpha = 0.3) +
  geom_node_point(aes(color = group, size = size)) +
  geom_node_text(aes(label = label), size = 3, repel = TRUE) +
  theme_void()
ggsave("network.png", width = 10, height = 10, dpi = 300)
```

### Chord Diagram

**Python:**
```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

links = pd.read_csv("chord_data.csv")  # columns: source, target, value
nodes = sorted(set(links["source"].tolist() + links["target"].tolist()))
n = len(nodes)
angles = np.linspace(0, 2 * np.pi, n, endpoint=False)
colors = ["#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#FDB462", "#B3DE69"][:n]

fig, ax = plt.subplots(figsize=(8, 8), subplot_kw={'projection': 'polar'})
for _, row in links.iterrows():
    si = nodes.index(row["source"]); ti = nodes.index(row["target"])
    if si != ti:
        ax.plot([angles[si], angles[ti]], [0.3, 0.3], 'o-', alpha=0.3,
                color="grey", lw=min(row["value"] / 10, 3))
for i, (ang, name) in enumerate(zip(angles, nodes)):
    ax.bar(ang, links[links["source"] == name]["value"].sum() if name in links["source"].values else
           links[links["target"] == name]["value"].sum(), width=0.4, color=colors[i], alpha=0.5)
ax.set_xticks(angles); ax.set_xticklabels(nodes)
ax.set_title("Chord Diagram")
plt.tight_layout(); plt.savefig("chord.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(circlize)

links <- read_csv("chord_data.csv")  # source, target, value
chordDiagram(links, annotationTrack = "grid", grid.col = brewer.pal(8, "Set2"))
# Save: png("chord.png", ...); chordDiagram(...); dev.off()
```

### Sankey / Alluvial Plot

**Python:**
```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch

def sankey_pure(ax, source_y, target_y, source_h, target_h, x_left=0, x_right=1,
                colors=None, alpha=0.4, edge_color="white", lw=0.5):
    """Draw Sankey flows between two columns using pure matplotlib bezier paths."""
    if colors is None:
        colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488", "#8491B4",
                  "#FDB462", "#B3DE69", "#276FBF", "#7E6148"]
    mid = (x_left + x_right) / 2
    for i, (sy, ty, sh, th) in enumerate(zip(source_y, target_y, source_h, target_h)):
        path_data = [
            (Path.MOVETO, (x_left, sy - sh/2)),
            (Path.CURVE4, (mid, sy - sh/2)),
            (Path.CURVE4, (mid, ty - th/2)),
            (Path.CURVE4, (x_right, ty - th/2)),
            (Path.LINETO, (x_right, ty + th/2)),
            (Path.CURVE4, (mid, ty + th/2)),
            (Path.CURVE4, (mid, sy + sh/2)),
            (Path.CURVE4, (x_left, sy + sh/2)),
            (Path.CLOSEPOLY, (x_left, sy - sh/2)),
        ]
        codes, verts = zip(*path_data)
        patch = PathPatch(Path(verts, codes), facecolor=colors[i % len(colors)],
                          alpha=alpha, edgecolor=edge_color, lw=lw)
        ax.add_patch(patch)

links = pd.read_csv("sankey_links.csv")  # columns: source, target, value

sources = sorted(links["source"].unique())
targets = sorted(links["target"].unique())
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488", "#8491B4"]

# Compute vertical positions proportional to flow totals
s_total = links.groupby("source")["value"].sum()
t_total = links.groupby("target")["value"].sum()
s_ypos = {}; y = 0; gap = 0.8
for s in sources:
    h = s_total[s]
    s_ypos[s] = y + h/2; y += h + gap
t_ypos = {}; y = 0
for t in targets:
    h = t_total[t]
    t_ypos[t] = y + h/2; y += h + gap

source_y_vals = [s_ypos[r["source"]] for _, r in links.iterrows()]
target_y_vals = [t_ypos[r["target"]] for _, r in links.iterrows()]
heights = links["value"].values

fig, ax = plt.subplots(figsize=(10, 6))
sankey_pure(ax, source_y_vals, target_y_vals, heights, heights,
            x_left=0.1, x_right=0.9, colors=colors)

# Node labels
for s in sources:
    ax.text(0.05, s_ypos[s], s, ha="right", va="center", fontsize=9, fontweight="bold")
for t in targets:
    ax.text(0.95, t_ypos[t], t, ha="left", va="center", fontsize=9, fontweight="bold")

ax.set_xlim(0, 1); ax.set_ylim(0, max(max(s_ypos.values()), max(t_ypos.values())) + 1)
ax.axis("off")
plt.tight_layout(); plt.savefig("sankey.png", dpi=300, bbox_inches="tight")
```
```

**R:**
```r
library(ggalluvial)

df <- read_csv("alluvial_data.csv")  # rows with categorical columns

ggplot(df, aes(axis1 = stage1, axis2 = stage2, axis3 = stage3, y = count)) +
  geom_alluvium(aes(fill = group), width = 1/4) +
  geom_stratum(width = 1/4, fill = "white", color = "grey50") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  theme_void()
ggsave("alluvial.png", width = 10, height = 6, dpi = 300)
```

### Radar / Spider Plot

**Python:**
```python
import numpy as np
import matplotlib.pyplot as plt

df = pd.read_csv("radar_data.csv", index_col=0)  # rows=groups, cols=metrics

categories = df.columns.tolist()
N = len(categories)
angles = np.linspace(0, 2 * np.pi, N, endpoint=False).tolist()
angles += angles[:1]  # close the circle

fig, ax = plt.subplots(figsize=(7, 7), subplot_kw=dict(polar=True))
colors = ["#E64B35", "#4DBBD5", "#00A087"]
for i, (name, row) in enumerate(df.iterrows()):
    values = row.values.tolist() + [row.values[0]]
    ax.fill(angles, values, alpha=0.1, color=colors[i % len(colors)])
    ax.plot(angles, values, "o-", color=colors[i % len(colors)], lw=2, label=name, markersize=4)

ax.set_xticks(angles[:-1]); ax.set_xticklabels(categories, fontsize=9)
ax.legend(loc="upper right", bbox_to_anchor=(1.3, 1.1))
plt.tight_layout(); plt.savefig("radar.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(fmsb)

radar_data <- read_csv("radar_data.csv") %>% column_to_rownames("group")
# Add max/min rows for scale
radar_data <- rbind(rep(max(radar_data), ncol(radar_data)),
                     rep(0, ncol(radar_data)),
                     radar_data)

radarchart(radar_data, pcol = c("#E64B35", "#4DBBD5"), pfcol = scales::alpha(c("#E64B35", "#4DBBD5"), 0.1),
           plwd = 2, cglcol = "grey", cglty = 1, axislabcol = "grey50", caxislabels = seq(0, 100, 25))
```

---

## Expression & Multi-Sample Plots

### Raincloud Plot

**Python:**
```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

df = pd.read_csv("expression_data.csv")
groups = df["group"].unique()
colors = ["#E64B35", "#4DBBD5", "#00A087", "#3C5488"]

fig, ax = plt.subplots(figsize=(8, 6))
for i, g in enumerate(groups):
    subset = df[df["group"] == g]["expression"].dropna().values
    # Half-violin
    parts = ax.violinplot([subset], positions=[i], showmeans=False, showmedians=False, showextrema=False)
    for pc in parts["bodies"]:
        pc.set_facecolor(colors[i % len(colors)]); pc.set_alpha(0.5)
    # Boxplot overlay
    bp = ax.boxplot([subset], positions=[i], widths=0.15, patch_artist=True,
                     medianprops=dict(color="black"), showfliers=False)
    for patch in bp["boxes"]:
        patch.set_facecolor("white"); patch.set_alpha(0.7)
    # Jittered strip
    x_jitter = np.random.normal(i, 0.06, len(subset))
    ax.scatter(x_jitter, subset, color="black", s=8, alpha=0.4)

ax.set_xticks(range(len(groups))); ax.set_xticklabels(groups)
ax.set_xlabel("Group"); ax.set_ylabel("Expression")
ax.set_title("Raincloud Plot")
plt.tight_layout(); plt.savefig("raincloud.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggdist); library(gghalves)

df <- read_csv("expression_data.csv")

ggplot(df, aes(group, expression, fill = group)) +
  ggdist::stat_halfeye(adjust = 0.5, width = 0.6, .width = 0, justification = -0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  ggdist::stat_dots(side = "left", dotsize = 0.5, justification = 1.1) +
  scale_fill_brewer(palette = "Set2") + theme_bw()
ggsave("raincloud.png", width = 8, height = 6, dpi = 300)
```

### Pairwise Scatter Matrix / Correlogram

**Python:**
```python
import seaborn as sns

df = pd.read_csv("expression_data.csv", index_col=0)
# Select top variable genes or specific genes
genes = df.iloc[:10]  # first 10 genes

g = sns.pairplot(genes.T, diag_kind="kde", kind="reg",
                 plot_kws={"scatter_kws": {"s": 15, "alpha": 0.5}},
                 diag_kws={"color": "#4DBBD5"})
plt.savefig("pairplot.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(GGally)

mat <- read_csv("expression_data.csv") %>% column_to_rownames("gene")
ggpairs(t(mat[1:10, ]), lower = list(continuous = wrap("smooth", alpha = 0.5, size = 0.5)),
        diag = list(continuous = wrap("densityDiag", fill = "#4DBBD5"))) + theme_bw()
ggsave("pairplot.png", width = 12, height = 10, dpi = 300)
```

### Gene Expression Trend (Time-series / Pseudotime)

**Python:**
```python
import seaborn as sns

df = pd.read_csv("time_series.csv")  # columns: gene, timepoint, expression, group

fig, ax = plt.subplots(figsize=(8, 5))
sns.lineplot(data=df, x="timepoint", y="expression", hue="group",
             style="gene", markers=True, dashes=False, ax=ax)
# Or for single gene with CI:
# sns.lineplot(data=df, x="timepoint", y="expression", err_style="band", ax=ax)
ax.set_xlabel("Time point"); ax.set_ylabel("Expression")
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
plt.tight_layout(); plt.savefig("trend.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
df <- read_csv("time_series.csv")

ggplot(df, aes(timepoint, expression, color = group, group = interaction(gene, group))) +
  geom_line(alpha = 0.4, size = 0.3) +
  stat_summary(aes(group = group), geom = "line", fun = mean, size = 1.2) +
  stat_summary(geom = "ribbon", fun.data = mean_se, alpha = 0.15) +
  scale_color_brewer(palette = "Set1") + theme_bw()
ggsave("trend.png", width = 8, height = 5, dpi = 300)
```

### Stacked Bar Chart (Composition / Proportions)

**Python:**
```python
comp = pd.read_csv("composition.csv")  # columns: sample, cell_type, proportion

# Convert to wide for stacked bar
mat = comp.pivot(index="sample", columns="cell_type", values="proportion").fillna(0)

fig, ax = plt.subplots(figsize=(10, 6))
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488", "#8491B4",
          "#91D1C2", "#DC0000", "#7E6148", "#B09C85"]
bottom = np.zeros(len(mat))
for i, col in enumerate(mat.columns):
    ax.bar(mat.index, mat[col], bottom=bottom, color=colors[i % len(colors)],
           label=col, edgecolor="white", lw=0.3, width=0.8)
    bottom += mat[col].values

ax.set_ylabel("Proportion"); ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
ax.set_xticklabels(mat.index, rotation=45, ha="right")
plt.tight_layout(); plt.savefig("stacked_bar.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
comp <- read_csv("composition.csv")

ggplot(comp, aes(sample, proportion, fill = cell_type)) +
  geom_col(position = "fill", width = 0.8) +
  scale_fill_manual(values = c("#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488", "#8491B4")) +
  labs(y = "Proportion") + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("stacked_bar.png", width = 10, height = 6, dpi = 300)
```

### Beeswarm / Sina Plot

**Python:**
```python
import seaborn as sns

df = pd.read_csv("expression_data.csv")
fig, ax = plt.subplots(figsize=(8, 6))
sns.swarmplot(data=df, x="group", y="expression", palette="colorblind", size=3, ax=ax)
# For sina-like: use sns.violinplot with inner=None and overlay swarmplot
ax.set_xlabel("Group"); ax.set_ylabel("Expression")
plt.tight_layout(); plt.savefig("beeswarm.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggbeeswarm)

df <- read_csv("expression_data.csv")
ggplot(df, aes(group, expression, color = group)) +
  geom_quasirandom(size = 1.5, width = 0.3) +
  stat_summary(geom = "point", fun = median, size = 4, shape = 23, fill = "white") +
  scale_color_brewer(palette = "Set2") + theme_bw()
ggsave("beeswarm.png", width = 8, height = 6, dpi = 300)
```

---

## Quality Control Plots

### Dispersion Plot (DESeq2-Style)

**Python:**
```python
disp = pd.read_csv("dispersion_estimates.csv")  # columns: mean, disp, disp_fit

fig, ax = plt.subplots(figsize=(8, 6))
ax.scatter(disp["mean"], disp["disp"], s=3, alpha=0.4, color="grey", rasterized=True)
ax.plot(disp["mean"], disp["disp_fit"], color="#E64B35", lw=2, label="Fitted")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("Mean of normalized counts"); ax.set_ylabel("Dispersion")
ax.legend()
plt.tight_layout(); plt.savefig("dispersion.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(DESeq2)
# dds <- DESeqDataSetFromMatrix(countData, colData, design)
# dds <- DESeq(dds)
# plotDispEsts(dds)
```

### Read Quality / GC Content Distribution

**Python:**
```python
qc = pd.read_csv("qc_metrics.csv")  # columns: sample, gc_content, read_length, quality_score

fig, axes = plt.subplots(1, 3, figsize=(15, 4))
axes[0].hist(qc["gc_content"], bins=50, color="#4DBBD5", edgecolor="white", density=True)
axes[0].set_xlabel("GC Content (%)"); axes[0].set_ylabel("Density")

axes[1].hist(qc["read_length"], bins=30, color="#00A087", edgecolor="white")
axes[1].set_xlabel("Read Length (bp)"); axes[1].set_ylabel("Count")

axes[2].boxplot([grp["quality_score"].values for _, grp in qc.groupby("sample")],
                patch_artist=True)
axes[2].set_xticklabels(qc["sample"].unique(), rotation=45, fontsize=7)
axes[2].set_ylabel("Quality Score (Phred)")

plt.tight_layout(); plt.savefig("qc_report.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
qc <- read_csv("qc_metrics.csv")

p1 <- ggplot(qc, aes(gc_content)) + geom_density(fill = "#4DBBD5", alpha = 0.7) + theme_bw()
p2 <- ggplot(qc, aes(read_length)) + geom_histogram(fill = "#00A087", bins = 30, color = "white") + theme_bw()
p3 <- ggplot(qc, aes(sample, quality_score)) + geom_boxplot(fill = "#E64B35", alpha = 0.5) + theme_bw()

library(patchwork)
p1 + p2 + p3 + plot_layout(ncol = 3)
ggsave("qc_report.png", width = 15, height = 4, dpi = 300)
```

### Saturation / Complexity Curve

**Python:**
```python
satur = pd.read_csv("saturation.csv")  # columns: total_reads, unique_molecules

fig, ax = plt.subplots(figsize=(7, 5))
ax.plot(satur["total_reads"] / 1e6, satur["unique_molecules"] / 1e6,
        color="#276FBF", lw=2, drawstyle="steps-post")
ax.set_xlabel("Total reads (M)"); ax.set_ylabel("Unique molecules (M)")
ax.set_title("Library Complexity / Saturation")
plt.tight_layout(); plt.savefig("saturation.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
satur <- read_csv("saturation.csv")

ggplot(satur, aes(total_reads / 1e6, unique_molecules / 1e6)) +
  geom_step(color = "#276FBF", size = 1) +
  labs(x = "Total reads (M)", y = "Unique molecules (M)") + theme_bw()
ggsave("saturation.png", width = 7, height = 5, dpi = 300)
```

---

## Single-Cell Plots

### UMAP/t-SNE with Cluster Labels

**Python:**
```python
embed = pd.read_csv("umap_coords.csv")   # columns: UMAP1, UMAP2, cluster, sample
cluster_colors = {"Cluster_0": "#E64B35", "Cluster_1": "#4DBBD5", "Cluster_2": "#00A087",
                  "Cluster_3": "#F39B7F", "Cluster_4": "#3C5488", "Cluster_5": "#8491B4"}

fig, ax = plt.subplots(figsize=(8, 7))
for name, grp in embed.groupby("cluster"):
    ax.scatter(grp["UMAP1"], grp["UMAP2"], c=cluster_colors.get(name, "grey"),
               s=0.5, label=name, rasterized=True)
ax.legend(markerscale=8, fontsize=7, loc="upper right", frameon=True)
ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
ax.set_xticks([]); ax.set_yticks([])
ax.set_title(f"{len(embed)} cells")
plt.tight_layout(); plt.savefig("umap_clusters.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(Seurat)
# DimPlot(seurat_obj, group.by = "seurat_clusters", cols = c("#E64B35", "#4DBBD5", ...)) +
#   theme_bw() + ggtitle(paste0(ncol(seurat_obj), " cells"))
# ggsave("umap_clusters.png", width = 8, height = 7, dpi = 300)
```

### Feature/Gene Expression on UMAP

**Python:**
```python
embed = pd.read_csv("umap_coords.csv")  # columns: UMAP1, UMAP2, gene_expression

fig, ax = plt.subplots(figsize=(8, 7))
pts = ax.scatter(embed["UMAP1"], embed["UMAP2"], c=embed["gene_expression"],
                 cmap="viridis", s=0.8, rasterized=True, vmin=0)
cbar = plt.colorbar(pts, ax=ax, shrink=0.8)
cbar.set_label("Expression")
ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
ax.set_xticks([]); ax.set_yticks([])
ax.set_title("Gene: SOX2")
plt.tight_layout(); plt.savefig("feature_umap.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(Seurat); library(Nebulosa)
# FeaturePlot(seurat_obj, features = "SOX2", cols = c("lightgrey", "darkblue")) + theme_bw()
# Or density: plot_density(seurat_obj, "SOX2")
# ggsave("feature_umap.png", width = 8, height = 7, dpi = 300)
```

### Dot Plot (Marker Genes per Cluster)

**Python:**
```python
dot = pd.read_csv("dotplot_data.csv")  # columns: gene, cluster, pct_expressed, avg_expression

fig, ax = plt.subplots(figsize=(10, 6))
clusters = dot["cluster"].unique()
genes = dot["gene"].unique()

pivot_pct = dot.pivot(index="cluster", columns="gene", values="pct_expressed")
pivot_exp = dot.pivot(index="cluster", columns="gene", values="avg_expression")

for ci, cluster in enumerate(clusters):
    for gi, gene in enumerate(genes):
        pct = pivot_pct.loc[cluster, gene] if gene in pivot_pct.columns else 0
        exp = pivot_exp.loc[cluster, gene] if gene in pivot_exp.columns else 0
        if pct > 0:
            ax.scatter(gi, ci, s=pct * 80, c=exp, cmap="Reds", edgecolors="grey",
                       lw=0.3, vmin=0, vmax=pivot_exp.max().max())

ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=45, ha="right", fontsize=9)
ax.set_yticks(range(len(clusters))); ax.set_yticklabels(clusters, fontsize=9)
ax.set_xlabel("Gene"); ax.set_ylabel("Cluster")
plt.tight_layout(); plt.savefig("dotplot.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(Seurat)
# DotPlot(seurat_obj, features = marker_genes, group.by = "seurat_clusters") +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
# ggsave("dotplot.png", width = 10, height = 6, dpi = 300)
```

### Cell Proportion Stacked Bar

**Python:**
```python
prop = pd.read_csv("cell_proportions.csv")  # columns: sample, cluster, proportion

mat = prop.pivot(index="sample", columns="cluster", values="proportion").fillna(0)
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488", "#8491B4",
          "#91D1C2", "#DC0000", "#7E6148", "#B09C85"]

fig, ax = plt.subplots(figsize=(10, 6))
bottom = np.zeros(len(mat))
for i, col in enumerate(mat.columns):
    ax.bar(mat.index, mat[col], bottom=bottom, color=colors[i % len(colors)],
           label=col, edgecolor="white", lw=0.3, width=0.7)
    bottom += mat[col].values

ax.set_ylabel("Proportion"); ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
ax.set_xticklabels(mat.index, rotation=45, ha="right")
plt.tight_layout(); plt.savefig("cell_prop.png", dpi=300, bbox_inches="tight")
```

### Pseudotime / Trajectory Plot

**Python:**
```python
traj = pd.read_csv("pseudotime.csv")  # columns: UMAP1, UMAP2, pseudotime

fig, ax = plt.subplots(figsize=(8, 7))
pts = ax.scatter(traj["UMAP1"], traj["UMAP2"], c=traj["pseudotime"],
                 cmap="inferno", s=0.8, rasterized=True)
plt.colorbar(pts, ax=ax, shrink=0.8, label="Pseudotime")
ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
ax.set_xticks([]); ax.set_yticks([])
ax.set_title("Pseudotime trajectory")
plt.tight_layout(); plt.savefig("pseudotime.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(monocle3)
# plot_cells(cds, color_cells_by = "pseudotime", cell_size = 0.8) + scale_color_viridis_c()
# ggsave("pseudotime.png", width = 8, height = 7, dpi = 300)
```

### Cell-Cell Communication

**Python:**
```python
ccc = pd.read_csv("cell_communication.csv")  # source, target, ligand_receptor, strength
ccc = ccc.nsmallest(30, "p").sort_values("strength")

fig, ax = plt.subplots(figsize=(10, 8))
scatter = ax.scatter(ccc["source"], ccc["target"], s=ccc["strength"] * 100,
                     c=-np.log10(ccc["p"]), cmap="Reds", edgecolors="grey", lw=0.3)
cbar = plt.colorbar(scatter, ax=ax, label="-log10(p-value)")
ax.set_xlabel("Source"); ax.set_ylabel("Target")
ax.tick_params(axis="x", rotation=45)
plt.tight_layout(); plt.savefig("cellchat.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(CellChat)
# netVisual_bubble(cellchat_obj, sources.use = sources, targets.use = targets, remove.isolate = FALSE)
# ggsave("cellchat.png", width = 10, height = 8, dpi = 300)
```

### Density on UMAP (Nebulosa-Style)

**Python:**
```python
from scipy.stats import gaussian_kde

embed = pd.read_csv("umap_coords.csv")
x, y = embed["UMAP1"].values, embed["UMAP2"].values
xy = np.vstack([x, y])
z = gaussian_kde(xy)(xy)

fig, ax = plt.subplots(figsize=(8, 7))
# Use hexbin for large datasets
hb = ax.hexbin(x, y, C=z, gridsize=80, cmap="viridis", mincnt=1)
plt.colorbar(hb, ax=ax, shrink=0.8, label="Density")
ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
ax.set_xticks([]); ax.set_yticks([])
plt.tight_layout(); plt.savefig("density_umap.png", dpi=300, bbox_inches="tight")
```

### Violin Plot (Gene Expression by Cluster)

**Python:**
```python
expr = pd.read_csv("sc_expression.csv")  # columns: cluster, expression, gene
# Plot top genes or specific gene list
gene_list = expr["gene"].unique()[:9]

fig, axes = plt.subplots(3, 3, figsize=(14, 12), sharey=False)
for ax, gene in zip(axes.flat, gene_list):
    sub = expr[expr["gene"] == gene]
    sns.violinplot(data=sub, x="cluster", y="expression", scale="width",
                   palette="colorblind", inner=None, ax=ax, cut=0)
    ax.set_title(gene, fontsize=10); ax.set_xlabel(""); ax.set_ylabel("")
plt.tight_layout(); plt.savefig("violin_clusters.png", dpi=300, bbox_inches="tight")
```

---

## Genomics Tracks & Epigenomics

### Coverage Track / Read Pileup

**Python:**
```python
cov = pd.read_csv("coverage.csv")  # columns: position, depth

fig, ax = plt.subplots(figsize=(14, 3))
ax.fill_between(cov["position"], cov["depth"], step="pre", color="#276FBF", alpha=0.8, lw=0)
ax.plot(cov["position"], cov["depth"], color="#276FBF", lw=0.3)
ax.set_xlabel("Genomic position (bp)"); ax.set_ylabel("Coverage depth")
ax.set_xlim(cov["position"].min(), cov["position"].max())
plt.tight_layout(); plt.savefig("coverage_track.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(Gviz)
# atrack <- AnnotationTrack(...)
# dtrack <- DataTrack(range = "coverage.bw", genome = "hg38", chromosome = "chr1")
# plotTracks(list(atrack, dtrack), from = start, to = end)
```

### ATAC-Seq Peak Genomic Region Distribution

**Python:**
```python
anno = pd.read_csv("peak_annotation.csv")  # columns: peak_id, region_type
counts = anno["region_type"].value_counts()
colors = {"Promoter": "#E64B35", "5' UTR": "#4DBBD5", "3' UTR": "#00A087",
          "Exon": "#F39B7F", "Intron": "#3C5488", "Intergenic": "#8491B4", "TTS": "#91D1C2"}

fig, axes = plt.subplots(1, 2, figsize=(12, 5))
# Pie
patches, texts, _ = axes[0].pie(counts.values, labels=counts.index,
                                 colors=[colors.get(k, "grey") for k in counts.index],
                                 autopct="%1.1f%%", textprops={"fontsize": 8})
# Bar
axes[1].barh(counts.index, counts.values, color=[colors.get(k, "grey") for k in counts.index])
axes[1].set_xlabel("Peak count"); axes[1].invert_yaxis()
plt.tight_layout(); plt.savefig("atac_annotation.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ChIPseeker)
# peakAnno <- annotatePeak("peaks.bed", tssRegion = c(-3000, 3000), TxDb = txdb)
# plotAnnoPie(peakAnno)
```

### ChIP-Seq Metaplot (Average Signal Around Features)

**Python:**
```python
signal = pd.read_csv("metaplot_matrix.csv", index_col=0)  # rows=regions, cols=position_bins

mean_signal = signal.mean(axis=0)
se_signal = signal.std(axis=0) / np.sqrt(signal.shape[0])
x = np.linspace(-3000, 3000, len(mean_signal))  # relative to TSS

fig, ax = plt.subplots(figsize=(8, 5))
ax.fill_between(x, mean_signal - se_signal, mean_signal + se_signal,
                color="#E64B35", alpha=0.3)
ax.plot(x, mean_signal, color="#E64B35", lw=2)
ax.axvline(0, ls="--", color="grey", lw=1)
ax.set_xlabel("Distance from TSS (bp)"); ax.set_ylabel("Average ChIP signal")
plt.tight_layout(); plt.savefig("metaplot.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(EnrichedHeatmap)
# EnrichedHeatmap(mat, col = c("white", "red"), name = "ChIP signal",
#                 top_annotation = HeatmapAnnotation(enriched = anno_enriched()))
```

### Hi-C Contact Map / Triangle Heatmap

**Python:**
```python
hic = pd.read_csv("hic_matrix.csv", index_col=0)  # symmetric matrix, rows=cols=bins

# Log-transform and show upper triangle only
mat = np.log1p(hic.values)
mask = np.tril(np.ones_like(mat, dtype=bool))  # mask lower triangle

fig, ax = plt.subplots(figsize=(8, 7))
im = ax.imshow(mat, cmap="Reds", aspect="auto", vmin=0, vmax=np.percentile(mat, 95))
# Mask lower triangle
ax.imshow(np.where(mask, np.nan, mat), cmap="Reds", aspect="auto",
          vmin=0, vmax=np.percentile(mat, 95))
plt.colorbar(im, ax=ax, shrink=0.8, label="log(1+contacts)")
ax.set_xlabel("Genomic bin"); ax.set_ylabel("Genomic bin")
ax.set_title("Hi-C Contact Map")
plt.tight_layout(); plt.savefig("hic_map.png", dpi=300, bbox_inches="tight")
```

### CNV Profile Along Chromosome

**Python:**
```python
cnv = pd.read_csv("cnv_profile.csv")  # columns: chrom, start, end, log2_ratio

chroms = cnv["chrom"].unique()
offsets = {}
cum_pos = 0
for chrom in chroms:
    offsets[chrom] = cum_pos
    mask = cnv["chrom"] == chrom
    cnv.loc[mask, "x_start"] = cnv.loc[mask, "start"] + cum_pos
    cnv.loc[mask, "x_end"] = cnv.loc[mask, "end"] + cum_pos
    cum_pos += cnv.loc[mask, "end"].max() if mask.any() else 0

fig, ax = plt.subplots(figsize=(16, 4))
for chrom in chroms:
    sub = cnv[cnv["chrom"] == chrom]
    for _, seg in sub.iterrows():
        color = "#E64B35" if seg["log2_ratio"] > 0.3 else "#4DBBD5" if seg["log2_ratio"] < -0.3 else "grey"
        ax.plot([seg["x_start"], seg["x_end"]], [seg["log2_ratio"], seg["log2_ratio"]],
                color=color, lw=2, solid_capstyle="butt")

ax.axhline(0, color="black", lw=0.5)
ax.axhline(0.58, ls="--", color="grey", lw=0.5)   # amplification
ax.axhline(-1, ls="--", color="grey", lw=0.5)       # deletion
ax.set_xlabel("Chromosome"); ax.set_ylabel("log2 ratio")
tick_pos = [(offsets[ch] + cnv[cnv["chrom"] == ch]["x_end"].max()) / 2 for ch in chroms]
ax.set_xticks(tick_pos); ax.set_xticklabels(chroms, fontsize=8)
plt.tight_layout(); plt.savefig("cnv_profile.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(DNAcopy)
# CNA.object <- CNA(log2_ratio, chrom, maploc, data.type = "logratio")
# smoothed <- smooth.CNA(CNA.object); segmented <- segment(smoothed)
# plot(segmented, plot.type = "w")
```

### Circos (Whole-Genome Circular Plot)

**R (circlize is the best option):**
```r
library(circlize)

# Initialize with cytoband or chromosome sizes
circos.initializeWithIdeogram(species = "hg38")

# Add scatter track (e.g., GWAS signals)
circos.genomicTrack(data, panel.fun = function(region, value, ...) {
  circos.genomicPoints(region, value, pch = 20, cex = 0.3, col = "#276FBF")
})

# Add link track (e.g., structural variants)
circos.genomicLink(region1, region2, col = add_transparency("#E64B35", 0.3))

circos.clear()
```

**Python (alternative):**
```python
# Use pyCircos or save individual tracks and composite in matplotlib
# For complex Circos plots, R/circlize is recommended over Python
# Simple circular layout can use matplotlib polar projection
```

### Methylation Level Plot

**Python:**
```python
meth = pd.read_csv("methylation.csv")  # columns: position, methylation_pct, group

fig, axes = plt.subplots(2, 1, figsize=(12, 5), sharex=True, gridspec_kw={"height_ratios": [3, 2]})
for group, color in [("Control", "#4DBBD5"), ("Treatment", "#E64B35")]:
    sub = meth[meth["group"] == group]
    axes[0].scatter(sub["position"], sub["methylation_pct"], c=color, s=4, alpha=0.6, label=group)
axes[0].set_ylabel("Methylation (%)"); axes[0].set_ylim(0, 105); axes[0].legend()
axes[0].set_title("CpG methylation levels")

# Add gene model below
axes[1].set_ylabel("Gene"); axes[1].set_ylim(0, 5)
axes[1].set_xlabel("Genomic position (bp)")
plt.tight_layout(); plt.savefig("methylation.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(bsseq)
# bs <- BSseq(chr = ..., pos = ..., M = meth_counts, Cov = total_counts)
# plotRegion(bs, region = GRanges("chr1", IRanges(start, end)), addRegions = gene_anno)
```

---

## Sequence & Phylogenetics

### Phylogenetic Tree

**Python:**
```python
import numpy as np
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform
import matplotlib.pyplot as plt

# Use a distance matrix (or load from file)
# If you have a Newick file, parse the distance matrix and use squareform
# For demo: simulate distances
n = 15
dist = np.random.rand(n * (n - 1) // 2)  # condensed distance vector
labels = [f"Species_{chr(65+i)}" for i in range(n)]

Z = linkage(dist, method="average")

fig, ax = plt.subplots(figsize=(10, 6))
dendrogram(Z, labels=labels, leaf_font_size=10, ax=ax, color_threshold=0.3)
ax.set_title("Phylogenetic Tree (Hierarchical Clustering)")
ax.set_ylabel("Distance")
plt.tight_layout(); plt.savefig("phylo_tree.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggtree)

tree <- read.tree("tree.newick")
ggtree(tree, layout = "rectangular") +
  geom_tiplab(size = 3) +
  xlim(0, max(tree$edge.length) * 1.2)
ggsave("phylo_tree.png", width = 10, height = 12, dpi = 300)

# For circular: ggtree(tree, layout = "circular")
# For heatmap + tree: gheatmap(p, heatmap_data)
```

### Sequence Logo

**Python:**
```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

ppm = pd.read_csv("position_weight_matrix.csv", index_col=0)  # rows=position, cols=ACGT
# Or create from sequences: count frequency per position, then compute information content
ic = ppm * np.log2(ppm / 0.25)  # information content relative to equal background
ic = ic.sum(axis=1).values  # total IC per position

n_pos = len(ppm)
n_nt = len(ppm.columns)
pos_weights = ppm.values.T * ic  # scale by IC

fig, ax = plt.subplots(figsize=(12, 3))
nuc_colors = {"A": "#00A087", "C": "#4DBBD5", "G": "#F39B7F", "T": "#E64B35"}
bottom = np.zeros(n_pos)
for i, nt in enumerate(ppm.columns):
    ax.bar(range(n_pos), pos_weights[i], bottom=bottom,
           color=nuc_colors.get(nt, "#8491B4"), label=nt, edgecolor="white", linewidth=0.2)
    bottom += pos_weights[i]
ax.set_xticks(range(n_pos)); ax.set_xlabel("Position")
ax.set_ylabel("Information Content"); ax.legend(fontsize=8)
ax.set_title("Sequence Logo")
plt.tight_layout(); plt.savefig("sequence_logo.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggseqlogo)

seqs <- read_csv("motif_sequences.csv")$sequence
ggseqlogo(seqs, method = "prob") + theme_bw()
ggsave("sequence_logo.png", width = 12, height = 3, dpi = 300)
```

### Motif Enrichment Plot

**Python:**
```python
motif = pd.read_csv("motif_enrichment.csv")  # columns: motif, pvalue, fold_enrichment

motif["neg_log10_p"] = -np.log10(motif["pvalue"])
motif = motif.nsmallest(15, "pvalue")

fig, ax = plt.subplots(figsize=(8, 5))
colors = plt.cm.Reds(motif["fold_enrichment"] / motif["fold_enrichment"].max())
ax.barh(motif["motif"], motif["neg_log10_p"], color=colors, edgecolor="white")
ax.set_xlabel("-log10(p-value)"); ax.invert_yaxis()
plt.tight_layout(); plt.savefig("motif_enrichment.png", dpi=300, bbox_inches="tight")
```

### Nucleotide Composition Matrix

**Python:**
```python
nuc = pd.read_csv("nucleotide_freq.csv", index_col=0)  # rows=position, cols=ACGT

fig, ax = plt.subplots(figsize=(14, 4))
nuc_frac = nuc.div(nuc.sum(axis=1), axis=0)
colors = {"A": "#00A087", "C": "#E64B35", "G": "#F39B7F", "T": "#4DBBD5"}
bottom = np.zeros(len(nuc_frac))
for base in ["A", "C", "G", "T"]:
    ax.fill_between(range(len(nuc_frac)), bottom, bottom + nuc_frac[base],
                    step="mid", color=colors[base], alpha=0.85, label=base, lw=0)
    bottom += nuc_frac[base].values
ax.set_xlabel("Position"); ax.set_ylabel("Frequency")
ax.legend(loc="upper right", ncol=4, fontsize=8)
ax.set_xlim(0, len(nuc_frac) - 1); ax.set_ylim(0, 1)
plt.tight_layout(); plt.savefig("nucleotide_composition.png", dpi=300, bbox_inches="tight")
```

### Alignment Dot Plot

**Python:**
```python
# For sequence self-comparison
seq1, seq2 = "ATCGATCG...", "ATCGATCG..."  # read from file
window, step = 15, 3
matches = np.zeros((len(seq1) // step, len(seq2) // step))
for i in range(0, len(seq1) - window, step):
    for j in range(0, len(seq2) - window, step):
        if seq1[i:i+window] == seq2[j:j+window]:
            matches[i // step, j // step] = 1

fig, ax = plt.subplots(figsize=(8, 8))
ax.imshow(matches, cmap="Blues", aspect="auto", interpolation="none")
ax.set_xlabel(f"{seq2[:20]}... (step={step}bp)"); ax.set_ylabel(f"{seq1[:20]}... (step={step}bp)")
plt.tight_layout(); plt.savefig("dotplot.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# Use the dotplot package or base R:
# library(seqinr)
# seq1 <- read.fasta("seq1.fasta")[[1]]
# seq2 <- read.fasta("seq2.fasta")[[1]]
# dotPlot(seq1, seq2, wsize = 15, wstep = 3, nmatch = 12)
```

---

## Multi-Omics & Advanced Statistics

### Correlation Matrix with Significance Annotations

**Python:**
```python
from scipy.stats import pearsonr
import numpy as np

mat = pd.read_csv("expression_matrix.csv", index_col=0)
cols = mat.columns[:20]  # select top variables
sub = mat[cols]

n = len(cols)
corr = np.zeros((n, n))
pval = np.zeros((n, n))
for i in range(n):
    for j in range(i, n):
        r, p = pearsonr(sub.iloc[:, i], sub.iloc[:, j])
        corr[i, j] = corr[j, i] = r
        pval[i, j] = pval[j, i] = p

mask = np.tril(np.ones_like(corr, dtype=bool))
fig, ax = plt.subplots(figsize=(10, 9))
im = ax.imshow(np.where(mask, np.nan, corr), cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
# Annotate significant cells
for i in range(n):
    for j in range(i + 1, n):
        if pval[i, j] < 0.05:
            ax.text(j, i, f"{corr[i,j]:.2f}", ha="center", va="center", fontsize=5,
                    color="white" if abs(corr[i,j]) > 0.6 else "black")
        else:
            ax.text(j, i, "×", ha="center", va="center", fontsize=6, color="grey")

ax.set_xticks(range(n)); ax.set_yticks(range(n))
ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=7)
ax.set_yticklabels(cols, fontsize=7)
plt.colorbar(im, ax=ax, shrink=0.8, label="Pearson r")
plt.tight_layout(); plt.savefig("corr_matrix.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(corrplot)
corr <- cor(mat, use = "pairwise.complete.obs")
pvals <- cor.mtest(mat, conf.level = 0.95)$p
corrplot(corr, method = "color", type = "upper", p.mat = pvals,
         sig.level = 0.05, insig = "label_sig", tl.col = "black", tl.cex = 0.6)
```

### Parallel Coordinates Plot

**Python:**
```python
from pandas.plotting import parallel_coordinates

df = pd.read_csv("multi_metrics.csv")  # columns: sample, group, metric1, metric2, ...

fig, ax = plt.subplots(figsize=(12, 6))
parallel_coordinates(df, "group", colormap=plt.cm.Set2,
                     axvlines=True, axvlines_kwargs={"lw": 0.5, "color": "grey"})
ax.set_xlabel("Metrics"); ax.set_ylabel("Value")
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left")
plt.tight_layout(); plt.savefig("parallel_coords.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(GGally)
ggparcoord(df, columns = 3:10, groupColumn = "group", scale = "uniminmax") +
  scale_color_brewer(palette = "Set2") + theme_bw()
ggsave("parallel_coords.png", width = 12, height = 6, dpi = 300)
```

### Hexbin / 2D Density Plot

**Python:**
```python
fig, axes = plt.subplots(1, 2, figsize=(12, 5))

# Hexbin
hb = axes[0].hexbin(df["x"], df["y"], gridsize=40, cmap="viridis", mincnt=1)
plt.colorbar(hb, ax=axes[0], label="Count"); axes[0].set_title("Hexbin")

# 2D KDE
sns.kdeplot(data=df, x="x", y="y", fill=True, cmap="Reds", levels=10, ax=axes[1])
axes[1].set_title("KDE Density")

plt.tight_layout(); plt.savefig("hexbin_density.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
ggplot(df, aes(x, y)) +
  geom_hex(bins = 40) + scale_fill_viridis_c() +
  theme_bw()
# For KDE: geom_density_2d_filled()
ggsave("hexbin.png", width = 6, height = 5, dpi = 300)
```

### Bland-Altman Plot

**Python:**
```python
method_a = df["method_a"].values
method_b = df["method_b"].values

mean_vals = (method_a + method_b) / 2
diff_vals = method_a - method_b
mean_diff = np.mean(diff_vals)
sd_diff = np.std(diff_vals)

fig, ax = plt.subplots(figsize=(7, 6))
ax.scatter(mean_vals, diff_vals, s=15, alpha=0.5, color="#276FBF", edgecolors="white")
ax.axhline(mean_diff, color="#E64B35", lw=1.5, label=f"Mean diff: {mean_diff:.3f}")
ax.axhline(mean_diff + 1.96 * sd_diff, ls="--", color="grey", lw=1, label=f"±1.96 SD")
ax.axhline(mean_diff - 1.96 * sd_diff, ls="--", color="grey", lw=1)
ax.set_xlabel("Mean of methods"); ax.set_ylabel("Difference (A - B)")
ax.legend(); ax.set_title("Bland-Altman Plot")
plt.tight_layout(); plt.savefig("bland_altman.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(blandr)
blandr.draw(df$method_a, df$method_b)  # generates the plot automatically

# Or with ggplot2:
# ggplot(df, aes((method_a + method_b)/2, method_a - method_b)) +
#   geom_point(alpha = 0.5) + geom_hline(yintercept = c(mean_diff, mean_diff + 1.96*sd, mean_diff - 1.96*sd)) +
#   theme_bw()
```

### Dumbbell Plot (Before/After Paired Comparison)

**Python:**
```python
paired = pd.read_csv("paired_data.csv")  # columns: label, before, after

fig, ax = plt.subplots(figsize=(6, 2 + len(paired) * 0.35))
for i, (_, row) in enumerate(paired.iterrows()):
    ax.plot([row["before"], row["after"]], [i, i], color="grey", lw=1.5, zorder=1)
    ax.scatter(row["before"], i, s=60, color="#4DBBD5", zorder=2, edgecolors="white", lw=0.5)
    ax.scatter(row["after"], i, s=60, color="#E64B35", zorder=2, edgecolors="white", lw=0.5)

ax.set_yticks(range(len(paired))); ax.set_yticklabels(paired["label"])
ax.set_xlabel("Value"); ax.invert_yaxis()
ax.legend(handles=[plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#4DBBD5",
                               markersize=8, label="Before"),
                    plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#E64B35",
                               markersize=8, label="After")], loc="lower right")
plt.tight_layout(); plt.savefig("dumbbell.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
ggplot(paired) +
  geom_segment(aes(x = before, xend = after, y = reorder(label, after)), color = "grey60") +
  geom_point(aes(before, label), color = "#4DBBD5", size = 3) +
  geom_point(aes(after, label), color = "#E64B35", size = 3) +
  labs(x = "Value", y = "") + theme_bw()
ggsave("dumbbell.png", width = 6, height = 4, dpi = 300)
```

### Swimmer Plot (Patient Timeline / Treatment Course)

**Python:**
```python
patients = pd.read_csv("swimmer_data.csv")  # columns: patient, start, duration, event_type, response

patients = patients.sort_values("duration")
colors_event = {"PR": "#4DBBD5", "CR": "#00A087", "PD": "#E64B35", "SD": "#8491B4"}

fig, ax = plt.subplots(figsize=(10, 2 + len(patients) * 0.4))
for i, (_, p) in enumerate(patients.iterrows()):
    # Treatment bar
    ax.barh(i, p["duration"], left=p["start"], height=0.5, color=colors_event.get(p["response"], "grey"),
            edgecolor="white", lw=0.3)
    # Event marker
    if not pd.isna(p.get("event_time")):
        ax.scatter(p["event_time"], i, marker="D", s=50, c=colors_event.get(p["event_type"], "black"),
                   edgecolors="white", lw=0.5, zorder=5)

ax.set_yticks(range(len(patients))); ax.set_yticklabels(patients["patient"])
ax.set_xlabel("Months"); ax.invert_yaxis()
legend_elements = [plt.Rectangle((0, 0), 1, 1, facecolor=c, label=l) for l, c in colors_event.items()]
ax.legend(handles=legend_elements, loc="lower right", fontsize=7)
plt.tight_layout(); plt.savefig("swimmer.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# Swimmer plots in R are usually custom-built with ggplot2
ggplot(patients, aes(x = start, y = reorder(patient, duration))) +
  geom_segment(aes(xend = start + duration, color = response), size = 3) +
  geom_point(data = events, aes(x = event_time, y = patient, shape = event_type), size = 3) +
  scale_color_manual(values = c("PR" = "#4DBBD5", "CR" = "#00A087", "PD" = "#E64B35", "SD" = "#8491B4")) +
  labs(x = "Months", y = "") + theme_bw()
ggsave("swimmer.png", width = 10, height = 6, dpi = 300)
```

### Waterfall Chart (Change from Baseline)

**Python:**
```python
waterfall = pd.read_csv("waterfall_data.csv")  # columns: sample, change_pct
waterfall = waterfall.sort_values("change_pct")

colors = ["#E64B35" if v > 0 else "#4DBBD5" for v in waterfall["change_pct"]]

fig, ax = plt.subplots(figsize=(8, 6))
ax.bar(range(len(waterfall)), waterfall["change_pct"], color=colors, edgecolor="white", lw=0.3, width=0.8)
ax.axhline(0, color="black", lw=0.5)
ax.axhline(20, ls="--", color="#E64B35", lw=0.5, alpha=0.5)
ax.axhline(-30, ls="--", color="#4DBBD5", lw=0.5, alpha=0.5)
ax.set_xlabel("Sample (ranked)"); ax.set_ylabel("Change from baseline (%)")
ax.set_xticks([])
plt.tight_layout(); plt.savefig("waterfall.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
waterfall <- waterfall %>% arrange(change_pct) %>% mutate(id = row_number())
ggplot(waterfall, aes(id, change_pct, fill = change_pct > 0)) +
  geom_col(width = 0.8) +
  geom_hline(yintercept = 0) +
  scale_fill_manual(values = c("TRUE" = "#E64B35", "FALSE" = "#4DBBD5")) +
  labs(x = "Sample (ranked)", y = "Change from baseline (%)") + theme_bw() +
  theme(legend.position = "none", axis.text.x = element_blank())
ggsave("waterfall.png", width = 8, height = 6, dpi = 300)
```

### Donut Chart

**Python:**
```python
counts = df["category"].value_counts()
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488"]

fig, ax = plt.subplots(figsize=(7, 7))
wedges, texts, autotexts = ax.pie(counts.values, labels=counts.index, autopct="%1.1f%%",
                                   colors=colors, pctdistance=0.85,
                                   textprops={"fontsize": 9})
# Add center circle to make donut
centre = plt.Circle((0, 0), 0.55, fc="white")
ax.add_artist(centre)
ax.set_title("Category Distribution")
plt.tight_layout(); plt.savefig("donut.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
ggplot(counts_df, aes(x = 2, y = n, fill = category)) +
  geom_col() + coord_polar(theta = "y") +
  xlim(0.5, 2.5) +  # creates the hole
  scale_fill_manual(values = c("#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488")) +
  theme_void()
ggsave("donut.png", width = 7, height = 7, dpi = 300)
```

### Ternary Plot

**Python:**
```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

def tern_to_xy(a, b, c):
    """Convert ternary (a,b,c) to cartesian (x,y)."""
    s = a + b + c + 1e-10
    return 0.5 * (2 * b + c) / s, (np.sqrt(3) / 2) * c / s

data = pd.read_csv("ternary_data.csv")  # columns: A, B, C (sum to 1 or 100), group

fig, ax = plt.subplots(figsize=(7, 7))
# Triangle boundary
corners = np.array([[0, 0], [1, 0], [0.5, np.sqrt(3)/2], [0, 0]])
ax.plot(corners[:, 0], corners[:, 1], 'k-', lw=1.5)
# Grid lines
for level in [0.2, 0.4, 0.6, 0.8]:
    pts = [tern_to_xy(level, 1-level, 0), tern_to_xy(level, 0, 1-level)]
    ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], 'grey', lw=0.3)
    pts = [tern_to_xy(0, level, 1-level), tern_to_xy(1-level, level, 0)]
    ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], 'grey', lw=0.3)
    pts = [tern_to_xy(0, 1-level, level), tern_to_xy(1-level, 0, level)]
    ax.plot([pts[0][0], pts[1][0]], [pts[0][1], pts[1][1]], 'grey', lw=0.3)

colors = ["#E64B35", "#4DBBD5", "#00A087"]
for i, (name, grp) in enumerate(data.groupby("group")):
    coords = np.array([tern_to_xy(*row) for row in grp[["A", "B", "C"]].values])
    ax.scatter(coords[:, 0], coords[:, 1], color=colors[i % len(colors)],
               s=30, label=name, edgecolors="white", lw=0.5)
ax.text(0, -0.03, "A", fontsize=12, fontweight="bold")
ax.text(1, -0.03, "B", fontsize=12, fontweight="bold")
ax.text(0.5, np.sqrt(3)/2 + 0.03, "C", fontsize=12, fontweight="bold")
ax.set_aspect("equal"); ax.axis("off"); ax.legend()
ax.set_title("Ternary Plot")
plt.tight_layout(); plt.savefig("ternary.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggtern)
ggtern(data, aes(A, B, C, color = group)) +
  geom_point(size = 2) +
  scale_color_manual(values = c("#E64B35", "#4DBBD5", "#00A087")) +
  theme_bw()
ggsave("ternary.png", width = 7, height = 6, dpi = 300)
```

### Polar Bar Chart

**Python:**
```python
categories = data["category"].values
values = data["value"].values
N = len(categories)
angles = np.linspace(0, 2 * np.pi, N, endpoint=False)
values_norm = values / values.max()

fig, ax = plt.subplots(figsize=(7, 7), subplot_kw=dict(polar=True))
bars = ax.bar(angles, values_norm, width=2 * np.pi / N * 0.85,
              color=plt.cm.viridis(np.linspace(0.2, 0.9, N)),
              edgecolor="white", lw=1, alpha=0.9)
ax.set_xticks(angles); ax.set_xticklabels(categories, fontsize=8)
ax.set_ylim(0, 1.2); ax.set_yticks([])
plt.tight_layout(); plt.savefig("polar_bar.png", dpi=300, bbox_inches="tight")
```

### 3D Scatter Plot

**Python:**
```python
from mpl_toolkits.mplot3d import Axes3D

df = pd.read_csv("pca_3d.csv")  # columns: PC1, PC2, PC3, group

fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(111, projection="3d")
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F"]
for i, (name, grp) in enumerate(df.groupby("group")):
    ax.scatter(grp["PC1"], grp["PC2"], grp["PC3"], c=colors[i % len(colors)],
               s=30, label=name, alpha=0.8)

ax.set_xlabel("PC1"); ax.set_ylabel("PC2"); ax.set_zlabel("PC3")
ax.legend(); ax.view_init(elev=20, azim=45)
plt.tight_layout(); plt.savefig("pca_3d.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(plotly)
plot_ly(df, x = ~PC1, y = ~PC2, z = ~PC3, color = ~group,
        colors = c("#E64B35", "#4DBBD5", "#00A087"), type = "scatter3d", mode = "markers")
# Or with rgl: plot3d(df$PC1, df$PC2, df$PC3, col = colors)
```

---

## Splicing & Transcript Structure

### Sashimi Plot (Alternative Splicing)

**Python:**
```python
# Minimal sashimi: coverage + junction arcs
junctions = pd.read_csv("junctions.csv")  # columns: start, end, count, sample
cov = pd.read_csv("splicing_coverage.csv")  # columns: position, depth, sample

fig, axes = plt.subplots(2, 1, figsize=(12, 5), sharex=True, gridspec_kw={"height_ratios": [3, 2]})

# Coverage tracks
for sample, color in [("Control", "#4DBBD5"), ("Case", "#E64B35")]:
    sub = cov[cov["sample"] == sample]
    axes[0].fill_between(sub["position"], sub["depth"], color=color, alpha=0.5, label=sample, lw=0)

# Junction arcs
for sample, y_offset, color in [("Control", 0, "#4DBBD5"), ("Case", 15, "#E64B35")]:
    sub = junctions[junctions["sample"] == sample]
    for _, j in sub.iterrows():
        mid = (j["start"] + j["end"]) / 2
        height = np.sqrt(j["count"]) * 3 + y_offset
        axes[1].plot([j["start"], mid, j["end"]], [0, height, 0],
                     color=color, lw=j["count"] / j["count"].max() * 3 + 0.5, alpha=0.7)

axes[0].legend(); axes[0].set_ylabel("Coverage")
axes[1].set_ylabel("Junction reads"); axes[1].set_xlabel("Genomic position")
plt.tight_layout(); plt.savefig("sashimi.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ggsashimi)
# ggsashimi(gtf = "annotations.gtf", bam_files = c("control.bam", "case.bam"),
#           region = "chr1:100000-120000", gene = "GENE_NAME",
#           palette = c("#4DBBD5", "#E64B35"))
```

### Exon-Intron / Transcript Structure

**Python:**
```python
import matplotlib.patches as mpatches

exons = pd.read_csv("exons.csv")    # columns: start, end, strand
cds = pd.read_csv("cds.csv")        # columns: start, end

fig, ax = plt.subplots(figsize=(14, 1.5))
y = 0.5

# Intron line
min_pos = exons["start"].min(); max_pos = exons["end"].max()
ax.plot([min_pos, max_pos], [y, y], color="grey", lw=1)

# Exon boxes
for _, exon in exons.iterrows():
    rect = mpatches.Rectangle((exon["start"], y - 0.3), exon["end"] - exon["start"], 0.6,
                               facecolor="#276FBF", edgecolor="#183059", lw=0.5)
    ax.add_patch(rect)

# CDS (thicker boxes)
for _, c in cds.iterrows():
    rect = mpatches.Rectangle((c["start"], y - 0.35), c["end"] - c["start"], 0.7,
                               facecolor="#E64B35", edgecolor="#183059", lw=0.5)
    ax.add_patch(rect)

# Arrow for strand
arrow_len = (max_pos - min_pos) * 0.02
ax.annotate("", xy=(max_pos + arrow_len, y), xytext=(max_pos, y),
            arrowprops=dict(arrowstyle="->", color="black", lw=1))

ax.set_xlim(min_pos - 200, max_pos + 500); ax.set_ylim(0, 1)
ax.set_xlabel("Genomic position (bp)")
ax.set_yticks([]); ax.spines[["left", "right", "top"]].set_visible(False)
plt.tight_layout(); plt.savefig("transcript_structure.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(gggenes)

exons <- read_csv("exons.csv")  # molecule, gene, start, end, strand, orientation

ggplot(exons, aes(xstart = start, xend = end, y = molecule, fill = gene)) +
  geom_gene_arrow() +
  theme_genes() +
  labs(x = "Genomic position")
ggsave("transcript_structure.png", width = 14, height = 3, dpi = 300)
```

### Isoform Comparison (Multiple Transcripts)

**Python:**
```python
isoforms = pd.read_csv("isoforms.csv")  # columns: transcript, type, start, end

fig, ax = plt.subplots(figsize=(12, 1 + len(isoforms["transcript"].unique()) * 0.5))
colors_type = {"exon": "#276FBF", "CDS": "#E64B35"}

for i, (tx_name, tx) in enumerate(isoforms.groupby("transcript")):
    for _, feature in tx.iterrows():
        rect = mpatches.Rectangle((feature["start"], i - 0.25),
                                   feature["end"] - feature["start"], 0.5,
                                   facecolor=colors_type.get(feature["type"], "grey"),
                                   edgecolor="white", lw=0.3)
        ax.add_patch(rect)
    ax.text(isoforms["end"].max() * 1.02, i, tx_name, fontsize=8, va="center")

ax.set_xlim(isoforms["start"].min() - 200, isoforms["end"].max() * 1.15)
ax.set_ylim(-0.5, len(isoforms["transcript"].unique()) - 0.5)
ax.set_xlabel("Genomic position (bp)"); ax.set_yticks([])
ax.spines[["left", "right", "top"]].set_visible(False)
plt.tight_layout(); plt.savefig("isoforms.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(gggenes)

ggplot(isoforms, aes(xstart = start, xend = end, y = transcript, fill = type, forward = strand)) +
  geom_gene_arrow() +
  scale_fill_manual(values = c("exon" = "#276FBF", "CDS" = "#E64B35")) +
  theme_genes()
ggsave("isoforms.png", width = 12, height = 4, dpi = 300)
```

### Junction Count Plot (Splice Junction Usage)

**Python:**
```python
junctions = pd.read_csv("junctions.csv")  # columns: junction (chr_start_end), count_ctrl, count_case

fig, ax = plt.subplots(figsize=(10, 2 + len(junctions) * 0.3))
y_pos = range(len(junctions))
width = 0.35

ax.barh([p + width/2 for p in y_pos], junctions["count_ctrl"], width,
        color="#4DBBD5", label="Control", edgecolor="white", lw=0.3)
ax.barh([p - width/2 for p in y_pos], junctions["count_case"], width,
        color="#E64B35", label="Case", edgecolor="white", lw=0.3)
ax.set_yticks(y_pos); ax.set_yticklabels(junctions["junction"], fontsize=8)
ax.set_xlabel("Read count"); ax.invert_yaxis(); ax.legend()
plt.tight_layout(); plt.savefig("junction_counts.png", dpi=300, bbox_inches="tight")
```

### Junction Lollipop/Arch Plot

**Python:**
```python
junctions = pd.read_csv("junctions.csv")  # start, end, count, significant

fig, ax = plt.subplots(figsize=(10, 4))
max_count = junctions["count"].max()
for _, j in junctions.iterrows():
    color = "#E64B35" if j["significant"] else "grey"
    lw = j["count"] / max_count * 4 + 0.3
    mid = (j["start"] + j["end"]) / 2
    # Draw arc as quadratic bezier
    t = np.linspace(0, 1, 100)
    x_curve = j["start"] + (j["end"] - j["start"]) * t
    h = j["count"] / max_count * 50  # arc height proportional to count
    y_curve = h * 4 * t * (1 - t)
    ax.plot(x_curve, y_curve, color=color, lw=lw, alpha=0.8)

ax.set_xlabel("Genomic position"); ax.set_ylabel("Splice junction reads")
ax.set_yticks([]); ax.spines[["left", "right", "top"]].set_visible(False)
plt.tight_layout(); plt.savefig("junction_arcs.png", dpi=300, bbox_inches="tight")
```

---

## Spatial Transcriptomics

### Spatial Feature Plot (Gene Expression on Tissue)

**Python:**
```python
spatial = pd.read_csv("spatial_coords.csv")  # columns: x, y, gene_expression, tissue_region

fig, ax = plt.subplots(figsize=(8, 8))
pts = ax.scatter(spatial["x"], spatial["y"], c=spatial["gene_expression"],
                 cmap="magma", s=20, edgecolors="none", vmin=0, vmax=np.percentile(spatial["gene_expression"], 99))
plt.colorbar(pts, ax=ax, shrink=0.7, label="Expression")
ax.set_xlabel("Spatial X"); ax.set_ylabel("Spatial Y")
ax.set_aspect("equal"); ax.invert_yaxis()
ax.set_title("Spatial expression of Gene X")
plt.tight_layout(); plt.savefig("spatial_feature.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(Seurat)
# SpatialFeaturePlot(seurat_obj, features = "GeneX", alpha = c(0.1, 1)) + scale_fill_viridis_c()
# ggsave("spatial_feature.png", width = 8, height = 8, dpi = 300)
```

### Spatial Scatter Pie (Cell Type per Spot)

**Python:**
```python
spots = pd.read_csv("spatial_spots.csv")  # columns: x, y, cell_type_A, cell_type_B, ...

cell_types = ["Neuron", "Astrocyte", "Microglia", "Oligodendrocyte", "Endothelial"]
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488"]

fig, ax = plt.subplots(figsize=(10, 10))
for _, spot in spots.iterrows():
    proportions = [spot[ct] for ct in cell_types]
    if sum(proportions) == 0:
        continue
    # Normalize
    total = sum(proportions)
    # Draw pie at each spot
    wedges, _ = ax.pie(proportions, colors=colors, radius=spot["spot_radius"] * 0.5,
                       center=(spot["x"], spot["y"]), wedgeprops=dict(lw=0))

ax.set_xlim(spots["x"].min() - 1, spots["x"].max() + 1)
ax.set_ylim(spots["y"].min() - 1, spots["y"].max() + 1)
ax.set_aspect("equal"); ax.invert_yaxis()
ax.set_xlabel("Spatial X"); ax.set_ylabel("Spatial Y")
plt.tight_layout(); plt.savefig("spatial_pie.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(scatterpie)
# ggplot() + geom_scatterpie(aes(x = x, y = y, r = radius), data = spots,
#                             cols = c("Neuron", "Astrocyte", "Microglia")) +
#   coord_fixed() + scale_fill_manual(values = colors) + theme_void()
# ggsave("spatial_pie.png", width = 10, height = 10, dpi = 300)
```

### Spatial Heatmap Overlay

**Python:**
```python
# Background tissue image (optional) + overlaid expression heatmap
tissue_img = plt.imread("tissue_image.png")  # optional H&E

fig, ax = plt.subplots(figsize=(10, 10))
if tissue_img is not None:
    ax.imshow(tissue_img, extent=[0, tissue_img.shape[1], tissue_img.shape[0], 0], alpha=0.6)

hb = ax.hexbin(spatial["x"], spatial["y"], C=spatial["gene_expression"],
               gridsize=50, cmap="Reds", reduce_C_function=np.mean)
plt.colorbar(hb, ax=ax, shrink=0.7, label="Mean expression")
ax.set_aspect("equal"); ax.invert_yaxis()
plt.tight_layout(); plt.savefig("spatial_heatmap.png", dpi=300, bbox_inches="tight")
```

### Spatial Neighborhood / Connectivity Graph

**Python:**
```python
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

neighbors = pd.read_csv("spatial_neighbors.csv")  # spot1, spot2, weight
coords = pd.read_csv("spatial_coords.csv").set_index("spot_id")

fig, ax = plt.subplots(figsize=(10, 10))
pos = {sid: (float(coords.loc[sid, "x"]), float(coords.loc[sid, "y"]))
       for sid in coords.index}
edge_segs = [[pos[r["spot1"]], pos[r["spot2"]]] for _, r in neighbors.iterrows()
             if r["spot1"] in pos and r["spot2"] in pos]
ax.add_collection(LineCollection(edge_segs, colors="grey", alpha=0.15, linewidths=0.3))
node_xy = np.array(list(pos.values()))
ax.scatter(node_xy[:, 0], node_xy[:, 1], s=15, c="#4DBBD5", alpha=0.8, edgecolors="white", linewidth=0.3)
ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off")
plt.tight_layout(); plt.savefig("spatial_graph.png", dpi=300, bbox_inches="tight")
```

---

## Microbiome & Metagenomics

### Alpha Diversity (Rarefaction Curve)

**Python:**
```python
otu = pd.read_csv("otu_table.csv", index_col=0)  # rows=OTUs, cols=samples

fig, ax = plt.subplots(figsize=(8, 6))
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488"]
for i, sample in enumerate(otu.columns):
    counts = otu[sample].values
    # Rarefaction: subsample and count species
    depths = np.linspace(100, counts.sum(), 30, dtype=int)
    richness = []
    for d in depths:
        subsampled = np.random.choice(np.repeat(otu.index, counts.astype(int)), d, replace=False)
        richness.append(len(set(subsampled)))
    ax.step(depths, richness, color=colors[i % len(colors)], label=sample, lw=1.5, where="post")

ax.set_xlabel("Sequencing depth"); ax.set_ylabel("Observed OTUs")
ax.legend(fontsize=7, loc="lower right")
plt.tight_layout(); plt.savefig("rarefaction.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(phyloseq); library(vegan)
# rarecurve(t(otu_table(physeq)), step = 100, col = colors, lwd = 1.5, xlab = "Depth", ylab = "OTUs")
```

### Beta Diversity (PCoA / NMDS)

**Python:**
```python
import pandas as pd
import numpy as np
from scipy.spatial.distance import braycurtis
import matplotlib.pyplot as plt

otu = pd.read_csv("otu_table.csv", index_col=0).T  # samples × OTUs
meta = pd.read_csv("metadata.csv", index_col=0)

# Bray-Curtis distance
dist_mat = np.zeros((otu.shape[0], otu.shape[0]))
for i in range(otu.shape[0]):
    for j in range(i + 1, otu.shape[0]):
        d = braycurtis(otu.iloc[i], otu.iloc[j])
        dist_mat[i, j] = dist_mat[j, i] = d

# PCoA via double-centering (no skbio dependency)
n = dist_mat.shape[0]
J = np.eye(n) - np.ones((n, n)) / n
B = -0.5 * J @ (dist_mat ** 2) @ J
eigvals, eigvecs = np.linalg.eigh(B)
order = np.argsort(eigvals)[::-1]
eigvals, eigvecs = eigvals[order], eigvecs[:, order]
coords = eigvecs[:, :2] * np.sqrt(eigvals[:2])
var_explained = eigvals[:2] / eigvals[eigvals > 0].sum()

fig, ax = plt.subplots(figsize=(7, 6))
for group, color in [("Control", "#4DBBD5"), ("Disease", "#E64B35")]:
    samples = meta[meta["group"] == group].index
    indices = [i for i, s in enumerate(otu.index) if s in samples]
    ax.scatter(coords[indices, 0], coords[indices, 1], c=color, s=50, label=group, edgecolors="white")
ax.set_xlabel(f"PCoA 1 ({var_explained[0]*100:.1f}%)")
ax.set_ylabel(f"PCoA 2 ({var_explained[1]*100:.1f}%)")
ax.legend(); ax.set_title("Beta Diversity (PCoA)")
plt.tight_layout(); plt.savefig("pcoa.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(phyloseq)
# ord <- ordinate(physeq, method = "PCoA", distance = "bray")
# plot_ordination(physeq, ord, color = "group") + stat_ellipse() + theme_bw()
# ggsave("pcoa.png", width = 7, height = 6, dpi = 300)
```

### Taxonomic Composition Stacked Bar

**Python:**
```python
taxa = pd.read_csv("taxonomy_abundance.csv")  # columns: sample, phylum, abundance
# Aggregate to phylum level
phylum = taxa[taxa["rank"] == "phylum"].pivot(index="sample", columns="taxon", values="abundance").fillna(0)
# Rename low-abundance to "Other"
phylum["Other"] = phylum.loc[:, phylum.sum() < phylum.sum().sum() * 0.01].sum(axis=1)
phylum = phylum[phylum.sum()[phylum.sum() >= phylum.sum().sum() * 0.01].index]
phylum = phylum.div(phylum.sum(axis=1), axis=0)

colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488", "#8491B4",
          "#91D1C2", "#DC0000", "#7E6148", "#B09C85", "grey"]

fig, ax = plt.subplots(figsize=(10, 6))
bottom = np.zeros(len(phylum))
for i, col in enumerate(phylum.columns):
    ax.bar(phylum.index, phylum[col], bottom=bottom, color=colors[i % len(colors)],
           label=col, edgecolor="white", lw=0.3, width=0.8)
    bottom += phylum[col].values
ax.set_ylabel("Relative abundance"); ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7)
ax.set_xticklabels(phylum.index, rotation=45, ha="right", fontsize=8)
plt.tight_layout(); plt.savefig("taxonomy_bar.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(phyloseq)
# physeq_phylum <- tax_glom(physeq, "phylum")
# psmelt(physeq_phylum) %>%
#   ggplot(aes(Sample, Abundance, fill = phylum)) +
#   geom_col(position = "fill") + scale_fill_manual(values = colors) + theme_bw() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
# ggsave("taxonomy_bar.png", width = 10, height = 6, dpi = 300)
```

### Phylogenetic Tree + Abundance Heatmap

**R:**
```r
library(ggtree); library(phyloseq)

tree <- phy_tree(physeq)
p <- ggtree(tree, layout = "rectangular") + geom_tiplab(size = 2)

# Add abundance heatmap alongside tree
p2 <- gheatmap(p, otu_table(physeq) %>% as.matrix() %>% log1p(),
               offset = 0.05, width = 0.5, colnames = FALSE,
               color = NA) +
  scale_fill_viridis_c(option = "A", name = "log(Abundance)")
ggsave("tree_heatmap.png", width = 12, height = 10, dpi = 300)
```

### Microbiome Co-occurrence Network

**Python:**
```python
# Correlation-based network
otu = pd.read_csv("otu_table.csv", index_col=0).T  # samples × OTUs
corr = otu.corr(method="spearman")
links = []
for i in range(len(corr.columns)):
    for j in range(i + 1, len(corr.columns)):
        if abs(corr.iloc[i, j]) > 0.6:
            links.append((corr.columns[i], corr.columns[j], corr.iloc[i, j]))
edges = pd.DataFrame(links, columns=["source", "target", "correlation"])

# Build edge list and node set
edge_list = list(edges.itertuples(index=False, name=None))
all_nodes = sorted(set(edges["source"].tolist() + edges["target"].tolist()))
n = len(all_nodes); idx = {name: i for i, name in enumerate(all_nodes)}

# Force-directed layout
rng = np.random.default_rng(42); pos_arr = rng.uniform(-1, 1, (n, 2))
adj = np.zeros((n, n))
for s, t, _ in edge_list:
    i, j = idx.get(s), idx.get(t)
    if i is not None and j is not None:
        adj[i, j] = adj[j, i] = 1
t_val = 1.0; k = 2.0
for _ in range(50):
    delta = pos_arr[:, None, :] - pos_arr[None, :, :]
    dist = np.maximum(np.sqrt((delta**2).sum(axis=-1)), 0.01)
    rep = (k**2 / dist)[:, :, None] * (delta / dist[:, :, None])
    rep = np.nan_to_num(rep).sum(axis=1)
    att = np.zeros((n, 2))
    for a, b in zip(*np.where(adj)):
        d = pos_arr[a] - pos_arr[b]; nm = max(np.linalg.norm(d), 0.01)
        att[a] -= (d / nm) * (nm**2 / k)
    disp = rep + att
    nd = np.maximum(np.linalg.norm(disp, axis=1), 0.01)
    pos_arr += disp / nd[:, None] * np.minimum(nd, t_val)[:, None]
    t_val -= t_val / 50

pos = {all_nodes[i]: pos_arr[i] for i in range(n)}

fig, ax = plt.subplots(figsize=(10, 10))
# Edges colored by correlation sign
for s, t, corr_val in edge_list:
    if s in pos and t in pos:
        ax.plot([pos[s][0], pos[t][0]], [pos[s][1], pos[t][1]],
                color="#E64B35" if corr_val > 0 else "#4DBBD5", alpha=0.3, lw=0.5)
# Nodes
node_xy = np.array([pos[n] for n in all_nodes])
ax.scatter(node_xy[:, 0], node_xy[:, 1], s=30, c="grey", alpha=0.8, edgecolors="white", linewidth=0.3)
ax.axis("off"); ax.set_title("Microbiome co-occurrence network\nRed: positive | Blue: negative")
plt.tight_layout(); plt.savefig("co_occurrence.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(SpiecEasi); library(igraph)
# se <- spiec.easi(otu, method = "mb", lambda.min.ratio = 1e-2, nlambda = 20)
# g <- adj2igraph(getRefit(se))
# plot(g, vertex.size = 3, vertex.label = NA, edge.color = ifelse(E(g)$weight > 0, "#E64B35", "#4DBBD5"))
```

---

## Drug Discovery & Dose-Response

### Dose-Response Curve (Four-Parameter Logistic)

**Python:**
```python
from scipy.optimize import curve_fit

def hill_eq(x, bottom, top, ic50, hill):
    return bottom + (top - bottom) / (1 + (x / ic50) ** hill)

data = pd.read_csv("dose_response.csv")  # columns: concentration (nM), viability (%), drug, cell_line

fig, axes = plt.subplots(1, 2, figsize=(12, 5))
drugs = data["drug"].unique()
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F"]

for i, drug in enumerate(drugs):
    sub = data[data["drug"] == drug]
    x = np.log10(sub["concentration"] + 1e-10)
    y = sub["viability"]

    # Fit
    try:
        popt, _ = curve_fit(hill_eq, 10**x, y, p0=[0, 100, np.median(10**x), 1])
        x_smooth = np.linspace(min(x), max(x), 200)
        y_smooth = hill_eq(10**x_smooth, *popt)
        axes[0].plot(x_smooth, y_smooth, color=colors[i], lw=2, label=f"{drug} IC50={popt[2]:.1f}nM")
    except:
        pass
    axes[0].scatter(x, y, color=colors[i], s=20, alpha=0.6, edgecolors="white")

axes[0].set_xlabel("log10(Concentration) (nM)"); axes[0].set_ylabel("Viability (%)")
axes[0].set_ylim(-5, 105); axes[0].legend(fontsize=8)

# IC50 bar chart
ic50s = {drug: np.median(data[data["drug"] == drug].nlargest(1, "concentration")["concentration"]) for drug in drugs}
axes[1].bar(ic50s.keys(), [np.log10(v) for v in ic50s.values()],
            color=colors[:len(drugs)], edgecolor="white")
axes[1].set_ylabel("log10(IC50) (nM)")
plt.tight_layout(); plt.savefig("dose_response.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(drc)
# model <- drm(viability ~ concentration, data = data, fct = LL.4(names = c("Hill", "Bottom", "Top", "IC50")))
# plot(model, type = "all", col = "#E64B35", lwd = 2, xlab = "Concentration (nM)", ylab = "Viability (%)")
# ED(model, 50)[1]  # IC50 value
```

### IC50/EC50 Comparison Bar

**Python:**
```python
ic50 = pd.read_csv("ic50_values.csv")  # columns: drug, cell_line, IC50

pivot = ic50.pivot(index="drug", columns="cell_line", values="IC50")
x = np.arange(len(pivot.index))
width = 0.25

fig, ax = plt.subplots(figsize=(8, 5))
for i, cell_line in enumerate(pivot.columns):
    ax.bar(x + i * width, np.log10(pivot[cell_line]), width, label=cell_line,
           color=["#E64B35", "#4DBBD5", "#00A087"][i], edgecolor="white")
ax.set_xticks(x + width); ax.set_xticklabels(pivot.index, rotation=30, ha="right")
ax.set_ylabel("log10(IC50) (nM)"); ax.legend()
plt.tight_layout(); plt.savefig("ic50_bar.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
ggplot(ic50, aes(drug, log10(IC50), fill = cell_line)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c("#E64B35", "#4DBBD5", "#00A087")) + theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave("ic50_bar.png", width = 8, height = 5, dpi = 300)
```

### Drug Sensitivity Heatmap

**Python:**
```python
sens = pd.read_csv("drug_sensitivity.csv")  # index=cell_lines, columns=drugs

fig, ax = plt.subplots(figsize=(10, 8))
sns.heatmap(sens, cmap="RdBu_r", center=0, annot=sens < 10, fmt="",
            linewidths=0.3, cbar_kws={"label": "Z-score (sensitivity)"},
            xticklabels=True, yticklabels=True, ax=ax)
ax.set_xlabel("Drug"); ax.set_ylabel("Cell line")
plt.tight_layout(); plt.savefig("drug_heatmap.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(pheatmap)
# pheatmap(sens_mat, scale = "column", color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
#          cellwidth = 10, cellheight = 10, fontsize = 7)
```

### Drug Synergy / Combination Plot

**Python:**
```python
synergy = pd.read_csv("synergy_matrix.csv", index_col=0)  # drugA conc × drugB conc

fig, ax = plt.subplots(figsize=(8, 7))
levels = np.linspace(-40, 40, 21)
cf = ax.contourf(synergy.columns.astype(float), synergy.index.astype(float),
                 synergy.values, levels=levels, cmap="RdBu_r", extend="both")
ax.contour(synergy.columns.astype(float), synergy.index.astype(float),
           synergy.values, levels=[0], colors="black", linewidths=1.5)
plt.colorbar(cf, ax=ax, label="Synergy score (δ)")
ax.set_xlabel("Drug A concentration"); ax.set_ylabel("Drug B concentration")
ax.set_title("Loewe Synergy Model")
plt.tight_layout(); plt.savefig("synergy.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(synergyfinder)
# res <- CalculateSynergy(data, method = "Loewe")
# plot(res, type = "2D", main = "Loewe Synergy")
```

### Drug-Target Network

**Python:**
```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

edges = pd.read_csv("drug_target_edges.csv")  # columns: drug, target, type

drugs = sorted(edges["drug"].unique())
targets = sorted(edges["target"].unique())
all_nodes = drugs + targets
n = len(all_nodes); idx = {name: i for i, name in enumerate(all_nodes)}

# Force-directed layout
rng = np.random.default_rng(42); pos_arr = rng.uniform(-1, 1, (n, 2))
adj = np.zeros((n, n))
for _, row in edges.iterrows():
    i, j = idx.get(row["drug"]), idx.get(row["target"])
    if i is not None and j is not None:
        adj[i, j] = adj[j, i] = 1
t_val = 1.0; k = 3.0
for _ in range(50):
    delta = pos_arr[:, None, :] - pos_arr[None, :, :]
    dist = np.maximum(np.sqrt((delta**2).sum(axis=-1)), 0.01)
    rep = (k**2 / dist)[:, :, None] * (delta / dist[:, :, None])
    rep = np.nan_to_num(rep).sum(axis=1)
    att = np.zeros((n, 2))
    for a, b in zip(*np.where(adj)):
        d = pos_arr[a] - pos_arr[b]; nm = max(np.linalg.norm(d), 0.01)
        att[a] -= (d / nm) * (nm**2 / k)
    disp = rep + att
    nd = np.maximum(np.linalg.norm(disp, axis=1), 0.01)
    pos_arr += disp / nd[:, None] * np.minimum(nd, t_val)[:, None]
    t_val -= t_val / 50

pos = {all_nodes[i]: pos_arr[i] for i in range(n)}

fig, ax = plt.subplots(figsize=(10, 8))
# Edges
edge_segs = [[pos[r["drug"]], pos[r["target"]]] for _, r in edges.iterrows()]
ax.add_collection(LineCollection(edge_segs, colors="grey", alpha=0.3, linewidths=0.5))

# Drugs (squares) and targets (circles)
drug_xy = np.array([pos[d] for d in drugs])
target_xy = np.array([pos[t] for t in targets])
ax.scatter(drug_xy[:, 0], drug_xy[:, 1], s=200, c="#E64B35", marker="s",
           edgecolors="white", linewidth=0.5, label="Drug", zorder=3)
ax.scatter(target_xy[:, 0], target_xy[:, 1], s=80, c="#4DBBD5", edgecolors="white",
           linewidth=0.5, label="Target", zorder=2)

for name, (x, y) in pos.items():
    ax.annotate(name, (x, y), fontsize=6, ha="center", xytext=(0, 4),
                textcoords="offset points")

ax.legend(); ax.axis("off")
plt.tight_layout(); plt.savefig("drug_target_network.png", dpi=300, bbox_inches="tight")
```

---

## Model Evaluation & ML Diagnostics

### Confusion Matrix Heatmap

**Python:**
```python
from sklearn.metrics import confusion_matrix

y_true = pd.read_csv("predictions.csv")["true_label"]
y_pred = pd.read_csv("predictions.csv")["pred_label"]
labels = sorted(y_true.unique())
cm = confusion_matrix(y_true, y_pred, labels=labels)
cm_norm = cm.astype("float") / cm.sum(axis=1, keepdims=True)

fig, ax = plt.subplots(figsize=(8, 7))
sns.heatmap(cm_norm, annot=cm, fmt="d", cmap="Blues", xticklabels=labels,
            yticklabels=labels, linewidths=0.5, square=True, ax=ax)
ax.set_xlabel("Predicted"); ax.set_ylabel("True")
ax.set_title("Confusion Matrix")
plt.tight_layout(); plt.savefig("confusion_matrix.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(caret)
# cm <- confusionMatrix(factor(y_pred), factor(y_true))
# cm_plot <- as.data.frame(cm$table)
# ggplot(cm_plot, aes(Prediction, Reference, fill = Freq)) + geom_tile() + geom_text(aes(label = Freq)) +
#   scale_fill_gradient(low = "white", high = "#276FBF") + theme_minimal()
# ggsave("confusion_matrix.png", width = 8, height = 7, dpi = 300)
```

### Precision-Recall Curve

**Python:**
```python
from sklearn.metrics import precision_recall_curve, average_precision_score

scores = pd.read_csv("predictions.csv")  # columns: true_label, score_modelA, score_modelB, ...

fig, ax = plt.subplots(figsize=(7, 7))
colors = ["#E64B35", "#4DBBD5", "#00A087"]
for i, col in enumerate([c for c in scores.columns if c.startswith("score")]):
    precision, recall, _ = precision_recall_curve(scores["true_label"], scores[col])
    ap = average_precision_score(scores["true_label"], scores[col])
    ax.plot(recall, precision, color=colors[i], lw=2, label=f"{col} (AP={ap:.3f})")

baseline = scores["true_label"].mean()
ax.axhline(baseline, ls="--", color="grey", lw=1, label=f"Random ({baseline:.2f})")
ax.set_xlabel("Recall"); ax.set_ylabel("Precision")
ax.set_aspect("equal"); ax.legend()
plt.tight_layout(); plt.savefig("pr_curve.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(PRROC)
# pr <- pr.curve(scores.class0 = scores[true_label == 1, "score"], scores.class1 = scores[true_label == 0, "score"])
# plot(pr, col = "#E64B35", lwd = 2)
```

### Feature Importance Bar

**Python:**
```python
importance = pd.read_csv("feature_importance.csv")  # columns: feature, importance
importance = importance.sort_values("importance", ascending=True)

fig, ax = plt.subplots(figsize=(8, 3 + len(importance) * 0.3))
colors = plt.cm.Blues(0.3 + 0.7 * importance["importance"] / importance["importance"].max())
ax.barh(importance["feature"], importance["importance"], color=colors, edgecolor="white")
ax.set_xlabel("Importance"); ax.invert_yaxis()
plt.tight_layout(); plt.savefig("feature_importance.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# imp <- varImp(model)
# ggplot(imp, aes(reorder(feature, Overall), Overall)) + geom_col(fill = "#276FBF") +
#   coord_flip() + labs(x = "", y = "Importance") + theme_bw()
# ggsave("feature_importance.png", width = 8, height = 6, dpi = 300)
```

### SHAP Summary Plot

**Python:**
```python
# Read precomputed SHAP values (can be computed with any SHAP library
# and exported to CSV, or use sklearn feature_importances_ as a proxy)
shap_vals = pd.read_csv("shap_values.csv", index_col=0)  # rows=samples, cols=features
mean_shap = shap_vals.abs().mean().sort_values(ascending=True).tail(20)

fig, ax = plt.subplots(figsize=(8, 6))
ax.barh(mean_shap.index, mean_shap.values, color="#276FBF", edgecolor="white")
ax.set_xlabel("Mean |SHAP value|"); ax.invert_yaxis()
ax.set_title("SHAP Feature Importance (Top 20)")
plt.tight_layout(); plt.savefig("shap_summary.png", dpi=300, bbox_inches="tight")
```

### Cross-Validation Scores

**Python:**
```python
cv_scores = pd.read_csv("cv_scores.csv")  # columns: model, fold, score

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

# Boxplot per model
sns.boxplot(data=cv_scores, x="model", y="score", palette="colorblind", ax=axes[0])
sns.stripplot(data=cv_scores, x="model", y="score", color="black", size=3, alpha=0.3, ax=axes[0])
axes[0].set_ylabel("Score (e.g., AUC)"); axes[0].tick_params(axis="x", rotation=30)
axes[0].set_title("Cross-validation scores per model")

# Line across folds
sns.lineplot(data=cv_scores, x="fold", y="score", hue="model", marker="o",
             palette="colorblind", ax=axes[1])
axes[1].set_xlabel("CV Fold"); axes[1].set_ylabel("Score")
axes[1].set_title("Score per fold")
plt.tight_layout(); plt.savefig("cv_scores.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# cv <- resamples(list(ModelA = fit_a, ModelB = fit_b))
# bwplot(cv, scales = "free")
# Or with ggplot2: cv$values %>% pivot_longer(...) %>% ggplot(aes(model, value)) + geom_boxplot()
```

### Learning Curve

**Python:**
```python
lc = pd.read_csv("learning_curve.csv")  # columns: train_size, train_score, val_score, train_std, val_std

fig, ax = plt.subplots(figsize=(7, 5))
ax.fill_between(lc["train_size"], lc["train_score"] - lc["train_std"],
                lc["train_score"] + lc["train_std"], color="#4DBBD5", alpha=0.3)
ax.fill_between(lc["train_size"], lc["val_score"] - lc["val_std"],
                lc["val_score"] + lc["val_std"], color="#E64B35", alpha=0.3)
ax.plot(lc["train_size"], lc["train_score"], "o-", color="#4DBBD5", lw=2, label="Training")
ax.plot(lc["train_size"], lc["val_score"], "o-", color="#E64B35", lw=2, label="Validation")
ax.set_xlabel("Training set size"); ax.set_ylabel("Score")
ax.legend(); ax.set_title("Learning Curve")
plt.tight_layout(); plt.savefig("learning_curve.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# lc <- learning_curve_dat(dat, outcome, test_prop = 1/4, models = c("glm", "rf"))
# ggplot(lc, aes(DataFraction, Score, color = model)) + geom_smooth(se = TRUE) + theme_bw()
```

### Residuals / Calibration Plot

**Python:**
```python
from scipy.stats import binned_statistic

pred = pd.read_csv("predictions.csv")  # columns: predicted_prob, true_label

# Calibration: bin predictions and compare to actual
bins = np.linspace(0, 1, 11)
bin_centers = (bins[:-1] + bins[1:]) / 2
observed = [pred[(pred["predicted_prob"] >= bins[i]) & (pred["predicted_prob"] < bins[i+1])]["true_label"].mean()
            for i in range(len(bins) - 1)]
predicted_mean = [pred[(pred["predicted_prob"] >= bins[i]) & (pred["predicted_prob"] < bins[i+1])]["predicted_prob"].mean()
                  for i in range(len(bins) - 1)]

fig, ax = plt.subplots(figsize=(6, 6))
ax.plot([0, 1], [0, 1], "k--", lw=1, label="Perfect calibration")
ax.plot(predicted_mean, observed, "o-", color="#E64B35", lw=2, markersize=8, label="Model")
ax.set_xlabel("Predicted probability"); ax.set_ylabel("Observed proportion")
ax.set_aspect("equal"); ax.legend()
ax.set_title("Calibration Curve")
plt.tight_layout(); plt.savefig("calibration.png", dpi=300, bbox_inches="tight")
```

---

## RNA Biology & Modifications

### RNA Secondary Structure (Circular Diagram)

**Python:**
```python
# Use forgi for visualization of RNA structure from dot-bracket notation
# structure = "(((...)))...((..))"  # dot-bracket from ViennaRNA / RNAfold
# Or visualize pre-computed coordinates

struct = pd.read_csv("rna_structure.csv")  # columns: resnum, resname, x, y, paired_to

fig, ax = plt.subplots(figsize=(10, 10))
# Plot backbone
ax.plot(struct["x"], struct["y"], "o-", color="grey", lw=1, markersize=4, zorder=1)
# Plot base pair arcs
for _, row in struct.iterrows():
    if not pd.isna(row["paired_to"]) and row["paired_to"] > row["resnum"]:
        partner = struct.iloc[int(row["paired_to"]) - 1]
        mid_x = (row["x"] + partner["x"]) / 2
        mid_y = (row["y"] + partner["y"]) / 2
        d = np.sqrt((row["x"] - partner["x"])**2 + (row["y"] - partner["y"])**2)
        ax.plot([row["x"], partner["x"]], [row["y"], partner["y"]],
                color="#E64B35", lw=2, alpha=0.6, zorder=0)

ax.set_aspect("equal"); ax.axis("off")
ax.set_title("RNA Secondary Structure")
plt.tight_layout(); plt.savefig("rna_structure.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(R4RNA)
# helix <- readHelix("structure.ct")
# plotHelix(helix)
```

### RNA Editing / Modification Site Plot

**Python:**
```python
edits = pd.read_csv("rna_editing.csv")  # columns: position, editing_level, sample, gene

fig, axes = plt.subplots(2, 1, figsize=(12, 6), gridspec_kw={"height_ratios": [3, 2]})

# Editing level scatter
for sample, color in [("Ctrl", "#4DBBD5"), ("Disease", "#E64B35")]:
    sub = edits[edits["sample"] == sample]
    axes[0].scatter(sub["position"], sub["editing_level"], c=color, s=3, alpha=0.5, label=sample)
axes[0].set_ylabel("Editing level (%)"); axes[0].legend(); axes[0].set_title("RNA editing sites")

# Density comparison
for sample, color in [("Ctrl", "#4DBBD5"), ("Disease", "#E64B35")]:
    sub = edits[edits["sample"] == sample]
    sub["editing_level"].plot.kde(ax=axes[1], color=color, lw=2, label=sample)
axes[1].set_xlabel("Editing level (%)"); axes[1].set_ylabel("Density"); axes[1].legend()
plt.tight_layout(); plt.savefig("rna_editing.png", dpi=300, bbox_inches="tight")
```

### miRNA-Target Regulatory Network

**Python:**
```python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

edges = pd.read_csv("mirna_target.csv")  # columns: miRNA, target_gene, score
edges = edges[edges["score"] > 0.7]

mirnas = sorted(edges["miRNA"].unique())
targets = sorted(edges["target_gene"].unique())
all_nodes = mirnas + targets
n = len(all_nodes); idx = {name: i for i, name in enumerate(all_nodes)}

# Force-directed layout (Fruchterman-Reingold)
rng = np.random.default_rng(42); pos_arr = rng.uniform(-1, 1, (n, 2))
adj = np.zeros((n, n))
for _, row in edges.iterrows():
    i, j = idx.get(row["miRNA"]), idx.get(row["target_gene"])
    if i is not None and j is not None:
        adj[i, j] = adj[j, i] = 1
t_val = 1.0; k = 3.0
for _ in range(50):
    delta = pos_arr[:, None, :] - pos_arr[None, :, :]
    dist = np.maximum(np.sqrt((delta**2).sum(axis=-1)), 0.01)
    rep = (k**2 / dist)[:, :, None] * (delta / dist[:, :, None])
    rep = np.nan_to_num(rep).sum(axis=1)
    att = np.zeros((n, 2))
    for a, b in zip(*np.where(adj)):
        d = pos_arr[a] - pos_arr[b]; nm = max(np.linalg.norm(d), 0.01)
        att[a] -= (d / nm) * (nm**2 / k)
    disp = rep + att
    nd = np.maximum(np.linalg.norm(disp, axis=1), 0.01)
    pos_arr += disp / nd[:, None] * np.minimum(nd, t_val)[:, None]
    t_val -= t_val / 50

pos = {all_nodes[i]: pos_arr[i] for i in range(n)}

fig, ax = plt.subplots(figsize=(10, 10))
# Edges
edge_segs = [[pos[r["miRNA"]], pos[r["target_gene"]]] for _, r in edges.iterrows()]
ax.add_collection(LineCollection(edge_segs, colors="grey", alpha=0.2, linewidths=0.3))

# miRNA nodes (triangles) and target nodes (circles)
mirna_xy = np.array([pos[m] for m in mirnas])
target_xy = np.array([pos[t] for t in targets])
ax.scatter(mirna_xy[:, 0], mirna_xy[:, 1], s=150, c="#E64B35", marker="^",
           edgecolors="white", linewidth=0.5, label="miRNA", zorder=3)
ax.scatter(target_xy[:, 0], target_xy[:, 1], s=50, c="#4DBBD5", edgecolors="white",
           linewidth=0.5, label="Target", zorder=2)
for m in mirnas:
    ax.annotate(m, pos[m], fontsize=7, fontweight="bold", ha="center",
                xytext=(0, 6), textcoords="offset points")

ax.legend(); ax.axis("off")
plt.tight_layout(); plt.savefig("mirna_network.png", dpi=300, bbox_inches="tight")
```

### CLIP-Seq Binding Profile (Metaplot)

**Python:**
```python
clip = pd.read_csv("clip_metaplot.csv")  # columns: position_rel_TSS, signal_ctrl, signal_KD, se_ctrl, se_KD
x = clip["position_rel_TSS"]

fig, ax = plt.subplots(figsize=(8, 5))
for col, color, label in [("signal_ctrl", "#4DBBD5", "Control"), ("signal_KD", "#E64B35", "Knockdown")]:
    ax.fill_between(x, clip[col] - clip[f"se_{col.split('_')[0]}"], clip[col] + clip[f"se_{col.split('_')[0]}"],
                    color=color, alpha=0.2)
    ax.plot(x, clip[col], color=color, lw=2, label=label)

ax.axvline(0, ls="--", color="grey", lw=1)
ax.set_xlabel("Distance from TSS (bp)"); ax.set_ylabel("CLIP signal (RPM)")
ax.legend(); ax.set_title("CLIP-seq binding profile")
plt.tight_layout(); plt.savefig("clip_metaplot.png", dpi=300, bbox_inches="tight")
```

---

## Population Genetics

### PCA (Population Structure)

**Python:**
```python
geno_pca = pd.read_csv("pop_pca.csv")  # columns: PC1, PC2, population, super_population

fig, ax = plt.subplots(figsize=(8, 7))
pop_colors = {"AFR": "#E64B35", "EUR": "#4DBBD5", "EAS": "#00A087",
              "SAS": "#F39B7F", "AMR": "#3C5488", "OCE": "#8491B4"}

for pop, grp in geno_pca.groupby("population"):
    superpop = grp["super_population"].iloc[0]
    ax.scatter(grp["PC1"], grp["PC2"], c=pop_colors.get(superpop, "grey"),
               s=15, label=pop, alpha=0.8, edgecolors="white", lw=0.2)

ax.set_xlabel(f"PC1 ({var_pc1:.1f}%)" if "var_pc1" in dir() else "PC1")
ax.set_ylabel(f"PC2 ({var_pc2:.1f}%)" if "var_pc2" in dir() else "PC2")
ax.legend(fontsize=6, loc="upper right", ncol=2, markerscale=1.5)
ax.set_title("Population structure (PCA)")
plt.tight_layout(); plt.savefig("pop_pca.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# pca <- prcomp(geno_mat)
# ggplot(as.data.frame(pca$x), aes(PC1, PC2, color = population)) + geom_point(size = 2) +
#   stat_ellipse() + scale_color_manual(values = pop_colors) + theme_bw()
# ggsave("pop_pca.png", width = 8, height = 7, dpi = 300)
```

### Admixture / STRUCTURE Bar Plot

**Python:**
```python
q = pd.read_csv("admixture_q.csv", index_col=0)  # rows=individuals, cols=ancestry components (K)
q = q.sort_index()  # ensure consistent order

fig, ax = plt.subplots(figsize=(14, 5))
colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488", "#8491B4", "#91D1C2"]
bottom = np.zeros(len(q))
for i, col in enumerate(q.columns):
    ax.bar(range(len(q)), q[col], bottom=bottom, color=colors[i % len(colors)],
           width=1, lw=0, label=f"K{i+1}")
    bottom += q[col].values

ax.set_xlim(0, len(q)); ax.set_ylim(0, 1)
ax.set_ylabel("Ancestry proportion"); ax.set_xlabel("Individual")
ax.set_xticks([]); ax.legend(fontsize=8, loc="upper right")
ax.set_title(f"ADMIXTURE analysis (K={len(q.columns)})")
plt.tight_layout(); plt.savefig("admixture.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(pophelper)
# plotQ(qlist, imgoutput = "join", returnplot = TRUE, exportplot = FALSE,
#       clustercol = colors, showdiv = TRUE, showtitle = TRUE)
```

### Fst Along Chromosome

**Python:**
```python
fst = pd.read_csv("fst_scan.csv")  # columns: CHR, POS, Fst

fig, axes = plt.subplots(len(fst["CHR"].unique()), 1, figsize=(14, 12), sharex=True, sharey=True)
chroms = sorted(fst["CHR"].unique())
colors = ["#276FBF", "#183059"]

for i, chrom in enumerate(chroms):
    sub = fst[fst["CHR"] == chrom]
    axes[i].scatter(sub["POS"] / 1e6, sub["Fst"], c=colors[i % 2], s=2, rasterized=True)
    axes[i].axhline(np.percentile(fst["Fst"], 99), ls="--", color="#E64B35", lw=1,
                    label=f"99th pct = {np.percentile(fst['Fst'], 99):.3f}")
    axes[i].set_ylabel(f"Chr{chrom}"); axes[i].legend(fontsize=7)

axes[-1].set_xlabel("Position (Mb)")
fig.suptitle("Fst scan (population 1 vs population 2)", fontsize=12)
plt.tight_layout(); plt.savefig("fst_scan.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# For a single chromosome:
# ggplot(fst, aes(POS / 1e6, Fst)) + geom_point(size = 0.5, color = "#276FBF") +
#   geom_hline(yintercept = quantile(fst$Fst, 0.99), lty = 2, color = "#E64B35") +
#   labs(x = "Position (Mb)", y = "Fst") + theme_bw()
# ggsave("fst_scan.png", width = 14, height = 3, dpi = 300)
```

### Site Frequency Spectrum (SFS)

**Python:**
```python
sfs = pd.read_csv("sfs.csv")  # columns: derived_allele_count, count (= number of sites)

# Folded SFS
fig, ax = plt.subplots(figsize=(8, 5))
ax.bar(sfs["derived_allele_count"], sfs["count"], color="#276FBF", edgecolor="white", width=0.9)
ax.set_xlabel("Derived allele count"); ax.set_ylabel("Number of sites")
ax.set_title("Site Frequency Spectrum")
plt.tight_layout(); plt.savefig("sfs.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# sfs <- table(cut(derived_counts, breaks = seq(0, n, by = 1)))
# barplot(sfs, col = "#276FBF", border = "white", xlab = "Derived allele count", ylab = "Sites")
```

### Tajima's D / Diversity Scan (Sliding Window)

**Python:**
```python
scan = pd.read_csv("diversity_scan.csv")  # columns: CHR, window_start, window_end, tajima_D, pi, theta

fig, axes = plt.subplots(3, 1, figsize=(14, 9), sharex=True)
for ax, metric, color, ylabel in [
    (axes[0], "tajima_D", "#E64B35", "Tajima's D"),
    (axes[1], "pi", "#4DBBD5", "Nucleotide diversity (π)"),
    (axes[2], "theta", "#00A087", "Watterson's θ")]:
    ax.plot(scan["window_start"] / 1e6, scan[metric], color=color, lw=0.8)
    ax.set_ylabel(ylabel)
    if metric == "tajima_D":
        ax.axhline(0, color="grey", lw=0.5)

axes[-1].set_xlabel("Position (Mb)")
fig.suptitle("Population diversity scan")
plt.tight_layout(); plt.savefig("diversity_scan.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# library(PopGenome)
# ggplot(scan, aes(window_start / 1e6)) +
#   geom_line(aes(y = tajima_D), color = "#E64B35") +
#   geom_hline(yintercept = 0, color = "grey50") +
#   labs(x = "Position (Mb)", y = "Tajima's D") + theme_bw()
```

### LD Heatmap

**Python:**
```python
ld = pd.read_csv("ld_matrix.csv", index_col=0)  # pairwise r² or D' matrix

fig, ax = plt.subplots(figsize=(8, 8))
im = ax.imshow(ld.values, cmap="Reds", vmin=0, vmax=1, aspect="auto")
plt.colorbar(im, ax=ax, shrink=0.8, label="r²")

# Label select SNPs
positions = ld.columns.astype(float) / 1000
tick_step = max(1, len(positions) // 10)
ax.set_xticks(range(0, len(positions), tick_step)); ax.set_yticks(range(0, len(positions), tick_step))
ax.set_xticklabels([f"{p:.0f}kb" for p in positions[::tick_step]], rotation=45)
ax.set_yticklabels([f"{p:.0f}kb" for p in positions[::tick_step]])
ax.set_xlabel("Position"); ax.set_ylabel("Position")
ax.set_title("Linkage Disequilibrium (r²)")
plt.tight_layout(); plt.savefig("ld_heatmap.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(LDheatmap)
# LDheatmap(ld_matrix, genetic.distances = positions, color = heat.colors(50), title = "LD Heatmap")
```

### Phylogenetic Tree with Population Metadata

**R:**
```r
library(ggtree)

tree <- read.tree("pop_tree.newick")
meta <- read_csv("sample_metadata.csv")  # sample, population, continent

p <- ggtree(tree, layout = "circular") %<+% meta +
  geom_tippoint(aes(color = continent), size = 2) +
  geom_tiplab(aes(label = sample), size = 2, offset = 0.002) +
  scale_color_manual(values = c("AFR" = "#E64B35", "EUR" = "#4DBBD5", "EAS" = "#00A087",
                                 "SAS" = "#F39B7F", "AMR" = "#3C5488"))

# Add heatmap ring
p2 <- gheatmap(p, geno_data, offset = 0.01, width = 0.1, colnames = FALSE, color = NA) +
  scale_fill_viridis_c()
ggsave("pop_tree.png", width = 14, height = 14, dpi = 300)
```

---

## Protein Structure & Biophysics

### Ramachandran Plot

**Python:**
```python
rama = pd.read_csv("ramachandran.csv")  # columns: residue, phi, psi

fig, ax = plt.subplots(figsize=(7, 7))
hb = ax.hexbin(rama["phi"], rama["psi"], gridsize=60, cmap="Blues", mincnt=1, extent=(-180, 180, -180, 180))
plt.colorbar(hb, ax=ax, shrink=0.8, label="Density")
ax.axhline(0, color="grey", lw=0.5, ls="--"); ax.axvline(0, color="grey", lw=0.5, ls="--")
ax.set_xlabel("Phi (φ)"); ax.set_ylabel("Psi (ψ)")
ax.set_xlim(-180, 180); ax.set_ylim(-180, 180)
ax.set_aspect("equal"); ax.set_title("Ramachandran Plot")
plt.tight_layout(); plt.savefig("ramachandran.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(bio3d)
# pdb <- read.pdb("structure.pdb")
# rama <- ramachandran(pdb)
# plot(rama, col = rgb(0, 0, 1, 0.1), xlab = expression(phi), ylab = expression(psi))
```

### Protein Contact Map (Residue-Residue Distance)

**Python:**
```python
dist_mat = pd.read_csv("contact_map.csv", index_col=0)  # residue × residue distance matrix

fig, ax = plt.subplots(figsize=(8, 7))
im = ax.imshow(dist_mat.values, cmap="RdBu_r", aspect="auto", vmin=0, vmax=20)
plt.colorbar(im, ax=ax, shrink=0.8, label="Distance (Angstrom)")
ax.set_xlabel("Residue"); ax.set_ylabel("Residue")
ax.set_title("Protein Contact Map")
plt.tight_layout(); plt.savefig("contact_map.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(bio3d)
# pdb <- read.pdb("structure.pdb")
# cm <- cmap(pdb$xyz[pdb$calpha], dcut = 8)
# image(cm, col = colorRampPalette(c("red", "white", "blue"))(100))
```

### RMSD Time Series (MD Simulation)

**Python:**
```python
rmsd = pd.read_csv("rmsd_timeseries.csv")  # columns: time (ns), RMSD

fig, ax = plt.subplots(figsize=(10, 4))
ax.plot(rmsd["time"], rmsd["RMSD"], color="#276FBF", lw=1.5)
ax.set_xlabel("Time (ns)"); ax.set_ylabel("RMSD (Angstrom)")
ax.set_title("Backbone RMSD over MD simulation")
plt.tight_layout(); plt.savefig("rmsd.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(bio3d)
# dcd <- read.dcd("trajectory.dcd")
# pdb <- read.pdb("structure.pdb")
# rmsd <- rmsd(pdb$xyz, dcd, fit = TRUE)
# ggplot(data.frame(time, rmsd), aes(time, rmsd)) + geom_line(color = "#276FBF") + theme_bw()
```

### RMSF / B-Factor Per Residue

**Python:**
```python
rmsf = pd.read_csv("rmsf.csv")  # columns: residue, RMSF, bfactor

fig, axes = plt.subplots(2, 1, figsize=(12, 6), sharex=True)
axes[0].plot(rmsf["residue"], rmsf["RMSF"], color="#E64B35", lw=1)
axes[0].fill_between(rmsf["residue"], 0, rmsf["RMSF"], color="#E64B35", alpha=0.2)
axes[0].set_ylabel("RMSF (Angstrom)")
axes[0].set_title("Per-Residue Fluctuation")

axes[1].plot(rmsf["residue"], rmsf["bfactor"], color="#4DBBD5", lw=1)
axes[1].fill_between(rmsf["residue"], 0, rmsf["bfactor"], color="#4DBBD5", alpha=0.2)
axes[1].set_xlabel("Residue number"); axes[1].set_ylabel("B-factor")
plt.tight_layout(); plt.savefig("rmsf_bfactor.png", dpi=300, bbox_inches="tight")
```

### Secondary Structure Timeline

**Python:**
```python
ss = pd.read_csv("secondary_structure_timeline.csv")  # columns: frame, residue, structure_type

pivot = ss.pivot(index="residue", columns="frame", values="structure_type")
color_map = {"H": "#E64B35", "E": "#4DBBD5", "T": "#00A087", "C": "lightgrey"}

fig, ax = plt.subplots(figsize=(12, 6))
cmap_colors = [[color_map.get(v, "white") for v in col] for col in pivot.values]
ax.imshow(cmap_colors, aspect="auto", interpolation="none")
ax.set_xlabel("Frame"); ax.set_ylabel("Residue")
ax.set_title("Secondary Structure over MD Trajectory\nH=Helix, E=Sheet, T=Turn, C=Coil")
plt.tight_layout(); plt.savefig("ss_timeline.png", dpi=300, bbox_inches="tight")
```

### PCA of MD Trajectory

**Python:**
```python
# PCA on trajectory coordinates
pca_traj = pd.read_csv("pca_trajectory.csv")  # columns: PC1, PC2, time (ns)

fig, ax = plt.subplots(figsize=(8, 7))
pts = ax.scatter(pca_traj["PC1"], pca_traj["PC2"], c=pca_traj["time"],
                 cmap="viridis", s=3, alpha=0.6, rasterized=True)
plt.colorbar(pts, ax=ax, shrink=0.8, label="Time (ns)")
ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
ax.set_title("MD Trajectory PCA (conformational sampling)")
plt.tight_layout(); plt.savefig("pca_md.png", dpi=300, bbox_inches="tight")
```

---

## Proteomics

### Protein Volcano Plot

```python
# Same as standard volcano plot (see Differential Expression section)
# Use columns: log2FC (ratio treated/control), -log10(pvalue) or -log10(FDR)
# Label significant proteins: FC > 1.5 or < 0.67, p < 0.05
```

### PSM / Peptide Distribution

**Python:**
```python
psm = pd.read_csv("psm_results.csv")  # columns: protein, peptide_count, PSMs

fig, axes = plt.subplots(1, 3, figsize=(14, 4))
axes[0].hist(psm["PSMs"], bins=30, color="#276FBF", edgecolor="white")
axes[0].set_xlabel("PSMs per protein"); axes[0].set_ylabel("Frequency")

# Peptides per protein
pep_counts = psm.groupby("protein")["peptide_count"].nunique()
axes[1].hist(pep_counts, bins=range(1, 21), color="#4DBBD5", edgecolor="white")
axes[1].set_xlabel("Unique peptides per protein")

# Rank-abundance curve
axes[2].loglog(range(1, len(psm) + 1), psm["PSMs"].sort_values(ascending=False).values,
               "o-", color="#E64B35", markersize=2, lw=1)
axes[2].set_xlabel("Protein rank"); axes[2].set_ylabel("PSMs")
plt.tight_layout(); plt.savefig("psm_distribution.png", dpi=300, bbox_inches="tight")
```

### Protein Sequence Coverage

**Python:**
```python
coverage = pd.read_csv("protein_coverage.csv")  # columns: protein, start, end

fig, ax = plt.subplots(figsize=(12, 2 + len(coverage["protein"].unique()) * 0.4))
for i, protein in enumerate(coverage["protein"].unique()):
    sub = coverage[coverage["protein"] == protein]
    max_end = sub["end"].max()
    # Draw protein backbone
    ax.plot([0, max_end], [i, i], color="lightgrey", lw=3, solid_capstyle="round")
    # Draw covered regions
    for _, row in sub.iterrows():
        ax.plot([row["start"], row["end"]], [i, i], color="#276FBF", lw=6, solid_capstyle="round")

ax.set_yticks(range(len(coverage["protein"].unique())))
ax.set_yticklabels(coverage["protein"].unique())
ax.set_xlabel("Amino acid position")
plt.tight_layout(); plt.savefig("protein_coverage.png", dpi=300, bbox_inches="tight")
```

### Mass Spectrum (MS2)

**Python:**
```python
ms2 = pd.read_csv("ms2_spectrum.csv")  # columns: mz, intensity, fragment_type, matched

fig, ax = plt.subplots(figsize=(12, 5))
# All peaks
for _, peak in ms2.iterrows():
    color = "#E64B35" if peak["matched"] else "grey"
    ax.vlines(peak["mz"], 0, peak["intensity"], color=color, lw=0.8)
# Annotate matched peaks
matched = ms2[ms2["matched"]]
for _, peak in matched.iterrows():
    ax.text(peak["mz"], peak["intensity"], peak.get("fragment_type", ""), fontsize=6,
            ha="center", va="bottom")

ax.set_xlabel("m/z"); ax.set_ylabel("Intensity")
ax.set_title("MS2 Spectrum with fragment annotation")
plt.tight_layout(); plt.savefig("ms2_spectrum.png", dpi=300, bbox_inches="tight")
```

### PTM Site Distribution

**Python:**
```python
ptm = pd.read_csv("ptm_sites.csv")  # columns: protein, position, modification_type

fig, axes = plt.subplots(1, 2, figsize=(12, 5))
# Bar chart by type
counts = ptm["modification_type"].value_counts()
colors = {"Phosphorylation": "#E64B35", "Ubiquitination": "#4DBBD5",
          "Acetylation": "#00A087", "Methylation": "#F39B7F", "SUMOylation": "#3C5488"}
axes[0].bar(counts.index, counts.values,
            color=[colors.get(k, "grey") for k in counts.index], edgecolor="white")
axes[0].set_ylabel("Number of sites"); axes[0].tick_params(axis="x", rotation=30)

# Position along protein (for single protein)
prot = ptm[ptm["protein"] == ptm["protein"].iloc[0]]
length = prot["position"].max()
for _, site in prot.iterrows():
    color = colors.get(site["modification_type"], "grey")
    axes[1].axvline(site["position"], color=color, lw=2, alpha=0.7)
axes[1].set_xlim(0, length); axes[1].set_xlabel("Residue position")
axes[1].set_ylabel(""); axes[1].set_yticks([])
plt.tight_layout(); plt.savefig("ptm_sites.png", dpi=300, bbox_inches="tight")
```

---

## Metabolomics

### PCA / PLS-DA Scores Plot

**Python:**
```python
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

metab = pd.read_csv("metabolite_matrix.csv", index_col=0)  # rows=samples, cols=metabolites
meta = pd.read_csv("metadata.csv", index_col=0)

X = StandardScaler().fit_transform(metab)
pca = PCA(n_components=2).fit_transform(X)

fig, ax = plt.subplots(figsize=(8, 7))
groups = meta["group"].unique()
colors = ["#E64B35", "#4DBBD5", "#00A087"]

for i, grp in enumerate(groups):
    mask = meta["group"] == grp
    ax.scatter(pca[mask, 0], pca[mask, 1], c=colors[i], s=50, label=grp, edgecolors="white")

# Add 95% confidence ellipse
from matplotlib.patches import Ellipse
for i, grp in enumerate(groups):
    mask = meta["group"] == grp
    cov = np.cov(pca[mask, :2].T)
    mean = pca[mask, :2].mean(axis=0)
    vals, vecs = np.linalg.eigh(cov)
    angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
    width, height = 2 * np.sqrt(vals) * 2.45  # 95% CI
    ell = Ellipse(xy=(float(mean[0]), float(mean[1])),
                  width=float(width), height=float(height), angle=float(angle),
                  facecolor=colors[i], alpha=0.15, edgecolor=colors[i], lw=1)
    ax.add_patch(ell)

ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
ax.legend(); ax.set_title("PCA Scores Plot")
plt.tight_layout(); plt.savefig("pca_metab.png", dpi=300, bbox_inches="tight")
```

### VIP Scores Bar Chart (PLS-DA)

**Python:**
```python
vip = pd.read_csv("vip_scores.csv")  # columns: metabolite, VIP_score
vip = vip.nlargest(20, "VIP_score").sort_values("VIP_score")

fig, ax = plt.subplots(figsize=(8, 6))
colors = ["#E64B35" if v > 1 else "#4DBBD5" for v in vip["VIP_score"]]
ax.barh(vip["metabolite"], vip["VIP_score"], color=colors, edgecolor="white")
ax.axvline(1, ls="--", color="red", lw=1, alpha=0.7, label="VIP = 1 (threshold)")
ax.set_xlabel("VIP Score"); ax.legend(); ax.invert_yaxis()
ax.set_title("Variable Importance in Projection (VIP)")
plt.tight_layout(); plt.savefig("vip_scores.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(ropls)
# plsda <- opls(metab_matrix, meta$group, predI = 1, orthoI = 2)
# vip <- getVipVn(plsda)
# ggplot(data.frame(metabolite = names(vip), vip = vip) %>% top_n(20, vip),
#        aes(reorder(metabolite, vip), vip)) + geom_col() + coord_flip() + theme_bw()
```

### Pathway Impact Bubble Plot

**Python:**
```python
pathway = pd.read_csv("pathway_impact.csv")  # columns: pathway, impact, -log10(p), metabolites

fig, ax = plt.subplots(figsize=(10, 8))
scatter = ax.scatter(pathway["impact"], pathway["-log10(p)"],
                     s=pathway["metabolites"] * 30, c=pathway["-log10(p)"],
                     cmap="Reds", edgecolors="grey", lw=0.5, alpha=0.9)
plt.colorbar(scatter, ax=ax, label="-log10(p-value)")

# Label significant pathways
for _, row in pathway[pathway["-log10(p)"] > 1.3].iterrows():
    ax.annotate(row["pathway"], (row["impact"], row["-log10(p)"]),
                fontsize=7, xytext=(5, 5), textcoords="offset points")

ax.set_xlabel("Pathway Impact"); ax.set_ylabel("-log10(p-value)")
ax.set_title("Metabolite Pathway Enrichment")
plt.tight_layout(); plt.savefig("pathway_impact.png", dpi=300, bbox_inches="tight")
```

### TIC / Chromatogram

**Python:**
```python
tic = pd.read_csv("tic.csv")  # columns: retention_time, intensity

fig, ax = plt.subplots(figsize=(14, 4))
ax.fill_between(tic["retention_time"], tic["intensity"], color="#276FBF", alpha=0.7, lw=0, step="pre")
ax.set_xlabel("Retention time (min)"); ax.set_ylabel("Intensity")
ax.set_title("Total Ion Chromatogram (TIC)")
plt.tight_layout(); plt.savefig("tic.png", dpi=300, bbox_inches="tight")
```

### Cloud Plot (m/z vs Retention Time)

**Python:**
```python
features = pd.read_csv("metabolite_features.csv")  # columns: mz, rt, log2FC, pvalue

fig, ax = plt.subplots(figsize=(12, 7))
sig = features[features["pvalue"] < 0.05]
ns = features[features["pvalue"] >= 0.05]

ax.scatter(ns["rt"], ns["mz"], c="grey", s=3, alpha=0.3, rasterized=True)
pts = ax.scatter(sig["rt"], sig["mz"], c=sig["log2FC"], cmap="RdBu_r", s=8,
                 vmin=-3, vmax=3, alpha=0.6, rasterized=True)
plt.colorbar(pts, ax=ax, label="log2FC")
ax.set_xlabel("Retention time (min)"); ax.set_ylabel("m/z")
ax.set_title("Metabolite Cloud Plot (significant features colored by log2FC)")
plt.tight_layout(); plt.savefig("cloud_plot.png", dpi=300, bbox_inches="tight")
```

---

## Immunology & Immune Repertoire

### V(D)J Gene Usage

**Python:**
```python
vdj = pd.read_csv("vdj_usage.csv")  # columns: sample, v_gene, frequency

fig, ax = plt.subplots(figsize=(14, 6))
# Grouped bar for each sample × V gene
pivot = vdj.pivot(index="v_gene", columns="sample", values="frequency").fillna(0)
x = np.arange(len(pivot))
width = 0.35
samples = pivot.columns.tolist()
colors = ["#E64B35", "#4DBBD5"]

for i, sample in enumerate(samples):
    ax.bar(x + i * width, pivot[sample], width, color=colors[i], label=sample, edgecolor="white", lw=0.3)

ax.set_xticks(x + width / 2); ax.set_xticklabels(pivot.index, rotation=90, fontsize=7)
ax.set_ylabel("Frequency (%)"); ax.set_xlabel("V gene segment"); ax.legend()
plt.tight_layout(); plt.savefig("vdj_usage.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(Immunarch)
# imm_rep <- repLoad("path/to/data")
# p <- vis(imm_rep, .plot = "geneUsage", .gene = "V", .quant = "count")
# p + theme_bw() + scale_fill_manual(values = c("#E64B35", "#4DBBD5"))
# ggsave("vdj_usage.png", width = 14, height = 6, dpi = 300)
```

### CDR3 Length Distribution

**Python:**
```python
cdr3 = pd.read_csv("cdr3_data.csv")  # columns: sample, cdr3_length, count

fig, ax = plt.subplots(figsize=(8, 5))
for sample, color in [("Naive", "#4DBBD5"), ("Memory", "#E64B35")]:
    sub = cdr3[cdr3["sample"] == sample]
    counts = sub.groupby("cdr3_length")["count"].sum()
    ax.bar(counts.index + (0.2 if sample == "Memory" else -0.2), counts.values,
           width=0.35, color=color, label=sample, alpha=0.8, edgecolor="white")

ax.set_xlabel("CDR3 length (amino acids)"); ax.set_ylabel("Count")
ax.legend(); ax.set_title("CDR3 Length Distribution")
plt.tight_layout(); plt.savefig("cdr3_length.png", dpi=300, bbox_inches="tight")
```

### Clonotype Frequency (Rank-Abundance)

**Python:**
```python
clono = pd.read_csv("clonotype_frequency.csv")  # columns: clonotype_id, frequency

clono = clono.sort_values("frequency", ascending=False).reset_index(drop=True)
clono["rank"] = clono.index + 1
clono["cum_freq"] = clono["frequency"].cumsum() / clono["frequency"].sum() * 100

fig, ax = plt.subplots(figsize=(8, 5))
ax.loglog(clono["rank"], clono["frequency"], "o", color="#276FBF", markersize=3, alpha=0.5)
ax.set_xlabel("Clonotype rank"); ax.set_ylabel("Frequency")
ax.set_title("Clonotype Rank-Abundance Curve")
plt.tight_layout(); plt.savefig("clonotype_rank.png", dpi=300, bbox_inches="tight")
```

### Diversity (Hill Curve)

**Python:**
```python
hill = pd.read_csv("hill_diversity.csv")  # columns: q, diversity, sample

fig, ax = plt.subplots(figsize=(8, 5))
colors = ["#E64B35", "#4DBBD5", "#00A087"]
for i, sample in enumerate(hill["sample"].unique()):
    sub = hill[hill["sample"] == sample]
    ax.plot(sub["q"], sub["diversity"], "o-", color=colors[i], lw=2, markersize=4, label=sample)

ax.set_xlabel("Order (q)"); ax.set_ylabel("Diversity (qD)")
ax.set_title("Hill Diversity Profile")
ax.legend()
plt.tight_layout(); plt.savefig("hill_curve.png", dpi=300, bbox_inches="tight")
```

### Spectratype Plot

**Python:**
```python
spectra = pd.read_csv("spectratype.csv")  # columns: v_family, cdr3_length, count, sample

v_families = spectra["v_family"].unique()
n_fams = len(v_families)
cols = 4; rows = (n_fams + cols - 1) // cols

fig, axes = plt.subplots(rows, cols, figsize=(cols * 4, rows * 3), sharey=True)
for ax, vf in zip(axes.flat, v_families):
    sub = spectra[spectra["v_family"] == vf]
    for sample, color in [("Naive", "#4DBBD5"), ("Memory", "#E64B35")]:
        s = sub[sub["sample"] == sample]
        ax.plot(s["cdr3_length"], s["count"], "o-", color=color, markersize=3, lw=1, label=sample)
    ax.set_title(vf, fontsize=9); ax.set_xlabel("CDR3 length")
for ax in axes.flat[n_fams:]:
    ax.set_visible(False)
axes[0, 0].legend(fontsize=7)
fig.suptitle("Spectratype Analysis")
plt.tight_layout(); plt.savefig("spectratype.png", dpi=300, bbox_inches="tight")
```

### Clonotype Tracking Alluvial

**Python:**
```python
# Same as Sankey/Alluvial plot — see Category 7
# Data: timepoint1, timepoint2, clonotype, frequency
# Use matplotlib Sankey (sankey_pure helper) for longitudinal tracking
```

---

## Single-Cell Expanded

### RNA Velocity Stream Plot

**Python:**
```python
# scvelo-based — typically run inside scvelo, export coordinates for matplotlib
velocity = pd.read_csv("velocity_coords.csv")  # columns: UMAP1, UMAP2, velocity_U1, velocity_U2

fig, ax = plt.subplots(figsize=(8, 7))
# Downsample for streamlines
step = max(1, len(velocity) // 2000)
sub = velocity.iloc[::step]
ax.quiver(sub["UMAP1"], sub["UMAP2"], sub["velocity_U1"], sub["velocity_U2"],
          angles="xy", scale_units="xy", scale=1, color="grey", alpha=0.4, width=0.002)
ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
ax.set_title("RNA Velocity")
plt.tight_layout(); plt.savefig("rna_velocity.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
# velocyto.R output:
# ggplot(emb, aes(UMAP1, UMAP2)) + geom_point(size = 0.3, color = "grey80") +
#   geom_segment(aes(xend = UMAP1 + delta_UMAP1, yend = UMAP2 + delta_UMAP2),
#                arrow = arrow(length = unit(0.1, "cm")), color = "grey40", alpha = 0.4) + theme_bw()
```

### Cell Cycle Phase PCA

**Python:**
```python
cc = pd.read_csv("cell_cycle.csv")  # columns: PC1, PC2, Phase

colors = {"G1": "#4DBBD5", "S": "#F39B7F", "G2M": "#E64B35"}

fig, axes = plt.subplots(1, 2, figsize=(14, 6))
# PCA colored by phase
for phase, color in colors.items():
    sub = cc[cc["Phase"] == phase]
    axes[0].scatter(sub["PC1"], sub["PC2"], c=color, s=5, label=phase, alpha=0.6, rasterized=True)
axes[0].set_xlabel("PC1"); axes[0].set_ylabel("PC2")
axes[0].legend(markerscale=3); axes[0].set_title("Cell Cycle Phases")

# Phase proportions
counts = cc["Phase"].value_counts()
axes[1].pie(counts.values, labels=counts.index, colors=[colors.get(k) for k in counts.index],
            autopct="%1.1f%%", textprops={"fontsize": 10})
axes[1].set_title("Phase Distribution")
plt.tight_layout(); plt.savefig("cell_cycle.png", dpi=300, bbox_inches="tight")
```

### Regulon Activity Heatmap (SCENIC/AUCell)

**Python:**
```python
auc = pd.read_csv("aucell_matrix.csv", index_col=0)  # rows=cells, cols=regulons

# Aggregate by cluster
cluster_meta = pd.read_csv("cluster_meta.csv", index_col=0)
auc_mean = auc.groupby(cluster_meta["cluster"]).mean()

fig, ax = plt.subplots(figsize=(12, 8))
sns.heatmap(auc_mean.T, cmap="Reds", linewidths=0.3,
            xticklabels=True, yticklabels=True, cbar_kws={"label": "Mean AUC"})
ax.set_xlabel("Cluster"); ax.set_ylabel("Regulon")
ax.set_title("Regulon Activity by Cluster (AUCell)")
plt.tight_layout(); plt.savefig("regulon_heatmap.png", dpi=300, bbox_inches="tight")
```

### Multi-Omics Integration UMAP

**Python:**
```python
multi = pd.read_csv("multiomics_umap.csv")  # columns: UMAP1, UMAP2, modality, cluster

fig, axes = plt.subplots(1, 2, figsize=(16, 7))
mod_colors = {"RNA": "#E64B35", "ATAC": "#4DBBD5", "ADT": "#00A087"}
cluster_colors = {"0": "#E64B35", "1": "#4DBBD5", "2": "#00A087",
                  "3": "#F39B7F", "4": "#3C5488", "5": "#8491B4"}

for mod, color in mod_colors.items():
    sub = multi[multi["modality"] == mod]
    axes[0].scatter(sub["UMAP1"], sub["UMAP2"], c=color, s=1, alpha=0.5, label=mod, rasterized=True)

for cl, color in cluster_colors.items():
    sub = multi[multi["cluster"] == cl]
    axes[1].scatter(sub["UMAP1"], sub["UMAP2"], c=color, s=1, label=f"Cl{cl}", rasterized=True)

axes[0].set_title("Modality"); axes[1].set_title("Cluster")
axes[0].legend(markerscale=5, fontsize=7); axes[1].legend(markerscale=5, fontsize=7, ncol=2)
for ax in axes: ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
plt.tight_layout(); plt.savefig("multiomics_umap.png", dpi=300, bbox_inches="tight")
```

### Ligand-Receptor Dot Plot (Multi-Group)

**Python:**
```python
lr = pd.read_csv("ligand_receptor_dot.csv")  # columns: source, target, pair, strength, pvalue

fig, ax = plt.subplots(figsize=(12, 10))
pairs = lr["pair"].unique()
sources = lr["source"].unique()

# Build matrix
pivot_strength = lr.pivot(index="pair", columns="source", values="strength")
pivot_pval = lr.pivot(index="pair", columns="source", values="pvalue")

for pi, pair in enumerate(pivot_strength.index):
    for si, source in enumerate(pivot_strength.columns):
        s = pivot_strength.loc[pair, source]
        p = pivot_pval.loc[pair, source]
        if pd.notna(s) and pd.notna(p):
            size = max(s * 5, 1)
            color_intensity = -np.log10(p) if p > 0 else 10
            ax.scatter(si, pi, s=size, c=color_intensity, cmap="Reds",
                       vmin=0, vmax=5, edgecolors="grey", lw=0.2)

ax.set_xticks(range(len(pivot_strength.columns)))
ax.set_xticklabels(pivot_strength.columns, rotation=45, ha="right", fontsize=8)
ax.set_yticks(range(len(pivot_strength.index)))
ax.set_yticklabels(pivot_strength.index, fontsize=6)
ax.set_xlabel("Source-Target pair"); ax.set_ylabel("Ligand-Receptor")
plt.tight_layout(); plt.savefig("lr_dotplot.png", dpi=300, bbox_inches="tight")
```

---

## Comparative Genomics & Synteny

### Synteny / Collinearity Plot

**Python:**
```python
synteny = pd.read_csv("synteny_blocks.csv")  # columns: chr1, start1, end1, chr2, start2, end2, block_id

fig, ax = plt.subplots(figsize=(14, 8))
# Chromosome boundaries
chr1_sizes = synteny.groupby("chr1")["end1"].max().sort_index()
chr2_sizes = synteny.groupby("chr2")["end2"].max().sort_index()

# Draw synteny links
block_colors = plt.cm.tab20(np.linspace(0, 1, synteny["block_id"].nunique()))
for i, (name, block) in enumerate(synteny.groupby("block_id")):
    for _, seg in block.iterrows():
        ax.plot([seg["start1"], seg["start2"]], [seg["end1"], seg["end2"]],
                color=block_colors[i % len(block_colors)], lw=1, alpha=0.6)

ax.set_xlabel("Species 1 position (bp)"); ax.set_ylabel("Species 2 position (bp)")
ax.set_title("Synteny between Species 1 and Species 2")
plt.tight_layout(); plt.savefig("synteny.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(circlize)
# circos.initializeWithIdeogram(species = "hg38")
# circos.genomicLink(region1, region2, col = add_transparency(colors, 0.4))
```

### Ka/Ks (dN/dS) Distribution

**Python:**
```python
kaks = pd.read_csv("kaks_values.csv")  # columns: gene_pair, Ka, Ks, Ka_Ks

fig, axes = plt.subplots(1, 3, figsize=(14, 4))
axes[0].hist(kaks["Ka"], bins=50, color="#E64B35", alpha=0.7, edgecolor="white")
axes[0].set_xlabel("Ka (non-synonymous)"); axes[0].set_ylabel("Gene pairs")

axes[1].hist(kaks["Ks"], bins=50, color="#4DBBD5", alpha=0.7, edgecolor="white")
axes[1].set_xlabel("Ks (synonymous)")

axes[2].hist(kaks["Ka_Ks"], bins=50, color="#00A087", alpha=0.7, edgecolor="white")
axes[2].axvline(1, ls="--", color="red", lw=1, label="Ka/Ks = 1")
axes[2].set_xlabel("Ka/Ks ratio")
axes[2].legend()

fig.suptitle("Ka/Ks Distribution (dN/dS)")
plt.tight_layout(); plt.savefig("kaks_distribution.png", dpi=300, bbox_inches="tight")
```

### Ks Distribution (WGD Detection)

**Python:**
```python
ks = pd.read_csv("ks_values.csv")  # columns: gene_pair, Ks

fig, ax = plt.subplots(figsize=(8, 5))
ax.hist(ks["Ks"], bins=80, color="#276FBF", alpha=0.7, edgecolor="white", density=True)
ks["Ks"].plot.kde(ax=ax, color="#E64B35", lw=2)
ax.set_xlabel("Ks (synonymous substitutions per site)")
ax.set_ylabel("Density")
ax.set_title("Ks Distribution (Whole Genome Duplication signal)")
plt.tight_layout(); plt.savefig("ks_distribution.png", dpi=300, bbox_inches="tight")
```

### Gene Family Expansion/Contraction

**Python:**
```python
family = pd.read_csv("gene_family_sizes.csv")  # columns: species, family, count_change

expansion = family[family["count_change"] > 0]["count_change"]
contraction = family[family["count_change"] < 0]["count_change"].abs()

fig, axes = plt.subplots(1, 2, figsize=(12, 5))
axes[0].bar(range(len(expansion)), expansion.sort_values(ascending=False).values,
            color="#E64B35", edgecolor="white", width=1)
axes[0].set_xlabel("Gene family rank"); axes[0].set_ylabel("Expansion (gene gain)")
axes[0].set_title("Gene Family Expansions")

axes[1].bar(range(len(contraction)), contraction.sort_values(ascending=False).values,
            color="#4DBBD5", edgecolor="white", width=1)
axes[1].set_xlabel("Gene family rank"); axes[1].set_ylabel("Contraction (gene loss)")
axes[1].set_title("Gene Family Contractions")
plt.tight_layout(); plt.savefig("gene_family_change.png", dpi=300, bbox_inches="tight")
```

### Pan-Genome Accumulation Curve

**Python:**
```python
pan = pd.read_csv("pangene_accumulation.csv")  # columns: n_genomes, core_genes, pan_genes

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(pan["n_genomes"], pan["pan_genes"], "o-", color="#E64B35", lw=2, markersize=4, label="Pan-genome")
ax.plot(pan["n_genomes"], pan["core_genes"], "s-", color="#4DBBD5", lw=2, markersize=4, label="Core genome")
ax.set_xlabel("Number of genomes"); ax.set_ylabel("Number of gene families")
ax.legend(); ax.set_title("Pan/Core Genome Accumulation Curve")
plt.tight_layout(); plt.savefig("pangene.png", dpi=300, bbox_inches="tight")
```

**R:**
```r
library(micropan)
# pan_curve <- pan(gene_cluster_matrix, n.perm = 100)
# plot(pan_curve, col = c("#E64B35", "#4DBBD5"), lwd = 2)
```

### Whole Genome Alignment Dot Plot

**Python:**
```python
# Alignment in PAF/MUMmer format
align = pd.read_csv("genome_alignment.csv")  # columns: ref_pos, query_pos

fig, ax = plt.subplots(figsize=(10, 10))
ax.scatter(align["ref_pos"] / 1e6, align["query_pos"] / 1e6, s=0.1, c="#276FBF", alpha=0.3, rasterized=True)
# Diagonal line
mx = max(align["ref_pos"].max(), align["query_pos"].max()) / 1e6
ax.plot([0, mx], [0, mx], "r--", lw=0.5)
ax.set_xlabel("Reference position (Mb)"); ax.set_ylabel("Query position (Mb)")
ax.set_aspect("equal")
ax.set_title("Whole Genome Alignment")
plt.tight_layout(); plt.savefig("genome_alignment.png", dpi=300, bbox_inches="tight")
```

### Chromosome Karyotype Ideogram

**R:**
```r
library(ggbio)

# Load cytoband data
# p <- ggbio() + layout_circle(cytobands, geom = "ideo", fill = "gray70") +
#   layout_circle(cytobands, geom = "bar", aes(y = value, fill = type))
# Or use circlize for complex karyotype comparisons:
# circos.initializeWithIdeogram(species = "hg38")
# circos.genomicIdeogram()
```
