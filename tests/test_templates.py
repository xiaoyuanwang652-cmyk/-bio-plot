"""Smoke tests for bio-plot template replacement implementations.

Each test exercises the pure matplotlib/numpy code patterns from plot-types.md,
using simulated data.  All tests must pass, otherwise a template rewrite broke something.
"""

import matplotlib
matplotlib.use("Agg")

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from matplotlib.collections import LineCollection

np.random.seed(42)
OUT = None  # set to a path string to save output PNGs for inspection


# ---------------------------------------------------------------------------
# helpers — verbatim copies from plot-types.md
# ---------------------------------------------------------------------------

def venn2_pure(sets, labels, colors, alpha, ax):
    a, b = sets
    a_only, b_only, ab = len(a - b), len(b - a), len(a & b)
    ax.add_patch(Circle((-0.35, 0), 0.6, facecolor=colors[0], alpha=alpha, edgecolor="grey", lw=1.5))
    ax.add_patch(Circle((0.35, 0), 0.6, facecolor=colors[1], alpha=alpha, edgecolor="grey", lw=1.5))
    ax.text(-0.45, 0, str(a_only), ha="center", va="center", fontsize=14, fontweight="bold")
    ax.text(0.45, 0, str(b_only), ha="center", va="center", fontsize=14, fontweight="bold")
    ax.text(0, 0, str(ab), ha="center", va="center", fontsize=14, fontweight="bold")
    ax.text(-0.35, 0.78, labels[0], ha="center", fontsize=12, fontweight="bold")
    ax.text(0.35, 0.78, labels[1], ha="center", fontsize=12, fontweight="bold")
    ax.set_xlim(-1.2, 1.2); ax.set_ylim(-0.8, 1.1)
    ax.set_aspect("equal"); ax.axis("off")


def venn3_pure(sets, labels, colors, alpha, ax):
    a, b, c = sets
    a_only = len(a - b - c); b_only = len(b - a - c); c_only = len(c - a - b)
    ab_only, ac_only, bc_only = len((a & b) - c), len((a & c) - b), len((b & c) - a)
    abc_all = len(a & b & c)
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
    for i, (x, y, lbl) in enumerate([(-0.3, -0.85, labels[0]), (0.3, -0.85, labels[1]), (0, 1.0, labels[2])]):
        ax.text(x, y, lbl, ha="center", fontsize=12, fontweight="bold")
    ax.set_xlim(-1.1, 1.1); ax.set_ylim(-1.1, 1.3)
    ax.set_aspect("equal"); ax.axis("off")


def sankey_pure(ax, source_y, target_y, source_h, target_h, x_left=0, x_right=1,
                colors=None, alpha=0.4):
    if colors is None:
        colors = ["#E64B35", "#4DBBD5", "#00A087", "#F39B7F", "#3C5488", "#8491B4"]
    mid = (x_left + x_right) / 2
    for i, (sy, ty, sh, th) in enumerate(zip(source_y, target_y, source_h, target_h)):
        path_data = [
            (Path.MOVETO, (x_left, sy - sh / 2)),
            (Path.CURVE4, (mid, sy - sh / 2)),
            (Path.CURVE4, (mid, ty - th / 2)),
            (Path.CURVE4, (x_right, ty - th / 2)),
            (Path.LINETO, (x_right, ty + th / 2)),
            (Path.CURVE4, (mid, ty + th / 2)),
            (Path.CURVE4, (mid, sy + sh / 2)),
            (Path.CURVE4, (x_left, sy + sh / 2)),
            (Path.CLOSEPOLY, (x_left, sy - sh / 2)),
        ]
        codes, verts = zip(*path_data)
        ax.add_patch(PathPatch(Path(verts, codes), facecolor=colors[i % len(colors)],
                               alpha=alpha, edgecolor="white", lw=0.5))


def spring_layout(edges_df, k=2.0, steps=50, seed=42):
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


def kaplan_meier(times, events):
    order = np.argsort(times); t_sorted = times[order]; e_sorted = events[order]
    unique_t, idx = np.unique(t_sorted, return_index=True)
    n_at_risk = len(times) - idx
    n_deaths = np.array([e_sorted[i:].sum() for i in idx])
    n_deaths[1:] = n_deaths[:-1] - n_deaths[1:]  # deaths at each unique time
    surv = np.cumprod(1 - n_deaths / np.maximum(n_at_risk, 1))
    return unique_t, surv


# ---------------------------------------------------------------------------
# tests
# ---------------------------------------------------------------------------

def test_venn2():
    set1, set2 = set(range(50)), set(range(30, 80))
    fig, ax = plt.subplots()
    venn2_pure([set1, set2], ["A", "B"], ["#E64B35", "#4DBBD5"], 0.5, ax)
    plt.close()


def test_venn3():
    set1, set2, set3 = set(range(50)), set(range(30, 80)), set(range(20, 60))
    fig, ax = plt.subplots()
    venn3_pure([set1, set2, set3], ["A", "B", "C"], ["#E64B35", "#4DBBD5", "#00A087"], 0.4, ax)
    plt.close()


def test_sankey():
    sources = ["A", "B", "C"]
    targets = ["X", "Y", "Z"]
    links = pd.DataFrame([
        ("A", "X", 20), ("A", "Y", 10), ("B", "Y", 15),
        ("B", "Z", 5),  ("C", "X", 8),  ("C", "Z", 12),
    ], columns=["source", "target", "value"])
    s_total = links.groupby("source")["value"].sum()
    t_total = links.groupby("target")["value"].sum()
    s_ypos, y, gap = {}, 0, 0.6
    for s in sources:
        h = s_total.get(s, 0); s_ypos[s] = y + h / 2; y += h + gap
    t_ypos, y = {}, 0
    for t in targets:
        h = t_total.get(t, 0); t_ypos[t] = y + h / 2; y += h + gap
    sy = [s_ypos[r["source"]] for _, r in links.iterrows()]
    ty = [t_ypos[r["target"]] for _, r in links.iterrows()]
    hv = links["value"].values
    fig, ax = plt.subplots()
    sankey_pure(ax, sy, ty, hv, hv)
    plt.close()


def test_spring_layout():
    edges = pd.DataFrame([
        ("TP53", "MDM2", 0.9), ("TP53", "p21", 0.7), ("BRCA1", "RAD51", 0.8),
        ("EGFR", "PIK3CA", 0.75), ("PIK3CA", "AKT1", 0.9), ("AKT1", "mTOR", 0.85),
        ("MYC", "MAX", 0.9), ("NFKB1", "RELA", 0.9),
    ], columns=["source", "target", "weight"])
    pos = spring_layout(edges, k=2, steps=30, seed=42)
    assert len(pos) >= 8
    assert all(len(v) == 2 for v in pos.values())


def test_network_draw():
    edges = pd.DataFrame([("A", "B", 0.5), ("B", "C", 0.7), ("C", "A", 0.3)],
                         columns=["source", "target", "weight"])
    pos = spring_layout(edges, k=2, steps=20)
    fig, ax = plt.subplots()
    segs = [[pos[r["source"]], pos[r["target"]]] for _, r in edges.iterrows()]
    ax.add_collection(LineCollection(segs, colors="grey", alpha=0.3))
    xy = np.array(list(pos.values()))
    ax.scatter(xy[:, 0], xy[:, 1], s=50, c="#4DBBD5")
    plt.close()


def test_kaplan_meier():
    times = np.array([5, 8, 12, 15, 20, 25, 30, 35, 40, 45])
    events = np.array([1, 1, 0, 1, 0, 1, 1, 0, 1, 1])
    t, surv = kaplan_meier(times, events)
    assert len(t) > 0
    assert np.all(surv >= 0) and np.all(surv <= 1)
    assert surv[0] <= 1.0
    # plot
    fig, ax = plt.subplots()
    ax.step(t, surv, where="post", color="#E64B35", lw=2)
    plt.close()


def test_ellipse_keyword_args():
    """matplotlib Ellipse must receive keyword args, not positional ndarrays."""
    from matplotlib.patches import Ellipse
    mean = np.array([0.5, 1.2])
    width, height, angle = np.float64(2.0), np.float64(0.8), np.float64(30.0)
    fig, ax = plt.subplots()
    ell = Ellipse(xy=(float(mean[0]), float(mean[1])),
                  width=float(width), height=float(height),
                  angle=float(angle), fill=False, edgecolor="red", lw=1.5)
    ax.add_patch(ell)
    plt.close()


def test_pcoa_double_centering():
    """numpy-based PCoA — no skbio needed."""
    D = np.random.uniform(0, 1, (20, 20))
    D = (D + D.T) / 2; np.fill_diagonal(D, 0)
    D2 = D ** 2
    n = D2.shape[0]
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ D2 @ J
    vals, vecs = np.linalg.eigh(B)
    idx = np.argsort(vals)[::-1][:2]
    pc = vecs[:, idx] * np.sqrt(np.maximum(vals[idx], 0))
    fig, ax = plt.subplots()
    ax.scatter(pc[:, 0], pc[:, 1], c="#4DBBD5", edgecolors="white")
    plt.close()


def test_ternary_conversion():
    """Manual barycentric coordinate conversion — no python_ternary needed."""
    n = 100
    a, b = np.random.uniform(0, 1, n), np.random.uniform(0, 1, n)
    c = 1 - a - b
    mask = c >= 0
    a, b, c = a[mask], b[mask], c[mask]
    x = 0.5 * (2 * b + c) / (a + b + c)
    y = (np.sqrt(3) / 2) * c / (a + b + c)
    fig, ax = plt.subplots()
    ax.scatter(x, y, s=10, c="#E64B35", alpha=0.6)
    plt.close()


def test_spatial_neighborhood():
    """Spatial graph drawing — no networkx needed."""
    n = 30
    coords = {f"s{i}": (np.random.uniform(0, 100), np.random.uniform(0, 100))
              for i in range(n)}
    edges = []; ids = list(coords.keys())
    for i in range(n):
        for j in range(i + 1, n):
            if np.sqrt((coords[ids[i]][0] - coords[ids[j]][0])**2 +
                       (coords[ids[i]][1] - coords[ids[j]][1])**2) < 30:
                edges.append((ids[i], ids[j]))
    fig, ax = plt.subplots()
    segs = [[coords[s], coords[t]] for s, t in edges]
    ax.add_collection(LineCollection(segs, colors="grey", alpha=0.15, linewidths=0.3))
    xy = np.array(list(coords.values()))
    ax.scatter(xy[:, 0], xy[:, 1], s=8, c="#4DBBD5")
    plt.close()


def test_shap_bar():
    """SHAP bar chart from precomputed values — no shap package needed."""
    vals = pd.DataFrame(np.random.normal(0, 0.5, (100, 20)),
                        columns=[f"f{i}" for i in range(20)])
    mean_shap = vals.abs().mean().sort_values(ascending=True).tail(15)
    fig, ax = plt.subplots()
    ax.barh(mean_shap.index, mean_shap.values, color="#276FBF", edgecolor="white")
    plt.close()


# ---------------------------------------------------------------------------
# runner
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    tests = [
        test_venn2, test_venn3, test_sankey,
        test_spring_layout, test_network_draw, test_kaplan_meier,
        test_ellipse_keyword_args, test_pcoa_double_centering,
        test_ternary_conversion, test_spatial_neighborhood, test_shap_bar,
    ]
    failed = 0
    for fn in tests:
        try:
            fn()
            print(f"  PASS  {fn.__name__}")
        except Exception as e:
            print(f"  FAIL  {fn.__name__}  —  {e}")
            failed += 1
    print(f"\n{len(tests) - failed}/{len(tests)} passed")
    exit(failed)
