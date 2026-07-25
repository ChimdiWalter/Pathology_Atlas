"""Unified figure generation for the pathology atlas manuscript."""
from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np

log = logging.getLogger(__name__)

# Nature Methods style parameters
NATURE_RCPARAMS = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7,
    "axes.titlesize": 7.5,
    "axes.titleweight": "regular",
    "axes.labelsize": 7,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6,
    "axes.linewidth": 0.5,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "lines.linewidth": 1.0,
    "lines.markersize": 4,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
}

# Consistent color palette
COLORS = {
    "dinov2": "#3574B0",
    "conch": "#E8712A",
    "dinov2_light": "#8CB4D8",
    "conch_light": "#F4B07A",
    "unique": "#3574B0",
    "shared": "#B8D4E8",
    "observed": "#C0392B",
    "null": "#7F8C8D",
}


def _panel_label(ax, letter, x=-0.16, y=1.14):
    """Add bold panel label to axes."""
    ax.text(x, y, letter, transform=ax.transAxes,
            fontsize=9, fontweight="bold", va="top", ha="left")


def fig_atlas_overview(atlas_json: dict, out_dir: Path) -> Path:
    """Figure 1: Atlas overview with UMAP, chart graph, and geodesic paths."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import rcParams
    rcParams.update(NATURE_RCPARAMS)

    mm = 1 / 25.4
    fig, axes = plt.subplots(1, 3, figsize=(180 * mm, 55 * mm))

    # Panel a: Chart summary
    ax = axes[0]
    charts = atlas_json.get("charts", [])
    if charts:
        orderings = [c["ordering"] for c in charts]
        sizes = [c["n"] for c in charts]
        ax.scatter(range(len(charts)), orderings, s=[s * 2 for s in sizes],
                   c=orderings, cmap="viridis", alpha=0.8, edgecolors="white",
                   linewidth=0.5)
        ax.set_xlabel("Chart index")
        ax.set_ylabel("Mean ordering")
    ax.set_title("Chart ordering")
    _panel_label(ax, "a")

    # Panel b: Path energy distribution
    ax = axes[1]
    paths = atlas_json.get("paths", [])
    if paths:
        energies = [p["energy"] for p in paths]
        mono = [p.get("monotonic", False) for p in paths]
        colors = [COLORS["dinov2"] if m else COLORS["null"] for m in mono]
        ax.barh(range(len(paths)), energies, color=colors, edgecolor="white",
                linewidth=0.3)
        ax.set_xlabel("Path energy")
        ax.set_ylabel("Path index")
    ax.set_title("Geodesic paths")
    _panel_label(ax, "b")

    # Panel c: Betti numbers
    ax = axes[2]
    betti = atlas_json.get("betti", [1, 0, 0])
    ax.bar(range(len(betti)), betti, color=[COLORS["dinov2"], COLORS["conch"],
           COLORS["dinov2_light"]], edgecolor="white", linewidth=0.3)
    ax.set_xticks(range(len(betti)))
    ax.set_xticklabels([f"$\\beta_{i}$" for i in range(len(betti))])
    ax.set_ylabel("Count")
    ax.set_title("Persistent homology")
    _panel_label(ax, "c")

    fig.tight_layout()
    out_path = out_dir / "fig1_overview.pdf"
    fig.savefig(str(out_path), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(str(out_path.with_suffix(".png")), bbox_inches="tight",
                pad_inches=0.03, dpi=300)
    plt.close(fig)
    log.info("Saved %s", out_path)
    return out_path


def fig_gene_discovery(atlas_json: dict, out_dir: Path) -> Path:
    """Figure 3: Gene discovery summary with transition/monotonic gene counts."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import rcParams
    rcParams.update(NATURE_RCPARAMS)

    mm = 1 / 25.4
    fig, axes = plt.subplots(1, 2, figsize=(180 * mm, 60 * mm))

    # Panel a: Transition genes per path
    ax = axes[0]
    paths = atlas_json.get("paths", [])
    if paths:
        n_trans = [p.get("n_transition_genes", 0) for p in paths]
        n_mono = [p.get("n_monotonic_genes", 0) for p in paths]
        x = range(len(paths))
        ax.bar(x, n_trans, color=COLORS["dinov2"], alpha=0.8,
               label="Transition DE", edgecolor="white", linewidth=0.3)
        ax.bar(x, n_mono, bottom=n_trans, color=COLORS["conch"], alpha=0.8,
               label="Monotonic", edgecolor="white", linewidth=0.3)
        ax.set_xlabel("Path index")
        ax.set_ylabel("Gene count")
        ax.legend(frameon=False, fontsize=5.5)
    ax.set_title("Genes discovered per path")
    _panel_label(ax, "a")

    # Panel b: Top genes
    ax = axes[1]
    top_trans = atlas_json.get("all_transition_genes", [])[:15]
    if top_trans:
        genes = [g["gene"] for g in top_trans]
        pvals = [-np.log10(g["pval"]) for g in top_trans]
        ax.barh(range(len(genes)), pvals, color=COLORS["dinov2"], alpha=0.8,
                edgecolor="white", linewidth=0.3)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels(genes, fontsize=5.5)
        ax.set_xlabel("$-\\log_{10}(p)$")
        ax.invert_yaxis()
    ax.set_title("Top transition DE genes")
    _panel_label(ax, "b")

    fig.tight_layout()
    out_path = out_dir / "fig3_gene_discovery.pdf"
    fig.savefig(str(out_path), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(str(out_path.with_suffix(".png")), bbox_inches="tight",
                pad_inches=0.03, dpi=300)
    plt.close(fig)
    log.info("Saved %s", out_path)
    return out_path


def fig_null_models(null_json: dict, out_dir: Path, observed: int = 6) -> Path:
    """Figure 5: Null model validation histograms and p-value summary."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import rcParams
    from matplotlib.lines import Line2D
    rcParams.update(NATURE_RCPARAMS)

    null_keys = ["shuffled_linkage", "random_embeddings", "shuffled_charts",
                 "random_graph", "random_pathways"]
    null_labels = ["Shuffled\nlinkage", "Random\nembeddings", "Shuffled\ncharts",
                   "Random\ngraph", "Random\npathways"]

    mm = 1 / 25.4
    fig, axes = plt.subplots(1, 2, figsize=(180 * mm, 65 * mm))

    # Panel a: Histograms
    ax = axes[0]
    for i, (key, label) in enumerate(zip(null_keys, null_labels)):
        data = null_json.get(key, {})
        counts = data.get("driver_counts", [0])
        y_offset = i * 0.18
        bins = np.arange(-0.5, max(counts) + 1.5, 1)
        hist, _ = np.histogram(counts, bins=bins)
        hist_norm = hist / hist.sum()
        centers = 0.5 * (bins[:-1] + bins[1:])
        ax.bar(centers, hist_norm + y_offset, width=0.8, bottom=0,
               alpha=0.6, color=COLORS["null"], edgecolor="white",
               linewidth=0.3)

    ax.axvline(observed, color=COLORS["observed"], linewidth=1.5,
               linestyle="--", zorder=10)
    ax.set_xlabel("Drivers recovered")
    ax.set_ylabel("Relative frequency (stacked)")
    ax.set_title("Null model distributions")
    legend_elements = [
        Line2D([0], [0], color=COLORS["observed"], linewidth=1.5,
               linestyle="--", label=f"Observed ({observed})"),
    ]
    ax.legend(handles=legend_elements, frameon=False, fontsize=5.5)
    _panel_label(ax, "a")

    # Panel b: p-value summary
    ax = axes[1]
    pvals = []
    labels = []
    for key, label in zip(null_keys, null_labels):
        data = null_json.get(key, {})
        p = data.get("p_value", 1.0)
        pvals.append(p)
        labels.append(label.replace("\n", " "))

    y_pos = range(len(pvals))
    log_p = [-np.log10(max(p, 1e-10)) for p in pvals]
    colors = [COLORS["observed"] if p < 0.05 else COLORS["null"]
              for p in pvals]
    ax.barh(y_pos, log_p, color=colors, edgecolor="white", linewidth=0.3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=6)
    ax.set_xlabel("$-\\log_{10}(p)$")
    ax.axvline(-np.log10(0.05), color="grey", linewidth=0.5, linestyle="--")
    ax.set_title("Null model p-values")
    _panel_label(ax, "b")

    fig.tight_layout()
    out_path = out_dir / "fig5_null_models.pdf"
    fig.savefig(str(out_path), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(str(out_path.with_suffix(".png")), bbox_inches="tight",
                pad_inches=0.03, dpi=300)
    plt.close(fig)
    log.info("Saved %s", out_path)
    return out_path


def fig_robustness(backbone_results: list[dict], out_dir: Path) -> Path:
    """Figure 7: Robustness across backbones (driver recovery bar chart)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import rcParams
    rcParams.update(NATURE_RCPARAMS)

    mm = 1 / 25.4
    fig, ax = plt.subplots(figsize=(180 * mm, 65 * mm))

    if backbone_results:
        names = [r.get("backbone", f"bb_{i}") for i, r in enumerate(backbone_results)]
        drivers = [r.get("n_drivers_recovered", r.get("n_drivers", 0))
                   for r in backbone_results]
        x = range(len(names))
        bars = ax.bar(x, drivers, color=COLORS["dinov2"], edgecolor="white",
                      linewidth=0.3)
        ax.set_xticks(x)
        ax.set_xticklabels(names, rotation=45, ha="right", fontsize=5.5)
        ax.set_ylabel("Drivers recovered (/6)")
        ax.set_ylim(0, 7)
        ax.axhline(6, color="grey", linewidth=0.4, linestyle="--", alpha=0.4)

        for i, (bar, d) in enumerate(zip(bars, drivers)):
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.1,
                    str(d), ha="center", va="bottom", fontsize=6)

    ax.set_title("Driver gene recovery across backbones")
    fig.tight_layout()
    out_path = out_dir / "fig7_robustness.pdf"
    fig.savefig(str(out_path), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(str(out_path.with_suffix(".png")), bbox_inches="tight",
                pad_inches=0.03, dpi=300)
    plt.close(fig)
    log.info("Saved %s", out_path)
    return out_path


def generate_all_figures(
    results_dir: str | Path,
    output_dir: str | Path,
) -> list[Path]:
    """Generate all manuscript figures from pre-computed results.

    Parameters
    ----------
    results_dir : path
        Directory containing atlas JSON results, null model JSON, etc.
    output_dir : path
        Directory to save generated figures.

    Returns
    -------
    list[Path]
        Paths to all generated figure files.
    """
    results_dir = Path(results_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    generated = []

    # Figure 1: Atlas overview
    atlas_candidates = sorted(results_dir.glob("atlas_*.json"))
    if atlas_candidates:
        atlas_json = json.load(open(atlas_candidates[0]))
        generated.append(fig_atlas_overview(atlas_json, output_dir))

    # Figure 3: Gene discovery
    if atlas_candidates:
        atlas_json = json.load(open(atlas_candidates[0]))
        generated.append(fig_gene_discovery(atlas_json, output_dir))

    # Figure 5: Null models
    null_candidates = sorted(results_dir.glob("null_models*.json"))
    if null_candidates:
        null_json = json.load(open(null_candidates[0]))
        real_data = null_json.get("real", {})
        observed = real_data.get("n_drivers", 6)
        generated.append(fig_null_models(null_json, output_dir, observed))

    # Figure 7: Robustness across backbones
    robustness_candidates = sorted(results_dir.glob("*robustness*.json")) + \
                            sorted(results_dir.glob("*backbone*.json"))
    if robustness_candidates:
        backbone_results = json.load(open(robustness_candidates[0]))
        if isinstance(backbone_results, list):
            generated.append(fig_robustness(backbone_results, output_dir))

    log.info("Generated %d figures in %s", len(generated), output_dir)
    return generated
