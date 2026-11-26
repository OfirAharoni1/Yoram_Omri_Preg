"""Figure 1F: pairwise 16S genus analysis and sensitivity plots.

Run with mipmlp_env: python fig_1F_16S.py
Layout adapted from https://github.com/louzounlab/PPM-Across-Cohorts/blob/master/
src/plotting/overlap_plot.py (top counts, signed dots, right total counts).
Only identifiers ending at the requested rank are used. Full taxonomy paths
and database suffixes are preserved; species are never collapsed into genera.
The p column includes the existing miMic analysis's corrections.
Colors use only the sign of saved scc, never a new abundance comparison.
For eval="man", calc_unique_corr defines scc = U1 - n0*n1/2 + 0.5,
with U1 = n0*n1 + n0*(n0+1)/2 - R0 and R0 the Control rank sum.
Both pairwise drivers use Control=0 and Pregnant=1. This saved score is
sample-size-dependent, not a standardized effect size or correlation.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
MIN_PAIRS = 3
BLUE, RED, PALE = "#0f60f7", "#db1435", "#E6E6FA"
PROJECT_NAMES = {
    "PRJNA1247940": "P_1_WGS",
    "ERP020710": "P_2_WGS",
    "PRJNA1254708": "P_1_16S",
    "PRJEB58050": "P_2_16S",
    "PRJEB37731": "C_1_WGS",
    "PRJNA48479": "C_2_WGS",
    "PRJNA669650": "C_1_16S",
    "PRJNA388263": "C_2_16S",
    "PRJNA545251": "C_3_16S",
}


def variant_suffix(no_escherichia=False, log=False):
    return ("_no_escherichia" if no_escherichia else "") + ("_log" if log else "")


def exclude_escherichia(frame, project, group, audit=None):
    """Remove complete paths with an exact Escherichia genus node before normalization."""
    matches = [col for col in frame.columns
               if "g__Escherichia" in (part.strip() for part in col.replace(",", ";").split(";"))]
    filtered = frame.loc[:, ~frame.columns.isin(matches)].copy()
    if any("g__Escherichia" in (part.strip() for part in col.replace(",", ";").split(";"))
           for col in filtered.columns):
        raise ValueError(f"Escherichia descendants remain in {project}")
    if audit is not None:
        audit.extend(dict(project=project, group=group, taxonomy_key=key)
                     for key in (matches or [""]))
    print(f"{project}: excluded {len(matches)} Escherichia taxonomy paths")
    return filtered


def sensitivity_root(kind, alpha, log=False):
    return BASE_DIR / f"1E_{kind}" / f"pairs_p{alpha:g}{variant_suffix(True, log)}"


def load_results(kind, alpha, rank, min_pairs=MIN_PAIRS, log=False, root=None, no_escherichia=False):
    """Read final saved results, keeping one full taxon identifier per pair."""
    root = Path(root) if root is not None else BASE_DIR / f"1E_{kind}{'_log' if log else ''}" / f"pairs_p{alpha:g}"
    summary = pd.read_csv(root / "comparison_summary.csv")
    summary = summary.loc[~summary.astype(str).apply(
        lambda col: col.str.contains("POOLED", case=False)).any(axis=1)]
    if summary.empty or not summary.status.eq("complete").all():
        raise ValueError(f"Missing or incomplete pairwise results: {root}")
    if not summary.alpha.eq(alpha).all():
        raise ValueError(f"Unexpected significance thresholds: {root}")
    rows, labels = [], []
    for pair in summary.itertuples():
        label = f"{pair.control_project} vs {pair.pregnancy_project}"
        labels.append(label)
        folder = root / f"{pair.control_project}_Control_VS_{pair.pregnancy_project}_Pregnant"
        tags = pd.read_csv(folder / "tag.csv", index_col=0)
        control = tags.index.str.startswith(f"Control_{pair.control_project}_")
        pregnant = tags.index.str.startswith(f"Pregnant_{pair.pregnancy_project}_")
        if (not control.any() or not pregnant.any() or not (control | pregnant).all()
                or not tags.loc[control, "Tag"].eq(0).all()
                or not tags.loc[pregnant, "Tag"].eq(1).all()):
            raise ValueError(f"Inconsistent coefficient group orientation: {folder}")
        frame = pd.read_csv(folder / "df_corrs.csv", index_col=0)
        if not frame.index.is_unique:
            raise ValueError(f"Duplicate taxonomy identifiers: {folder}")
        # Require the terminal rank; do not inherit significance from descendants.
        frame = frame.loc[frame.index.str.split(";").str[-1].str.startswith(rank + "__")]
        frame = frame.loc[frame.p < alpha, ["p", "scc"]].copy()
        if not np.isfinite(frame.to_numpy()).all() or frame.scc.eq(0).any():
            raise ValueError(f"Missing or ambiguous saved direction: {folder}")
        frame.index.name = "taxonomy_key"
        frame["comparison"] = label
        rows.append(frame.reset_index())
    if len(set(labels)) != len(labels):
        raise ValueError("Duplicate pairwise comparisons in summary")
    results = pd.concat(rows, ignore_index=True)
    counts = results.groupby("taxonomy_key").comparison.nunique()
    selected = sorted(counts[counts >= min_pairs].index,
                      key=lambda key: (-counts[key], key.split(";")[-1], key))
    if not selected and not (log or no_escherichia):
        raise ValueError(f"No {rank} taxa significant in at least {min_pairs} pairs")
    scores = results.pivot(index="comparison", columns="taxonomy_key", values="scc")
    scores = scores.reindex(index=labels, columns=selected)
    totals = results.groupby("comparison").taxonomy_key.nunique().reindex(labels, fill_value=0)
    return results, scores, counts.reindex(selected), totals


def create_figure(kind="16S", alpha=0.05, rank="g", min_pairs=MIN_PAIRS, log=False, root=None, no_escherichia=False):
    """Plot saved scores; dot magnitudes normalized within each displayed row."""
    results, scores, counts, totals = load_results(kind, alpha, rank, min_pairs=min_pairs, log=log, root=root, no_escherichia=no_escherichia)
    nrows, ncols = scores.shape
    names = [key.split(";")[-1][3:] for key in scores.columns]
    if len(set(names)) != len(names):
        raise ValueError("Ambiguous display names across full taxonomy paths")
    rank_label = "genera" if rank == "g" else "species"
    fig = plt.figure(figsize=(max(12, ncols * 0.40 + 6), max(7, nrows * 0.65 + 5)))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 3], width_ratios=[5, 1.2],
                            hspace=0.08, wspace=0.08)
    matrix = fig.add_subplot(grid[1, 0])
    top = fig.add_subplot(grid[0, 0], sharex=matrix)
    right = fig.add_subplot(grid[1, 1], sharey=matrix)
    x, y = np.arange(ncols), np.arange(nrows)
    bars = top.bar(x, counts.to_numpy(), color="#bba3ff", width=0.7)
    top.bar_label(bars, fontsize=8, padding=2)
    top.set_ylabel("Significant pairs")
    top.set_ylim(0, max(counts.max() + 1, 4) if len(counts) else 4)
    top.yaxis.set_major_locator(MaxNLocator(integer=True))
    top.tick_params(axis="x", bottom=False, labelbottom=False)
    bars = right.barh(y, totals.to_numpy(), color="#bba3ff", height=0.65)
    right.bar_label(bars, fontsize=9, padding=3)
    right.set_xlim(0, max(totals.max() * 1.25, 1))
    right.set_xlabel(f"All significant\n{rank_label}")
    right.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=3))
    right.tick_params(axis="y", left=False, labelleft=False)
    for row_index, (_, row) in enumerate(scores.iterrows()):
        values = row.to_numpy(dtype=float)
        significant = np.isfinite(values)
        matrix.scatter(x, np.full(ncols, row_index), s=20, color=PALE,
                       edgecolors="#bbbbbb", linewidths=0.4)
        scale = np.abs(values[significant]).max() if significant.any() else 1
        # As in overlap_plot.py, magnitude is relative within each displayed pair.
        diameters = 5 + 9 * np.abs(values[significant]) / scale
        matrix.scatter(x[significant], np.full(significant.sum(), row_index),
                       s=diameters ** 2,
                       c=np.where(values[significant] > 0, BLUE, RED),
                       edgecolors="black", linewidths=0.4)
    matrix.set_xlim(-0.5, ncols - 0.5)
    if not ncols:
        matrix.set_xlim(-0.5, 0.5)
        matrix.text(0.5, 0.5, "No taxa meet the pair threshold",
                    transform=matrix.transAxes, ha="center", va="center")
    matrix.set_ylim(nrows - 0.5, -0.5)
    matrix.set_xticks(x, names, rotation=65, ha="right", fontsize=8)
    pair_labels = [" vs ".join(PROJECT_NAMES[project] for project in label.split(" vs "))
                   for label in scores.index]
    matrix.set_yticks(y, pair_labels, fontsize=9)
    matrix.tick_params(length=0)
    for ax in (top, matrix, right):
        for spine in ax.spines.values():
            spine.set_visible(False)
    legend = [Line2D([], [], marker="o", linestyle="", color=color, label=label)
              for color, label in [(BLUE, "Positive coefficient (scc > 0)"),
                                   (RED, "Negative coefficient (scc < 0)"),
                                   (PALE, "Not significant in saved results")]]
    fig.legend(handles=legend, loc="upper center", ncol=3, frameon=False,
               bbox_to_anchor=(0.58, 0.96))
    fig.suptitle(f"Figure 1F — {kind}: {rank_label} significant in ≥{min_pairs} pairs"
                 + (" (without Escherichia)" if no_escherichia else "")
                 + (" (log-transformed abundances)" if log else ""), y=0.995)
    fig.text(0.5, 0.01, "Dot size: |saved scc|"
             + " relative to the largest displayed score in each pair. "
             "Pale includes taxa without a saved significant result.", ha="center", fontsize=8)
    fig.subplots_adjust(left=0.25 if ncols < 30 else 0.16, bottom=0.38, top=0.87, right=0.98)
    out = BASE_DIR / f"1F_{kind}" / "figure_plots"
    out.mkdir(parents=True, exist_ok=True)
    suffix = variant_suffix(no_escherichia, log)
    stem = out / f"fig_1F_{kind}{suffix}"
    for extension in ("png", "pdf"):
        fig.savefig(stem.with_suffix(f".{extension}"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    # Retain exact saved values for auditing; missing matrix entries stay missing.
    scores.to_csv(out / f"selected_taxa_scc{suffix}.csv")
    results.to_csv(out / f"all_significant_taxa{suffix}.csv", index=False)
    counts.rename("significant_pairs").to_csv(out / f"selected_taxa_counts{suffix}.csv")
    totals.rename("significant_taxa").to_csv(out / f"comparison_totals{suffix}.csv")
    print(f"{kind}: {ncols} {rank_label}, {nrows} pairs; PNG/PDF saved to {out}")


def run_analysis(kind, output_root, log=False, no_escherichia=False):
    """Run the existing pairwise analysis, optionally transforming its input."""
    from functools import partial
    from mimic_pairwise import run_pairwise
    if kind == "16S":
        import fig_1E_16S as source
    elif kind == "SG":
        import fig_1E_SG as source
    else:
        raise ValueError(kind)
    transform = (lambda frame: np.log(frame + 1e-6)) if log else None
    audit = []
    taxon_filter = partial(exclude_escherichia, audit=audit) if no_escherichia else None
    compare = partial(source.run_comparison, transform=transform, plot=False, taxon_filter=taxon_filter)
    run_pairwise(compare, source.PROJECTS, Path(output_root), source.ALPHA, plot=False)
    if no_escherichia:
        out = BASE_DIR / f"1F_{kind}" / "figure_plots"
        out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(audit).drop_duplicates().to_csv(
            out / f"removed_taxa{variant_suffix(True, log)}.csv", index=False)


def run_figures(kind="16S", alpha=0.05, rank="g", min_pairs=MIN_PAIRS, log_only=False, sensitivity_only=False):
    import tempfile
    if not sensitivity_only:
        if not log_only:
            with tempfile.TemporaryDirectory(prefix="fig_1F_original_") as root:
                run_analysis(kind, root)
                create_figure(kind, alpha, rank, min_pairs, root=root)
        root = BASE_DIR / f"1E_{kind}_log" / f"pairs_p{alpha:g}"
        run_analysis(kind, root, log=True)
        create_figure(kind, alpha, rank, min_pairs, log=True, root=root)
    for log in (False, True):
        if log_only and not log:
            continue
        root = sensitivity_root(kind, alpha, log)
        run_analysis(kind, root, log=log, no_escherichia=True)
        create_figure(kind, alpha, rank, min_pairs, log=log, root=root, no_escherichia=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--log-only", action="store_true")
    parser.add_argument("--sensitivity-only", action="store_true")
    args = parser.parse_args()
    run_figures(log_only=args.log_only, sensitivity_only=args.sensitivity_only)
