"""Targeted SG replication of Figure 1F's 16S genera.

Run: ~/miniconda3/envs/mipmlp_env/bin/python fig_1F_SG_genera16S.py
Reads existing inputs and writes plots and audits to 1F_SG_genera16S/.
Uses the existing SG loader, pairwise species intersection and sample filtering,
SAMBA representation, and miMic signed Mann–Whitney calculation. Only exact
mapped MetaPhlAn genus nodes are tested, without hierarchical or multiple-test correction.
The exclusion branches recompute the corresponding corrected 16S results.
"""
from pathlib import Path
import difflib
import json

import numpy as np
import pandas as pd
from samba.microbiome2matrix import otu22d
from fig_1E_SG import load_table, PROJECTS
from updated_miMic_test.miMic_test import calc_unique_corr, create_list_of_names
from fig_1F_16S import plt, Line2D, BLUE, RED, PALE, PROJECT_NAMES
from fig_1F_16S import run_analysis, exclude_escherichia, variant_suffix, sensitivity_root
from functools import partial

BASE = Path(__file__).resolve().parent
OUT = BASE / "1F_SG_genera16S"
ALPHA = 0.05
# Original 16S labels are retained for looking up the saved 16S tests.
# Map candidates from shotgun_names.tsv. A blank SG label keeps the original
# 16S target visible while leaving its SG result unavailable.
TARGETS = [
    ("Bariatricus", "Bariatricus", "shared_species_label"),
    ("Bariatricus", "Coprococcus", "shared_species_label"),
    ("CAG-217", "GGB3256", "shared_species_label"),
    ("Porcincola", "Porcincola", "shared_species_label"),
    ("Staphylococcus", "Staphylococcus", "shared_species_label"),
    ("DTU014", "GGB24949", "shared_species_label"),
    ("G11", "", "no_supported_match"),
    ("RUG762", "GGB25595", "shared_species_label"),
    ("Anaerofilum_74150", "Anaerofilum", "exploratory_taxid_only"),
    ("DTU012", "GGB25648", "shared_species_label"),
    ("Escherichia", "Escherichia", "shared_species_label"),
    ("Laedolimicola", "Clostridia_unclassified", "exploratory_unclassified_sg_label"),
    ("Onthomonas", "Eubacteriales_unclassified", "exploratory_unclassified_sg_label"),
    ("SFMI01", "GGB9762", "shared_species_label"),
    ("UBA5905", "GGB9540", "shared_species_label"),
]
target_genera = list(dict.fromkeys(genus for genus, _, _ in TARGETS))


def genus_keys(columns):
    return sorted({";".join(key.split(";")[:6]) for key in columns})


def main(log=False, no_escherichia=False):
    global OUT
    OUT = BASE / "1F_SG_genera16S"
    suffix = variant_suffix(no_escherichia, log)
    def output(name):
        path = Path(name)
        return OUT / f"{path.stem}{suffix}{path.suffix}"
    OUT.mkdir(exist_ok=True)
    removal_audit = []
    taxon_filter = partial(exclude_escherichia, audit=removal_audit) if no_escherichia else None
    tables = {(group, project): load_table(project, group, taxon_filter=taxon_filter)
              for group, projects in PROJECTS.items() for project in projects}
    if no_escherichia:
        pd.DataFrame(removal_audit).drop_duplicates().to_csv(output("removed_taxa.csv"), index=False)
    audit, results, sample_rows = [], [], []
    for (group, project), table in tables.items():
        keys = genus_keys(table.columns)
        names = {key.split(";")[-1][3:] for key in keys}
        for genus, sg_genus, mapping_status in TARGETS:
            exact = [key for key in keys if key.split(";")[-1] == "g__" + sg_genus] if sg_genus else []
            # Suggestions are string similarities only, never accepted aliases.
            candidates = difflib.get_close_matches(sg_genus, sorted(names), n=4, cutoff=0.45) if sg_genus and not exact else []
            audit.append(dict(project=project, group=group, genus=genus,
                              sg_genus=sg_genus, mapping_status=mapping_status,
                              status=("exact" if exact else "unmatched") if sg_genus else "no_selected_sg_mapping",
                              taxonomy_keys=" | ".join(exact),
                              unverified_similar_names=" | ".join(candidates) if not exact else ""))
    for control in PROJECTS["Control"]:
        for pregnant in PROJECTS["Pregnant"]:
            a, b = tables["Control", control], tables["Pregnant", pregnant]
            shared = sorted(set(a.columns) & set(b.columns))
            processed = pd.concat([a[shared], b[shared]])
            processed = processed.loc[:, (processed > 0).any(axis=0)]
            processed = processed.loc[processed.sum(axis=1) > 0]
            tags = pd.DataFrame({"Tag": [0 if i.startswith("Control_") else 1
                                         for i in processed.index]}, index=processed.index)
            if not processed.index.is_unique or tags.Tag.nunique() != 2:
                raise ValueError("Invalid pairwise sample groups")
            label = f"{control} vs {pregnant}"
            sample_rows.append(dict(comparison=label, control_samples=int(tags.Tag.eq(0).sum()),
                                    pregnant_samples=int(tags.Tag.eq(1).sum()),
                                    shared_species=len(shared), retained_species=processed.shape[1]))
            # Exact existing SAMBA transform: genus values average immediate
            # species children. No target-only renormalization or genus sums.
            if log:
                processed = np.log(processed + 1e-6)
            imgs, names = otu22d(processed, save=False, with_names=True)
            names = pd.DataFrame(names)
            nodes = sorted({v for v in names.to_numpy().ravel()
                            if isinstance(v, str) and len(v.split(";")) == 6})
            for genus, sg_genus, mapping_status in TARGETS:
                matches = [v for v in nodes if v.split(";")[-1] == sg_genus] if sg_genus else []
                if len(matches) > 1:
                    raise ValueError(f"Ambiguous MetaPhlAn genus {sg_genus}: {matches}")
                row = dict(genus=genus, sg_genus=sg_genus, mapping_status=mapping_status,
                           comparison=label, control_project=control, pregnancy_project=pregnant,
                           status=("excluded_by_sensitivity" if no_escherichia and sg_genus == "Escherichia" else
                                   "unmatched_in_pair" if sg_genus else "no_selected_sg_mapping"),
                           taxonomy_key="", p_raw=np.nan, scc=np.nan, significant=False)
                if matches:
                    key = matches[0]
                    _, _, score, p = calc_unique_corr(names, key, imgs, tags, eval="man")
                    if not np.isfinite([score, p]).all():
                        raise ValueError(f"Nonfinite test: {label}, {sg_genus}")
                    row.update(status="tested", taxonomy_key=create_list_of_names([key])[0],
                               p_raw=p, scc=score, significant=bool(p < ALPHA))
                results.append(row)
    sg = pd.DataFrame(results)
    pd.DataFrame(audit).to_csv(output("taxonomy_matching.csv"), index=False)
    pd.DataFrame(sample_rows).to_csv(output("sample_summary.csv"), index=False)
    sg.to_csv(output("SG_target_results.csv"), index=False)

    original = []
    root = (sensitivity_root("16S", ALPHA, log) if no_escherichia else
            BASE / ("1E_16S_log/pairs_p0.05" if log else "1E_16S/pairs_p0.05"))
    for pair in pd.read_csv(root / "comparison_summary.csv").itertuples():
        if pair.status != "complete":
            raise ValueError("Incomplete original 16S comparison")
        folder = root / f"{pair.control_project}_Control_VS_{pair.pregnancy_project}_Pregnant"
        frame = pd.read_csv(folder / "df_corrs.csv", index_col=0)
        for genus in target_genera:
            hits = frame.loc[frame.index.str.split(";").str[-1] == "g__" + genus]
            if len(hits) > 1:
                raise ValueError(f"Ambiguous original 16S genus: {genus}")
            original.append(dict(genus=genus,
                                 comparison=f"{pair.control_project} vs {pair.pregnancy_project}",
                                 taxonomy_key=hits.index[0] if len(hits) else "",
                                 p_saved=hits.p.iloc[0] if len(hits) else np.nan,
                                 scc=hits.scc.iloc[0] if len(hits) else np.nan,
                                 significant=bool(len(hits) and hits.p.iloc[0] < ALPHA)))
    s16 = pd.DataFrame(original)
    s16.to_csv(output("original_16S_target_results.csv"), index=False)
    summary = []
    for genus, sg_genus, mapping_status in TARGETS:
        row = dict(genus=genus, sg_genus=sg_genus, mapping_status=mapping_status)
        sg_subset = sg.loc[sg.genus.eq(genus) & sg.sg_genus.eq(sg_genus)]
        s16_subset = s16.loc[s16.genus.eq(genus)]
        for kind, subset in [("SG", sg_subset), ("16S", s16_subset)]:
            sig = subset.loc[subset.significant]
            row.update({f"{kind}_available_pairs": int(subset.scc.notna().sum()),
                        f"{kind}_significant_pairs": len(sig),
                        f"{kind}_positive_significant_pairs": int(sig.scc.gt(0).sum()),
                        f"{kind}_negative_significant_pairs": int(sig.scc.lt(0).sum())})
        x = set(np.sign(sg_subset.loc[sg_subset.significant, "scc"]))
        y = set(np.sign(s16_subset.loc[s16_subset.significant, "scc"]))
        row["significant_direction_comparison"] = (
            "no selected SG mapping" if not sg_genus else
            "SG genus unavailable in all pairs" if not row["SG_available_pairs"] else
            "no significant SG result" if not x else
            "no significant 16S result" if not y else
            "concordant" if len(x) == len(y) == 1 and x == y else
            "opposite" if len(x) == len(y) == 1 else "mixed directions")
        summary.append(row)
    summary = pd.DataFrame(summary)
    summary.to_csv(output("SG_vs_16S_summary.csv"), index=False)
    plot(sg, log=log, no_escherichia=no_escherichia)
    no_mapping = summary.loc[summary.sg_genus.eq(""), "genus"].tolist()
    unmatched = summary.loc[summary.sg_genus.ne("") & summary.SG_available_pairs.eq(0),
                            "sg_genus"].tolist()
    notes = dict(alpha=ALPHA, SG_p_values="raw; no multiple-testing correction",
                 original_16S_p_values=("recomputed from log-transformed abundances, corrected; not directly equivalent to raw SG p-values" if log else "saved, corrected; not directly equivalent to raw SG p-values"),
                 matching="Test exact MetaPhlAn nodes selected from shotgun_names.tsv. 16S labels are used for saved 16S results.",
                 exploratory_candidates={
                     "Anaerofilum_74150": "Anaerofilum; TaxID-only evidence",
                     "Laedolimicola": "Clostridia_unclassified; unresolved SG genus label",
                     "Onthomonas": "Eubacteriales_unclassified (unresolved SG genus label)",
                 },
                 excluded_candidates={
                     "Staphylococcus": ["Pseudoclavibacter (TaxID-only)"],
                     "Escherichia": ["Arthrobacter (TaxID-only)", "Streptomyces (TaxID-only)"],
                 },
                 separate_candidates="The two Bariatricus candidates use separate SG tests and share the same saved 16S results.",
                 targets_without_selected_sg_mapping=no_mapping, unmatched_SG_genera=unmatched,
                 coefficient="Original miMic scc = U_pregnant - n_control*n_pregnant/2 + 0.5; positive generally indicates higher SAMBA genus values in pregnancy. The +0.5 offset is retained, including ties; this is not a standardized effect size.",
                 comparison="Independent cohorts; direction comparison summarizes significant pairs, not paired cross-platform samples.")
    if no_escherichia:
        notes["excluded_genus"] = "Escherichia; all exact genus-rank descendants removed before normalization"
    if log:
        notes["abundance_transform"] = "ln(relative abundance + 1e-6), applied after pairwise filtering and before SAMBA"
    (output("analysis_notes.json")).write_text(json.dumps(notes, indent=2) + "\n")
    print(summary.to_string(index=False))
    print("16S targets without a selected SG mapping:", ", ".join(no_mapping))
    print("Mapped SG genera unavailable in all pairs:", ", ".join(unmatched))
    print("Outputs:", OUT)


def plot(sg, log=False, no_escherichia=False):
    labels = sg.comparison.drop_duplicates().tolist()
    fig = plt.figure(figsize=(15, 8))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 3], width_ratios=[6, 1], hspace=.08, wspace=.08)
    matrix = fig.add_subplot(grid[1, 0])
    top = fig.add_subplot(grid[0, 0], sharex=matrix)
    right = fig.add_subplot(grid[1, 1], sharey=matrix)
    target_index = pd.MultiIndex.from_tuples([(genus, sg_genus) for genus, sg_genus, _ in TARGETS],
                                             names=["genus", "sg_genus"])
    x_positions = np.arange(len(target_index))
    y_positions = np.arange(len(labels))
    counts = sg.groupby(["genus", "sg_genus"]).significant.sum().reindex(target_index)
    bars = top.bar(x_positions, counts, color="#bba3ff")
    top.bar_label(bars, padding=2)
    top.set(ylabel="Significant SG pairs", ylim=(0, len(labels) + 1), yticks=range(len(labels) + 1))
    top.tick_params(axis="x", labelbottom=False, bottom=False)
    totals = sg.groupby("comparison", sort=False).significant.sum().reindex(labels)
    bars = right.barh(y_positions, totals, color="#bba3ff")
    right.bar_label(bars, padding=3)
    right.set(xlim=(0, max(1, totals.max() + 1)), xlabel="Significant\nSG tests")
    right.tick_params(axis="y", labelleft=False, left=False)
    for i, label in enumerate(labels):
        subset = sg.loc[sg.comparison.eq(label)].set_index(["genus", "sg_genus"]).reindex(target_index)
        scale = subset.loc[subset.significant, "scc"].abs().max()
        for j, r in enumerate(subset.itertuples()):
            if r.status != "tested":
                matrix.scatter(j, i, marker="x", color="#777777", s=35)
            else:
                size = (5 + 9 * abs(r.scc) / scale) ** 2 if r.significant else 20
                matrix.scatter(j, i, s=size, color=(BLUE if r.scc > 0 else RED) if r.significant else PALE,
                               edgecolors="black", linewidths=.4)
    matrix.set(xticks=x_positions, yticks=y_positions,
               xlim=(-.5, len(target_index) - .5), ylim=(len(labels) - .5, -.5))
    display_names = []
    for genus, sg_genus, mapping_status in TARGETS:
        name = f"{genus} → {sg_genus or 'No SG mapping'}"
        if mapping_status.startswith("exploratory_"):
            name += " *"
        display_names.append(name)
    matrix.set_xticklabels(display_names, rotation=60, ha="right", fontsize=9)
    matrix.set_yticklabels([" vs ".join(PROJECT_NAMES[p] for p in label.split(" vs ")) for label in labels])
    for ax in [matrix, top, right]:
        for spine in ax.spines.values():
            spine.set_visible(False)
    handles = [Line2D([], [], marker=marker, linestyle="", color=color, label=label)
               for marker, color, label in [("o", BLUE, "Positive scc, raw p < 0.05"),
                    ("o", RED, "Negative scc, raw p < 0.05"), ("o", PALE, "Tested, p ≥ 0.05"),
                    ("x", "#777777", "Unmatched / unavailable")]]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(.6, .96))
    fig.suptitle("Figure 1F — SG tests for mapped 16S targets; raw p < 0.05"
                 + (" (without Escherichia)" if no_escherichia else "")
                 + (" (log-transformed abundances)" if log else ""))
    fig.text(.5, .015,
             "* Exploratory match (TaxID-only or unresolved SG genus).\n"
             + "Dot size: |signed scc|"
             + " relative to the largest significant target score in each SG pair.",
             ha="center")
    fig.subplots_adjust(left=.23, bottom=.43, top=.83, right=.96)
    for extension in ["png", "pdf"]:
        fig.savefig(OUT / f"fig_1F_SG_genera16S{variant_suffix(no_escherichia, log)}.{extension}", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--log-only", action="store_true")
    parser.add_argument("--sensitivity-only", action="store_true")
    args = parser.parse_args()
    if not args.sensitivity_only:
        if not args.log_only:
            main()
        run_analysis("16S", BASE / "1E_16S_log/pairs_p0.05", log=True)
        main(log=True)
    for log in (False, True):
        if args.log_only and not log:
            continue
        run_analysis("16S", sensitivity_root("16S", ALPHA, log), log=log, no_escherichia=True)
        main(log=log, no_escherichia=True)
