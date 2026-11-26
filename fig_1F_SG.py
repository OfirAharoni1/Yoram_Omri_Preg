"""Figure 1F: saved SG species results, excluding strains and pooled analyses.

Run with mipmlp_env: python fig_1F_SG.py
Runs the existing 1E_SG pairwise analysis on original, log-transformed,
and Escherichia-excluded inputs; uses terminal s__ identifiers, p < 0.01
and signed scc.
Retains species significant in all four pairwise comparisons.
Shared plotting/read-only loading logic lives in fig_1F_16S.py.
Outputs PNG/PDF and saved-score audit CSVs in 1F_SG/figure_plots/.
"""
from fig_1F_16S import run_figures


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--log-only", action="store_true")
    parser.add_argument("--sensitivity-only", action="store_true")
    args = parser.parse_args()
    run_figures(kind="SG", alpha=0.01, rank="s", min_pairs=4, log_only=args.log_only, sensitivity_only=args.sensitivity_only)
