"""Render the two manuscript figures from the archived donor and ROC summaries."""

import argparse
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt


SCORES = (
    "SenMayo_Score",
    "Lipid_Perox_Score",
    "Metab_Fatty_acid_degradation",
    "Metab_Oxidative_phosphorylation",
)


def save_figure(fig, output_dir, name):
    fig.tight_layout()
    fig.savefig(output_dir / f"{name}.pdf")
    fig.savefig(output_dir / f"{name}.png", dpi=180)
    plt.close(fig)


def plot_donor_scores(scores, paired_tests, output_dir):
    fig, axes = plt.subplots(1, len(SCORES), figsize=(12, 3.5))
    for ax, score in zip(axes, SCORES):
        paired = scores.pivot(index="sample_id", columns="cell_type", values=score)
        paired = paired[["PT_Healthy", "PT_Injured"]]
        if paired.isna().any().any():
            raise ValueError(f"Incomplete donor pairs for {score}")
        test = paired_tests.loc[score]
        if len(paired) != test.n_donors:
            raise ValueError(f"Donor count differs from paired test for {score}")
        for healthy, injured in paired.itertuples(index=False, name=None):
            ax.plot([0, 1], [healthy, injured], "-o", alpha=0.65, linewidth=1)
        ax.set_xticks([0, 1], ["Healthy", "Injured"])
        ax.set_title(score.removeprefix("Metab_").replace("_", "\n"), fontsize=9)
        ax.set_ylabel("Donor mean score")
        ax.text(0.05, 0.95, f"{len(paired)} paired donors\nBH q={test.fdr:.4f}",
                transform=ax.transAxes, va="top", fontsize=8)
    save_figure(fig, output_dir, "Audit_Figure1_donor_scores")


def plot_roc(roc, output_dir):
    cohorts = roc.groupby("cohort", sort=False)
    fig, axes = plt.subplots(1, len(cohorts), figsize=(10, 4.6), squeeze=False)
    for ax, (cohort, data) in zip(axes[0], cohorts):
        positions = range(len(data))
        ax.errorbar(data.auc, positions,
                    xerr=[data.auc - data.ci_low, data.ci_high - data.auc],
                    fmt="o", capsize=3)
        ax.set_yticks(positions, data.gene)
        ax.axvline(0.5, color="gray", ls="--")
        ax.set_xlim(0, 1.03)
        ax.set_title(cohort)
        ax.set_xlabel("AUC (training-locked direction)\n"
                      "95% stratified bootstrap CI; 2,000 resamples")
    save_figure(fig, output_dir, "Audit_Figure2_ROC")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    repo = Path(__file__).resolve().parents[1]
    parser.add_argument("--tables-dir", type=Path, default=repo / "audit_20261209" / "tables",
                        help="Directory containing the donor means, paired tests, and ROC summaries.")
    parser.add_argument("--output-dir", type=Path, default=Path("rendered_figures"),
                        help="Destination for PDF and PNG files (default: ./rendered_figures).")
    args = parser.parse_args()
    scores = pd.read_csv(args.tables_dir / "discovery_donor_mean_scores.csv")
    paired_tests = pd.read_csv(args.tables_dir / "discovery_donor_paired_tests.csv", index_col="score")
    if not paired_tests.index.is_unique:
        raise ValueError("Expected one paired test per score")
    roc = pd.read_csv(args.tables_dir / "ROC_training_locked_direction.csv")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    plot_donor_scores(scores, paired_tests, args.output_dir)
    plot_roc(roc, args.output_dir)


if __name__ == "__main__":
    main()
