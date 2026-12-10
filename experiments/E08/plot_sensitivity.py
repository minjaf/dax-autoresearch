"""Render the pairwise Nr0b1 contrast ranges from globin_sensitivity.py."""
import argparse
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


COHORTS = {"manual_Sertoli": "Manual Sertoli", "custom_Sertoli": "Custom Sertoli",
           "manual_early_Sertoli": "Manual early Sertoli"}
CUTOFFS = [5, 7.5, 10, 15, 20, None]


def plot(source, target):
    with open(source) as handle:
        data = {(r["cohort"], None if r["cutoff_pct"] == "none" else float(r["cutoff_pct"])): r
                for r in csv.DictReader(handle, delimiter="\t")}
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "DAX-E08",
                         "axes.spines.right": False, "axes.spines.top": False, "font.size": 10})
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(9.5, 3.8))
    for ax, (name, title) in zip(axes, COHORTS.items()):
        ax.axhline(0, linewidth=0.8, color="#34434e")
        for i, cutoff in enumerate(CUTOFFS):
            row = data[name, cutoff]
            if row["accepted"].lower() != "true":
                ax.axvspan(i - .5, i + .5, color="#e9edef", lw=0, zorder=0)
                continue
            lo, hi = float(row["min_difference"]), float(row["max_difference"])
            color = "#146f75" if hi < 0 else "#8d4e26"
            ax.vlines(i, lo, hi, lw=2.2, color=color)
            ax.hlines([lo, hi], i - .12, i + .12, lw=2, color=color)
        ax.set_title(title, loc="left", fontsize=12)
        ax.set_xticks(range(len(CUTOFFS)), ["5", "7.5", "10", "15", "20", "None"])
        ax.set_xlim(-.5, 5.5)
        ax.set_yticks([-.08, -.06, -.04, -.02, 0, .02])
        ax.set_ylim(-.08, .035)
        ax.spines["left"].set_color("#adb7bd")
        ax.spines["bottom"].set_color("#adb7bd")
    axes[0].set_ylabel("Matched Nr0b1 difference\n(deletion − control, CP10k)")
    fig.subplots_adjust(left=.115, right=.98, top=.79, bottom=.25, wspace=.18)
    fig.suptitle("Sertoli Nr0b1 across globin cutoffs", x=.115, y=.98, ha="left", fontsize=16)
    fig.text(.55, .13, "Maximum globin fraction per cell (%)", ha="center")
    fig.text(.115, .025, "Bars span the four deletion–control mouse pairs. Shading indicates insufficient shared cells.",
             fontsize=9, color="#495760")
    fig.savefig(target, metadata={"Date": None}, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", help="summary.tsv produced by globin_sensitivity.py")
    parser.add_argument("figure", help="Output SVG path")
    args = parser.parse_args()
    plot(args.summary, args.figure)
