"""Create the final, publication-style NR1H4/FXR project overview figure."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch


ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "figures" / "fig_project_pipeline_overview.png"


def add_box(ax, x, y, width, height, heading, lines, face, edge):
    patch = FancyBboxPatch(
        (x, y), width, height,
        boxstyle="round,pad=0.025,rounding_size=0.18",
        linewidth=1.8, edgecolor=edge, facecolor=face, zorder=2,
    )
    ax.add_patch(patch)
    ax.text(
        x + width / 2, y + height - 0.42, heading,
        ha="center", va="center", fontsize=15.2, fontweight="bold",
        color="#16324F", zorder=3,
    )
    ax.text(
        x + width / 2, y + height / 2 - 0.17, "\n".join(lines),
        ha="center", va="center", fontsize=12.2, linespacing=1.55,
        color="#263746", zorder=3,
    )


def arrow(ax, points, color="#627789", linewidth=1.9, mutation_scale=17):
    for start, end in zip(points[:-2], points[1:-1]):
        ax.plot(
            [start[0], end[0]], [start[1], end[1]],
            color=color, linewidth=linewidth, solid_capstyle="round", zorder=1,
        )
    ax.add_patch(FancyArrowPatch(
        points[-2], points[-1], arrowstyle="-|>", mutation_scale=mutation_scale,
        linewidth=linewidth, color=color, shrinkA=0, shrinkB=0, zorder=1,
    ))


def main():
    fig, ax = plt.subplots(figsize=(18, 12), facecolor="white")
    ax.set_facecolor("white")
    ax.set_xlim(0, 18)
    ax.set_ylim(0, 12)
    ax.axis("off")

    fig.text(
        0.5, 0.955,
        "NR1H4/FXR VIRTUAL SCREENING & DE NOVO DESIGN PIPELINE",
        ha="center", va="center", fontsize=22, fontweight="bold", color="#18334D",
    )
    fig.text(
        0.5, 0.918,
        "Multi-source compound curation, predictive screening, structure-based docking, and chemical space expansion for MASH",
        ha="center", va="center", fontsize=12.7, color="#536777",
    )

    top_y, top_h, top_w = 8.45, 2.45, 5.25
    top_x = [0.45, 6.375, 12.30]
    palette = ("#EEF5FA", "#EAF4F1", "#F0F2FA")
    edges = ("#477A9E", "#4D8A75", "#6678A4")

    add_box(ax, top_x[0], top_y, top_w, top_h, "1 TARGET & COMPOUND POOL", [
        "NR1H4 / FXR (MASH; bile acid signaling)",
        "PDB 6HL1 (CDCA + NCoA-2; structural fit)",
        "ChEMBL + COCONUT + ZINC20: 3,708,102 records",
        "Track B: LeaderPicker clustering (max 2 / cluster)",
    ], palette[0], edges[0])
    add_box(ax, top_x[1], top_y, top_w, top_h, "2 PREDICTIVE SCREENING", [
        "Scaffold-split activity models (0 test overlap)",
        "ADMET-AI filters: DILI, hERG, AMES, ClinTox,",
        "HIA, Bioavailability, CYP3A4",
        "Solubility & logP: comparison only (unfiltered)",
    ], palette[1], edges[1])
    add_box(ax, top_x[2], top_y, top_w, top_h, "3 GNINA DOCKING & RANKING", [
        "JN3 redocking check: ~1.58 Å RMSD (pose check)",
        "Vina (kcal/mol) · CNNaffinity (pK) · CNNscore (0–1)",
        "Rank: 0.40 Activity percentile +",
        "0.20 inverse DILI percentile +",
        "0.40 inverse Vina affinity percentile",
        "CNNscore kept separate as pose reference",
    ], palette[2], edges[2])

    # Main screening flow.
    arrow(ax, [(top_x[0] + top_w + 0.10, top_y + top_h / 2),
               (top_x[1] - 0.10, top_y + top_h / 2)])
    arrow(ax, [(top_x[1] + top_w + 0.10, top_y + top_h / 2),
               (top_x[2] - 0.10, top_y + top_h / 2)])

    mid_x, mid_y, mid_w, mid_h = 3.40, 4.60, 11.20, 2.55
    add_box(ax, mid_x, mid_y, mid_w, mid_h, "4 DE NOVO SPACE EXPANSION (REINVENT)", [
        "1,200 generated → 382 QC-passed structures",
        "Novel Murcko scaffolds: 84 / 103 (81.6%)",
        "vs. screening representative set",
        "Downstream ADMET & GNINA evaluation",
    ], "#F5F0FA", "#8565A6")

    # Parallel inputs converge above the centered REINVENT box without crossing.
    arrow(ax, [(top_x[1] + top_w / 2, top_y - 0.05),
               (top_x[1] + top_w / 2, mid_y + mid_h + 0.12)])
    branch_x = 11.65
    branch_y = mid_y + mid_h + 0.37
    arrow(ax, [(top_x[2] + top_w / 2, top_y - 0.05),
               (top_x[2] + top_w / 2, branch_y),
               (branch_x, branch_y),
               (branch_x, mid_y + mid_h + 0.05)])

    bottom_x, bottom_y, bottom_w, bottom_h = 3.40, 0.75, 11.20, 2.75
    add_box(ax, bottom_x, bottom_y, bottom_w, bottom_h, "5 CONCLUSION & OUTLOOK", [
        "Heuristic-ranked candidates with dual-score docking",
        "Expanded scaffold diversity beyond screened pool",
        "Experimental validation needed for binding & efficacy",
        "Clinical context: FXR agonist limits in MASH",
    ], "#EFF6F5", "#4D8A83")
    arrow(ax, [(mid_x + mid_w / 2, mid_y - 0.05),
               (mid_x + mid_w / 2, bottom_y + bottom_h + 0.08)])

    fig.subplots_adjust(left=0.025, right=0.975, top=0.88, bottom=0.055)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)
    print(OUTPUT)


if __name__ == "__main__":
    main()
