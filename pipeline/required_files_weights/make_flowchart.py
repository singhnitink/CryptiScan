#!/usr/bin/env python3
"""
make_flowchart.py -- Figure 1 for the CryptiScan manuscript.

Twelve stages in three bands, numbered cards under a coloured band header
per phase. Writes PDF for LaTeX and PNG for slides.

The figure is drawn at the width it is printed at, so a point set here is a
point on the page and the smallest label can be held to the 12 pt house
minimum. That budget is what sets the layout. Twelve cards across a 522 pt
text block leave about 115 pt each, which at 12 pt is seventeen characters a
line, so the per-card METHOD and OUTPUT rows of the earlier version cannot
be set legibly and have moved into the caption. They were the smallest type
in the figure, printing at 2.9 pt once the drawing was scaled to the column.

    python3 make_flowchart.py [--outdir Figs] [--width-pt 522]
"""

import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

# --- palette -----------------------------------------------------------
# One accent per band, all from the same hue family as the original figure
# so the three phases read as one system rather than three charts.
ACCENT = ["#8C1D3F", "#1F5673", "#2F6B3C"]
TINT = ["#FBEFF3", "#EDF4F8", "#EEF5EF"]
INK = "#16181D"
SUB = "#5C6370"
EDGE = "#D9DCE1"
SURF = "#FFFFFF"

mpl.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "savefig.bbox": "tight", "savefig.pad_inches": 0.04,
})

# The twelve stages, worded to match Figure 1 of the manuscript. Two entries
# differ deliberately from the figure as first published, because the figure
# described behavior the pipeline does not have:
#
#   Stage 3 said "verify residues and backbone". No backbone-continuity check
#   existed. Breaks are now detected and reported, never repaired, so the card
#   says what actually happens.
#   Stage 6 said "under restraints", which is not the mechanism. PDBFixer
#   and OpenMM hold every other atom at zero mass and anneal the new side
#   chain, so the card says that instead.
BANDS = [
    ("A", "TARGET ACQUISITION, CURATION AND CRYPTIC SITE DISCOVERY", [
        ("1", "Target Ingestion",
         "Fetch from RCSB or read a local file.",
         "RCSB API / local file", "<pdb>_raw.pdb"),
        ("2", "Structure Curation",
         "Drop waters and ligands, fix altlocs.",
         "MDAnalysis 2.7", "<pdb>_protein.pdb"),
        ("3", "Chain Selection",
         "Isolate the chain, report any breaks.",
         "MDAnalysis topology", "<pdb>.pdb (chain)"),
        ("4", "Crypticity Scoring",
         "Per-residue crypticity from sequence.",
         "CryptoBank ProtT5", "crypticity ranking"),
    ]),
    ("B", "VARIANT SELECTION, MUTAGENESIS AND GENERATIVE SAMPLING", [
        ("5", "ESM-Scan Selection",
         "Rank polar and charged substitutions.",
         "ESM-1v (650M)", r"$\Delta s$ fitness matrix"),
        ("6", "Mutagenesis",
         "Rebuild and anneal on a frozen backbone.",
         "PDBFixer + OpenMM", "<pdb>_mutant.pdb"),
        ("7", "Mutant Ensemble",
         "Draw independent conformations at 300 K.",
         "aSAM (mdCATH)", "2000 states (.dcd)"),
        ("8", "Wild-Type Ensemble",
         "Matched reference, identical settings.",
         "aSAM (mdCATH)", "2000 states (.dcd)"),
    ]),
    ("C", "POCKET QUANTIFICATION, CONTROLS AND REPORTING", [
        ("9", "Clustering",
         "PCA and k-means, one frame per cluster.",
         "scipy + MDAnalysis", "10 representatives"),
        ("10", "Pocket Detection",
         "Guided detection in both ensembles.",
         "fpocket (-P, -u 2)", "volume, SASA"),
        ("11", "Statistics & Figures",
         "Effect sizes, specificity and fold controls.",
         r"Cliff's $\delta$, KS, MWU", "figures/, stats CSV"),
        ("12", "Report & Archive",
         "Run manifest, FASTA, every table.",
         "make_report.py", "<job>.zip"),
    ]),
]


def wrap(text, width):
    words, lines, cur = text.split(), [], ""
    for w in words:
        trial = (cur + " " + w).strip()
        if len(trial) <= width:
            cur = trial
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return lines


# Type scale. Every size here is a size on the printed page, because draw()
# fits the canvas to the width the figure is placed at. The house minimum is
# 12 pt, so nothing below FS_MIN may appear.
FS_MIN = 12.0
FS_BODY = 12.0
FS_TITLE = 12.5
FS_NUM = 12.0
FS_BAND = 12.5
FS_HEAD = 15.0


def fit_width(fig, width_pt):
    """Scale the canvas until the saved file is exactly width_pt wide.

    A tight bounding box grows the canvas past figsize, and the document then
    scales the file down to the text block, shrinking every label by the same
    ratio. Fitting removes that step. Type is fixed in points, so the layout
    shifts a little on each pass and the fit is iterative.
    """
    target = width_pt / 72.0
    pad = 2 * mpl.rcParams["savefig.pad_inches"]
    for _ in range(6):
        fig.canvas.draw()
        got = fig.get_tightbbox(fig.canvas.get_renderer()).width + pad
        if abs(got - target) < 0.003:
            break
        fig.set_size_inches(fig.get_size_inches() * (target / got))


def draw(outdir, width_pt=522.0):
    # Geometry in figure units; one unit = one card width. The unit is set by
    # the printed width, which is what lets the character budgets below be
    # worked out in points rather than guessed.
    ncol, cw = 4, 1.0
    gapx, gapy = 0.17, 0.22
    band_h = 0.20
    W = ncol * cw + (ncol - 1) * gapx
    pt_per_unit = width_pt / W          # ~115 pt at four columns

    def ch_frac(pt):
        """A size in points as a fraction of one card width."""
        return pt / pt_per_unit

    # Characters that fit on a line of a given width, for this face at this
    # size. Measured against the rendered figure rather than assumed.
    def budget(width_units, pt):
        return max(6, int(width_units * pt_per_unit / (0.60 * pt)))

    title_x = 0.085 + ch_frac(13)       # right of the number disc
    title_budget = budget(cw - title_x - 0.05, FS_TITLE)
    body_budget = budget(cw - 0.10, FS_BODY)

    line_t = ch_frac(FS_TITLE * 1.18)
    line_b = ch_frac(FS_BODY * 1.30)

    # Card height follows the tallest card in the figure, so the grid is even.
    def card_lines(name, body):
        return (len(wrap(name, title_budget)), len(wrap(body, body_budget)))

    nt = max(card_lines(c[1], c[2])[0] for _, _, cs in BANDS for c in cs)
    nb = max(card_lines(c[1], c[2])[1] for _, _, cs in BANDS for c in cs)
    head_h = ch_frac(10) + max(ch_frac(26), nt * line_t)
    ch = head_h + ch_frac(8) + nb * line_b + ch_frac(10)

    H = len(BANDS) * (band_h + ch + gapy + 0.10) + ch_frac(34)

    fig = plt.figure(figsize=(W * 1.6, H * 1.6))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(-0.04, W + 0.04)
    ax.set_ylim(-0.03, H)
    ax.axis("off")

    ax.text(W / 2, H - ch_frac(6), "CryptiScan Computational Pipeline",
            ha="center", va="top", fontsize=FS_HEAD, fontweight="bold",
            color=INK)

    y = H - ch_frac(34)
    for bi, (letter, title, cards) in enumerate(BANDS):
        acc, tint = ACCENT[bi], TINT[bi]

        ax.add_patch(Rectangle((0, y - band_h), ch_frac(26), band_h,
                               facecolor=acc, edgecolor="none", zorder=3))
        ax.text(ch_frac(13), y - band_h / 2, letter, ha="center", va="center",
                fontsize=FS_BAND, fontweight="bold", color=SURF, zorder=4)
        ax.text(ch_frac(34), y - band_h / 2, title, ha="left", va="center",
                fontsize=FS_BAND, fontweight="bold", color=acc, zorder=4)
        ax.plot([0, W], [y - band_h - 0.03, y - band_h - 0.03],
                color=acc, lw=1.1, zorder=2)

        top = y - band_h - 0.09
        for ci, (num, name, body, method, output) in enumerate(cards):
            x = ci * (cw + gapx)
            bot = top - ch

            ax.add_patch(FancyBboxPatch(
                (x, bot), cw, ch, boxstyle="round,pad=0,rounding_size=0.022",
                facecolor=SURF, edgecolor=EDGE, lw=0.9, zorder=3))
            ax.add_patch(FancyBboxPatch(
                (x, top - head_h), cw, head_h,
                boxstyle="round,pad=0,rounding_size=0.022",
                facecolor=tint, edgecolor=EDGE, lw=0.9, zorder=4))
            ax.add_patch(Rectangle((x, top - head_h - 0.01), cw, 0.012,
                                   facecolor=tint, edgecolor="none", zorder=4))

            cy = top - ch_frac(5) - max(ch_frac(26), nt * line_t) / 2
            ax.add_patch(plt.Circle((x + 0.085, cy), ch_frac(9.5),
                                    facecolor=acc, edgecolor="none", zorder=6))
            ax.text(x + 0.085, cy, num, ha="center", va="center",
                    fontsize=FS_NUM, fontweight="bold", color=SURF, zorder=7)

            tl = wrap(name, title_budget)
            ty = cy + (len(tl) - 1) * line_t / 2
            for line in tl:
                ax.text(x + title_x, ty, line, ha="left", va="center",
                        fontsize=FS_TITLE, fontweight="bold", color=INK,
                        zorder=7)
                ty -= line_t

            by = top - head_h - ch_frac(10)
            for line in wrap(body, body_budget):
                ax.text(x + 0.05, by, line, ha="left", va="top",
                        fontsize=FS_BODY, color=SUB, zorder=5)
                by -= line_b

            if ci < ncol - 1:
                ax.add_patch(FancyArrowPatch(
                    (x + cw + 0.035, bot + ch / 2),
                    (x + cw + gapx - 0.035, bot + ch / 2),
                    arrowstyle="-|>", mutation_scale=9, lw=1.0,
                    color=acc, zorder=5))

        if bi < len(BANDS) - 1:
            ymid = top - ch - gapy / 2
            ax.plot([0.08, W - 0.08], [ymid, ymid], color=EDGE, lw=0.8,
                    zorder=1)
            ax.add_patch(FancyArrowPatch(
                (W / 2, ymid + 0.045), (W / 2, ymid - 0.045),
                arrowstyle="-|>", mutation_scale=10, lw=1.2,
                color=ACCENT[bi + 1], zorder=4))

        y = top - ch - gapy

    fit_width(fig, width_pt)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for ext, dpi in (("pdf", None), ("png", 400)):
        fig.savefig(outdir / f"flowchart.{ext}", **({"dpi": dpi} if dpi else {}))
        print(f"  wrote {outdir / ('flowchart.' + ext)}")
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="Figs")
    ap.add_argument("--width-pt", type=float, default=522.0,
                    help="width in points the figure is placed at "
                         "(default 522, the two-column text width)")
    a = ap.parse_args()
    draw(a.outdir, a.width_pt)
