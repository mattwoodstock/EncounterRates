"""Fig. 1: where each behaviour acts in the predation sequence and which part of the
functional response it changes.

    python3 analysis/fig1_concept.py   → figures/Fig1_where_behaviour_acts.{png,tiff,pdf}
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from figio import DOUBLE, PRINT_RC, save
from palette import GREY, TEXT, TEXT2, WES

plt.rcParams.update(PRINT_RC)
PREY, PRED, GROUP, ENV = WES[0], WES[1], WES[2], WES[4]

STAGES = [
    ("Search", [("search speed, persistence", PRED), ("predator density", PRED),
                ("2D or 3D habitat", ENV), ("light, turbidity", ENV)]),
    ("Detection", [("prey flight-initiation distance", PREY), ("predator eye size; prey contrast", ENV),
                   ("vigilance (many eyes)", GROUP), ("refuges", GROUP), ("schooling", GROUP),
                   ("search image (switching)", PRED)]),
    ("Pursuit", [("escape speed, cruise speed", PREY), ("reaction latency", PREY),
                 ("prey burst endurance", PREY), ("predator chase endurance", PRED), ("protean, optimal-angle escape", PREY),
                 ("turning radii", PRED), ("interception", PRED),
                 ("alarm, flash expansion, fountain", GROUP)]),
    ("Strike", [("strike success", PRED), ("confusion effect", GROUP)]),
    ("Handling and\ndigestion", [("handling time", PRED), ("gut capacity, digestion", PRED)]),
]


def main():
    fig = plt.figure(figsize=(DOUBLE * 0.98, 4.4))
    ax = fig.add_axes([0, 0.42, 1, 0.58]); ax.set_xlim(0, 10); ax.set_ylim(-0.25, 4.45); ax.axis("off")
    w, gap = 1.72, 0.3
    xs = [0.1 + k * (w + gap) for k in range(len(STAGES))]
    for k, (x, (name, traits)) in enumerate(zip(xs, STAGES)):
        ax.add_patch(FancyBboxPatch((x, 3.25), w, 0.75, boxstyle="round,pad=0.02,rounding_size=0.08",
                                    fc="#f2f2f2", ec=TEXT2, lw=0.7))
        ax.text(x + w / 2, 3.625, name, ha="center", va="center", fontsize=7, fontweight="bold", color=TEXT)
        if k < len(STAGES) - 1:
            ax.add_patch(FancyArrowPatch((x + w + 0.02, 3.625), (x + w + gap - 0.02, 3.625),
                                         arrowstyle="-|>", mutation_scale=7, lw=0.8, color=TEXT2))
        for i, (t, c) in enumerate(traits):
            ax.text(x + 0.05, 3.0 - i * 0.36, "■ ", color=c, fontsize=5.5, va="top")
            ax.text(x + 0.2, 3.0 - i * 0.36, t, color=TEXT, fontsize=5.4, va="top")
    ax.text(0.0, 4.4, "a", fontsize=8.5, fontweight="bold", va="top")
    for k, (lab, c) in enumerate([("prey trait", PREY), ("predator trait", PRED),
                                  ("group or refuge", GROUP), ("environment", ENV)]):
        ax.text(4.2 + k * 1.45, 0.0, "■ ", color=c, fontsize=6, va="top")
        ax.text(4.35 + k * 1.45, 0.0, lab, color=TEXT2, fontsize=5.8, va="top")
    # (b) what each group of stages changes
    n = np.logspace(-2, 0.4, 80)
    def t2(a, h, q=1.0):
        return a * n ** q / (1 + a * h * n ** q)
    panels = [("Attack rate (P1)\nsearch and detection", [(t2(3, 5), GREY, "-"), (t2(0.6, 5), PREY, "-")]),
              ("Effective handling time (P2)\npursuit, strike, handling", [(t2(3, 5), GREY, "-"), (t2(3, 11), PRED, "-")]),
              ("Shape (P3)\nprotection that depends on density",
               [(t2(3, 5), GREY, "-"), (t2(3, 5, 2.5), GROUP, "-"), (t2(3, 5) / (1 + n * 3), WES[3], "--"),
                (np.minimum(3 * n, 0.08), WES[4], ":")])]
    for k, (title, lines) in enumerate(panels):
        a = fig.add_axes([0.06 + k * 0.33, 0.08, 0.25, 0.26])
        for y, c, ls in lines:
            a.plot(n, y, ls, color=c, lw=1.3)
        a.set_xscale("log"); a.set_xticks([]); a.set_yticks([])
        a.spines[["top", "right"]].set_visible(False)
        a.set_xlabel("prey density", fontsize=6); a.set_ylabel("intake", fontsize=6)
        a.set_title(title, fontsize=6.3, loc="left")
        if k == 0:
            a.text(-0.12, 1.42, "b", transform=a.transAxes, fontsize=8.5, fontweight="bold")
        if k == 2:
            a.text(1.02, 0.85, "type III", color=GROUP, fontsize=5.4, transform=a.transAxes)
            a.text(1.02, 0.6, "dome", color=WES[3], fontsize=5.4, transform=a.transAxes)
            a.text(1.02, 0.35, "abrupt", color=WES[4], fontsize=5.4, transform=a.transAxes)
            a.text(1.02, 0.1, "type II", color=GREY, fontsize=5.4, transform=a.transAxes)
    save(fig, "Fig1_where_behaviour_acts")


if __name__ == "__main__":
    main()
