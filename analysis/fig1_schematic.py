"""Figure 1: conceptual schematic of the predation sequence and model geometry.

    python3 analysis/fig1_schematic.py   → figures/fig1_schematic.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
BLUE, ORANGE, AQUA, TEXT, TEXT2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.size": 8.5, "savefig.dpi": 300, "savefig.bbox": "tight"})


def box(ax, xy, w, h, text, fc):
    ax.add_patch(FancyBboxPatch(xy, w, h, boxstyle="round,pad=0.02,rounding_size=0.04",
                                fc=fc, ec="none", alpha=0.18))
    ax.add_patch(FancyBboxPatch(xy, w, h, boxstyle="round,pad=0.02,rounding_size=0.04",
                                fc="none", ec=fc, lw=1.4))
    ax.text(xy[0] + w / 2, xy[1] + h / 2, text, ha="center", va="center", color=TEXT)


def arrow(ax, a, b, text=None, color=TEXT2, rad=0.0, tx=0, ty=0, style="-|>"):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=10, lw=1.2,
                                 color=color, connectionstyle=f"arc3,rad={rad}"))
    if text:
        ax.text((a[0] + b[0]) / 2 + tx, (a[1] + b[1]) / 2 + ty, text, ha="center",
                va="center", color=color, fontsize=7.5)


fig = plt.figure(figsize=(7.4, 3.3))
ax = fig.add_axes([0.0, 0.0, 0.64, 1.0]); ax.set_xlim(0, 10); ax.set_ylim(0, 6.2); ax.axis("off")
gx = fig.add_axes([0.66, 0.06, 0.33, 0.88]); gx.set_aspect("equal"); gx.axis("off")

# --- (a) predation sequence ----------------------------------------------------------
box(ax, (0.3, 3.9), 2.3, 1.1, "Search\n(cruise speed)", BLUE)
box(ax, (3.9, 3.9), 2.3, 1.1, "Pursuit\n(burst speed)", BLUE)
box(ax, (7.4, 3.9), 2.3, 1.1, "Strike\nat contact $r_c$", BLUE)
box(ax, (3.9, 0.7), 2.3, 1.1, "Handling\n$\\tau_h$", BLUE)
arrow(ax, (2.65, 4.45), (3.85, 4.45), "detection\nrate $\\lambda$", ty=0.45)
arrow(ax, (6.25, 4.45), (7.35, 4.45), "pursuit\ntime $\\bar t_p$", ty=0.45)
arrow(ax, (8.55, 3.85), (6.25, 1.25), "capture\n($p_s$)", rad=-0.25, tx=0.95, ty=-0.55)
arrow(ax, (3.85, 1.25), (1.45, 3.85), "", rad=-0.25)
arrow(ax, (5.05, 3.85), (1.6, 3.85), "", rad=-0.45, color=ORANGE)
ax.text(3.3, 2.75, "escape\n($1-p$)", color=ORANGE, ha="center", fontsize=7.5)
arrow(ax, (8.3, 5.05), (5.2, 5.05), "", rad=0.35, color=ORANGE)
ax.text(6.75, 5.85, "missed strike ($1-p_s$): chase resumes", color=ORANGE, ha="center", fontsize=7.5)
# prey behaviour annotations
ax.text(1.45, 5.55, "Avoidance\n(prey flee first, $\\rho_{\\rm eff}>1$)\nreduces $\\lambda$ (Eq. 3)",
        ha="center", color=AQUA, fontsize=7.5)
ax.text(6.95, 3.25, "Evasion lowers $p$,\nlengthens $\\bar t_p$ (Eq. 4)", ha="center",
        color=AQUA, fontsize=7.2)
ax.text(5.05, 0.15, "$a = \\pi R^2 \\bar w A p$     $h = \\tau_h + \\bar t_p / p$     (Eq. 2)",
        ha="center", color=TEXT, fontsize=8.5)
ax.text(0.05, 6.05, "a", fontweight="bold", fontsize=10)

# --- (b) geometry ----------------------------------------------------------------------
gx.set_xlim(-1.5, 3.4); gx.set_ylim(-2.0, 3.0)
gx.add_patch(Circle((0, 0), 1.0, fc=BLUE, alpha=0.10, ec=BLUE, lw=1.2))
gx.add_patch(Circle((0, 0), 0.25, fc=BLUE, alpha=0.25, ec=BLUE, lw=1.0))
px, py = 1.75, 0.7
gx.add_patch(Circle((px, py), 1.55, fc="none", ec=ORANGE, lw=1.2, ls="--"))
gx.plot(0, 0, marker=">", ms=12, color=BLUE)
gx.plot(px, py, marker="o", ms=6, color=ORANGE)
gx.annotate("", xy=(px + 0.55, py + 0.32), xytext=(px, py),
            arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.2))
gx.text(0, -1.25, "predator detection\nradius $R$", ha="center", color=BLUE, fontsize=7.5)
gx.text(0.05, 0.33, "$r_c$", ha="center", color=BLUE, fontsize=7.5)
gx.text(px, py + 1.75, "prey flight-initiation\nradius $\\rho_{\\rm eff} R$", ha="center",
        color=ORANGE, fontsize=7.5)
gx.text(-1.45, 2.85, "b", fontweight="bold", fontsize=10)
fig.savefig(ROOT / "figures" / "fig1_schematic.png")
