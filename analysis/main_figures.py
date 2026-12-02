"""Panelled main-text figures (see docs/figure_plan.md).

    python3 analysis/main_figures.py   → figures/F4_trait_map.png, F5_curve_shapes.png,
                                         F6_realism.png, F7_measurement_management.png
Run analysis/trait_screen.py (and replicates.py, depletion.py, switching.py) first.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"
TEXT, TEXT2, GRID, GREY = "#191919", "#666666", "#e5e5e5", "#b9b9b9"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SHAPE_MARK = {"type II": "o", "sublinear": "v", "sigmoid (type III)": "^", "dome (type IV)": "D",
              "abrupt saturation": "s", "no predation": "X"}
plt.rcParams.update({"font.size": 8, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT,
                     "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.titlesize": 8.5,
                     "axes.titleweight": "bold", "legend.frameon": False, "legend.fontsize": 7,
                     "savefig.dpi": 300, "savefig.bbox": "tight"})


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def letter(ax, s):
    ax.text(-0.02, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight="bold",
            va="bottom", ha="right", color=TEXT)


def load():
    d = pd.read_csv(RES / "traits_merged.csv", dtype={"level": str})
    t = pd.read_csv(RES / "trait_screen_fits.csv", dtype={"level": str})
    t["key"] = t.trait + "|" + t.level
    return d, t


def curve(ax, d, trait, level, label, color, ls="-", mk="o", lw=1.6):
    g = d[(d.trait == trait) & (d.level == level)].groupby("n").f.agg(["mean", "std"])
    if g.empty:
        return None
    ax.plot(g.index, g["mean"], ls, color=color, lw=lw, marker=mk, ms=3.2, label=label)
    return g


# ------------------------------------------------------------------ Fig. 4: trait map
FACETS = [
    ("Prey flight", ["blind prey|—", "prey escape speed|0.5", "prey escape speed|0.9",
                     "prey flight-initiation radius|0.5", "prey flight-initiation radius|2",
                     "prey reaction latency|0.25", "prey reaction latency|1", "protean escape|0.5",
                     "protean escape|1.5", "prey flight rule|nearest", "prey cruise speed|0.1",
                     "prey burst endurance|1", "prey burst endurance|5"]),
    ("Groups and refuges", ["refuge (constant number)|10", "refuge (constant number)|50",
                            "refuge (constant proportion)|0.25", "refuge (constant proportion)|0.5",
                            "schooling|cohesive flight", "schooling|solitary flight",
                            "schooling + confusion|—", "schooling + confusion|miss pause 1",
                            "schooling + alarm|—", "schooling + alarm + confusion|—",
                            "schooling|flash expansion", "schooling|fountain", "schooling|full repertoire",
                            "schooling|refuge 10", "vigilance (solitary prey)|g = 2",
                            "vigilance (solitary prey)|g = 10", "vigilance (schooling)|g = 0.5",
                            "vigilance (schooling)|g = 0.5 + alarm"]),
    ("Predator traits", ["predator chase endurance|1", "predator chase endurance|3", "strike success|0.5",
                         "strike success|0.25", "predator search persistence|0.5",
                         "predator search persistence|straight", "interception pursuit|—",
                         "handling time|0.5", "handling time|10", "predator density|5",
                         "predator density|80"]),
    ("Manoeuvrability", ["predator turning radius|0.1", "predator turning radius|0.3",
                         "turning radii 0.3 / 0.03|—", "turning radii + protean escape|—",
                         "turning radii + chase give-up|—", "optimal-angle escape|instant turns",
                         "optimal-angle escape|turning radii + give-up", "schooling|turning radii"]),
    ("Satiation", ["satiation|—", "satiation|escape speed 0.9", "satiation|blind prey",
                   "satiation|refuge 10"]),
]
SHORT = {
    "blind prey|—": "blind", "prey escape speed|0.5": "speed 0.5", "prey escape speed|0.9": "speed 0.9",
    "prey flight-initiation radius|0.5": "FID 0.5", "prey flight-initiation radius|2": "FID 2",
    "prey reaction latency|0.25": "latency 0.25", "prey reaction latency|1": "latency 1",
    "protean escape|0.5": "protean 0.5", "protean escape|1.5": "protean 1.5",
    "prey flight rule|nearest": "flee nearest", "prey cruise speed|0.1": "cruise 0.1",
    "prey burst endurance|1": "endurance 1", "prey burst endurance|5": "endurance 5",
    "refuge (constant number)|10": "refuge 10 places", "refuge (constant number)|50": "refuge 50 places",
    "refuge (constant proportion)|0.25": "refuge 25%", "refuge (constant proportion)|0.5": "refuge 50%",
    "schooling|cohesive flight": "school", "schooling|solitary flight": "school, solitary flight",
    "schooling + confusion|—": "+ confusion", "schooling + confusion|miss pause 1": "+ confusion, costly miss",
    "schooling + alarm|—": "+ alarm", "schooling + alarm + confusion|—": "+ alarm + confusion",
    "schooling|flash expansion": "+ flash expansion", "schooling|fountain": "+ fountain",
    "schooling|full repertoire": "+ all manoeuvres", "schooling|refuge 10": "+ refuge 10",
    "vigilance (solitary prey)|g = 2": "vigilance g 2", "vigilance (solitary prey)|g = 10": "vigilance g 10",
    "vigilance (schooling)|g = 0.5": "school + vigilance", "vigilance (schooling)|g = 0.5 + alarm": "school + vigilance + alarm",
    "predator chase endurance|1": "chase endurance 1", "predator chase endurance|3": "chase endurance 3",
    "strike success|0.5": "strike 0.5", "strike success|0.25": "strike 0.25",
    "predator search persistence|0.5": "tortuous search", "predator search persistence|straight": "straight search",
    "interception pursuit|—": "interception", "handling time|0.5": "handling 0.5", "handling time|10": "handling 10",
    "predator density|5": "5 predators", "predator density|80": "80 predators",
    "predator turning radius|0.1": "predator turn 0.1", "predator turning radius|0.3": "predator turn 0.3",
    "turning radii 0.3 / 0.03|—": "both turn", "turning radii + protean escape|—": "both turn + protean",
    "turning radii + chase give-up|—": "both turn + give-up", "optimal-angle escape|instant turns": "optimal angle",
    "optimal-angle escape|turning radii + give-up": "optimal angle + turn + give-up",
    "schooling|turning radii": "school + turn",
    "satiation|—": "gut limit", "satiation|escape speed 0.9": "gut limit, speed 0.9",
    "satiation|blind prey": "gut limit, blind", "satiation|refuge 10": "gut limit + refuge 10",
    "planar (2D) space|sighted": "2D", "planar (2D) space|blind": "2D blind",
}
LO, HI = -7, 2.5


YLO = -4.5


def low_and_max(g):
    """Intake at the two lowest densities (initial slope, model-free) and maximum mean intake."""
    m = g.groupby("n").f.mean().sort_index()
    return m.iloc[:2].sum(), m.max()


def ratios(d):
    """Model-free attack-rate and maximum-intake ratios relative to the baseline."""
    b_lo, b_max = low_and_max(d[d.trait == "baseline"])
    rows = []
    for (tr, lv), g in d.groupby(["trait", "level"]):
        lo, mx = low_and_max(g)
        rows.append(dict(key=tr + "|" + lv, lo_ratio=lo / b_lo, max_ratio=mx / b_max))
    return pd.DataFrame(rows).set_index("key")


def boot_ratios(rep, B=300, seed=1):
    """Bootstrap 95% intervals of the two ratios from the ten-replicate runs."""
    rng = np.random.default_rng(seed)
    base = rep[rep.trait == "baseline"]
    out = {}
    for (tr, lv), g in rep.groupby(["trait", "level"]):
        xs, ys = [], []
        for _ in range(B):
            def rs(x):
                return pd.concat([q.iloc[rng.integers(0, len(q), len(q))] for _, q in x.groupby("n")])
            lo, mx = low_and_max(rs(g)); blo, bmx = low_and_max(rs(base))
            xs.append(lo / blo); ys.append(mx / bmx)
        out[tr + "|" + lv] = np.percentile(xs, [2.5, 97.5]).tolist() + np.percentile(ys, [2.5, 97.5]).tolist()
    return out


def fig_trait_map(t, d, cis=None):
    t = t.copy()
    r = ratios(d)
    t = t[~t.trait.str.startswith("planar")]   # different density units; shown in Fig. S7
    t["x"] = np.log2(np.clip(t.key.map(r.lo_ratio).astype(float), 2 ** LO, 2 ** HI))
    t["y"] = np.log2(np.clip(t.key.map(r.max_ratio).astype(float), 2 ** YLO, 2 ** HI))
    t.to_csv(RES / "trait_map_points.csv", index=False, float_format="%.4g")
    fig, axes = plt.subplots(2, 3, figsize=(10.5, 7.4), sharex=True, sharey=True)
    axes = axes.ravel()
    for k, (title, keys) in enumerate(FACETS):
        ax = axes[k]; style(ax)
        ax.axhline(0, color=TEXT2, lw=0.7); ax.axvline(0, color=TEXT2, lw=0.7)
        ax.scatter(t.x, t.y, s=14, color=GREY, alpha=0.55, lw=0, zorder=1)
        sub = t[t.key.isin(keys)]
        for _, r in sub.iterrows():
            ax.scatter(r.x, r.y, s=34, marker=SHAPE_MARK.get(r["shape"], "o"), color=SERIES[0],
                       edgecolor="white", lw=0.8, zorder=3)
            if cis is not None and r.key in cis:
                c = cis[r.key]
                ax.plot(np.log2(np.clip(c[:2], 2 ** LO, 2 ** HI)), [r.y, r.y], color=SERIES[0], lw=1, zorder=2)
                ax.plot([r.x, r.x], np.log2(np.clip(c[2:], 2 ** YLO, 2 ** HI)), color=SERIES[0], lw=1, zorder=2)
        texts = [ax.text(r.x, r.y, SHORT.get(r.key, r.key), fontsize=6.2, color=TEXT)
                 for _, r in sub.iterrows()]
        try:
            from adjustText import adjust_text
            adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color=TEXT2, lw=0.4),
                        expand=(1.15, 1.3))
        except ImportError:
            pass
        ax.set_title(title, loc="left")
        letter(ax, "abcde"[k])
        ax.set_xlim(LO - 0.3, HI + 0.3); ax.set_ylim(YLO - 0.3, HI + 0.3)
    for ax in axes[3:5]:
        ax.set_xlabel("log₂ change in intake at low prey density")
    for ax in axes[[0, 3]]:
        ax.set_ylabel("log₂ change in maximum intake")
    axes[2].tick_params(labelbottom=True); axes[2].set_xlabel("log₂ change in intake at low prey density")
    # key panel
    ax = axes[5]; ax.axis("off")
    for i, (shape, mk) in enumerate(SHAPE_MARK.items()):
        ax.scatter(0.05, 0.95 - i * 0.085, marker=mk, s=40, color=SERIES[0], transform=ax.transAxes)
        ax.text(0.12, 0.95 - i * 0.085, shape, va="center", transform=ax.transAxes, fontsize=7.5)
    ax.scatter(0.05, 0.44, s=16, color=GREY, transform=ax.transAxes)
    ax.text(0.12, 0.44, "all other settings", va="center", transform=ax.transAxes, fontsize=7.5)
    ax.plot([0.02, 0.08], [0.36, 0.36], color=SERIES[0], lw=1, transform=ax.transAxes)
    ax.text(0.12, 0.36, "95% bootstrap interval (ten replicates)", va="center", transform=ax.transAxes, fontsize=7.5)
    ax.text(0.0, 0.0, "x: intake at the two lowest prey densities, relative to\nbaseline (the initial slope: "
            "attack rate, P1)\ny: maximum intake relative to baseline (evasion,\nhandling and satiation, P2)\n"
            "Marker: shape of the response (P3)\nPoints on the left or bottom edge lie beyond the axis",
            transform=ax.transAxes, fontsize=7, color=TEXT2, va="bottom")
    fig.tight_layout()
    fig.savefig(FIG / "F4_trait_map.png")
    plt.close(fig)


# ------------------------------------------------------------- Fig. 5: four (five) shapes
def fig_shapes(d):
    cols = [
        ("Scaled type II: flight", [("prey escape speed", "0.9", "escape speed 0.9"),
                                    ("prey flight-initiation radius", "2", "flight distance 2")]),
        ("Sublinear: schooling", [("schooling", "cohesive flight", "school"),
                                  ("schooling", "full repertoire", "school, all manoeuvres")]),
        ("Type III: limited refuges", [("refuge (constant number)", "10", "10 places"),
                                       ("refuge (constant number)", "50", "50 places")]),
        ("Type IV: confusion", [("schooling + confusion", "miss pause 1", "confusion, costly miss"),
                                ("schooling + confusion", "—", "confusion, free miss")]),
        ("Abrupt: satiation", [("satiation", "—", "gut limit"),
                               ("satiation", "escape speed 0.9", "gut limit, speed 0.9")]),
    ]
    fig, axes = plt.subplots(2, len(cols), figsize=(12, 5.2), sharex=True)
    for c, (title, items) in enumerate(cols):
        top, bot = axes[0, c], axes[1, c]
        style(top); style(bot)
        g0 = d[(d.trait == "baseline")].groupby("n")
        top.plot(g0.f.mean().index, g0.f.mean(), "-", color=GREY, lw=2, label="baseline")
        risk0 = (d[d.trait == "baseline"].assign(r=lambda x: x.f * x.NZ / x.NP).groupby("n").r.mean())
        bot.plot(risk0.index, risk0, "-", color=GREY, lw=2)
        for k, (tr, lv, lab) in enumerate(items):
            col = SERIES[k]
            curve(top, d, tr, lv, lab, col)
            s = d[(d.trait == tr) & (d.level == lv)].assign(r=lambda x: x.f * x.NZ / x.NP).groupby("n").r.mean()
            bot.plot(s.index, s, "-", marker="o", ms=3.2, color=col)
        top.set_title(title, loc="left"); top.set_ylim(bottom=0)
        top.legend(loc="upper left", fontsize=6.5)
        bot.set_xscale("log"); top.set_xscale("log"); bot.set_yscale("log")
        bot.set_xlabel("prey density")
        letter(top, "abcde"[c]); letter(bot, "fghij"[c])
    axes[0, 0].set_ylabel("intake (captures per predator\nper time unit)")
    axes[1, 0].set_ylabel("per-capita risk to prey\n(captures per prey per time unit)")
    fig.tight_layout()
    fig.savefig(FIG / "F5_curve_shapes.png")
    plt.close(fig)


# ------------------------------------------------------------------ Fig. 6: realism
def fig_realism(d):
    panels = [
        ("Predator turning", [("baseline", "—", "instant turns"),
                              ("predator turning radius", "0.1", "radius 0.1"),
                              ("predator turning radius", "0.3", "radius 0.3"),
                              ("turning radii 0.3 / 0.03", "—", "radius 0.3, agile prey (0.03)")]),
        ("Prey manoeuvres", [("protean escape", "1.5", "protean, instant turns"),
                             ("turning radii + protean escape", "—", "protean, turning limits"),
                             ("optimal-angle escape", "instant turns", "optimal angle, instant turns"),
                             ("turning radii + chase give-up", "—", "turning limits + give-up"),
                             ("optimal-angle escape", "turning radii + give-up", "optimal angle + limits + give-up")]),
        ("Satiation", [("baseline", "—", "no gut limit"), ("satiation", "—", "gut limit"),
                       ("blind prey", "—", "blind, no gut limit"), ("satiation", "blind prey", "blind, gut limit")]),
        ("Satiation masks evasion", [("prey escape speed", "0.9", "speed 0.9, no gut limit"),
                                     ("satiation", "escape speed 0.9", "speed 0.9, gut limit"),
                                     ("refuge (constant number)", "10", "refuge 10, no gut limit"),
                                     ("satiation", "refuge 10", "refuge 10, gut limit")]),
        ("School manoeuvres", [("schooling", "cohesive flight", "school"),
                               ("schooling", "flash expansion", "+ flash expansion"),
                               ("schooling", "fountain", "+ fountain"),
                               ("schooling", "full repertoire", "+ all manoeuvres"),
                               ("schooling", "turning radii", "+ turning limits")]),
        ("Vigilance (many eyes)", [("vigilance (solitary prey)", "g = 2", "solitary, g 2"),
                                   ("vigilance (solitary prey)", "g = 10", "solitary, g 10"),
                                   ("vigilance (schooling)", "g = 0.5", "school, g 0.5"),
                                   ("vigilance (schooling)", "g = 0.5 + alarm", "school, g 0.5 + alarm")]),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.6), sharex=True)
    for k, (title, items) in enumerate(panels):
        ax = axes.ravel()[k]; style(ax)
        if title != "Predator turning" and title != "Satiation":
            g0 = d[d.trait == "baseline"].groupby("n").f.mean()
            ax.plot(g0.index, g0, "-", color=GREY, lw=2, label="baseline")
        for i, (tr, lv, lab) in enumerate(items):
            curve(ax, d, tr, lv, lab, SERIES[i])
        ax.set_xscale("log"); ax.set_title(title, loc="left"); ax.legend(loc="upper left", fontsize=6.3)
        letter(ax, "abcdef"[k])
    for ax in axes[1]:
        ax.set_xlabel("prey density")
    for ax in axes[:, 0]:
        ax.set_ylabel("intake (captures per predator per time unit)")
    fig.tight_layout()
    fig.savefig(FIG / "F6_realism.png")
    plt.close(fig)


def main():
    d, t = load()
    cis = None
    if (RES / "replicates.csv").exists():
        cis = boot_ratios(pd.read_csv(RES / "replicates.csv", dtype={"level": str}))
    fig_trait_map(t, d, cis)
    fig_shapes(d)
    fig_realism(d)


if __name__ == "__main__":
    main()
