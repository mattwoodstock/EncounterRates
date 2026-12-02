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
from palette import WES as SERIES, TEXT, TEXT2, GRID, GREY
from figio import save, PRINT_RC, SINGLE, DOUBLE
SHAPE_MARK = {"type II": "o", "sublinear": "v", "sigmoid (type III)": "^", "dome (type IV)": "D",
              "abrupt saturation": "s", "no predation": "X"}
plt.rcParams.update({"font.size": 8, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT,
                     "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.titlesize": 8.5,
                     "axes.titleweight": "bold", "legend.frameon": False, "legend.fontsize": 7,
                     "savefig.dpi": 300, "savefig.bbox": "tight"})
plt.rcParams.update(PRINT_RC)
plt.rcParams.update({"axes.titleweight": "bold"})


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def letter(ax, s):
    ax.text(-0.02, 1.04, s, transform=ax.transAxes, fontsize=8.5, fontweight="bold",
            va="bottom", ha="right", color=TEXT)


def load():
    d = pd.read_csv(RES / "traits_merged.csv", dtype={"level": str})
    t = pd.read_csv(RES / "trait_screen_fits.csv", dtype={"level": str})
    t["key"] = t.trait + "|" + t.level
    sel = RES / "stats_shape_selection.csv"
    if sel.exists():                          # shapes from QAICc model selection (analysis/stats.py)
        q = pd.read_csv(sel, dtype={"level": str})
        name = {"type II": "type II", "generalised, q > 1 (sigmoid)": "sigmoid (type III)",
                "generalised, q < 1 (sublinear)": "sublinear", "type IV (dome)": "dome (type IV)",
                "abrupt (capped linear)": "abrupt saturation", "no predation": "no predation"}
        m = dict(zip(q.trait + "|" + q.level, q.best.map(name)))
        keep = t["shape"] == "no predation"
        t.loc[~keep, "shape"] = t.key.map(m)[~keep].fillna(t["shape"][~keep])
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
    ("Refuges and vigilance", ["refuge (constant number)|10", "refuge (constant number)|50",
                               "refuge (constant proportion)|0.25", "refuge (constant proportion)|0.5",
                               "schooling|refuge 10", "vigilance (solitary prey)|g = 2",
                               "vigilance (solitary prey)|g = 10", "vigilance (schooling)|g = 0.5",
                               "vigilance (schooling)|g = 0.5 + alarm"]),
    ("Schooling", ["schooling|cohesive flight", "schooling|solitary flight",
                   "schooling + confusion|—", "schooling + confusion|miss pause 1",
                   "schooling + alarm|—", "schooling + alarm + confusion|—",
                   "schooling|flash expansion", "schooling|fountain", "schooling|full repertoire"]),
    ("Predator traits", ["predator chase endurance|1", "predator chase endurance|3", "strike success|0.5",
                         "strike success|0.25", "predator search persistence|0.5",
                         "predator search persistence|straight", "interception pursuit|—",
                         "handling time|0.5", "handling time|10", "predator density|5",
                         "predator density|80"]),
    ("Maneuverability", ["predator turning radius|0.1", "predator turning radius|0.3",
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
    "schooling|full repertoire": "+ all maneuvers", "schooling|refuge 10": "+ refuge 10",
    "vigilance (solitary prey)|g = 2": "vigilance g 2", "vigilance (solitary prey)|g = 10": "vigilance g 10",
    "vigilance (schooling)|g = 0.5": "school + vigilance", "vigilance (schooling)|g = 0.5 + alarm": "school + vigil. + alarm",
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
        lo, mx = low_and_max(g); blo, bmx = low_and_max(base)
        out[tr + "|" + lv] = (np.percentile(xs, [2.5, 97.5]).tolist() + np.percentile(ys, [2.5, 97.5]).tolist()
                              + [lo / blo, mx / bmx])
    return out


def fig_trait_map(t, d, cis=None):
    t = t.copy()
    r = ratios(d)
    t = t[~t.trait.str.startswith("planar")]   # different density units; shown in Fig. S7
    t["x"] = np.log2(np.clip(t.key.map(r.lo_ratio).astype(float), 2 ** LO, 2 ** HI))
    t["y"] = np.log2(np.clip(t.key.map(r.max_ratio).astype(float), 2 ** YLO, 2 ** HI))
    t.to_csv(RES / "trait_map_points.csv", index=False, float_format="%.4g")
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 6.4), sharex=True, sharey=True)
    axes = axes.ravel()
    keylines = []
    for k, (title, keys) in enumerate(FACETS):
        ax = axes[k]; style(ax)
        ax.axhline(0, color=TEXT2, lw=0.7); ax.axvline(0, color=TEXT2, lw=0.7)
        ax.scatter(t.x, t.y, s=8, color=GREY, alpha=0.55, lw=0, zorder=1)
        sub = t[t.key.isin(keys)].copy()
        if cis is not None:   # headline settings: plot the ten-replicate estimate with its interval
            for i, r in sub.iterrows():
                if r.key in cis:
                    sub.loc[i, "x"] = np.log2(np.clip(cis[r.key][4], 2 ** LO, 2 ** HI))
                    sub.loc[i, "y"] = np.log2(np.clip(cis[r.key][5], 2 ** YLO, 2 ** HI))
        for _, r in sub.iterrows():
            ax.scatter(r.x, r.y, s=20, marker=SHAPE_MARK.get(r["shape"], "o"), color=SERIES[0],
                       edgecolor="white", lw=0.8, zorder=3)
            if cis is not None and r.key in cis:
                c = cis[r.key]
                ax.plot(np.log2(np.clip(c[:2], 2 ** LO, 2 ** HI)), [r.y, r.y], color=SERIES[0], lw=1, zorder=2)
                ax.plot([r.x, r.x], np.log2(np.clip(c[2:4], 2 ** YLO, 2 ** HI)), color=SERIES[0], lw=1, zorder=2)
        big = sub[(sub.x.abs() > 0.32) | (sub.y.abs() > 0.32)].sort_values(["y", "x"], ascending=False)
        small = sub[~sub.index.isin(big.index)]
        texts = []
        for num, (_, r) in enumerate(big.iterrows(), start=1):
            texts.append(ax.text(r.x, r.y, str(num), fontsize=6.5, color=TEXT, fontweight="bold"))
        try:
            from adjustText import adjust_text
            adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color=TEXT2, lw=0.4),
                        expand=(1.6, 1.8), force_text=(0.4, 0.6))
        except ImportError:
            pass
        key = "; ".join(f"{n} {SHORT.get(k_, k_)}" for n, k_ in enumerate(big.key, start=1))
        if len(small):
            key += "; within ±25% of baseline: " + ", ".join(SHORT.get(k_, k_) for k_ in small.key)
        keylines.append(f"({'abcdef'[k]}) {key}")
        ax.set_title(title, loc="left")
        letter(ax, "abcdef"[k])
        ax.set_xlim(LO - 0.3, HI + 0.3); ax.set_ylim(YLO - 0.3, HI + 0.3)
    for ax in axes[3:]:
        ax.set_xlabel("log₂ change in intake at low prey density")
    for ax in axes[[0, 3]]:
        ax.set_ylabel("log₂ change in maximum intake")
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], ls="", marker=mk, color=SERIES[0], ms=4) for mk in SHAPE_MARK.values()]
    hs += [Line2D([], [], ls="", marker="o", color=GREY, ms=3), Line2D([], [], color=SERIES[0], lw=1)]
    labs = list(SHAPE_MARK.keys()) + ["all other settings", "95% bootstrap interval"]
    fig.tight_layout(rect=(0, 0.25, 1, 1))
    fig.legend(hs, labs, loc="upper center", ncol=8, fontsize=6, bbox_to_anchor=(0.5, 0.245),
               handletextpad=0.3, columnspacing=0.9)
    import textwrap
    body = "\n".join(textwrap.fill(k_, 165, subsequent_indent="      ") for k_ in keylines)
    fig.text(0.01, 0.205, body, fontsize=6, va="top", ha="left", color=TEXT, linespacing=1.25)
    save(fig, "Fig4_trait_map")


# ------------------------------------------------------------- Fig. 5: four (five) shapes
def fig_shapes(d):
    cols = [
        ("Flight: type II", [("prey escape speed", "0.9", "speed 0.9"),
                                    ("prey flight-initiation radius", "2", "flight distance 2")]),
        ("Schooling: sublinear", [("schooling", "cohesive flight", "school"),
                                  ("schooling", "full repertoire", "all maneuvers")]),
        ("Refuges: type III", [("refuge (constant number)", "10", "10 places"),
                                       ("refuge (constant number)", "50", "50 places")]),
        ("Confusion: dome", [("schooling + confusion", "miss pause 1", "costly miss"),
                                ("schooling + confusion", "—", "free miss")]),
        ("Satiation: abrupt", [("satiation", "—", "gut limit"),
                               ("satiation", "escape speed 0.9", "gut limit, speed 0.9")]),
    ]
    fig, axes = plt.subplots(2, len(cols), figsize=(DOUBLE, 3.8), sharex=True)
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
        top.set_title(title, loc="left"); top.set_ylim(0, top.get_ylim()[1] * 1.55)
        top.legend(loc="upper left", fontsize=6, handlelength=1.4)
        bot.set_xscale("log"); top.set_xscale("log"); bot.set_yscale("log")
        bot.set_xlabel("prey density")
        letter(top, "abcde"[c]); letter(bot, "fghij"[c])
    axes[0, 0].set_ylabel("intake (captures per predator\nper time unit)")
    axes[1, 0].set_ylabel("per-capita risk to prey\n(captures per prey per time unit)")
    fig.tight_layout()
    save(fig, "Fig5_curve_shapes")


# ------------------------------------------------------------------ Fig. 6: realism
def fig_realism(d):
    panels = [
        ("Predator turning", [("baseline", "—", "instant turns"),
                              ("predator turning radius", "0.1", "radius 0.1"),
                              ("predator turning radius", "0.3", "radius 0.3"),
                              ("turning radii 0.3 / 0.03", "—", "radius 0.3, agile prey (0.03)")]),
        ("Prey maneuvers", [("protean escape", "1.5", "protean, instant turns"),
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
        ("School maneuvers", [("schooling", "cohesive flight", "school"),
                               ("schooling", "flash expansion", "+ flash expansion"),
                               ("schooling", "fountain", "+ fountain"),
                               ("schooling", "full repertoire", "+ all maneuvers"),
                               ("schooling", "turning radii", "+ turning limits")]),
        ("Vigilance (many eyes)", [("vigilance (solitary prey)", "g = 2", "solitary, g 2"),
                                   ("vigilance (solitary prey)", "g = 10", "solitary, g 10"),
                                   ("vigilance (schooling)", "g = 0.5", "school, g 0.5"),
                                   ("vigilance (schooling)", "g = 0.5 + alarm", "school, g 0.5 + alarm")]),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 4.7), sharex=True)
    for k, (title, items) in enumerate(panels):
        ax = axes.ravel()[k]; style(ax)
        if title != "Predator turning" and title != "Satiation":
            g0 = d[d.trait == "baseline"].groupby("n").f.mean()
            ax.plot(g0.index, g0, "-", color=GREY, lw=2, label="baseline")
        for i, (tr, lv, lab) in enumerate(items):
            curve(ax, d, tr, lv, lab, SERIES[i])
        ax.set_xscale("log"); ax.set_title(title, loc="left")
        lo, hi = ax.get_ylim(); ax.set_ylim(min(0, lo), hi * (1.75 if title == "Prey maneuvers" else 1.45))
        ax.legend(loc="upper left", fontsize=6, handlelength=1.4)
        letter(ax, "abcdef"[k])
    for ax in axes[1]:
        ax.set_xlabel("prey density")
    for ax in axes[:, 0]:
        ax.set_ylabel("intake (captures per predator per time unit)")
    fig.tight_layout()
    save(fig, "Fig6_realism")


def main():
    d, t = load()
    cis = None
    if (RES / "replicates.csv").exists():
        cis = boot_ratios(pd.read_csv(RES / "replicates.csv", dtype={"level": str}))
    fig_trait_map(t, d, cis)
    fig_shapes(d)
    fig_realism(d)
    fig_measurement()
    fig_gallery(d, t)



# ------------------------------------------------ Fig. 7: measurement, switching and gear
def pending(ax, text):
    ax.text(0.5, 0.5, text, ha="center", va="center", transform=ax.transAxes, fontsize=6.5,
            color=TEXT2, wrap=True)
    ax.set_xticks([]); ax.set_yticks([])


def fig_measurement():
    from scipy.special import lambertw
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 4.6))
    axes = axes.ravel()
    for ax in axes:
        style(ax)
    # (a) depletion trials: proportion eaten with Rogers fits
    if (RES / "depletion.csv").exists():
        dep = pd.read_csv(RES / "depletion.csv")
        fits = pd.read_csv(RES / "depletion_fits.csv").set_index("setting")
        V, T = 1000.0, 100.0
        for k, s in enumerate(dep.setting.unique()):
            g = dep[dep.setting == s].assign(p=lambda x: x.captures / x.NP).groupby("NP").p.mean()
            axes[0].plot(g.index, g.values, "o", color=SERIES[k], ms=3, label=s.replace("refuge (constant number) 10", "refuge 10"))
            a, h = fits.loc[s, "a_rogers"], fits.loc[s, "h_rogers"]
            if a > 0.05 and h > 0:
                N0 = np.logspace(np.log10(5), 3, 60); ap = a / V
                Ne = N0 - np.real(lambertw(ap * h * N0 * np.exp(-ap * (T - h * N0)))) / (ap * h)
                axes[0].plot(N0, Ne / N0, "-", color=SERIES[k], lw=1)
        axes[0].set(xscale="log", xlabel="initial prey number", ylabel="proportion eaten",
                    title="Depletion trials (one predator)")
        axes[0].legend(fontsize=6, loc="upper right")
        # (b) recovered parameters
        f = fits.reset_index()
        x = np.arange(len(f)); w = 0.38
        axes[1].bar(x - w / 2, f.a_rogers, w, color=SERIES[0], label="depletion (Rogers)")
        axes[1].bar(x + w / 2, f.a_replacement, w, color=GREY, label="replacement design")
        axes[1].set_xticks(x, [s.replace("refuge (constant number) 10", "refuge 10") for s in f.setting],
                           rotation=35, ha="right", fontsize=6)
        axes[1].set(ylabel="attack rate a", title="Recovered attack rate")
        axes[1].legend(fontsize=6, loc="upper left")
        axes[1].grid(axis="x", visible=False)
    # (c, d) switching
    if (RES / "switching.csv").exists() and "lock" not in str(RES / "switching.csv"):
        d = pd.read_csv(RES / "switching.csv")
        d["n2"] = np.round(d.NP * d.frac_type2).astype(int); d["n1"] = d.NP - d.n2
        d["c1"] = d.captures - d.captures_type2
        diet = d[d.design == "diet"].groupby(["search_image", "n1"]).agg(c1=("c1", "sum"), c=("captures", "sum")).reset_index()
        for k, (si, g) in enumerate(diet.groupby("search_image")):
            axes[2].plot(g.n1 / 500, g.c1 / g.c, "o-", color=SERIES[k], ms=3,
                         label="no search image" if si == 1 else "search image")
        axes[2].plot([0, 1], [0, 1], "--", color=TEXT2, lw=0.8)
        axes[2].set(xlabel="proportion of type 1 available", ylabel="proportion of type 1 in diet",
                    title="Predator switching")
        axes[2].legend(fontsize=6, loc="upper left")
        fr = d[d.design == "fr"].copy(); fr["f1"] = fr.c1 / (fr.NZ * fr.T_meas); fr["n"] = fr.n1 / fr.L ** 3
        for k, (si, g) in enumerate(fr.groupby("search_image")):
            m = g.groupby("n").f1.mean()
            axes[3].plot(m.index, m.values, "o-", color=SERIES[k], ms=3,
                         label="no search image" if si == 1 else "search image")
        axes[3].set(xscale="log", xlabel="type-1 density (type 2 fixed)", ylabel="type-1 intake",
                    title="Type-1 functional response")
        axes[3].legend(fontsize=6, loc="upper left")
    else:
        pending(axes[2], "Predator switching:\nresults pending")
        pending(axes[3], "Type-1 functional response\nwith switching: results pending")
    # (e, f) gear
    if (RES / "gear_response.csv").exists():
        gr = pd.read_csv(RES / "gear_response.csv")
        for ax, mode, title in [(axes[4], "passive", "Stationary gear"), (axes[5], "active", "Towed gear")]:
            g = gr[gr["mode"] == mode]
            for k, ((resp, rho), h) in enumerate(g.groupby(["response", "rho"])):
                m = h.groupby("nu").f.mean()
                ax.plot(m.index, m.values, "o-" if rho == 1 or resp == "none" else "s--", ms=3,
                        color={"none": GREY, "avoid": SERIES[3], "attract": SERIES[0]}[resp],
                        label=f"{resp}" + ("" if resp == "none" else f", {rho:g} R"))
            ax.set(xlabel="prey speed", ylabel="catch per gear unit per time unit", title=title)
            ax.legend(fontsize=6, loc="upper left")
    else:
        pending(axes[4], "Stationary gear × prey response:\nresults pending")
        pending(axes[5], "Towed gear × prey response:\nresults pending")
    for k, ax in enumerate(axes):
        letter(ax, "abcdef"[k])
    fig.tight_layout()
    save(fig, "Fig7_measurement_management")


# ------------------------------------------------------------- Fig. S7: curve gallery
def fig_gallery(d, t):
    keys = list(t.key)
    base = d[d.trait == "baseline"].groupby("n").f.mean()
    half = int(np.ceil(len(keys) / 2))
    for part, ks in (("a", keys[:half]), ("b", keys[half:])):
        ncol = 5; nrow = int(np.ceil(len(ks) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(DOUBLE, 1.42 * nrow + 0.35), sharex=True)
        for ax, k in zip(axes.ravel(), ks):
            tr, lv = k.split("|")
            g = d[(d.trait == tr) & (d.level == lv)].groupby("n").f.mean()
            ax.plot(base.index, base.values, color=GREY, lw=1)
            ax.plot(g.index, g.values, "-o", color=SERIES[0], lw=0.9, ms=2)
            ax.set_xscale("log")
            sh = t.set_index("key").loc[k, "shape"]
            ax.set_title(f"{SHORT.get(k, tr + ('' if lv == '—' else ' ' + lv))}\n({sh})", fontsize=6,
                         fontweight="normal", pad=2)
            ax.tick_params(labelsize=6, length=2, pad=1)
            ax.spines[["top", "right"]].set_visible(False)
        for ax in axes.ravel()[len(ks):]:
            ax.axis("off")
        fig.supxlabel("prey density", fontsize=7)
        fig.supylabel("intake (captures per predator per time unit)", fontsize=7)
        fig.tight_layout(h_pad=0.6, w_pad=0.4)
        save(fig, f"FigS7{part}_curve_gallery")


if __name__ == "__main__":
    main()
