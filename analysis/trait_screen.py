"""Trait screen: effect of each predator/prey trait on the fitted functional response.

    python3 analysis/trait_screen.py   → results/trait_screen_fits.csv, figures/fig5_trait_screen.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[1]
RES, FIG = ROOT / "results", ROOT / "figures"
CAT = ["#257de0", "#f47230", "#00b894"]
TEXT2 = "#666666"


def type2(n, a, h):
    return a * n / (1 + a * h * n)


def real(n, a, h, q):
    return a * n**q / (1 + a * h * n**q)


def fit(d):
    g = d.groupby("n").f.agg(["mean", "std"]).reset_index()
    if (g["mean"] > 0).sum() < 4:
        return dict(a=np.nan, h=np.nan, q=np.nan, fmax=g["mean"].max(), dome=False, shape="no predation")
    sig = np.maximum(g["mean"] * 0.05, g["std"].fillna(0)) + 1e-3
    def best(fun, starts, bounds):
        out, sse = None, np.inf
        for p0 in starts:
            try:
                par, _ = curve_fit(fun, g.n, g["mean"], p0=p0, sigma=sig, bounds=bounds,
                                   maxfev=50000)
                e = np.sum(((fun(g.n, *par) - g["mean"]) / sig) ** 2)
                if e < sse:
                    out, sse = par, e
            except (RuntimeError, ValueError):
                pass
        return out
    p2 = best(type2, [[3, 2], [1, 5], [0.3, 10]], (0, [1e3, 1e3]))
    p3 = best(real, [[3, 2, 1], [1, 5, 2], [5, 5, 3], [0.5, 6, 1.5]], ([0, 0, 0.3], [1e4, 1e3, 5]))
    a, h = (p2 if p2 is not None else (np.nan, np.nan))
    q = p3[2] if p3 is not None else np.nan
    # dome-shaped (type IV) response: intake falls at high density; neither model applies
    dome = g["mean"].iloc[-1] < 0.8 * g["mean"].max()
    # abrupt (digestion-limited) saturation: intake reaches its plateau by the third density and
    # stays flat; the generalised exponent then describes the corner, not a sigmoid
    m = g["mean"].values
    abrupt = (not dome) and m[2] >= 0.9 * m.max() and m[-4:].std() < 0.05 * m.max()
    shape = "no predation" if m.max() < 0.005 else "dome (type IV)" if dome else "abrupt saturation" if abrupt else (
        "sigmoid (type III)" if q > 1.3 else "sublinear" if q < 0.92 else "type II")
    if dome or abrupt:
        q = np.nan
    return dict(a=a, h=h, q=q, fmax=g["mean"].max(), dome=dome, shape=shape)


def tornado(t, groups, colours, fname):
    """Log2 change in attack rate and maximum intake, and exponent q, for each trait level."""
    s = t[~t.trait.isin(["baseline"])].copy()
    s["label"] = s.trait + np.where(s.level == "—", "", " (" + s.level + ")")
    order = {g: k for k, g in enumerate(groups)}
    s["_o"] = s.group.map(order)
    s = s.sort_values(["_o", "trait", "level"], kind="stable")
    y = np.arange(len(s))[::-1]
    fig, axes = plt.subplots(1, 3, figsize=(10, 0.24 * len(s) + 1.2), sharey=True)
    cols = s.group.map(colours)
    for ax, col, title in [(axes[0], "a_ratio", "attack rate a"),
                           (axes[1], "fmax_ratio", "maximum intake"),
                           (axes[2], "q", "shape exponent q")]:
        v = s[col].values.astype(float)
        if col != "q":
            v = np.log2(np.clip(v, 1 / 64, 64))
            ax.axvline(0, color=TEXT2, lw=0.8)
            ax.set_xlabel(f"log₂ change in {title}")
        else:
            ax.axvline(1, color=TEXT2, lw=0.8)
            ax.set_xlabel("generalised exponent q (1 = type II)")
            ax.set_xlim(0.5, 5.2)
        ax.barh(y, v - (1 if col == "q" else 0), left=(1 if col == "q" else 0), color=cols,
                height=0.7)
        if col == "q":                       # dome-shaped responses have no meaningful q
            for yi, sh in zip(y, s["shape"].values):
                if sh in ("dome (type IV)", "abrupt saturation", "no predation"):
                    ax.text(1.05, yi, sh, va="center", fontsize=6.5, color=TEXT2)
        ax.grid(axis="x", color="#e5e5e5", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(s.label, fontsize=7)
    handles = [plt.Rectangle((0, 0), 1, 1, color=colours[g]) for g in groups if g in set(s.group)]
    fig.legend(handles, [g for g in groups if g in set(s.group)], loc="lower center",
               ncol=len(handles), frameon=False, fontsize=8, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(FIG / fname, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    d = pd.read_csv(RES / "traits.csv", dtype={"level": str})
    key = lambda x: x.trait + "|" + x.level
    for name in ("traits_fix.csv", "traits_alarm.csv", "traits_confusion.csv", "realism.csv",
                 "vigilance.csv"):   # corrections replace original rows; new settings are added
        fix = RES / name
        if fix.exists():
            b = pd.read_csv(fix, dtype={"level": str})
            d = pd.concat([d[~key(d).isin(set(key(b)))], b], ignore_index=True)
    d.to_csv(RES / "traits_merged.csv", index=False)
    rows = []
    for (trait, level, group), g in d.groupby(["trait", "level", "group"], sort=False):
        r = fit(g)
        r.update(trait=trait, level=level, group=group,
                 crowding=g.crowding.mean() if "crowding" in g else np.nan,
                 captures=g.captures.sum())
        rows.append(r)
    t = pd.DataFrame(rows)
    b = t[t.trait == "baseline"].iloc[0]
    t["a_ratio"] = t.a / b.a
    t["h_ratio"] = t.h / b.h
    t["fmax_ratio"] = t.fmax / b.fmax
    t.to_csv(RES / "trait_screen_fits.csv", index=False, float_format="%.4g")
    print(t[["group", "trait", "level", "a", "h", "q", "a_ratio", "h_ratio", "fmax_ratio",
             "crowding"]].round(3).to_string())

    main_groups = ["reference", "prey", "predator", "environment"]
    tornado(t[t.group.isin(main_groups)], main_groups,
            {"reference": TEXT2, "prey": CAT[0], "predator": CAT[1], "environment": CAT[2]},
            "fig5_trait_screen.png")
    ext_groups = ["comparison", "manoeuvrability", "satiation", "school manoeuvres", "vigilance"]
    comp = t[(t.trait + "|" + t.level).isin([
        "blind prey|—", "prey escape speed|0.9", "protean escape|1.5", "schooling|cohesive flight",
        "refuge (constant number)|10", "schooling + alarm|—"])].copy()
    comp["group"] = "comparison"
    ext = pd.concat([comp, t[t.group.isin(ext_groups)]], ignore_index=True)
    if len(ext) > len(comp):
        tornado(ext, ext_groups, {"comparison": TEXT2, "manoeuvrability": CAT[0],
                                  "satiation": CAT[1], "school manoeuvres": CAT[2],
                                  "vigilance": "#b5179e"}, "fig7_extended_traits.png")

    # curves for traits that change the shape or scale of the response
    show = [("baseline", "—", "baseline", "#191919"),
            ("refuge (constant number)", "10", "refuge, 10 places", CAT[0]),
            ("refuge (constant number)", "50", "refuge, 50 places", "#0f4a96"),
            ("refuge (constant proportion)", "0.5", "refuge, proportion 0.5", "#84b9f3"),
            ("schooling", "cohesive flight", "schooling", CAT[1]),
            ("schooling + confusion", "—", "schooling + confusion, no miss pause", "#f2a600"),
            ("schooling + confusion", "miss pause 1", "schooling + confusion, miss pause 1", "#b5179e"),
            ("prey burst endurance", "1", "prey burst endurance 1", CAT[2])]
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for trait, level, lab, c in show:
        g = d[(d.trait == trait) & (d.level == level)].groupby("n").f.mean()
        ax.plot(g.index, g.values, "o-", color=c, ms=3.5, lw=1.5, label=lab)
    ax.set(xscale="log", xlabel="prey density n", ylabel="captures per predator per time unit")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#e5e5e5", lw=0.6)
    ax.legend(fontsize=7, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIG / "fig6_trait_curves.png", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
