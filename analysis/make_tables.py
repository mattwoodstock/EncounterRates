"""Statistics tables for the manuscript (Table 5 and Table S2), injected between markers.

    python3 analysis/make_tables.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES, MS = ROOT / "results", ROOT / "manuscript" / "manuscript.md"
HEAD = ["baseline|—", "blind prey|—", "prey escape speed|0.9", "prey flight-initiation radius|2",
        "prey reaction latency|1", "refuge (constant number)|10", "refuge (constant number)|50",
        "refuge (constant proportion)|0.5", "schooling|cohesive flight", "schooling + alarm|—",
        "schooling + confusion|miss pause 1", "vigilance (schooling)|g = 0.5",
        "strike success|0.25", "predator chase endurance|1", "predator turning radius|0.3",
        "turning radii + chase give-up|—", "satiation|—", "satiation|escape speed 0.9"]


def ci(r, k):
    if not np.isfinite(r.get(f"ratio_{k}", np.nan)):
        return "NA"
    f = (lambda v: f"{v:.3f}") if r[f"ratio_{k}"] < 0.1 else (lambda v: f"{v:.2f}")
    return f"{f(r[f'ratio_{k}'])} ({f(r[f'ratio_{k}_lo'])}–{f(r[f'ratio_{k}_hi'])})"


def q(v):
    return "NA" if not np.isfinite(v) else ("< 0.001" if v < 0.001 else f"{v:.3f}")


def build(keys=None):
    t = pd.read_csv(RES / "stats_trait_vs_baseline.csv", dtype={"level": str})
    s = pd.read_csv(RES / "stats_shape_selection.csv", dtype={"level": str})
    t["key"] = t.trait + "|" + t.level; s["key"] = s.trait + "|" + s.level
    m = s.merge(t, on=["key", "trait", "level"], how="left", suffixes=("", "_t"))
    if keys:
        m = m.set_index("key").loc[[k for k in keys if k in set(m.key)]].reset_index()
    lines = ["| Setting | Attack-rate ratio (95% CI) | $q_{\\text{FDR}}$ | Handling-time ratio (95% CI) | $q_{\\text{FDR}}$ | Best shape (QAICc weight) | $q$ | $P$ ($q$ = 1) |",
             "|---|---|---|---|---|---|---|---|"]
    for _, r in m.iterrows():
        name = r.trait + ("" if r.level == "—" else f" ({r.level})")
        name = (name.replace("behaviour", "behavior").replace("manoeuvres", "maneuvers")
                .replace("manoeuvrability", "maneuverability").replace("generalised", "generalized"))
        if r.trait == "baseline":
            a = h = "1 (reference)"; qa = qh = "NA"
        else:
            a, h, qa, qh = ci(r, "a"), ci(r, "h"), q(r.get("q_a", np.nan)), q(r.get("q_h", np.nan))
        best = r.best
        wcol = {"type II": "w_type II", "abrupt (capped linear)": "w_abrupt (capped linear)",
                "type IV (dome)": "w_type IV (dome)"}.get(best, "w_type III")
        w = r.get(wcol, np.nan)
        best = best.replace("generalised", "generalized")
        bs = best if not np.isfinite(w) else f"{best} ({w:.2f})"
        qq = "NA" if not np.isfinite(r.q) or best == "no predation" else f"{r.q:.2f}"
        pq = q(r.p_q_eq_1)
        if best.startswith("abrupt") or best.startswith("type IV"):
            # type II and generalized parameters do not describe these shapes
            a = h = qa = qh = qq = pq = "NA"
        lines.append(f"| {name} | {a} | {qa} | {h} | {qh} | {bs} | {qq} | {pq} |")
    return "\n".join(lines)


def inject(text, tag, body):
    a, b = f"<!-- {tag} -->", f"<!-- /{tag} -->"
    i, j = text.index(a) + len(a), text.index(b)
    return text[:i] + "\n" + body + "\n" + text[j:]


def main():
    s = MS.read_text()
    s = inject(s, "TABLE5", build(HEAD))
    s = inject(s, "TABLES2", build())
    MS.write_text(s)
    print("tables injected")


if __name__ == "__main__":
    main()
