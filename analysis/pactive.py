"""Capture probability per active chase for runs in which predators can rest.

Reads results/pactive/<name>.csv (reruns of the affected settings with the original seeds,
experiments/rerun_pactive.jl), checks that captures match the original results/<name>.csv
exactly, and writes results/pactive_summary.csv with the episode-based p (successes /
episodes, which counts prey passing a resting predator as failed chases) beside the
active-chase p (successes / chases with at least one step of pursuit), by setting.
"""
from pathlib import Path
import numpy as np
import pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
GROUP = {"traits": ["trait", "level"], "traits_confusion": ["trait", "level"],
         "realism": ["trait", "level"], "replicates": ["trait", "level"], "school_size": [],
         "light": [], "fish": [], "fish_pause": [], "fish_gut": []}


def norm(x):
    """Key column as text, with numbers written to 9 significant digits."""
    v = pd.to_numeric(x, errors="coerce")
    return np.where(v.notna(), v.map(lambda y: f"{y:.9g}"), x.astype(str))


def check(name):
    new = pd.read_csv(RES / "pactive" / f"{name}.csv")
    # a capture counts as a chase even without a step of pursuit (see EncounterABM.jl)
    new["active_episodes"] = new.successes + new.active_episodes - new.active_successes
    new["active_successes"] = new.successes
    new["p_capture_active"] = new.successes / new.active_episodes.where(new.active_episodes > 0)
    old = pd.read_csv(RES / f"{name}.csv")
    cols = list(old.columns)
    inputs = cols[cols.index("NZ"):cols.index("seed") + 1]
    meta = cols[cols.index("prey_frac_fleeing") + 1:]
    key = [c for c in inputs + meta if c in new and c not in ("run_id", "n")]
    for c in key:
        old[c], new[c] = norm(old[c]), norm(new[c])
    m = new.merge(old[key + ["captures", "episodes"]].drop_duplicates(key), on=key, how="left",
                  suffixes=("", "_orig"))
    bad = (m.captures != m.captures_orig).sum()
    return new, m, bad


def setting_cols(name, d):
    meta = [c for c in GROUP.get(name, []) if c in d]
    extra = {"light": ["I", "pupil_ratio", "c_prey", "phi", "c_att"], "fish": ["phi"],
             "fish_pause": ["rest_miss", "phi"], "school_size": ["setting", "NP"]}.get(name, [])
    return meta + [c for c in extra if c in d and c not in meta]


if __name__ == "__main__":
    rows = []
    for n in GROUP:
        f = RES / "pactive" / f"{n}.csv"
        if not f.exists():
            continue
        new, m, bad = check(n)
        print(n, len(new), "rows; matched", m.captures_orig.notna().sum(), "; capture mismatches", bad)
        assert bad == 0
        g = setting_cols(n, new) or ["rest_miss"]
        for k, d in new.groupby(g):
            k = k if isinstance(k, tuple) else (k,)
            ok = d[d.episodes > 0]
            rows.append(dict(experiment=n, setting="; ".join(f"{c}={v}" for c, v in zip(g, k)),
                             runs=len(d), captures=int(d.captures.sum()), giveups=int(d.giveups.sum()),
                             episodes=int(d.episodes.sum()), active_chases=int(d.active_episodes.sum()),
                             p_episode=d.successes.sum() / max(d.episodes.sum(), 1),
                             p_active=d.active_successes.sum() / max(d.active_episodes.sum(), 1),
                             p_episode_mean=ok.p_capture.mean(), p_active_mean=ok.p_capture_active.mean()))
    out = pd.DataFrame(rows)
    out.to_csv(RES / "pactive_summary.csv", index=False, float_format="%.4g")
    print(out.assign(diff=out.p_active - out.p_episode).sort_values("diff").tail(12).to_string())
