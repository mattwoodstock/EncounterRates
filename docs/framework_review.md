# Review of the original (2023–24) encounter-rate framework

This note records what was wrong with, or limiting about, the PlanktonIndividuals-based
code in `legacy/src/` and the 2024 draft (`legacy/encounter_experiments_2024_draft.docx`).
For each issue it gives the consequence and how `EncounterABM` handles it. Line numbers
refer to `legacy/src/annotated_code.jl`. `boundary_effects.jl` and
`poseidon_submission.jl` share the same logic; the differences are noted where relevant.

Severity: **A** = changes results qualitatively; **B** = biases numbers; **C** = design or
reproducibility issue.

---

## 1. Encounter detection

| # | Issue | Where | Sev. |
|---|---|---|---|
| 1.1 | The threshold is squared (`encounter_tresh_sq = encounter_tresh^2`), but `dist_3d` is a true distance (the sqrt *is* taken). The effective capture radius was 0.01² = 10⁻⁴ domain units (1 cm in the 100 m domain the draft describes), not the 1 m stated in the Methods. | l.72, l.385 | A |
| 1.2 | Because 10⁻⁴ is far below a step length, encounters only happen when a predator lands **exactly** on a prey. That happens through the "reach in one step → jump onto prey" rule (l.312–314). The true capture radius is therefore the predator's step length, `velo1·ΔT` (0.006 domain units), so it changes with speed and with the time step. | l.312–314 | A |
| 1.3 | Encounters are only checked at the end of each step. Prey that a predator passes through, or that move into and out of range within a step, are missed, so results depend on `ΔT`. | l.364–385 | B |
| 1.4 | Several predators can jump onto the same prey in one step, and each counts an encounter. One prey can be "consumed" more than once. | l.385–412 | B |

**EncounterABM:** an explicit capture radius `rc`, separate from step length. Continuous-time swept-sphere contact test (`first_contact`). Captures are resolved in time order so each prey and each predator captures at most once per step. Experiment E1 shows the swept test converges as Δt → 0 and the endpoint test does not.

## 2. Movement kinematics

| # | Issue | Where | Sev. |
|---|---|---|---|
| 2.1 | Random moves use `vec[idim] = 2rand()-1` per axis, **not normalised**. Step length varies from 0 to √3 × speed (mean ≈ 0.96×), and directions are biased toward the cube diagonals. | l.187, l.330 | B |
| 2.2 | Directed moves (prey escape, predator approach) use `Optim.optimize` inside a **box** `[x−d, x+d]³`. The optimum lies at a box corner, so directed movers travel up to √3 × their nominal speed (+73 %). The speed ratio the draft reports is not the one actually simulated. | l.31–34, l.58–61 | A |
| 2.3 | The prey objective (maximise the *sum* of Euclidean distances to visible predators) ignores the periodic boundary. A predator just across the boundary appears ~1 domain away, so prey can flee *toward* it. Summed distance is also dominated by far predators rather than the nearest threat. | l.22–24 | A |
| 2.4 | Running a numerical optimiser per agent per step to choose a heading is expensive, and its answer is determined by the box geometry rather than by biology. The intended behaviours ("move directly away", "move directly toward") have closed-form headings. | l.26–64 | C |
| 2.5 | The `boundary_effects.jl` / `poseidon_submission.jl` versions use only the nearest predator, so the experiments did not all run the same escape rule. | l.198 there | C |
| 2.6 | Order of updates: all prey move first, then predators move knowing the prey's new positions. This gives predators an information advantage, which inflates capture of fast prey. | l.165–360 | B |

**EncounterABM:** unit heading vectors with exact speeds. Synchronous update (everyone decides from the state at time t). Closed-form pure-pursuit and escape headings using minimum-image vectors. Escape is either from the nearest predator or along the inverse-square–weighted sum over all visible predators (a risk gradient). Cruising is a correlated random walk with an explicit persistence time, which spans the ballistic-to-diffusive range of Visser & Kiørboe (2006).

## 3. Scales, run length, and what was actually measured

Rescaling the original parameters to the predator's detection radius R (= 0.492 domain units) and the time R/v:

| quantity | original | in units of R, R/v |
|---|---|---|
| predator step | 0.006 | 0.012 R |
| effective capture radius | 0.006 (step length) | 0.012 R |
| handling time | 8 steps | 0.10 R/v |
| run length | 300 steps | **3.7 R/v** |
| predator perception volume | 50 % of domain | — |

| # | Issue | Sev. |
|---|---|---|
| 3.1 | **No burn-in and a very short run.** A predator crosses its own detection radius only ~3.7 times per run, so most encounters come from the random initial positions and the spatial structure never settles. The reported "local density" was taken at step 300, while the system was still changing. | A |
| 3.2 | Handling time (0.1 R/v) is tiny compared with pursuit time (~R/v), so the saturation in Fig. 2 cannot come from handling. It must come from pursuit time, which the analysis did not measure. This undermines fitting `aP/(1+ahP)` with h fixed at 8 min (`data exploration.R` l.175–193). | A |
| 3.3 | Predators see 50 % of the domain, so with 100 predators almost every prey is always visible to several of them. Encounter-rate theory (and most real systems) has perception volume ≪ volume per predator. | B |
| 3.4 | `res.encounters` stores the encounter rate of the **whole predator population** per step, and the R fit uses prey *number*, not density. Fitted values of `a` are therefore population-level and have mixed units. Table 2 values are not per-capita attack rates. | B |
| 3.5 | `res.densities` is overwritten by each replicate, so only the last replicate is kept. | C |
| 3.6 | `update!(sim)` (PlanktonIndividuals) runs phytoplankton physiology with zero diffusion. It adds run time but does nothing to the encounter process. The "10 m"/"100 m" grid extent is never used, since positions live in [0, 1]³. | C |
| 3.7 | Respawned prey are placed uniformly, including next to predators, which the draft notes. That is consistent with constant density, but it means some captures need no pursuit. These should be logged separately. | C |

**EncounterABM:** all parameters non-dimensional (R = 1, predator speed = 1). Burn-in (20 R/v) followed by a 200 R/v measurement window. Perception volume ≈ 0.4 % of the domain per predator. Rates are per predator per unit time, and densities are per volume. Every pursuit episode is logged: start, end, success or failure, duration.

## 4. Inference and interpretation

| # | Issue | Sev. |
|---|---|---|
| 4.1 | **Circularity.** The simulation already produces the functional response, and its own handling and pursuit dynamics set the saturation. Fitting a Type II curve to that output and then plugging *local* densities back into the fitted curve to estimate "consumption" (draft eq. 2, Fig. 5) uses the model twice. | A |
| 4.2 | **Jensen's inequality is applied backwards.** For a concave (Type II) response, E[f(X)] ≤ f(E[X]): prey heterogeneity *lowers* the average intake even when the mean local density equals the global density. The draft's C_local < C_global combines this variance effect with a second, separate effect: the mean local density is itself lower, because prey avoid predators and recently eaten prey leave a gap. These need separating. In EncounterABM the clean statistic is the predator–prey pair-correlation function g(r). g(r ≤ R) < 1 is a "depletion halo". The corresponding mean-field correction to encounter rate is the spatial-moment idea of Barraquand & Murrell (2013). | A |
| 4.3 | "Predators should not catch prey faster than themselves" was treated as a model failure. It is an established emergent result of group chase-and-escape models (Kamimura & Ohira 2010; Angelani 2012; Janosov et al. 2017). In the original code, though, the box-bound speed artefact (2.2) and the prey-first update (2.6) are alternative explanations. EncounterABM experiment E3 tests it cleanly by varying predator density. | B |
| 4.4 | No analytic benchmark. Without behaviour, the model should reproduce the Gerritsen & Strickler (1977) ideal-gas encounter kernel. The original code was never checked against it. EncounterABM passes this test (E0 and `test/runtests.jl`). | B |
| 4.5 | The ODD protocol (Grimm et al. 2020) is expected for an individual-based-model paper. The draft has no ODD. | C |

## 5. Reproducibility

* Hard-coded working directories (`cd("D:/pz_encounter")`, `setwd(...)`).
* No random seeds, so replicates cannot be reproduced.
* Three diverging copies of the same script.
* No tests.
* Results were written as positional CSVs with no headers.

**EncounterABM:** a single package (`EncounterABM/`) with a test suite, seeded replicates, CSVs with headers, and one driver script per experiment (`experiments/run_experiments.jl`). It uses only Julia's standard library.
