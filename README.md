# EncounterRates

Does prey behaviour modulate predator functional response curves (attack rate, handling time
and shape)?

**Main result:** prey flight lowers the attack rate only when prey react before predators
detect them (flight-initiation distance > predator detection distance); otherwise it acts after
the encounter, on capture probability and pursuit time (effective handling time). A screen of
19 traits shows that schooling lowers the attack rate by about 80%, and that refuges with a
fixed number of places are the only behaviour that turns a type II response into type III.
For realistic fish handling times, behaviour acts mainly through the attack rate.

This repository contains a minimal, non-dimensional, 3D individual-based model
(`EncounterABM`), the experiments and figures for the manuscript, and the original
PlanktonIndividuals-based code (`legacy/`).

## Layout

| Path | Contents |
|---|---|
| `EncounterABM/` | Julia package (standard library only): model, analytic benchmarks, tests |
| `experiments/run_experiments.jl` | Runs experiments (validation, timestep, factorial, predators, gear, fish, light, sensitivity, traits, traits_fix, traits_alarm, traits_confusion) → `results/*.csv` |
| `analysis/make_all_figures.sh` | Rebuilds every figure, statistic and manuscript table from `results/` |
| `analysis/figio.py`, `analysis/palette.py` | Figure export (600 dpi PNG, LZW TIFF in `figures/tiff/`, vector PDF in `figures/pdf/`; Wiley widths 82 / 173 mm) and Wes Anderson colours |
| `analysis/make_figures.py`, `analysis/main_figures.py`, `analysis/fig1_concept.py` | Main and supporting figures |
| `analysis/stats.py`, `analysis/make_tables.py` | Quasi-Poisson statistics (trait vs baseline, QAICc shape selection, GLMs) and Tables 5 / S2 |
| `manuscript/` | Manuscript draft (Markdown + BibTeX; render with pandoc) |
| `docs/framework_review.md` | What was wrong with the original framework, and the fixes |
| `docs/questions_for_author.md` | Open design and methodology decisions |
| `docs/publication_strategy.md` | Target journals and what is needed for high impact |
| `analysis/fish_scaling.py` | Maps a piscivore–forage fish pair to model units (SwimmingIndividuals visual model) |
| `analysis/forage_diagnostic.py` | Model-vs-data test of the handling-time prediction with FoRAGE |
| `analysis/theory.py` | Closed-form approximations (avoidance factor, pursuit time) vs simulations |
| `analysis/trait_screen.py` | Trait screen fits and Figs 5–6 → `results/trait_screen_fits.csv` |
| `legacy/` | Original 2023–24 code, outputs and draft (kept for reference) |

## Reproduce

```bash
julia --project=EncounterABM -e 'include("EncounterABM/test/runtests.jl")'
```

```bash
julia -t auto --project=EncounterABM experiments/run_experiments.jl
```

```bash
bash analysis/make_all_figures.sh /path/to/FoRAGE_V6_November_2026_sources_and_meta.csv
```

```bash
python3 analysis/forage_diagnostic.py /path/to/FoRAGE_V6_November_2026_sources_and_meta.csv
```

FoRAGE data: github.com/jpdelong/FoRAGE-database (archive: KNB doi:10.5063/F17H1GTQ); not redistributed here.

```bash
cd manuscript && pandoc manuscript.md --citeproc -o manuscript.docx
```

The full experiment set takes about 10–20 minutes on 4 threads. Every run is seeded.

## Model in one paragraph

Lengths are in units of the predator detection radius R; time is in units of R/u (u =
predator speed). Predators search with a correlated random walk, chase the nearest prey
within R (pure pursuit), and handle each capture for τh. Prey within ρR of a predator
flee along the inverse-square risk gradient at speed ν; otherwise they cruise. Capture is
detected in continuous time (swept-sphere test), so results do not depend on Δt. Captured
prey respawn uniformly, which keeps density constant. Every pursuit episode is logged, so
the intake rate decomposes into a detection rate λ, a capture probability p and a pursuit
time t̄ₚ: f = λp / (1 + λt̄ₚ + λpτh), i.e. a type II response with a = βp and
h = τh + t̄ₚ/p.
