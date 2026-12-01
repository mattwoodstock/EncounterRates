# EncounterRates

How does animal behaviour (prey escape speed and detection range) change predator–prey
encounter rates and the parameters of the functional response?

This repository contains a minimal, non-dimensional, 3D individual-based model
(`EncounterABM`), the experiments and figures for the manuscript, and the original
PlanktonIndividuals-based code (`legacy/`).

## Layout

| Path | Contents |
|---|---|
| `EncounterABM/` | Julia package (standard library only): model, analytic benchmarks, tests |
| `experiments/run_experiments.jl` | Runs experiments E0–E5 and writes `results/*.csv` |
| `analysis/make_figures.py` | Fits and figures → `figures/*.png`, `results/fr_fits.csv` |
| `manuscript/` | Manuscript draft (Markdown + BibTeX; render with pandoc) |
| `docs/framework_review.md` | What was wrong with the original framework, and the fixes |
| `docs/questions_for_author.md` | Open design and methodology decisions |
| `docs/publication_strategy.md` | Target journals and what is needed for high impact |
| `analysis/fish_scaling.py` | Maps a piscivore–forage fish pair to model units (SwimmingIndividuals visual model) |
| `analysis/forage_diagnostic.py` | Model-vs-data test of the handling-time prediction with FoRAGE |
| `legacy/` | Original 2023–24 code, outputs and draft (kept for reference) |

## Reproduce

```bash
julia --project=EncounterABM -e 'include("EncounterABM/test/runtests.jl")'
```

```bash
julia -t auto --project=EncounterABM experiments/run_experiments.jl
```

```bash
python3 analysis/make_figures.py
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
