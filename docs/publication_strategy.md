# Publication strategy: target journals and what is needed for high impact

## Honest assessment of the current draft

**What it has.**
- A clean, general theoretical result: perception asymmetry decides whether prey behaviour acts on the attack rate (avoidance) or on handling time (evasion), via a = βp and h = τh + t̄ₚ/p.
- A validated, time-step-robust algorithm.
- A link to fisheries (passive vs. active gear).
- A route into ecosystem models (SwimmingIndividuals).

**What it lacks for a top-tier journal.**
1. **Empirical confrontation.** The FoRAGE test of the handling-time prediction is mixed: supported for fish predators only (n = 18 immobile-prey curves) and not overall. High-impact journals will want a cleaner data test or a convincing reason the lab data cannot show the effect, such as truncated chases in small arenas.
2. **Analytic generality.** The capture probability p(ν, ρ) and the pursuit time t̄ₚ(ν, ρ) are currently numerical. Closed-form or scaling approximations, e.g. t̄ₚ ≈ (1 − ρ)/(1 − ν E[cos θ]) + (ρ − r_c)/(1 − ν), would turn simulation results into theory.
3. **A demonstrated ecosystem consequence.** Showing that the closure changes a prediction people care about would make the paper consequential rather than technical. Candidates: predation mortality, diel vertical migration (DVM) patterns or fishery yield in SwimmingIndividuals; stability in a Rosenzweig–MacArthur or size-spectrum model.
4. **Realistic parameters with data provenance.** Swimming speeds, endurance and flight-initiation distances for the focal pair currently come from rules of thumb.

## Candidate journals (ordered by ambition)

| Tier | Journal | Fit | What it would take |
|---|---|---|---|
| Broad, high impact | *Nature Ecology & Evolution*, *PNAS* | General principle + data + ecosystem consequence | All four gaps closed; the headline would be "perception asymmetry sets which functional-response parameter behaviour controls", supported by a comparative data test and an ecosystem-scale demonstration |
| Field-leading ecology | *Ecology Letters* | Concise conceptual advance with a data test | Gaps 1–2 closed; 5,000 words, 6 figures |
| Field-leading theory | *The American Naturalist* | Theory + model, data optional | Gap 2 closed; the current draft is closest to this |
| Biology broad | *Proceedings of the Royal Society B* | Mechanism + behaviour + data | Gap 1 or 4 strengthened |
| Ecosystem/fisheries | *Fish and Fisheries*, *ICES JMS* | Gear and ecosystem-model closure | Gaps 3–4; better as the companion fisheries paper |
| Methods/modelling | *Methods in Ecology and Evolution*, *Ecological Modelling*, *PLoS Comput Biol* | Algorithm + closure + diagnostics | Already close; a lower-risk fallback |

**Recommendation.** Aim for *Ecology Letters* or *American Naturalist* with the theory paper. Doing so requires the analytic approximations (gap 2) and a tighter data test (gap 1). Then use the SwimmingIndividuals closure (gap 3) as either the final section or the second paper. If the ecosystem demonstration turns out striking, for example a qualitative change in DVM or predation mortality patterns, the combined package becomes a *Nature Ecology & Evolution* / *PNAS* candidate.

## Concrete additions, in priority order

1. Derive approximations for p and t̄ₚ, and check them against simulations. This is analytic work.
2. Improve the data test. Restrict FoRAGE to aquatic visual predators on mobile prey. Add arena size as a covariate, since the prediction is that pursuit cost shows up only in large arenas. Alternatively, use field chase data such as video or biologging of capture success and chase duration.
3. Implement the closure in SwimmingIndividuals: capture probability and pursuit time replace the passive-prey travel time. Then report one ecosystem-level difference.
4. Obtain literature values for burst and cruise speeds, endurance, and flight-initiation distance for the focal pair, with citations, to replace the illustrative values.
5. Write Fig. 1 (the conceptual schematic) and the full ODD (Appendix S1).

## Update (December 2026)

Decision: Ecology Letters (Letter format), headline = perception order ("who sees whom first").
Since the first assessment we added: closed-form theory (gap 2, done); literature-based
empirical support for the threshold (light/turbidity, reaction distance, field encounter rates);
an optics-based crepuscular scenario; a literature-parameterised mackerel–clupeid pair with an
out-of-sample check of per-chase capture success. Remaining for a PNAS/NEE reach: a direct
quantitative field test of the threshold, and the closure implemented in SwimmingIndividuals.

## Update after mock review (December 2026)

Reframed around the modelling framework (separating encounter from capture,
time-step independence, decomposition into functional-response parameters) with perception
order as the main ecological insight rather than a law. Claims tempered; sensitivity analysis
added (Table S1). Open question for the authors: Ecology Letters versus a methods-forward
submission to Methods in Ecology and Evolution (see docs/reviewer_report_ecology_letters.md).

Decisions (December 2026): target Ecology Letters; keep the title "Separating encounter from
capture: an individual-based framework linking predator and prey movement to functional
responses"; keep both applications (light/eye-size scenario, mackerel–clupeid pair) in the main
text as illustrative sections.

Refocus (December 2026): the paper is organised around one hypothesis, that prey escape
behaviour modulates predator functional response curves, with three predictions (P1 attack
rate, P2 handling time, P3 curve shape). Every scenario is reported as evidence for or against
these predictions (manuscript Table 3). Title changed accordingly; revert if preferred.
