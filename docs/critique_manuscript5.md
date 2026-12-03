# Critique of Manuscript 5 (December 2026)

Reviewer stance: Ecology Letters referee with a field and empirical background. The anticipated
headline objection is "this is model output, and real predators and prey may not behave this way."
Section 1 is how the paper should defend itself against that objection. Sections 2–4 are the other
problems a referee is likely to raise.

## 1. Defending model output against field and empirical data

### 1.1 Change what the paper claims
- Present the paper as mechanistic theory that makes testable, conditional predictions, not as a
  quantitative forecast for any real system. Ecology Letters publishes theory papers, but referees
  will hold a paper to the claims it makes.
- Claim three things only: (i) the **direction** of each effect, (ii) **which parameter** it acts on
  (attack rate, handling time or shape), and (iii) the **conditions** that switch an effect on or off.
  These conditions are dimensionless ratios that can be measured: prey escape speed to predator
  speed, flight-initiation distance (FID) to detection distance, refuge capacity to the number of
  prey threatened at once, and physiological handling time to chase duration.
- Do not present simulated magnitudes (for example "lowered the attack rate by up to 99%") as
  properties of nature. Give each magnitude together with the ratio that produced it.
- Phrase results so they say what the model predicts, not what nature does. The last sentence of
  the abstract and the opening of the Discussion currently state general truths.

### 1.2 Show the model works inside the observed parameter space
- Add a "realism envelope" figure or table that plots every simulated setting in dimensionless
  space, overlaid on published ranges:
  - **ν/u:** burst-speed ratios of prey and predatory fishes.
  - **ρ:** FID or reactive distance relative to predator detection distance (Stankowich & Blumstein
    2005 meta-analysis, Domenici 2010 review, Walker et al. 2005).
  - **Strike success:** Juanes 2002, Turesson et al.
  - **School sizes and densities:** Pitcher & Parrish; Handegard et al. 2012.
  - **Handling and digestion times:** FoRAGE.
- Settings outside the observed envelope (prey faster than predators, ρ = 2) remain useful as
  bounds, but they should be labeled as bounds.
- Convert non-dimensional prey densities into real units for one or two systems, so readers can
  see which part of the curve real populations occupy. For example, with R ≈ 1 m, n = 0.01–2 means
  0.01–2 fish per m³. Without this, a referee will ask whether the type III region lies at
  densities that ever occur in nature.

### 1.3 Validate against several empirical patterns at once
Use pattern-oriented modeling (Grimm et al. 2005, Science): show that one parameter set reproduces
several independent patterns that were not used to build it. Some of these already exist and
others are cheap to add.

| Pattern | Data | Status |
|---|---|---|
| Mass-action encounter kernel | Gerritsen & Strickler 1977 | done (Fig. S1) |
| Escape probability rises with reaction distance | Walker et al. 2005; Milton 2023 | **add**: model p against ρ, from existing output |
| Capture success falls with school size | Landeau & Terborgh 1986 | **add**: confusion runs across school sizes |
| Per-chase success of piscivores | Juanes 2002; Turesson | done, but a weak test |
| No pursuit signal in handling times | FoRAGE | done (Appendix S3) |
| Detecting refuge type III depends on experimental design | FoRAGE V6 type III fits | **new**, preliminary, see 1.4 |
| Gear: herding and attraction raise catch, avoidance lowers it | Fréon & Misund; Stoner 2004 | qualitative only |

### 1.4 New preliminary test with independent data
FoRAGE V6 compares type II and refuge type III fits for 2,719 predator functional responses from 515
sources, scored by cross-validated expected log predictive density (ELPD). I checked whether
the type III form was preferred more often under the experimental conditions in which our depletion
experiment predicts refuge type III should be detectable. The model predicts it should be more
detectable when prey are replaced and when several predators share an arena. The test was a
logistic GLM with ELPD > 0 as the response and standard errors clustered by source, controlling for
prey mobility and dimensionality:
- **Prey replaced:** odds ratio 1.83 (95% CI 1.11–2.99), P = 0.017.
- **More than one predator per arena:** odds ratio 1.43 (0.98–2.07), P = 0.06.
- **Mobile vs passive prey:** no difference.

Both effects point in the direction the model predicts. Three caveats apply:
- The ELPD differences are mostly small, so the binary outcome is weak.
- The test was devised after the model result, so it should be reported as an exploratory check
  of a model prediction, not as a confirmatory test.
- Designs may differ for other reasons.

Even with those caveats, this is the kind of independent, non-obvious agreement that answers the
"model output" objection.

The same database gave **no** difference in attack rate between mobile and passive prey after
controlling for mass and dimensionality (log₁₀ ratio +0.16, 95% CI −0.29 to 0.62). The model
predicts this ambiguity: prey movement alone raises the attack rate (blind prey ×1.13), while
early flight lowers it, so the mobile-vs-passive contrast does not test P1. State this explicitly,
because a referee may run the same test. A real test of P1 needs prey vigilance or FID data, which
FoRAGE does not record.

### 1.5 State what would refute each prediction
Add a "would be refuted by" column to Table 4. Examples:
- **P1:** paired measurements in which prey with FID > predator detection distance show attack
  rates no lower than prey with FID < detection distance.
- **P3 (refuges):** experiments that vary refuge number and find no sigmoid response when refuge
  capacity is comparable to the number of prey threatened at once.
- **Schooling:** grouped prey that show attack rates equal to or higher than solitary prey at low
  density.

This shows the hypothesis is falsifiable and turns the paper into a research program.

### 1.6 Make the most of robustness that does not depend on calibration
- The closed-form results (Eqs 3–4) contain no fitted parameters and reproduce the simulations.
  Move this result earlier and make it the main reply to "it is just one model."
- The sensitivity test (42 of 42 combinations, across seven variants) and the ten-replicate
  confirmation (Table S3) show that the conclusions do not depend on particular rules or random
  seeds.

### 1.7 Fix the mackerel–clupeid example
- It currently predicts about 30 clupeids per hour, which the paper itself says exceeds realistic
  rations. This hands a referee the "unrealistic" criticism directly.
- Rerun it with the satiation module, using gut capacity and digestion time from the literature,
  so that predicted daily rations can be compared with published mackerel consumption estimates.
- Replace the one unsourced strike parameter, or bound it with a sensitivity range.

## 2. Internal consistency

1. **Contradictory statements about curve shape.** The abstract and Discussion report four kinds
   of shape change (and switching producing sigmoid curves). The paragraph after Example 2 says
   "changes in curve shape were supported only for refuges with a limited number of places." Make
   them consistent.
2. **Abrupt saturation is built in.** Under satiation, the abrupt cap follows directly from the
   gut-capacity rule. A referee will call it circular. Present it as a check of the model, not as
   a result about behavior.
3. **Misleading fitted ratios under satiation.** The fitted attack-rate ratio of 2.55 and q of 3.21
   are artifacts of fitting the wrong model. Drop them from Table 5 or show "NA".
4. **The confusion-effect dome depends on the assumed 1-unit pause after a missed strike.** Cite
   evidence for post-miss recovery or refractory periods in piscivores, or say clearly that the
   dome is conditional on that assumption.
5. **Small shape departures.** Schooling q = 0.84–0.92 is statistically clear but ecologically
   small. Report how much intake differs from the type II fit at the densities where it matters,
   not only P-values.
6. **Title and P2 framing.** The title emphasizes escape behavior, but the strongest results
   concern refuges and schooling. Meanwhile, P2 is weak under realistic handling times. The
   framing should follow the evidence.

## 3. Statistics on simulation output
- P-values from simulations depend on how many replicates the authors choose to run. White et al.
  (2014, Ecological Modelling) argue against significance tests on simulation output. A referee
  familiar with that paper will object to the BH-adjusted q values for 60 settings.
- Lead with effect sizes and intervals: ratios, Table S3 and Fig. 4.
- Keep the tests only where the comparison has a natural noise model, such as the replicate
  variation reported in Table S3.
- Say explicitly that the significance of an effect reflects the replicate number, not its
  ecological importance.

## 4. Scope, assumptions and presentation
- **Prey pay no cost for fleeing or hiding.** Results are therefore an upper bound on avoidance,
  which conflicts with the Introduction's emphasis on economic escape theory. Either add a simple
  foraging cost to FID in one experiment, or frame the results explicitly as the maximum effect of
  avoidance.
- **Constant prey density (replacement) and periodic boundaries.** The depletion experiment shows
  this matters. Cite it where the assumption is introduced, not only in the limitations.
- **Single-species, non-cooperative predators.** Cooperative hunting and multi-species attacks on
  schools (Handegard et al. 2012) are a major field reality for schooling prey. Name this as a
  limitation of the schooling results.
- **Plankton encounter theory.** Plankton models of encounter with prey escape (Kiørboe, Visser
  and colleagues) are the closest precedent. A plankton referee will expect them cited and
  contrasted.
- **Length.** The manuscript is about 19,400 words with 8 figures and 5 tables. The Ecology Letters
  limits for a Letter are roughly 5,000 words and 6 display items. A workable cut:
  - **Main text:** Figs 1, 2 (or 3), 4 and 5, plus Table 4.
  - **Supporting Information:** realism (Fig. 6), measurement, switching and gear (Fig. 7), and
    the natural scenarios (Fig. 8). Put one sentence for each in the main text.

## 5. Priority list

| # | Action | Effort | Value against "model output" |
|---|---|---|---|
| 1 | Change claims to conditional/directional wording; add a "would be refuted by" column | text, 1 h | high |
| 2 | Realism envelope figure (simulated ratios against published ranges) | literature + figure, half a day | high |
| 3 | FoRAGE design test (1.4) written up as an exploratory check, with a figure | 1–2 h | high |
| 4 | Pattern checks against Landeau & Terborgh and Walker et al. | runs + figure, half a day | high |
| 5 | Mackerel example with satiation, giving daily ration against published consumption | runs, 1–2 h | medium |
| 6 | Fix consistency points 2.1–2.5; reduce reliance on P-values | text, 1–2 h | medium |
| 7 | Cut to Ecology Letters length | text, separate pass | required |

## 6. Status in Manuscript 6 (December 2026)

| Item | Status |
|---|---|
| 1.1 Conditional claims | Abstract, Introduction, Discussion and title rewritten as predictions conditional on measurable ratios |
| 1.2 Realism envelope and density units | Fig. S10d; densities converted to m⁻³ in Methods; out-of-range settings labeled as bounds |
| 1.3 Pattern-oriented validation | Escape vs reaction distance (Fig. S10a), school size vs Landeau & Terborgh (Fig. S10b, new experiment) |
| 1.4 FoRAGE design test | Fig. S10c, Results and Appendix S3, reported as exploratory; mobile-vs-passive null explained |
| 1.5 Refutation column | Table 4 rewritten with "Would be refuted by" |
| 1.6 Calibration-free robustness | New Discussion paragraph on transfer to nature |
| 1.7 Mackerel example | Digestion from published rations (Fig. S11); miss-pause sensitivity (0, 1, 5 s) |
| 2.1–2.6 Consistency | Contradiction fixed; satiation framed as a check; NA for abrupt/dome parameters; confusion conditional on miss cost; schooling effect size (≤12%) |
| 3 Statistics | Effect sizes lead; White et al. (2014) caveat in Methods |
| 4 Scope | No-cost upper bound, replacement and cooperative hunting stated; plankton precedent cited |
| Bug found | Full predators could capture prey on contact; fixed, regression test added, satiation runs redone (≤2% change) |
| Not done | Cutting to Ecology Letters length (formatting, excluded by request) |
