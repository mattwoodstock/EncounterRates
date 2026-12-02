# Referee report (mock), Ecology Letters

**Manuscript:** "Who sees whom first: perception order determines whether prey behaviour
changes predator–prey encounter rates" (draft of December 2026)

**Recommendation:** Major revision.

## Summary of the submission

The authors develop a non-dimensional individual-based model of predators that search,
detect, pursue and strike, and prey that detect predators and flee. Three technical
contributions are claimed:

1. a continuous-time ("swept") capture test that makes encounter counts independent of the
   time step;
2. a time-budget decomposition of the intake rate into detection rate, capture probability
   and pursuit time;
3. closed-form approximations for the loss of encounters to avoidance and for pursuit time.

The ecological result is that prey behaviour reduces encounter rates mainly when prey react
before predators detect them, and otherwise acts on capture and pursuit. Two applications
follow: an optics-based light scenario that produces a twilight predation window for
large-eyed predators, and a literature-parameterised mackerel–clupeid pair.

## Overall assessment

The modelling is careful, and its technical contributions are valuable beyond the specific
question. A validated, time-step-independent encounter algorithm, with a decomposition that
links individual movement rules to functional-response parameters, is something many
individual-based and ecosystem modellers need. That, in my view, is the paper's real advance.

The manuscript instead leads with a strong ecological claim ("perception order determines")
phrased more absolutely than the simulations support. Several statements present model
outcomes as explanations of field patterns, or as requirements for other fields (digital
twins), without direct evidence. Reframing around the modelling advance, and tempering the
ecological claims to what the simulations show, would make the paper more convincing and
more broadly useful.

## Major comments

1. **Framing and claims of novelty.** The title, abstract and discussion use deterministic
   language: "determines", "only when", "resolves an ambiguity", "explains several
   well-known patterns", "correct two common expectations", "necessary component".
   - The results are simulations of one model with specific behavioural rules (pure pursuit,
     inverse-square flight, no schooling, no refuges).
   - The broadly important contribution is methodological: separating encounter from capture,
     making encounters time-step independent, and linking movement rules to
     functional-response parameters.
   - I recommend reframing the title and abstract around this, and presenting perception
     order as the main ecological insight the framework yields, not as a law.

2. **"Unchanged" encounter rates overstate a weak effect.** The claim that prey behaviour
   leaves encounter rates "unchanged" when predators detect first rests on confidence
   intervals from four replicates. Reductions of about 10% would be invisible at that power.
   - The effect looks graded rather than all-or-nothing.
   - The authors should quantify the reduction at each flight radius with enough replicates,
     and describe a transition rather than a threshold, except where the theory gives a true
     threshold (prey that flee first and outpace a searching predator).

3. **Robustness to modelling choices.** The behavioural rules are one choice among many.
   - Please show that the main result is robust to the flight rule, movement persistence,
     capture radius and predator density.
   - Report where the magnitude changes; for example, whether multiple predators weaken
     avoidance.

4. **Definition of an encounter.** Encounters are counted as pursuit-episode starts. At
   moderate density, episodes merge, so the metric depends on density.
   - The authors restrict the encounter analysis to low density. This is sensible but must be
     stated prominently, with its consequences.
   - Readers should also see how this definition relates to the "first-encounter" and
     "mean-encounter" definitions of Gurarie & Ovaskainen (2013).

5. **The light scenario is illustrative, not a demonstration.**
   - Irradiance is in relative units, and the 3.2-fold pupil ratio is assumed.
   - The link between eye size and the Aksnes–Utne half-saturation constant (K_e ∝ A⁻²) is
     an approximation bridging two models.
   - The twilight window is therefore a qualitative prediction under stated assumptions.
     Statements that it "matches reports" or "explains" crepuscular feeding should be softened
     to "is consistent with", and the assumptions listed.

6. **The mackerel–clupeid comparison is weak validation.** One parameter is calibrated to
   per-strike success. The "uncalibrated" per-chase success (0.54–0.70) is then compared with
   a field range so wide (15–74% across species and definitions) that it is hard to fail.
   Present this as a consistency check, not as reproducing field capture success.

7. **Handling-time pathway.** Fig. 3 emphasises a large inflation of handling time by
   evasion, yet the paper later concludes that this pathway is negligible for fish.
   - The emphasis should match the conclusion.
   - Also state the regime in which the pathway matters (physiological handling comparable to
     chase duration).

8. **Constant prey density.** Captured prey reappear at random. This "chemostat" design
   differs from the depletion designs of most functional-response experiments, and it may
   affect spatial structure (depletion halo). Please discuss.

9. **Relation to existing pursuit–evasion and encounter models.** The discussion should
   acknowledge more clearly what is new relative to Gerritsen & Strickler (1977), Hutchinson &
   Waser (2007), the chase-and-escape literature and spatial-moment approaches, and what is
   reformulation.

## Minor comments

- **Abstract:** avoid "reproduced field capture success"; state the calibration.
- **Introduction:** "an arms race over who detects whom first" is rhetorical; rephrase.
- **Introduction:** "Without one, ecologists cannot say …" is too strong.
- **Results headings:** they read as general laws; qualify them as model outcomes.
- **Discussion:** "Ecologists who fit functional responses … conflate two behavioural
  pathways" is too sweeping; rephrase as a caution.
- **Discussion, ecosystem paragraph:** "three properties that digital twins need" is
  asserted, not shown; frame it as a potential contribution.
- **Fig. 2:** report the number of replicates and the density used in the legend.
- **Table 2:** mark the single assumed value (missed-strike pause) explicitly.

## Response and revisions made

| Comment | Revision |
|---|---|
| 1 | Retitled and reframed around the modelling framework; ecological claims stated as model outcomes; deterministic language removed throughout. |
| 2 | Encounter effects re-described as graded, with the reductions reported at each flight radius; "threshold" kept only for the theoretical case in Eq. 3. |
| 3 | New sensitivity analysis (7 variants × 2 speeds × 4 radii × 6 replicates; Appendix S2, Table S1). The pattern is robust; at ρ = 2 the magnitude ranges from 0.01 to 0.29, and avoidance weakens at high predator density. |
| 4 | Encounter definition, the low-density restriction and its relation to Gurarie & Ovaskainen added to Methods. |
| 5 | Light scenario presented as illustrative, with its assumptions stated; comparison language softened. |
| 6 | Mackerel–clupeid comparison presented as a consistency check, with the width of the field range stated. |
| 7 | Handling-time result stated together with the regime in which it applies. |
| 8 | Chemostat design and its implications added to the limitations. |
| 9 | Novelty relative to existing theory clarified in the Introduction and Discussion. |
