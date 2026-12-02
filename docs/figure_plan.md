# Figure and coverage plan

Goal: every trait and scenario the model can represent appears in the manuscript, with the main
text organised around the hypothesis (prey behaviour modulates functional-response curves) and
the Supporting Information holding the complete set. The main text is deliberately long so it
can be cut.

## Main-text figures (all multi-panel)

Every main-text figure is a panelled composite with lettered panels, a shared colour key per
group (prey, predator, group/refuge, manoeuvrability, satiation, environment, design) and a
consistent marker per curve shape (circle = type II, triangle down = sublinear, triangle up =
type III, diamond = dome/type IV), so readers can follow a trait from figure to figure.

**Fig. 1. Where behaviour acts** (3 panels)
- (a) Predation sequence (search → detection → pursuit → strike → handling/digestion) with every trait placed at the stage it acts.
- (b) Geometry: detection distance, flight-initiation distance, capture distance, turning circle, refuge, school zones.
- (c) How each stage maps onto the functional response: attack rate, effective handling time, curve shape (P1–P3).

**Fig. 2. Flight modulates the curve** (5 + 2 panels)
- (a–e) Functional responses for flight-initiation distances 0 (blind), 0.25, 0.5, 1 and 2, coloured by escape speed.
- (f) Fitted attack rate and (g) fitted handling time against escape speed.

**Fig. 3. Encounter versus capture** (4 panels)
- (a) Encounter and (b) capture rates relative to blind prey.
- (c) Closed-form avoidance factor against simulations.
- (d) Closed-form pursuit time against simulations.

**Fig. 4. The trait map** (1 large + 2 marginal panels)
- (a) Every trait setting (≈60) in response space: x = log₂ change in attack rate, y = log₂ change in maximum intake; colour = group, marker = shape; 95% bootstrap intervals for headline settings; quadrants labelled avoidance (P1) and evasion (P2).
- (b) Generalised exponent q for every setting, ordered as in (a).
- (c) Bootstrap intervals for the ten-replicate headline settings.

**Fig. 5. Four ways behaviour bends the curve** (4 × 2 panels)
- Columns: scaled type II (flight), sublinear (schooling), type III (constant-number refuges), dome/type IV (confusion with costly misses).
- Top row: functional responses against the baseline. Bottom row: capture probability (or the protected fraction) against prey density, which shows the mechanism.

**Fig. 6. Realism: manoeuvrability, satiation and school manoeuvres** (6 panels)
- (a) Predator turning radius; (b) prey turning radius with protean and optimal-angle escape.
- (c) Satiation alone; (d) satiation with fast prey, showing how a gut limit masks the evasion pathway.
- (e) School manoeuvres: flash expansion, fountain, alarm, full repertoire; (f) vigilance (many eyes) with and without schooling and alarm.

**Fig. 7. Consequences for measurement and management** (6 panels)
- (a) Laboratory depletion trials: prey eaten against initial prey number with Rogers fits; (b) attack rate and handling time recovered by depletion and replacement designs.
- (c) Predator switching: diet proportion against availability; (d) functional response for one prey type with and without a search image.
- (e) Passive and (f) towed gear: catch against prey speed for prey that ignore, avoid or are attracted to gear.

**Fig. 8. Natural scenarios** (4 panels)
- (a) Clear and (b) turbid water: intake across light for equal or larger predator eyes and conspicuous or camouflaged prey.
- (c) Mackerel–clupeid functional responses with every strike succeeding and (d) with literature strike success.

## Tables

| Table | Content |
|---|---|
| 1 | Model parameters |
| 2 | Mackerel–clupeid parameterisation |
| 3 | Trait library: every trait, its implementation, levels, literature basis and the figure where it appears |
| 4 | Evidence for P1–P3, including the new tests |
| 5 | Headline settings with bootstrap 95% CIs (ten replicates) for a, h, maximum intake and q |

## Supporting Information

| Item | Content |
|---|---|
| Fig. S1 | Validation: mass-action kernel and time-step convergence |
| Fig. S2–S3 | Functional-response components; component-based versus fitted parameters |
| Fig. S4 | Spatial structure created by evasion |
| Fig. S5 | Predator density (interference) |
| Fig. S6 | Full trait screen as tornado plots (attack rate, maximum intake, q), all settings |
| Fig. S7 | Curve gallery: small multiples of every functional response with the baseline in grey |
| Fig. S8 | Vigilance (many eyes) with and without schooling and alarm |
| Fig. S9 | FoRAGE handling-time diagnostic |
| Table S1 | Sensitivity analysis |
| Appendix S1 | ODD protocol covering every submodel |
| Appendix S4 | Interactive simulator (link) |

## Coverage check

Every row of Table 3 lists the figure in which the trait appears; the build script
(`analysis/coverage_check.py`, to be written) will fail if a trait setting in the results has
no figure.
