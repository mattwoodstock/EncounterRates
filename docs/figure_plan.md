# Figure and coverage plan

Goal: every trait and scenario the model can represent appears in the manuscript, with the main
text organised around the hypothesis (prey behaviour modulates functional-response curves) and
the Supporting Information holding the complete set. The main text is deliberately long so it
can be cut.

## Main-text figures

| Fig. | Title (working) | What it shows | Content covered |
|---|---|---|---|
| 1 | Where behaviour acts | Conceptual map: the predation sequence (search → detection → pursuit → strike → handling/digestion) with every trait placed at the stage it acts, linked to the functional-response property it changes (attack rate, handling time, shape) | All 30+ traits, as icons/labels; the hypothesis and P1–P3 |
| 2 | Flight modulates the curve | Functional responses across prey escape speed × flight-initiation distance; fitted a and h | Core factorial (P1, P2) |
| 3 | Encounter versus capture | Encounter and capture rates relative to blind prey; closed-form avoidance factor as an inset | Mechanism; closed-form theory |
| 4 | The trait map | Every trait setting as a point in "response space": x = change in attack rate, y = change in maximum intake (log₂), colour = group (prey, predator, group/refuge, manoeuvrability, satiation, environment), marker = curve shape (type II, sublinear, type III, dome/type IV); 95% bootstrap intervals for headline settings; quadrants labelled avoidance (P1) and evasion (P2) | All trait-screen, realism and vigilance settings (≈60) on one panel |
| 5 | Four ways behaviour bends the curve | One column per shape: scaled type II (flight), sublinear (schooling), sigmoid/type III (constant-number refuges), dome/type IV (confusion with costly misses); top row = curves, bottom row = capture probability against prey density, which shows the mechanism | P3 |
| 6 | Realism: manoeuvrability and satiation | (a) predator and prey turning radii, protean and optimal-angle escape; (b) satiation masking evasion (escape speed 0.9 with and without a gut limit); (c) school manoeuvres (flash expansion, fountain, alarm, full repertoire) | Turning, satiation, school manoeuvres |
| 7 | Consequences for measurement and management | (a) laboratory depletion trials versus replacement: recovered a and h, and Juliano shape test; (b) predator switching: diet proportion against availability; (c) fishing gear: passive vs towed collectors × prey that ignore, avoid or are attracted to gear | Depletion, switching, gear |
| 8 | Natural scenarios | (a) crepuscular window for large-eyed predators, contrast and turbidity; (b) mackerel–clupeid functional responses with literature parameters | Light/eye size, camouflage, turbidity; parameterised fish pair |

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
