---
title: "Who sees whom first: perception order determines whether prey behaviour changes predator–prey encounter rates"
author:
  - Matthew S. Woodstock
  - Jann Paul Mattern
  - Gregory L. Britten
date: "Working draft — December 2026"
bibliography: references.bib
link-citations: true
---

<!--
AUTHOR NOTES (remove before submission)
- Target: Ecology Letters (Letter; ≤5,000 words main text, ≤6 figures). Backup: The American
  Naturalist. See docs/publication_strategy.md.
- Author list and affiliations carried over from the 2024 draft; confirm before circulating.
- references.bib flags three entries whose volume/pages could not be verified
  (arlinghaus2017, mihalitsis2021, porter2004).
- Assumed parameter: pause after a missed strike (1 s). Every other Table 2 value is sourced.
-->

# Abstract

Prey behaviour is widely assumed to reduce predator–prey encounter rates, but encounters and captures are rarely separated. We built a time-step-independent individual-based model in which predators search, detect, pursue and strike, and prey detect predators and flee. Prey behaviour changed encounter rates only when prey began fleeing before predators detected them. Otherwise, encounters occurred at the mass-action rate and behaviour acted after detection, by lowering capture probability and lengthening pursuit. A closed-form geometric approximation, with no fitted parameters, predicted the loss of encounters to avoidance. Optics-based vision models showed that large-eyed predators gain a twilight window in which they detect prey first, and turbidity removed the prey's long-range advantage. A mackerel–clupeid parameterisation reproduced field capture success without fitting it. Perception order is therefore a measurable trait that ecosystem models and digital twins need in order to represent predation.

**Keywords:** encounter rate; functional response; predator–prey interactions; sensory ecology; flight-initiation distance; visual range; individual-based model; crepuscular predation

# Introduction

Predation links individual behaviour to population and food-web dynamics through the functional response, which describes how a consumer's intake rate changes with resource density [@holling1959; @holling1965]. The type II functional response has two parameters, an attack rate and a handling time, and food-web, size-spectrum and ecosystem models inherit both [@blanchard2017; @kalinkat2013]. Classical encounter theory supplies the attack rate for passive targets as the volume a predator sweeps per unit time, set by its detection radius and the mean relative speed of predator and prey [@gerritsen1977]. This mass-action kernel follows from the same mathematics as collision rates in an ideal gas, and ecologists have rederived and extended it many times [@hutchinson2007; @gurarie2013]. The kernel predicts that faster prey meet predators more often, because relative speed rises with prey speed [@gerritsen1977]. Extensions show that tortuous movement, home ranging and long-range perception all shift encounter rates away from this baseline [@visser2006; @martinezgarcia2020]. None of these extensions, however, allows prey to respond to the predator they are about to meet. Real prey detect predators and flee, so the classical kernel omits the behaviour that most directly opposes predation.

Antipredator behaviour is nearly universal, and its effects on prey can rival those of consumption itself [@lima1990; @preisser2005]. Kinematic analyses separate avoidance, in which prey move away before a predator commits to an attack, from evasion, in which prey escape an attack already under way [@weihs1984; @domenici2011]. Both depend on how far each animal perceives the other and on their relative speed and manoeuvrability [@howland1974; @domenici2001]. Prey that react farther from an attacking predator escape more often, which shows that reaction distance shapes the outcome of encounters [@milton2023]. Economic escape theory predicts that prey delay flight until the expected cost of staying exceeds the cost of fleeing, so flight-initiation distance is often shorter than detection distance [@ydenberg1986; @cooper2014]. Predators counter with stealth, ambush, countershading and enlarged or heated eyes that work in dim light [@johnsen2014; @fritsches2005]. Prey add camouflage, schooling and refuge use, and schooling alone can confuse predators enough to suppress attack success [@johnsen2014; @landeau1986]. These traits are, in effect, an arms race over who detects whom first.

The consequences of that arms race for encounter rates remain unresolved because most studies do not separate encounters from captures. Functional-response experiments usually record prey eaten, which bundles detection, pursuit and capture into one fitted attack rate and one fitted handling time [@jeschke2002; @kiorboe2018]. Field and laboratory studies show that light and water clarity change predation by visual piscivores, but they rarely determine whether the change acts on detection or on capture [@hansen2013; @derobertis2003]. Video observations of freshwater piscivores found that encounter rates tracked water transparency rather than prey density, which suggests that perception limits encounters in the field [@turesson2007]. Physics-inspired chase-and-escape models have explored pursuit and evasion in detail, but they report catch times in closed systems rather than encounter rates at constant prey density [@kamimura2010; @angelani2012; @janosov2017]. Spatial moment theory shows that predator–prey spatial covariance alters encounter rates at large scales, but it does not specify the behaviour that generates the covariance [@barraquand2013]. A framework that tracks detection and capture separately, and that reduces to the mass-action kernel when behaviour is absent, is therefore missing. Without one, ecologists cannot say when prey behaviour changes encounter rates at all.

Here we develop such a framework and use it to test the hypothesis that prey behaviour modulates predator–prey encounter rates. We built a minimal individual-based model whose encounter counts converge as the time step shrinks and match the mass-action kernel when behaviour is switched off (Appendix S2). We logged every pursuit, which decomposes the intake rate into a detection rate, a capture probability and a pursuit time. We derived closed-form approximations for these components and compared them with simulations. We then coupled the model to an optics-based visual-range model to ask how eye size, camouflage, light and turbidity set the perception order [@aksnes1997; @nilsson2014]. Finally, we parameterised a generic mackerel–clupeid pair from the literature and compared emergent capture success with field estimates [@ferguson2015; @turesson2004]. We show that prey behaviour changes encounter rates only when prey react before predators detect them, and otherwise changes what follows an encounter. This conditional answer makes perception order a measurable, mechanistic input for predation in ecosystem models.

# Material and methods

## Model overview

We describe the model following the ODD protocol in Appendix S1 and summarise it here [@grimm2020]. Predators and prey move in a cube with periodic boundaries, and the model computes every distance by the minimum-image convention. We scale lengths by the predator's detection radius $R$ and time by $R/u$, where $u$ is the predator's pursuit speed, so all results are non-dimensional (Table 1). Predators search with a correlated random walk at cruise speed, pursue the nearest detected prey at burst speed and strike on contact. Prey cruise with a correlated random walk and flee at escape speed $\nu$ once a predator comes within their flight-initiation radius $\rho R$. A fleeing prey moves along the inverse-square risk gradient of all predators within that radius, so near and multiple threats outweigh distant ones. Every agent chooses its heading from the state at the start of a step, and all agents then move simultaneously. We detect captures in continuous time by testing whether the straight-line relative path of each predator–prey pair passes within the capture radius $r_c$ during the step. This swept test makes encounter counts independent of the time step, which an endpoint test does not (Appendix S2, Fig. S1).

**Table 1.** Model parameters in non-dimensional units (length $R$, time $R/u$).

| Symbol | Meaning | Values |
|---|---|---|
| $\nu$ | prey escape speed / predator pursuit speed | 0–1.5 |
| $\rho$ | prey flight-initiation radius / predator detection radius | 0 (blind), 0.25, 0.5, 1, 2 |
| $r_c$ | capture (strike) radius | 0.05 |
| $\tau_h$ | handling time | 2 |
| $n$ | prey density | 0.01–2 |
| $N_Z$ | predators per $10^3 R^3$ | 20 (1–80) |
| $\Delta t$ | time step | 0.025 |
| $T$ | measurement window after 20-unit burn-in | 200 |

## Decomposing the functional response

We split predator time into searching, pursuing and handling, and we logged every pursuit episode from the first detection to its end in capture or escape (Fig. 1). Let $\lambda$ be the rate at which episodes begin per unit search time, $p$ the probability that an episode ends in capture and $\bar t_p$ the mean episode duration. Over a long interval the time budget gives the intake rate as

$$f = \frac{\lambda p}{1 + \lambda \bar t_p + \lambda p \tau_h}. \qquad (1)$$

When $\lambda = \beta n$ and neither $p$ nor $\bar t_p$ depends on prey density, Eq. (1) is exactly a type II response with

$$a = \beta p, \qquad h = \tau_h + \bar t_p / p, \qquad (2)$$

so behaviour can act on the attack rate through the detection kernel $\beta$ or the capture probability $p$, and on the handling time through the pursuit cost per capture $\bar t_p/p$. Avoidance by prey that flee before detection can only lower $\beta$, because a prey that is never detected never starts an episode. Evasion after detection can only lower $p$ and raise $\bar t_p$, because it acts once an episode is under way. This separation mirrors the distinction between avoidance and evasion in the kinematic literature [@weihs1984]. We therefore measured encounters (episode starts) and captures separately in every simulation. We compared both with simulations of blind prey of the same speed, which isolates the effect of reacting from the effect of moving. Departures of $p$ or $\bar t_p$ from density independence would signal behavioural nonlinearities, so we also fitted generalised functional responses [@real1977].

![](../figures/fig1_schematic.png)

**Figure 1.** (a) The predation sequence in the model, showing where prey avoidance and evasion act and how the measured components combine into the type II parameters (Eq. 2). (b) Geometry of predator detection radius $R$, capture radius $r_c$ and prey flight-initiation radius $\rho_{\text{eff}}R$.

## Closed-form approximations

We derived approximations for the two components that behaviour alters most. Consider a predator that searches in a straight line at speed $u$ and enters a prey's flight radius at angle $\alpha$ between its heading and the line of sight. If the prey then flees radially at speed $\nu$, the separation obeys $\dot d = -(u\cos\alpha - \nu)$ and $\dot\alpha = u\sin\alpha/d$. Integration gives $d(\alpha) \propto \tan(\alpha/2)^{\nu/u}/\sin\alpha$, whose minimum lies at $\cos\alpha^* = \nu/u$. The predator detects the prey only if it entered at an angle below a critical $\alpha_c$ that satisfies $G(\alpha_c) = G(\alpha^*)/\rho$, where $G(\alpha) = \sin\alpha/\tan(\alpha/2)^{\nu/u}$. Entry angles through a sphere follow $2\sin\alpha\cos\alpha$, so avoidance scales the attack rate by

$$A(\nu,\rho) = \rho^2\sin^2\alpha_c \quad (\rho > 1,\ \nu < u), \qquad A = 0 \quad (\rho > 1,\ \nu \ge u). \qquad (3)$$

Pure pursuit closes at about $u$ until prey react and at $u - \nu$ thereafter, which gives the pursuit time

$$\bar t_p \approx \frac{1-\rho}{u} + \frac{\rho - r_c}{u-\nu}\ (0<\rho<1), \qquad \bar t_p \approx \frac{1-r_c}{u-\nu}\ (\rho \ge 1). \qquad (4)$$

For blind prey we averaged the closing speed over the prey's random heading, which gives $\bar t_p \approx (1-r_c)\ln[(1+\nu)/(1-\nu)]/(2\nu)$ when $u = 1$. Neither approximation contains a fitted parameter, so agreement with simulations tests the mechanism rather than a calibration. The second case of Eq. (3) also predicts a sharp threshold, which we test directly in the light and mackerel–clupeid experiments. A predator that searches more slowly than prey escape can never detect prey that flee first, whatever the predator's pursuit speed.

## Experiments

We ran six experiments, all seeded and reproducible. The factorial experiment crossed nine prey speeds (0–1.5), five flight radii (0–2) and eight prey densities with four replicates, for 1,440 runs. We estimated encounter and capture rates relative to blind prey at low density ($n \le 0.05$), where pursuit episodes rarely overlap, with bootstrap 95% confidence intervals. We fitted type II and generalised functional responses $f = an^q/(1 + ahn^q)$ to the mean intake rates for each speed and flight radius [@real1977]. The light experiment coupled the model to the Aksnes–Utne visual-range model, $r^2 e^{cr} = C_0 A_t E' I/(K_e + I)$, with beam attenuation $c$, target contrast $C_0$, target area $A_t$ and irradiance $I$ [@aksnes1997; @aksnes1993]. We let eye size enter through the half-saturation constant, $K_e \propto A^{-2}$, because photon catch in dim light scales with pupil area $A^2$ [@nilsson2014]. We crossed eight light levels with equal or 3.2-fold larger predator pupils, conspicuous or half-contrast (camouflaged) prey, two flight-initiation fractions and clear or turbid water ($c$ = 0 or 0.5 m⁻¹). We ran the mackerel–clupeid experiment with literature parameters (Table 2) and three further experiments on validation, predator density and foraging mode (Appendix S2).

## Mackerel–clupeid parameterisation

We converted a generic 0.9 m mackerel and 0.15 m clupeid to model units with published swimming, strike and handling values (Table 2). Visual ranges followed the visual model implemented in the SwimmingIndividuals ecosystem model, which gives a predator detection distance of 0.84 m and a prey detection distance of 4.5 m at surface light [@woodstock2026; @aksnes1997]. Because prey see the larger predator farther than the predator sees them, we varied the flight-initiation fraction $\varphi$ so that the effective flight radius $\rho_{\text{eff}} = \varphi\rho$ spanned the threshold at one detection radius [@cooper2014]. A strike at contact succeeded with probability $p_s = 1/(1 + \Omega^k)$, where $\Omega = \nu L_{\text{pred}}/L_{\text{prey}}$ approximates the prey's turning rate relative to the predator's [@howland1974; @domenici2011]. We calibrated only the steepness $k$, so that $p_s = 0.25$ per strike, within the range reported for piscivores [@juanes2002]. We then treated success per chase, chase duration and intake as predictions rather than fitted quantities. A missed strike let the prey escape that contact and paused the predator for 1 s, the only parameter without a published value. Predators and prey could burst for 15 s and needed 40 min to recover, following burst-endurance and repeat-swimming studies [@beamish1978; @farrell1998].

**Table 2.** Generic mackerel–clupeid pair in model units (`analysis/fish_scaling.py`).

| Quantity | Value (source) | Model units |
|---|---|---|
| Predator / prey length | 0.90 m / 0.15 m | — |
| Predator detects prey; prey detect predator | 0.84 m; 4.5 m (SwimmingIndividuals visual model) | $R = 1$; $\rho = 5.37$ |
| Predator strike speed | 8.5 BL s⁻¹; 3.3–15.8 BL s⁻¹ in king mackerel strikes [@ferguson2015] | $u = 1$ |
| Predator cruise speed | 1 BL s⁻¹; 0.33–2.19 BL s⁻¹ in scombroids [@magnuson1973] | 0.118 |
| Prey escape speed | 18 BL s⁻¹, schooling herring [@domenici1994] | $\nu$ = 0.353 |
| Prey cruise speed | 3 BL s⁻¹; 3–4 BL s⁻¹ sustained by clupeoids [@blaxter1959] | 0.059 |
| Strike distance | 0.7 BL; ram-striking piscivores [@porter2004; @mihalitsis2021] | $r_c$ = 0.75 |
| Handling time | 120 s; 10th percentile, fish-on-fish functional responses [@uiterwaal2022] | $\tau_h$ = 1,095 |
| Burst endurance / recovery | 15 s [@beamish1978] / 40 min [@farrell1998] | 137 / 21,896 |
| Strike success | 0.25 per strike [@juanes2002]; calibrates $k$ = 1.46 | $\Omega$ = 2.12 |

# Results

## Prey behaviour changed encounter rates only when prey reacted first

Prey behaviour left encounter rates unchanged whenever predators detected prey before prey reacted (Fig. 2a). With flight radii of 0.25 and 0.5, encounter rates of sighted prey were 0.85–1.00 times those of blind prey of the same speed, and every 95% confidence interval included one. With a flight radius equal to the predator's detection radius, encounter rates fell only for fast prey, to 0.83 at speed 0.75 and 0.69 at speed 0.9. With a flight radius of twice the detection radius, encounter rates collapsed to 0.46, 0.13, 0.02 and 0.001 times the blind rate as prey speed rose from 0.25 to 0.9. Capture rates declined earlier and more consistently than encounter rates, because evasion lowered capture probability even when it left detection unchanged (Fig. 2b). Sighted prey that were as fast as or faster than predators were never captured, in any replicate or at any density. These fast prey were nevertheless encountered up to 2.9 times as often as blind prey, because they repeatedly slipped into and out of the predator's detection radius. Encounters and captures can therefore move in opposite directions, so a study that counts only one of them cannot tell how prey behaviour acts.

![](../figures/fig2_encounter_vs_capture.png)

**Figure 2.** (a) Encounter (detection) and (b) capture rates of sighted prey relative to blind prey of the same speed, at low prey density, for four prey flight-initiation radii $\rho$. Bars are bootstrap 95% confidence intervals; the horizontal line marks no effect and the dotted line marks equal predator and prey speeds.

## Avoidance and evasion acted on different functional-response parameters

Intake rates followed type II functional responses whenever prey were slower than predators (Fig. 3). Generalised fits gave exponents of 0.95–1.10 for all combinations in which predators detected prey at least as far away as prey reacted, so behaviour never produced a sigmoid response in that range. With a flight radius equal to the detection radius, the fitted attack rate stayed between 3.13 and 3.30 up to prey speed 0.75, against 3.22 for stationary prey. The fitted handling time instead rose from 2.3 to 3.2, 3.9, 5.8 and 11.2 as prey speed rose from 0 to 0.9, although the physiological handling time stayed at 2. Maximum intake fell correspondingly from 0.40 to 0.087 captures per unit time. With a flight radius of twice the detection radius, the attack rate fell to 1.38, 0.39 and 0.04 at prey speeds of 0.25, 0.5 and 0.75. Attack rates and handling times computed from the measured components (Eq. 2) matched the fitted values within 8% and 11%, respectively (Fig. S3). Evasion thus raised handling time through pursuit cost, whereas avoidance lowered the attack rate by removing encounters.

![](../figures/fig3_functional_responses.png)

**Figure 3.** Emergent functional responses for prey escape speeds $\nu$ (colours) and flight-initiation radii $\rho$ (panels). Points are means of four replicates; lines are fitted type II responses for $\nu < 1$.

## Closed-form approximations predicted the simulations

The geometric avoidance factor (Eq. 3) predicted the loss of encounters without any fitted parameter (Fig. 4a). At a flight radius of 2, it predicted attack-rate reductions to 0.44 and 0.107 of the mass-action kernel at prey speeds 0.25 and 0.5, against 0.42 and 0.112 in the simulations. At prey speed 0.75 both theory and simulation gave near-total avoidance (0.003 and 0.010). The pursuit-time approximation (Eq. 4) fell within 20% of simulated values for sighted prey up to speed 0.75 (Fig. 4b). It overestimated pursuit time by up to 22% at speed 0.9, where prey turning and competition among predators shorten chases. For blind prey, averaging the closing speed over random prey headings reproduced simulated pursuit times at low and moderate speeds. Geometry alone therefore explains how much avoidance and evasion change the components of predation. The approximations can stand in for simulations wherever a larger model cannot resolve individual chases.

![](../figures/fig4_closed_form_theory.png)

**Figure 4.** (a) Attack-rate reduction by avoidance relative to the mass-action kernel (Eq. 3; lines) for several flight radii, with simulated values for $\rho = 2$ (points). (b) Simulated against closed-form pursuit times (Eq. 4) for blind and sighted prey.

## Eye size, light and turbidity set the perception order

Optics-based visual ranges turned the perception threshold into a diel and environmental pattern (Fig. 5). In clear water with equal pupils, the prey's relative flight radius stayed at 1.07 at all light levels, and predators captured almost nothing (at most 0.8 per hour). When the predator's pupil was 3.2 times wider than the prey's, the prey's relative flight radius fell from 1.07 in bright light to 0.35 in the darkest light simulated. Predation then rose from 7.2 captures per hour in the darkest light to 26.2 at intermediate light and collapsed to 0.2 in bright light, which forms a twilight window. Camouflage lowered prey contrast, shortened predator detection and shifted the window to darker light, where it peaked at 17.2 captures per hour. Turbidity removed the window, because attenuation shortened long sighting distances more than short ones and cut the prey's relative flight radius from 1.07 to 0.70. In turbid water, even predators with equal pupils captured up to 24.8 prey per hour in bright light. When prey fled late instead, turbidity slightly lowered predation (26.2 to 24.2 per hour in bright light), because predator detection rather than prey vigilance then limited encounters.

![](../figures/fig5_crepuscular_window.png)

**Figure 5.** Captures per predator per hour across irradiance for prey that begin fleeing at 20% of their detection distance, in (a) clear and (b) turbid water. Lines combine equal or 3.2-fold larger predator pupils with conspicuous or camouflaged prey. Visual ranges follow the Aksnes–Utne model with eye size entering through photon catch.

## A mackerel–clupeid pair reproduced field capture success

The literature-parameterised mackerel–clupeid pair showed the same threshold (Fig. 6). Clupeids that began fleeing within 0.81 predator detection radii were captured at every density, whereas those fleeing at 1.07 or 2.68 radii yielded a single capture across all densities. The threshold arose because clupeids escape at 2.7 m s⁻¹, which exceeds the 0.9 m s⁻¹ at which mackerel search. With strike success calibrated to 0.23–0.26 per strike, predators struck repeatedly, and 54–70% of chases ended in capture. That uncalibrated per-chase success falls within the range reported for piscivore attack sequences [@turesson2004; @juanes2002]. Chases lasted 1.5–2.2 s and cost 2.7–3.1 s of pursuit per capture, which is 2–3% of the 120 s handling time. Missed strikes reduced intake by 29% at the lowest clupeid density but by only 4% near saturation, because handling then dominated predator time. For digestion-limited fish, prey behaviour therefore acts mainly on the attack rate, not on handling time.

![](../figures/fig6_mackerel_clupeid.png)

**Figure 6.** Captures per mackerel per hour across clupeid density for flight-initiation distances (FID) in units of the predator's detection range, with (a) every strike succeeding or (b) strike success calibrated to field estimates. Crosses mark (almost) no captures.

# Discussion

Our results support the hypothesis that prey behaviour modulates predator–prey encounter rates, but only when prey react before predators detect them. When predators detected prey first, encounters followed the mass-action kernel [@gerritsen1977], and behaviour acted afterwards, lowering capture probability and lengthening pursuit. When prey reacted first, avoidance removed encounters, and a geometric approximation without fitted parameters predicted how many. This conditional answer resolves an ambiguity in encounter theory, which treats targets as passive even though most prey are not [@hutchinson2007; @lima1990]. It also explains why encounters and captures can diverge, as they did for fast prey that were encountered more often yet never caught. The distinction maps onto the classical separation of avoidance and evasion [@weihs1984; @domenici2011] and gives each a specific functional-response parameter (Eq. 2). Ecologists who fit functional responses to prey-eaten data therefore conflate two behavioural pathways that respond to different traits [@jeschke2002]. Measuring perception order, the prey's flight-initiation distance relative to the predator's detection distance, separates them.

Perception order is set by traits under strong selection, which explains several well-known patterns in visual predation. Prey see a larger predator farther than the predator sees them, so in bright clear water the prey usually hold the first look [@aksnes1997; @woodstock2026]. Predators regain it by enlarging or warming their eyes, which raises photon catch and temporal resolution in dim light [@nilsson2012; @fritsches2005]. Our optics-based scenario showed that this advantage opens a twilight window, which matches reports that visual piscivores feed most successfully at low light [@hansen2013]. Prey counter with camouflage and countershading, which shorten the distance at which predators detect them [@johnsen2014]. In our model, camouflage shifted the window toward darker light rather than closing it. Economic escape theory adds a behavioural lever, because prey that delay flight to keep feeding give up the first look [@ydenberg1986; @cooper2014]. These traits all act on one quantity, the effective flight radius, which predicts whether behaviour changes encounters at all.

Turbidity illustrates how the same mechanism can produce opposite outcomes, which makes it a useful test. Our model predicts that turbidity increases predation when prey vigilance limits it, because attenuation erodes the prey's long-range advantage. It predicts the reverse when predator detection limits predation, which matches experiments in which turbidity reduced pursuit and capture by sablefish [@derobertis2003]. Field encounter rates of freshwater piscivores rose with water transparency rather than prey density, which suggests that predator detection often limits encounters in those lakes [@turesson2007]. Salmonid reaction distances that decline steeply with turbidity support the same interpretation [@hansen2013]. Distinguishing the two regimes requires measuring prey flight-initiation distance alongside predator detection distance in the same system. Laboratory arenas rarely allow that, because they truncate approach and flight. Video, acoustic or tagging studies of free-ranging predators and prey could supply both distances and therefore test the threshold directly.

Our results also correct two common expectations about how evasion affects intake. First, evasion inflated effective handling time in our general experiments, but this pathway matters only when physiological handling is as short as a chase. Fish-on-fish handling times in the FoRAGE database have a median of 603 s, whereas modelled chases lasted seconds, so pursuit adds little to fish handling times (Appendix S3) [@uiterwaal2022]. Comparative tests in FoRAGE found no consistent signature of pursuit cost in fitted handling times, even after accounting for arena size (Appendix S3). Second, predators that hunted independently did not capture faster prey even at high predator density, which contrasts with chase-and-escape models that include coordinated pursuit [@kamimura2010; @janosov2017]. Additional predators instead caused mild interference of the kind described by Beddington and DeAngelis [@beddington1975; @deangelis1975] (Appendix S2). Capturing faster prey therefore requires cooperative tactics such as encirclement, not just more predators. Both corrections narrow where behaviour matters and sharpen what ecosystem models must represent.

The framework has direct value for ecosystem models, which must represent predation without resolving individual chases. Agent-based ecosystem models now simulate millions of super-individuals with explicit perception and bioenergetics, but their time steps and grid cells are far coarser than a chase [@woodstock2026]. SwimmingIndividuals, for example, assigns capture when a predator can reach its chosen prey within a time step, which implicitly treats prey as passive [@woodstock2026]. The avoidance factor (Eq. 3), capture probability and pursuit time provide a sub-grid closure that requires only body size, speed, light and water clarity. The closure is cheap, time-step-independent and testable, three properties that digital twins of ecosystems need to remain mechanistic and comparable with observations [@dekoning2023]. Spatial structure adds a further correction, because evasion created a depletion halo in which predators saw 28–42% of the prey that mean density implies (Appendix S2) [@barraquand2013; @chesson2012]. Size-spectrum and food-web models could adopt the same closure through allometric scaling of speed and detection distance [@kalinkat2013; @blanchard2017]. Temperature-driven shifts in relative speed would then propagate into predation through the same equations [@dell2014].

Several simplifications bound our conclusions, and each suggests a direct extension. Our prey did not school, so the model omits the confusion effect and the collective vigilance that groups provide [@landeau1986; @nottestad1999]. Prey also lacked refuges, so the model cannot produce the low-density protection that refuge use can create. We modelled vision alone, whereas fish also detect predators with the lateral line at short range [@milton2023]. Our optics coupling used the Aksnes–Utne model with eye size entering through photon catch, rather than the full radiance and noise model of Nilsson and colleagues, which requires depth-specific radiance data [@nilsson2014]. The mackerel–clupeid parameters come from different species and include one unsourced pause after missed strikes. Each extension would change parameter values, but the threshold itself follows from geometry and should persist. Testing it in the field, by measuring who sees whom first, is the most direct next step.

# Acknowledgements

[To be completed.]

# Data and code availability

All code (the EncounterABM model, experiment scripts, analyses and figures) is available at https://github.com/mattwoodstock/EncounterRates. Every simulation is seeded and reproducible. FoRAGE data are available from the database authors [@uiterwaal2022] and are not redistributed.

# References

::: {#refs}
:::

# Supporting Information

## Appendix S1. ODD protocol

**Purpose and patterns.** The model asks how prey escape behaviour changes predator–prey encounter rates, capture rates and the parameters of the functional response. We designed it to be as simple as possible while still separating detection, pursuit, capture and handling, following the ODD guidance to describe purpose before structure [@grimm2020]. We evaluate it against two patterns that any encounter model should reproduce. The first is the mass-action encounter kernel for agents that move in straight lines without reacting [@gerritsen1977; @hutchinson2007]. The second is convergence of encounter counts as the time step shrinks. We further compare emergent capture success with field estimates for piscivores [@turesson2004; @juanes2002]. These patterns constrain movement, detection and capture independently. A model that meets all three is therefore unlikely to be right for the wrong reasons.

**Entities, state variables and scales.** The model contains predators and prey in a cubic domain with periodic boundaries, so no agent meets an edge. Each predator carries a position, a unit heading, a handling timer, a burst timer, a recovery timer and the start time of its current pursuit episode. Each prey carries a position, a unit heading, a burst timer and a recovery timer. Global parameters set the speeds, radii, handling time, endurance limits, strike success and densities (Tables 1–2). We scale lengths by the predator's detection radius and time by that radius divided by the predator's pursuit speed, which makes results independent of absolute body size. A time step of 0.025 units resolves pursuit paths finely, and the swept capture test removes the remaining dependence on step length. Simulations run for a burn-in of 20 units followed by a measurement window of 200 units in the general experiments. The mackerel–clupeid and light experiments use real-time windows of 55 and 30 minutes.

**Process overview and scheduling.** Each step begins by computing all predator–prey displacement vectors with the minimum-image convention. Handling predators stay still and count down their handling time. Other predators find the nearest prey; if it lies within the detection radius and the predator is not recovering, the predator heads straight toward it at burst speed, and otherwise it cruises. Prey with any predator inside their flight radius head along the negative inverse-square risk gradient at escape speed until their burst endurance runs out, and other prey cruise. The model then tests every non-handling predator–prey pair for contact along straight-line relative paths during the step and resolves contacts in order of their time. A contact triggers a strike that succeeds with probability $p_s$, success starts handling, and the captured prey reappears at a random position, which holds prey density constant. Finally, all agents move simultaneously, which prevents either predators or prey from reacting to moves made within the same step. This synchronous schedule removes the information advantage that sequential updating gives whichever group moves second.

**Design concepts.** Functional responses, encounter rates, capture rates and spatial structure emerge from individual rules rather than being imposed. Agents adapt only through fixed rules that respond to current perception, and they have no memory, learning or prediction. Predators sense prey within their detection radius, and prey sense predators within their flight-initiation radius, both without error. Predators interact indirectly by competing for the same prey and directly when one predator captures another's target. Stochasticity enters through random reorientation during cruising, random initial positions, random reappearance of captured prey and the strike-success draw. Prey do not form groups, so collective behaviour arises only as an emergent spatial pattern. We observe captures, misses, pursuit episodes, time budgets, local prey counts and the predator–prey pair-correlation function after the burn-in. These observations support the decomposition in Eq. (1) and the diagnostics in Appendices S2–S3.

**Initialisation, input and submodels.** Each run places predators and prey uniformly at random with random headings, using a seeded random-number generator. The model uses no external input data during a run, because all forcing enters through parameters. Cruising follows a correlated random walk in which each agent draws a new isotropic heading with probability $1 - e^{-\Delta t/\tau}$ per step. Pursuit follows pure pursuit, in which the predator heads toward the current position of its nearest detected prey. Flight follows the negative gradient of an inverse-square risk field, which weights near predators more than distant ones. The swept capture test solves for the earliest time within a step at which the relative path enters the capture radius. Strike success follows $p_s = 1/(1 + \Omega^k)$, where $\Omega$ approximates the prey's turning rate relative to the predator's [@howland1974]. The light experiment computes visual ranges from the Aksnes–Utne equation by bisection at each light level and rescales every parameter to model units [@aksnes1997].

## Appendix S2. Supporting results

Without behaviour, simulated encounter rates matched the mass-action kernel within 10% across prey speeds of 0–2, and most combinations fell within 4% (Fig. S1a). Diffusive movement lowered encounter rates to 36–88% of the straight-line value, as theory for tortuous movement predicts [@visser2006]. The swept capture test gave capture rates within 4% of the converged value over a 32-fold range of time steps (Fig. S1b). An endpoint test lost 12%, 39% and 69% of encounters at time steps of 0.1, 0.2 and 0.4 when predators did not pursue. Pursuing predators masked the error, because a chase continues until contact whichever test is used. Ecosystem models that check encounters only at the end of each step therefore underestimate passive encounters most. Towed fishing gear and drifting predators are examples of such passive encounters. The swept test removes the bias at negligible computational cost.

![](../figures/figS1_validation.png)

**Figure S1.** Model validation. (a) Encounter rates of non-reacting agents, normalised by $\pi r_c^2 n$, compared with the mass-action prediction (lines) for cruising and stationary collectors; filled symbols show straight-line movement and open symbols diffusive movement. (b) Capture rate relative to the converged value across time steps for the swept and endpoint capture tests, with and without pursuit.

The components behaved as the theory requires (Fig. S2). The detection kernel followed the mass-action curve for prey that reacted no earlier than predators detected them, and it collapsed for prey that reacted first. Capture probability stayed above 0.75 whenever prey were slower than predators, so evasion acted mainly through pursuit time. Pursuit time rose steeply as prey speed approached predator speed, because the closing speed $u - \nu$ approached zero. At exactly equal speeds, sighted prey and predators locked into chases that never closed, and predators spent more than 99% of their time pursuing. Endurance limits or abandoned chases would break this lock in nature. Component-based attack rates and handling times matched fitted parameters within 8% and 11% (Fig. S3). The decomposition is therefore quantitatively consistent with the emergent functional response.

![](../figures/figS2_decomposition.png)

**Figure S2.** Components of the functional response at prey density 0.05: (a) detection kernel, (b) capture probability, (c) mean pursuit time and (d) attack rate relative to the mass-action kernel, for prey flight radii $\rho$.

![](../figures/figS3_mechanistic_vs_fitted.png)

**Figure S3.** Attack rates and handling times computed from the measured components (Eq. 2) against fitted type II parameters for prey slower than predators.

Evasion created a depletion halo around predators (Fig. S4). The pair-correlation function fell to 0.14–0.23 between 0.5 and 0.85 detection radii and rose to 1.08–1.41 just beyond the detection radius, where fleeing prey accumulated. Close to predators the function rose again, because each predator's current target lies inside its detection radius. At prey density 2, predators saw 28–42% of the prey expected from mean density, against 88% for stationary prey. At low density the ratio exceeded one, again because of the prey under pursuit. Mean local density therefore differs from global density in a direction that depends on density and behaviour. Spatial moment theory identifies this predator–prey covariance as the correction to mass-action encounter rates [@barraquand2013]. It differs from the variance effect described by Jensen's inequality, which lowers mean intake even when mean local and global densities agree [@ruel1999; @chesson2012].

![](../figures/figS4_spatial_structure.png)

**Figure S4.** Spatial structure generated by evasion (flight radius 1). (a) Predator–prey pair-correlation function at prey density 1; the dotted line marks the predator detection radius. (b) Prey within the predator's detection radius relative to the uniform expectation across prey density.

Increasing predator density 80-fold never allowed predators to capture faster prey (Fig. S5). For slower prey, per-capita intake declined by 4% and 11% at prey speeds of 0.5 and 0.9, and capture probability fell from 1.0 to 0.88 and 0.66. Competitors caused these declines by removing targets mid-chase, which is exploitation interference [@beddington1975; @deangelis1975]. Collectors that did not pursue showed opposite responses to prey behaviour depending on whether they moved (Fig. S6). The catch of stationary collectors rose 20-fold with prey speed for prey that did not detect them, because prey movement alone generated encounters. The catch of cruising collectors rose only 1.9-fold, and prey that detected them escaped completely at speeds of 0.75 and above. Prey that detected stationary collectors never entered them. These results reproduce the classical contrast between sit-and-wait and widely foraging predators [@huey1981] and predict behavioural selectivity of passive and active fishing gear [@arlinghaus2017].

![](../figures/figS5_predator_density.png)

**Figure S5.** Effect of predator density on (a) per-capita intake and (b) capture probability at prey density 0.25.

![](../figures/figS6_foraging_mode_gear.png)

**Figure S6.** Catch rates of non-pursuing collectors that are (a) stationary (ambush predators, passive fishing gear) or (b) cruising (active foragers, towed gear), across prey speed and prey detection range.

## Appendix S3. Model–data diagnostics

We compared the model with independent information at five levels, from theory to field data. The model matched the mass-action kernel and converged with time step (Appendix S2). The time budget reconstructed from measured components matched simulated intake in every run. The FoRAGE database supplied a comparative test of the handling-time pathway [@uiterwaal2022]. We regressed log handling time on log predator mass, log prey:predator mass ratio, prey mobility and their interaction for 2,393 functional responses, with standard errors clustered by source (`analysis/forage_diagnostic.py`; Fig. S7). The difference between mobile and immobile prey slopes was −0.10 (95% CI −0.29 to 0.09) across all predators and +0.09 (−0.16 to 0.33) for aquatic predators. It was +1.60 (0.16 to 3.03) for fish predators, but that subset contained only 18 immobile-prey curves. Adding arena size relative to predator length did not reveal the predicted effect, and the largest arenas showed a significant difference in the opposite direction (−0.28, p = 0.002).

![](../figures/figS7_forage_handling.png)

**Figure S7.** Handling time in FoRAGE functional responses against relative prey size, adjusted for predator mass, for mobile and immobile prey.

The FoRAGE result has a quantitative explanation rather than a mechanistic one. Fish-on-fish handling times had a median of 603 s (10th–90th percentiles 120–10,126 s), whereas modelled chases lasted 0.1–4 s. Pursuit therefore adds about 1% or less to the median handling time, which lies far below what fitted functional responses can resolve. Laboratory arenas also truncate chases, which removes the pursuit cost the model predicts. The mackerel–clupeid pair provided the stronger test, because it predicted success per chase without fitting it. Calibrating per-strike success to 0.25 produced per-chase success of 0.54–0.70, within the range reported for piscivore attack sequences [@turesson2004; @juanes2002]. The model's maximum intake of about 30 clupeids per hour exceeds realistic daily rations, which shows that encounter-limited rates must be combined with gut- and digestion-limited rates [@jeschke2002]. Field measurements of flight-initiation distance, predator detection distance and chase duration in the same system would test the perception threshold directly.
