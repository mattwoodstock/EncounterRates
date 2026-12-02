---
title: "Separating encounter from capture: an individual-based framework linking predator and prey movement to functional responses"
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
  Naturalist; a methods-forward version would also suit Methods in Ecology and Evolution.
  See docs/publication_strategy.md and docs/reviewer_report_ecology_letters.md.
- Author list and affiliations carried over from the 2024 draft; confirm before circulating.
- references.bib flags three entries whose volume/pages could not be verified
  (arlinghaus2017, mihalitsis2021, porter2004).
- Assumed parameter: pause after a missed strike (1 s). Every other Table 2 value is sourced.
-->

# Abstract

Functional responses summarise predation with an attack rate and a handling time, which hide the movement and behaviour that generate them. We developed an individual-based framework that separates encounter (detection) from capture and links both to movement rules. Continuous-time capture detection makes encounter counts independent of the time step, and the framework reduces to the mass-action kernel when prey do not react. Logging every pursuit decomposed intake into detection rate, capture probability and pursuit time, which we approximated in closed form. Prey behaviour reduced encounter rates weakly when predators detected prey first and strongly when prey fled first. In the first case, behaviour acted mainly on capture probability and pursuit time. This pattern held across alternative flight rules, movement persistence, capture radii and predator densities, although its magnitude varied. The framework offers a tractable way to represent behaviour-dependent predation in individual-based and ecosystem models.

**Keywords:** encounter rate; functional response; predator–prey interactions; animal movement; individual-based model; flight-initiation distance; visual range

# Introduction

Predation links individual behaviour to population and food-web dynamics through the functional response, which describes how a consumer's intake rate changes with resource density [@holling1959; @holling1965]. The type II functional response has two parameters, an attack rate and a handling time, and food-web, size-spectrum and ecosystem models inherit both [@blanchard2017; @kalinkat2013]. Classical encounter theory derives the attack rate for passive targets from the volume a predator sweeps per unit time, which depends on its detection radius and on the mean relative speed of predator and prey [@gerritsen1977]. This mass-action kernel follows from the same mathematics as collision rates in an ideal gas, and ecologists have rederived and extended it many times [@hutchinson2007; @gurarie2013]. Extensions show that tortuous movement, home ranging and long-range perception shift encounter rates away from this baseline [@visser2006; @martinezgarcia2020]. These extensions improve how movement enters encounter rates, but they treat prey as targets that do not respond to an approaching predator. Many prey detect predators and flee, so the movement that determines encounters is partly a response to the predator itself [@lima1990]. Representing that response is a modelling problem as much as an ecological one.

Antipredator behaviour is widespread, and its effects on prey populations can be comparable to those of consumption [@lima1990; @preisser2005]. Kinematic analyses distinguish avoidance, in which prey move away before a predator commits to an attack, from evasion, in which prey escape an attack already under way [@weihs1984; @domenici2011]. Both depend on how far each animal perceives the other and on their relative speed and manoeuvrability [@howland1974; @domenici2001]. In a predatory cichlid and its guppy prey, prey that reacted farther from the predator escaped more often [@milton2023]. Economic escape theory predicts that prey delay flight until the expected cost of staying exceeds the cost of fleeing, so flight-initiation distance can be shorter than detection distance [@ydenberg1986; @cooper2014]. Visual predators and prey also differ in eye size, contrast and camouflage, which alter how far each detects the other [@johnsen2014; @fritsches2005]. Schooling can further reduce attack success through confusion [@landeau1986]. These traits act on the same quantities, the distances at which predator and prey detect and respond to each other.

Linking these behaviours to functional-response parameters remains difficult because encounters and captures are rarely measured separately. Functional-response experiments usually record prey eaten, which combines detection, pursuit and capture into one fitted attack rate and one fitted handling time [@jeschke2002; @kiorboe2018]. Field and laboratory studies show that light and water clarity change predation by visual piscivores, but they seldom separate effects on detection from effects on capture [@hansen2013; @derobertis2003]. Video observations of freshwater piscivores found that encounter rates tracked water transparency rather than prey density [@turesson2007]. Chase-and-escape models describe pursuit and evasion in detail, but they usually report catch times in closed systems rather than rates at constant prey density [@kamimura2010; @angelani2012; @janosov2017]. Spatial moment theory shows how predator–prey spatial covariance alters encounter rates, but it takes the covariance as given rather than deriving it from behaviour [@barraquand2013]. Individual-based ecosystem models can represent behaviour explicitly, yet their coarse time steps make encounter outcomes sensitive to how contacts are detected [@woodstock2026]. A framework that separates encounter from capture, is independent of the time step and reduces to the mass-action kernel would connect these approaches.

Here we develop such a framework and use it to ask how prey behaviour changes encounter rates, capture rates and functional-response parameters. We built a minimal individual-based model with continuous-time capture detection and validated it against the mass-action kernel (Appendix S2). We logged every pursuit, which decomposes the intake rate into a detection rate, a capture probability and a pursuit time, and we derived closed-form approximations for these components. We tested the robustness of the results to alternative flight rules, movement persistence, capture radii and predator densities. We then illustrated two applications: coupling movement to an optics-based visual-range model, and parameterising a generic mackerel–clupeid pair from the literature [@aksnes1997; @nilsson2014; @ferguson2015]. In our simulations, the relative distances at which predators detect prey and prey begin to flee largely determined whether behaviour acted on encounters or on capture. We present this as a modelling result that suggests which behavioural traits ecosystem models should parameterise. The framework itself, rather than any single scenario, is the main contribution.

# Material and methods

## Model overview

We describe the model following the ODD protocol in Appendix S1 and summarise it here [@grimm2020]. Predators and prey move in a cube with periodic boundaries, and the model computes every distance by the minimum-image convention. We scale lengths by the predator's detection radius $R$ and time by $R/u$, where $u$ is the predator's pursuit speed, so all results are non-dimensional (Table 1). Predators search with a correlated random walk at cruise speed, pursue the nearest detected prey at burst speed and strike on contact. Prey cruise with a correlated random walk and flee at escape speed $\nu$ once a predator comes within their flight-initiation radius $\rho R$. By default, a fleeing prey moves along the inverse-square risk gradient of all predators within that radius, and we tested fleeing from the nearest predator as an alternative. Every agent chooses its heading from the state at the start of a step, and all agents then move simultaneously. We detect captures in continuous time by testing whether the straight-line relative path of each predator–prey pair passes within the capture radius $r_c$ during the step. This swept test makes encounter counts independent of the time step, which a test of end-of-step positions does not (Appendix S2, Fig. S1).

**Table 1.** Model parameters in non-dimensional units (length $R$, time $R/u$).

| Symbol | Meaning | Values |
|---|---|---|
| $\nu$ | prey escape speed / predator pursuit speed | 0–1.5 |
| $\rho$ | prey flight-initiation radius / predator detection radius | 0 (blind), 0.25, 0.5, 1, 2 |
| $r_c$ | capture (strike) radius | 0.05 (0.2 in sensitivity runs) |
| $\tau_h$ | handling time | 2 |
| $n$ | prey density | 0.01–2 |
| $N_Z$ | predators per $10^3 R^3$ | 20 (1–80) |
| $\Delta t$ | time step | 0.025 |
| $T$ | measurement window after 20-unit burn-in | 200 |

## Decomposing the functional response

We split predator time into searching, pursuing and handling, and we logged every pursuit episode from the first detection to its end in capture or escape (Fig. 1). Let $\lambda$ be the rate at which episodes begin per unit search time, $p$ the probability that an episode ends in capture and $\bar t_p$ the mean episode duration. Over a long interval the time budget gives the intake rate as

$$f = \frac{\lambda p}{1 + \lambda \bar t_p + \lambda p \tau_h}. \qquad (1)$$

When $\lambda = \beta n$ and neither $p$ nor $\bar t_p$ depends on prey density, Eq. (1) is a type II response with

$$a = \beta p, \qquad h = \tau_h + \bar t_p / p, \qquad (2)$$

so behaviour can act on the attack rate through the detection kernel $\beta$ or the capture probability $p$, and on the handling time through the pursuit cost per capture $\bar t_p/p$. We define an encounter as the start of a pursuit episode, which corresponds to a first encounter in the classification of @gurarie2013. At moderate and high prey density, successive detections merge into single episodes, so we estimated encounter rates only at low density ($n \le 0.05$), where fewer than 0.21 prey are expected within a detection radius. Avoidance by prey that flee before detection can lower $\beta$, whereas evasion after detection lowers $p$ and raises $\bar t_p$ [@weihs1984]. We measured encounters and captures separately in every simulation and compared both with simulations of blind prey of the same speed. This comparison isolates the effect of reacting from the effect of moving. Departures of $p$ or $\bar t_p$ from density independence would indicate behavioural nonlinearities, so we also fitted generalised functional responses [@real1977].

![](../figures/fig1_schematic.png)

**Figure 1.** (a) The predation sequence in the model, showing where prey avoidance and evasion act and how the measured components combine into the type II parameters (Eq. 2). (b) Geometry of predator detection radius $R$, capture radius $r_c$ and prey flight-initiation radius $\rho_{\text{eff}}R$.

## Closed-form approximations

We derived approximations for the two components that behaviour alters most. Consider a predator that searches in a straight line at speed $u$ and enters a prey's flight radius at angle $\alpha$ between its heading and the line of sight. If the prey then flees radially at speed $\nu$, the separation obeys $\dot d = -(u\cos\alpha - \nu)$ and $\dot\alpha = u\sin\alpha/d$. Integration gives $d(\alpha) \propto \tan(\alpha/2)^{\nu/u}/\sin\alpha$, whose minimum lies at $\cos\alpha^* = \nu/u$. The predator detects the prey only if it entered at an angle below a critical $\alpha_c$ that satisfies $G(\alpha_c) = G(\alpha^*)/\rho$, where $G(\alpha) = \sin\alpha/\tan(\alpha/2)^{\nu/u}$. Entry angles through a sphere follow $2\sin\alpha\cos\alpha$, so avoidance scales the attack rate by

$$A(\nu,\rho) = \rho^2\sin^2\alpha_c \quad (\rho > 1,\ \nu < u), \qquad A = 0 \quad (\rho > 1,\ \nu \ge u). \qquad (3)$$

Pure pursuit closes at about $u$ until prey react and at $u - \nu$ thereafter, which gives the pursuit time

$$\bar t_p \approx \frac{1-\rho}{u} + \frac{\rho - r_c}{u-\nu}\ (0<\rho<1), \qquad \bar t_p \approx \frac{1-r_c}{u-\nu}\ (\rho \ge 1). \qquad (4)$$

For blind prey we averaged the closing speed over the prey's random heading, which gives $\bar t_p \approx (1-r_c)\ln[(1+\nu)/(1-\nu)]/(2\nu)$ when $u = 1$. These approximations assume straight-line search, radial flight and a single predator, so they bracket rather than reproduce the full model. Neither contains a fitted parameter, which allows a direct comparison with simulations. The second case of Eq. (3) gives a true threshold: a predator that searches more slowly than prey escape cannot detect prey that flee first.

## Experiments

We ran seven experiments, all seeded and reproducible. The factorial experiment crossed nine prey speeds (0–1.5), five flight radii (0–2) and eight prey densities with four replicates, for 1,440 runs. We estimated encounter and capture rates relative to blind prey at low density with bootstrap 95% confidence intervals. We fitted type II and generalised functional responses $f = an^q/(1 + ahn^q)$ to mean intake rates for each speed and flight radius [@real1977]. The sensitivity experiment repeated the low-density comparison with six replicates under seven model variants: the baseline, fleeing from the nearest predator, short (1) and infinite movement persistence, a fourfold larger capture radius, and predator densities of 5 and 80 per $10^3R^3$. The light experiment coupled the model to the Aksnes–Utne visual-range model, $r^2 e^{cr} = C_0 A_t E' I/(K_e + I)$, with beam attenuation $c$, target contrast $C_0$, target area $A_t$ and irradiance $I$ [@aksnes1997; @aksnes1993]. We let eye size enter through the half-saturation constant, $K_e \propto A^{-2}$, an approximation motivated by photon catch scaling with pupil area in dim light [@nilsson2014]. We crossed eight relative light levels with equal or 3.2-fold larger predator pupils, conspicuous or half-contrast prey, two flight-initiation fractions and clear or turbid water ($c$ = 0 or 0.5 m⁻¹), and we ran validation, predator-density and foraging-mode experiments reported in Appendix S2.

## Mackerel–clupeid parameterisation

We converted a generic 0.9 m mackerel and 0.15 m clupeid to model units using published swimming, strike and handling values, drawn from several species (Table 2). Visual ranges followed the visual model implemented in the SwimmingIndividuals ecosystem model, which gives a predator detection distance of 0.84 m and a prey detection distance of 4.5 m at surface light [@woodstock2026; @aksnes1997]. Because prey see the larger predator farther than the predator sees them, we varied the flight-initiation fraction $\varphi$ so that the effective flight radius $\rho_{\text{eff}} = \varphi\rho$ spanned one detection radius [@cooper2014]. A strike at contact succeeded with probability $p_s = 1/(1 + \Omega^k)$, where $\Omega = \nu L_{\text{pred}}/L_{\text{prey}}$ approximates the prey's turning rate relative to the predator's [@howland1974; @domenici2011]. We calibrated the steepness $k$ so that $p_s = 0.25$ per strike, within the range reported for piscivores [@juanes2002]. We treated success per chase, chase duration and intake as outputs to compare with independent observations. A missed strike let the prey escape that contact and paused the predator for 1 s, a value we assumed because we found no published estimate. Predators and prey could burst for 15 s and needed 40 min to recover, following burst-endurance and repeat-swimming studies [@beamish1978; @farrell1998].

**Table 2.** Generic mackerel–clupeid pair in model units (`analysis/fish_scaling.py`). The pause after a missed strike (1 s) is the only assumed value.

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

## Prey behaviour reduced encounters weakly or strongly depending on who reacted first

Without behaviour, the model reproduced the mass-action encounter kernel within 10% and gave time-step-independent capture rates (Appendix S2, Fig. S1). With behaviour, the effect of prey reactions on encounter rates increased with the prey's flight radius relative to the predator's detection radius (Fig. 2a). With flight radii of 0.25 and 0.5, encounter rates of sighted prey were 0.85–1.00 times those of blind prey of the same speed, and the confidence intervals from four replicates included one. With a flight radius equal to the detection radius, encounter rates fell to 0.83 and 0.69 at prey speeds of 0.75 and 0.9. With a flight radius of twice the detection radius, encounter rates fell to 0.46, 0.13, 0.02 and 0.001 times the blind rate as prey speed rose from 0.25 to 0.9. Capture rates declined more than encounter rates at every flight radius, because evasion lowered capture probability even when detection was little changed (Fig. 2b). Sighted prey that were at least as fast as predators were never captured, although they were encountered up to 2.9 times as often as blind prey because they repeatedly entered and left the predator's detection radius. Encounters and captures therefore responded differently to the same behaviour, which is why the framework records them separately.

![](../figures/fig2_encounter_vs_capture.png)

**Figure 2.** (a) Encounter (detection) and (b) capture rates of sighted prey relative to blind prey of the same speed, at prey densities of 0.01–0.05 (four replicates per density), for four prey flight-initiation radii $\rho$. Bars are bootstrap 95% confidence intervals; the horizontal line marks no effect and the dotted line marks equal predator and prey speeds.

The sensitivity analysis showed that this pattern did not depend on a particular modelling choice, although its magnitude did (Table S1). With six replicates per variant, a flight radius of 0.5 reduced encounter rates to 0.88–0.97 of the blind rate across all seven variants, which indicates a small but consistent effect. A flight radius equal to the detection radius reduced encounter rates to 0.70–0.84 across variants. A flight radius of twice the detection radius reduced them to 0.01–0.29, the widest range of any comparison. High predator density weakened avoidance most (0.29 at prey speed 0.5), plausibly because prey fleeing one predator moved toward another. Short movement persistence strengthened avoidance (0.06), because predators that turned frequently rarely approached fleeing prey head-on. Fleeing from the nearest predator rather than along the risk gradient changed ratios by at most 0.04. The transition from weak to strong effects of behaviour was therefore robust, whereas its exact position and magnitude depended on movement rules and predator density.

## Avoidance and evasion acted on different functional-response parameters

Intake rates followed type II functional responses whenever prey were slower than predators (Fig. 3). Generalised fits gave exponents of 0.95–1.10 for combinations in which predators detected prey at least as far away as prey reacted, so behaviour did not produce a sigmoid response in that range. With a flight radius equal to the detection radius, the fitted attack rate stayed between 3.13 and 3.30 up to prey speed 0.75, against 3.22 for stationary prey. The fitted handling time instead rose from 2.3 to 3.2, 3.9, 5.8 and 11.2 as prey speed rose from 0 to 0.9, while the physiological handling time stayed at 2. This increase is large only because physiological handling in these runs was comparable to chase duration, a regime we examine further below. With a flight radius of twice the detection radius, the attack rate fell to 1.38, 0.39 and 0.04 at prey speeds of 0.25, 0.5 and 0.75. Attack rates and handling times computed from the measured components (Eq. 2) matched the fitted values within 8% and 11%, respectively (Fig. S3). In these simulations, evasion acted mainly through pursuit cost, whereas avoidance acted mainly through the attack rate.

![](../figures/fig3_functional_responses.png)

**Figure 3.** Emergent functional responses for prey escape speeds $\nu$ (colours) and flight-initiation radii $\rho$ (panels), with physiological handling time 2. Points are means of four replicates; lines are fitted type II responses for $\nu < 1$.

## Closed-form approximations captured the main effects

The geometric avoidance factor (Eq. 3) approximated the loss of encounters without any fitted parameter (Fig. 4a). At a flight radius of 2, it predicted attack-rate reductions to 0.44 and 0.107 of the mass-action kernel at prey speeds of 0.25 and 0.5, against 0.42 and 0.112 in the baseline simulations. At prey speed 0.75 both theory and simulation gave near-total avoidance (0.003 and 0.010). The pursuit-time approximation (Eq. 4) fell within 20% of simulated values for sighted prey up to speed 0.75 (Fig. 4b). It overestimated pursuit time by up to 22% at speed 0.9, where prey turning and competition among predators shortened chases. For blind prey, averaging the closing speed over random prey headings reproduced simulated pursuit times at low and moderate speeds. Because the approximations assume a single predator and straight-line search, they did not capture the variation in avoidance among sensitivity variants. They nevertheless offer a parameter-free first estimate of how behaviour modifies encounter and pursuit.

![](../figures/fig4_closed_form_theory.png)

**Figure 4.** (a) Attack-rate reduction by avoidance relative to the mass-action kernel (Eq. 3; lines) for several flight radii, with baseline simulations for $\rho = 2$ (points). (b) Simulated against closed-form pursuit times (Eq. 4) for blind and sighted prey.

## Application 1: light, eye size and turbidity

Coupling the framework to optics-based visual ranges produced light-dependent predation under the assumptions stated in the Methods (Fig. 5). In clear water with equal pupils, the prey's relative flight radius stayed at 1.07 at all light levels, and predators captured at most 0.8 prey per hour. With a 3.2-fold larger predator pupil, the prey's relative flight radius fell from 1.07 in bright light to 0.35 at the lowest light simulated. Predation then rose from 7.2 captures per hour at the lowest light to 26.2 at intermediate light and fell to 0.2 in bright light, which forms a window of predation at low light. Lower prey contrast shortened predator detection and moved this window to lower light, where it peaked at 17.2 captures per hour. Turbidity shortened long sighting distances proportionally more than short ones and reduced the prey's relative flight radius from 1.07 to 0.70, which removed the window. When prey fled late, turbidity instead slightly reduced predation (26.2 to 24.2 per hour in bright light), because predator detection then limited encounters. These outcomes depend on the assumed pupil ratio and on our approximation linking pupil size to light sensitivity, so we treat them as qualitative predictions.

![](../figures/fig5_crepuscular_window.png)

**Figure 5.** Illustrative application: captures per predator per hour across relative irradiance for prey that begin fleeing at 20% of their detection distance, in (a) clear and (b) turbid water. Lines combine equal or 3.2-fold larger predator pupils with conspicuous or lower-contrast prey. Visual ranges follow the Aksnes–Utne model, with eye size entering through an approximate photon-catch scaling.

## Application 2: a mackerel–clupeid pair

The literature-parameterised mackerel–clupeid pair showed the same contrast between early and late flight (Fig. 6). Clupeids that began fleeing within 0.81 predator detection radii were captured at every density, whereas those fleeing at 1.07 or 2.68 radii yielded one capture across all densities. This outcome follows from Eq. (3), because clupeids escape at 2.7 m s⁻¹, which exceeds the 0.9 m s⁻¹ at which mackerel search. With per-strike success calibrated to 0.25, predators struck repeatedly, and 54–70% of chases ended in capture. This per-chase success lies within the wide range reported for piscivores (about 15–74%, depending on species and definition), so it is consistent with, but not a strong test of, the strike model [@turesson2004; @juanes2002]. Chases lasted 1.5–2.2 s and cost 2.7–3.1 s of pursuit per capture, about 2–3% of the 120 s handling time. Missed strikes reduced intake by 29% at the lowest clupeid density and by 4% near saturation, because handling then dominated predator time. For this digestion-limited pair, prey behaviour therefore affected intake mainly through the attack rate rather than through handling time.

![](../figures/fig6_mackerel_clupeid.png)

**Figure 6.** Captures per mackerel per hour across clupeid density for flight-initiation distances (FID) in units of the predator's detection range, with (a) every strike succeeding or (b) per-strike success calibrated to 0.25. Crosses mark (almost) no captures.

# Discussion

We developed an individual-based framework that separates encounter from capture, is independent of the time step and reduces to the mass-action kernel when prey do not react. These properties allowed us to ask how prey behaviour changes each component of predation rather than only the number of prey eaten. In our simulations, prey reactions reduced encounter rates weakly when predators detected prey first and strongly when prey began fleeing first, and capture rates fell in both cases. The pattern held across alternative flight rules, movement persistence, capture radii and predator densities, although its magnitude varied, particularly with predator density. These results extend classical encounter theory, which treats prey as passive targets [@gerritsen1977; @hutchinson2007], by showing how a prey's response to the approaching predator enters the encounter rate. They also connect the kinematic distinction between avoidance and evasion [@weihs1984; @domenici2011] to specific functional-response parameters (Eq. 2). The closed-form approximations provide a first estimate of these effects without simulation. We see the framework, rather than any single scenario, as the main contribution of this work.

The framework suggests why behavioural effects on predation can be difficult to detect in functional-response data. Experiments that record only prey eaten estimate an attack rate and a handling time that combine detection, pursuit and capture [@jeschke2002]. In our simulations, avoidance mainly lowered the attack rate, whereas evasion mainly added pursuit time. Separating these pathways requires measuring encounters and captures separately, or measuring the distances at which predators detect prey and prey begin to flee. Studies of escape behaviour already measure flight-initiation and alert distances [@ydenberg1986; @cooper2014], and studies of visual foraging measure predator reaction distances [@hansen2013]. Measuring both in the same system would allow the predictions of Eqs. (3) and (4) to be tested. Our comparison with the FoRAGE database showed that handling times in laboratory functional responses of fish are usually much longer than modelled chases, so pursuit cost is unlikely to be visible in those data (Appendix S3) [@uiterwaal2022]. The handling-time pathway is therefore most relevant where physiological handling is short relative to chases.

The light scenario illustrates how the framework can incorporate sensory ecology, but its outcomes rest on assumptions that need empirical support. Under the Aksnes–Utne model, prey detected the larger predator farther than the predator detected them, as expected from target size [@aksnes1997]. A larger predator pupil improved dim-light detection under our photon-catch approximation [@nilsson2014], which created a window of predation at low light. This prediction is consistent with reports that some visual piscivores forage most successfully at low light [@hansen2013] and with the specialised eyes of some pelagic predators [@fritsches2005; @nilsson2012]. It does not, however, establish that perception order causes those patterns, which also involve prey behaviour, predator activity and light-dependent contrast [@johnsen2014]. Our turbidity results show that the same mechanism can increase or decrease predation, depending on whether prey vigilance or predator detection limits encounters. Experimental and field results on turbidity include both reduced predator pursuit and capture [@derobertis2003] and encounter rates that increase with transparency [@turesson2007]. Distinguishing the two regimes would require measuring prey flight-initiation distance and predator detection distance together.

Several model results also bear on how predator interactions are represented in larger models. Independently hunting predators did not capture prey faster than themselves, even at high predator density (Appendix S2). Chase-and-escape models that include coordinated pursuit do allow such captures [@kamimura2010; @janosov2017], which suggests that cooperation, not predator density alone, is required. Higher predator density instead caused mild interference consistent with Beddington–DeAngelis responses [@beddington1975; @deangelis1975]. Evasion also created a zone of reduced prey density around predators, so mean local prey density differed from global density (Appendix S2). Spatial moment theory treats such predator–prey covariance as a correction to mass-action encounter rates [@barraquand2013; @chesson2012]. The framework provides one way to estimate that covariance from movement rules rather than assuming it. Each of these results depends on the specific behavioural rules we used and should be tested with alternative rules.

The framework may be useful for individual-based and ecosystem models that cannot resolve individual chases. Agent-based ecosystem models simulate large numbers of super-individuals with explicit perception and bioenergetics, but their time steps are much longer than a chase [@woodstock2026]. In SwimmingIndividuals, for example, a predator captures its chosen prey if it can reach it within the time step, which treats prey as passive during that step [@woodstock2026]. The avoidance factor, capture probability and pursuit time could be added as sub-step terms, parameterised from body size, speed, light and water clarity. Such terms would be inexpensive to compute and would not depend on the model's time step. They could also be compared with observations of detection distances, flight-initiation distances and capture success. These properties are consistent with the goals of digital twins, which combine mechanistic models with continuous data [@dekoning2023]. Size-spectrum and food-web models could use the same terms through allometric scaling of speed and detection distance [@kalinkat2013; @blanchard2017], and temperature effects on relative speed could enter in the same way [@dell2014].

Several simplifications limit the generality of our results. Prey did not school, so the model omits confusion effects and collective vigilance [@landeau1986; @nottestad1999]. Prey lacked refuges, and captured prey reappeared at random positions, which holds prey density constant but differs from the depletion designs of most functional-response experiments. Random reappearance may also weaken the zone of reduced prey density around predators. We modelled vision alone, although fish also detect predators with the lateral line at short range [@milton2023]. The light scenario used the Aksnes–Utne model with an approximate eye-size scaling rather than the full radiance and noise model of Nilsson and colleagues, which requires depth-specific radiance data [@nilsson2014]. The mackerel–clupeid parameters combine values from several species and include one assumed parameter. Testing the framework against paired measurements of detection distance, flight-initiation distance, encounter rate and capture success is the most direct next step.

# Acknowledgements

[To be completed.]

# Data and code availability

All code (the EncounterABM model, experiment scripts, analyses and figures) is available at https://github.com/mattwoodstock/EncounterRates. Every simulation is seeded and reproducible. FoRAGE data are available from the database authors [@uiterwaal2022] and are not redistributed.

# References

::: {#refs}
:::

# Supporting Information

## Appendix S1. ODD protocol

**Purpose and patterns.** The model asks how prey escape behaviour changes predator–prey encounter rates, capture rates and the parameters of the functional response. We designed it to be as simple as possible while still separating detection, pursuit, capture and handling, following the ODD guidance to describe purpose before structure [@grimm2020]. We evaluate it against two patterns that an encounter model should reproduce. The first is the mass-action encounter kernel for agents that move in straight lines without reacting [@gerritsen1977; @hutchinson2007]. The second is convergence of encounter counts as the time step shrinks. We also compare emergent capture success with field estimates for piscivores, although the wide range of those estimates makes this a weak test [@turesson2004; @juanes2002]. These patterns constrain movement, detection and capture separately. Meeting them does not validate the behavioural rules, which we therefore varied in a sensitivity analysis.

**Entities, state variables and scales.** The model contains predators and prey in a cubic domain with periodic boundaries, so no agent meets an edge. Each predator carries a position, a unit heading, a handling timer, a burst timer, a recovery timer and the start time of its current pursuit episode. Each prey carries a position, a unit heading, a burst timer and a recovery timer. Global parameters set the speeds, radii, handling time, endurance limits, strike success and densities (Tables 1–2). We scale lengths by the predator's detection radius and time by that radius divided by the predator's pursuit speed, which makes results independent of absolute body size. A time step of 0.025 units resolves pursuit paths finely, and the swept capture test removes the remaining dependence on step length. Simulations run for a burn-in of 20 units followed by a measurement window of 200 units in the general experiments. The mackerel–clupeid and light experiments use real-time windows of 55 and 30 minutes.

**Process overview and scheduling.** Each step begins by computing all predator–prey displacement vectors with the minimum-image convention. Handling predators stay still and count down their handling time. Other predators find the nearest prey; if it lies within the detection radius and the predator is not recovering, the predator heads straight toward it at burst speed, and otherwise it cruises. Prey with any predator inside their flight radius flee at escape speed until their burst endurance runs out, and other prey cruise. The model then tests every non-handling predator–prey pair for contact along straight-line relative paths during the step and resolves contacts in order of their time. A contact triggers a strike that succeeds with probability $p_s$, success starts handling, and the captured prey reappears at a random position, which holds prey density constant. Finally, all agents move simultaneously, which prevents either predators or prey from reacting to moves made within the same step. This synchronous schedule avoids the information advantage that sequential updating gives whichever group moves second.

**Design concepts.** Functional responses, encounter rates, capture rates and spatial structure emerge from individual rules rather than being imposed. Agents adapt only through fixed rules that respond to current perception, and they have no memory, learning or prediction. Predators sense prey within their detection radius, and prey sense predators within their flight-initiation radius, both without error. Predators interact indirectly by competing for the same prey and directly when one predator captures another's target. Stochasticity enters through random reorientation during cruising, random initial positions, random reappearance of captured prey and the strike-success draw. Prey do not form groups, so any spatial structure in the prey arises from flight alone. We observe captures, misses, pursuit episodes, time budgets, local prey counts and the predator–prey pair-correlation function after the burn-in. These observations support the decomposition in Eq. (1) and the diagnostics in Appendices S2–S3.

**Initialisation, input and submodels.** Each run places predators and prey uniformly at random with random headings, using a seeded random-number generator. The model uses no external input data during a run, because all forcing enters through parameters. Cruising follows a correlated random walk in which each agent draws a new isotropic heading with probability $1 - e^{-\Delta t/\tau}$ per step. Pursuit follows pure pursuit, in which the predator heads toward the current position of its nearest detected prey. Flight follows either the negative gradient of an inverse-square risk field, which weights near predators more than distant ones, or a heading directly away from the nearest predator. The swept capture test solves for the earliest time within a step at which the relative path enters the capture radius. Strike success follows $p_s = 1/(1 + \Omega^k)$, where $\Omega$ approximates the prey's turning rate relative to the predator's [@howland1974]. The light experiment computes visual ranges from the Aksnes–Utne equation by bisection at each light level and rescales every parameter to model units [@aksnes1997].

## Appendix S2. Supporting results

Without behaviour, simulated encounter rates matched the mass-action kernel within 10% across prey speeds of 0–2, and most combinations fell within 4% (Fig. S1a). Diffusive movement lowered encounter rates to 36–88% of the straight-line value, as theory for tortuous movement predicts [@visser2006]. The swept capture test gave capture rates within 4% of the converged value over a 32-fold range of time steps (Fig. S1b). A test of end-of-step positions lost 12%, 39% and 69% of encounters at time steps of 0.1, 0.2 and 0.4 when predators did not pursue. Pursuing predators masked the error, because a chase continues until contact whichever test is used. Models that check encounters only at the end of each step may therefore underestimate passive encounters most. Towed fishing gear and drifting predators are examples of such passive encounters. The swept test removes this bias at small computational cost.

![](../figures/figS1_validation.png)

**Figure S1.** Model validation. (a) Encounter rates of non-reacting agents, normalised by $\pi r_c^2 n$, compared with the mass-action prediction (lines) for cruising and stationary collectors; filled symbols show straight-line movement and open symbols diffusive movement. (b) Capture rate relative to the converged value across time steps for the swept and end-of-step capture tests, with and without pursuit.

**Table S1.** Sensitivity of encounter rates (relative to blind prey of the same speed) to model variants, at prey density 0.05 with six replicates (`results/sensitivity_summary.csv`).

| Variant | ν = 0.5, ρ = 0.5 | ρ = 1 | ρ = 2 | ν = 0.75, ρ = 0.5 | ρ = 1 | ρ = 2 |
|---|---|---|---|---|---|---|
| Baseline | 0.93 | 0.81 | 0.14 | 0.89 | 0.72 | 0.03 |
| Flee nearest predator | 0.94 | 0.83 | 0.18 | 0.88 | 0.73 | 0.06 |
| Short persistence (τ = 1) | 0.93 | 0.84 | 0.06 | 0.88 | 0.70 | 0.01 |
| Straight-line search | 0.90 | 0.82 | 0.18 | 0.90 | 0.72 | 0.03 |
| Capture radius 0.2 | 0.92 | 0.81 | 0.14 | 0.92 | 0.73 | 0.02 |
| 5 predators | 0.90 | 0.80 | 0.09 | 0.90 | 0.70 | 0.01 |
| 80 predators | 0.97 | 0.84 | 0.29 | 0.88 | 0.75 | 0.11 |

The components of the functional response behaved as Eq. (2) requires (Fig. S2). The detection kernel followed the mass-action curve for prey that reacted no earlier than predators detected them, and it fell sharply for prey that reacted first. Capture probability stayed above 0.75 whenever prey were slower than predators, so evasion acted mainly through pursuit time. Pursuit time rose steeply as prey speed approached predator speed, because the closing speed $u - \nu$ approached zero. At equal speeds, sighted prey and pure-pursuit predators locked into chases that never closed, and predators spent more than 99% of their time pursuing. Endurance limits or abandoned chases, which we included only in the mackerel–clupeid experiment, would break this lock. Component-based attack rates and handling times matched fitted parameters within 8% and 11% (Fig. S3). The decomposition is therefore quantitatively consistent with the emergent functional response.

![](../figures/figS2_decomposition.png)

**Figure S2.** Components of the functional response at prey density 0.05: (a) detection kernel, (b) capture probability, (c) mean pursuit time and (d) attack rate relative to the mass-action kernel, for prey flight radii $\rho$.

![](../figures/figS3_mechanistic_vs_fitted.png)

**Figure S3.** Attack rates and handling times computed from the measured components (Eq. 2) against fitted type II parameters for prey slower than predators.

Evasion created a zone of reduced prey density around predators (Fig. S4). The pair-correlation function fell to 0.14–0.23 between 0.5 and 0.85 detection radii and rose to 1.08–1.41 just beyond the detection radius, where fleeing prey accumulated. Close to predators the function rose again, because each predator's current target lies inside its detection radius. At prey density 2, predators saw 28–42% of the prey expected from mean density, against 88% for stationary prey. At low density the ratio exceeded one, again because of the prey under pursuit. Mean local density therefore differed from global density in a direction that depended on density and behaviour. Spatial moment theory treats this predator–prey covariance as a correction to mass-action encounter rates [@barraquand2013]. It differs from the variance effect described by Jensen's inequality, which lowers mean intake even when mean local and global densities agree [@ruel1999; @chesson2012].

![](../figures/figS4_spatial_structure.png)

**Figure S4.** Spatial structure generated by evasion (flight radius 1). (a) Predator–prey pair-correlation function at prey density 1; the dotted line marks the predator detection radius. (b) Prey within the predator's detection radius relative to the uniform expectation across prey density.

Increasing predator density 80-fold did not allow predators to capture faster prey (Fig. S5). For slower prey, per-capita intake declined by 4% and 11% at prey speeds of 0.5 and 0.9, and capture probability fell from 1.0 to 0.88 and 0.66. These declines arose because competitors removed targets mid-chase, which is a form of exploitation interference [@beddington1975; @deangelis1975]. Collectors that did not pursue responded differently to prey behaviour depending on whether they moved (Fig. S6). The catch of stationary collectors rose 20-fold with prey speed for prey that did not detect them, because prey movement alone generated encounters. The catch of cruising collectors rose 1.9-fold, and prey that detected them escaped completely at speeds of 0.75 and above. Prey that detected stationary collectors never entered them in our simulations, which reflects our assumption of perfect detection. These results parallel the contrast between sit-and-wait and widely foraging predators [@huey1981] and suggest that passive and active fishing gear may select differently on fish behaviour [@arlinghaus2017].

![](../figures/figS5_predator_density.png)

**Figure S5.** Effect of predator density on (a) per-capita intake and (b) capture probability at prey density 0.25.

![](../figures/figS6_foraging_mode_gear.png)

**Figure S6.** Catch rates of non-pursuing collectors that are (a) stationary (ambush predators, passive fishing gear) or (b) cruising (active foragers, towed gear), across prey speed and prey detection range.

## Appendix S3. Model–data diagnostics

We compared the model with independent information at several levels. The model matched the mass-action kernel and converged with time step (Appendix S2). The time budget reconstructed from measured components matched simulated intake in every run. The FoRAGE database supplied a comparative test of the handling-time pathway [@uiterwaal2022]. We regressed log handling time on log predator mass, log prey:predator mass ratio, prey mobility and their interaction for 2,393 functional responses, with standard errors clustered by source (`analysis/forage_diagnostic.py`; Fig. S7). The difference between mobile and immobile prey slopes was −0.10 (95% CI −0.29 to 0.09) across all predators and +0.09 (−0.16 to 0.33) for aquatic predators. It was +1.60 (0.16 to 3.03) for fish predators, but that subset contained only 18 immobile-prey curves. Adding arena size relative to predator length did not reveal the predicted effect, and the largest arenas showed a difference in the opposite direction (−0.28, p = 0.002).

![](../figures/figS7_forage_handling.png)

**Figure S7.** Handling time in FoRAGE functional responses against relative prey size, adjusted for predator mass, for mobile and immobile prey.

The FoRAGE results do not support a detectable pursuit cost in laboratory handling times, and a simple calculation suggests why. Fish-on-fish handling times had a median of 603 s (10th–90th percentiles 120–10,126 s), whereas modelled chases lasted 0.1–4 s. Pursuit would therefore add about 1% or less to the median handling time, which is below what fitted functional responses can resolve. Laboratory arenas also truncate chases, which further reduces any pursuit cost. The mackerel–clupeid comparison provided a consistency check rather than a strong test, because the observed range of per-chase success is wide. Calibrating per-strike success to 0.25 produced per-chase success of 0.54–0.70, within the reported range [@turesson2004; @juanes2002]. The model's maximum intake of about 30 clupeids per hour exceeds realistic daily rations, which shows that encounter-limited rates must be combined with gut- and digestion-limited rates in applications [@jeschke2002]. Paired field measurements of detection distance, flight-initiation distance, chase duration and capture success would provide a stronger test.
