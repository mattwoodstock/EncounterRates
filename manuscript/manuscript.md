---
title: "Prey escape behaviour modulates predator functional responses: an individual-based test linking movement to attack rate and handling time"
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
  Naturalist. Decisions recorded in docs/publication_strategy.md.
- Central hypothesis: prey behaviour modulates predator functional response curves. All
  scenarios are framed as tests that support or refute it (Table 3).
- Title changed from "Separating encounter from capture…" to reflect this focus; revert if
  preferred.
- Author list and affiliations carried over from the 2024 draft; confirm before circulating.
- references.bib flags three entries whose volume/pages could not be verified
  (arlinghaus2017, mihalitsis2021, porter2004).
- Assumed parameter: pause after a missed strike (1 s). Every other Table 2 value is sourced.
-->

# Abstract

Functional responses summarise predation with an attack rate and a handling time, but whether and how prey behaviour modulates these parameters is rarely tested. We tested the hypothesis that prey escape behaviour modulates predator functional response curves, using an individual-based model in which predators pursue prey and prey detect predators and flee. The model reduces to the mass-action encounter kernel when prey do not react, and it decomposes intake into detection rate, capture probability and pursuit time. Prey that began fleeing before predators detected them lowered the attack rate by up to 99%. Prey that fled after detection left the attack rate almost unchanged but raised the effective handling time through pursuit. Behaviour did not change the type II shape of the curves. For a mackerel–clupeid pair and in laboratory data, the handling-time pathway was negligible because digestion dominates handling. Prey behaviour therefore modulates functional responses mainly through the attack rate.

**Keywords:** functional response; predator–prey interactions; prey escape behaviour; attack rate; handling time; flight-initiation distance; individual-based model

# Introduction

Predation links individual behaviour to population and food-web dynamics through the functional response, which describes how a consumer's intake rate changes with resource density [@holling1959; @holling1965]. The type II functional response has two parameters, an attack rate that sets the initial slope and a handling time that sets the maximum intake rate. Food-web, size-spectrum and ecosystem models use these parameters to translate predator and prey densities into consumption [@blanchard2017; @kalinkat2013]. Allometric studies show that both parameters vary systematically with predator and prey body mass [@kalinkat2013]. Most models nevertheless treat the parameters as fixed for a given predator–prey pair, which implicitly assumes that prey behaviour does not change them. Functional-response experiments estimate the parameters from prey eaten, so any effect of prey behaviour is absorbed into the fitted values [@jeschke2002; @kiorboe2018]. Whether prey behaviour modulates the shape and parameters of functional responses therefore remains largely untested. Answering that question requires a way to vary prey behaviour while holding everything else constant.

There are clear reasons to expect prey behaviour to modulate functional responses. Antipredator behaviour is widespread, and its effects on prey populations can be comparable to those of consumption [@lima1990; @preisser2005]. Kinematic analyses distinguish avoidance, in which prey move away before a predator commits to an attack, from evasion, in which prey escape an attack already under way [@weihs1984; @domenici2011]. Avoidance should reduce the rate at which predators find prey, which is the attack rate. Evasion should lengthen chases and cause some to fail, which adds time to each capture and so resembles longer handling. Both depend on how far each animal perceives the other and on their relative speed and manoeuvrability [@howland1974; @domenici2001]. In a predatory cichlid and its guppy prey, prey that reacted farther from the predator escaped more often [@milton2023]. Economic escape theory predicts that prey delay flight until the expected cost of staying exceeds the cost of fleeing, so the distance at which prey begin to flee can differ from the distance at which they detect a predator [@ydenberg1986; @cooper2014].

Existing theory does not test these expectations directly. Classical encounter theory derives the attack rate from the volume a predator sweeps per unit time, which depends on its detection radius and on the relative speed of predator and prey [@gerritsen1977; @hutchinson2007]. Extensions incorporate tortuous movement, home ranging and long-range perception, but they treat prey as targets that do not respond to an approaching predator [@visser2006; @gurarie2013; @martinezgarcia2020]. Chase-and-escape models describe pursuit and evasion in detail, but they usually report catch times in closed systems rather than intake rates across prey densities [@kamimura2010; @angelani2012; @janosov2017]. Empirical studies show that light and water clarity change predation by visual piscivores, but they rarely separate effects on detection from effects on capture [@hansen2013; @derobertis2003; @turesson2007]. Individual-based models can represent behaviour explicitly, but their encounter outcomes can depend on the time step [@woodstock2026]. A model that varies prey behaviour, reproduces classical encounter theory when behaviour is absent and is independent of the time step would allow a direct test. Such a model would also show which behavioural traits need to be measured to predict functional responses.

Here we test the hypothesis that prey escape behaviour modulates predator functional response curves. We derived three predictions from the avoidance–evasion distinction. First, prey that begin fleeing before predators detect them should lower the attack rate (P1). Second, prey that flee after detection should raise the effective handling time through pursuit costs (P2). Third, if escape success depends on prey density, behaviour could change the shape of the response from type II to another form (P3). We tested these predictions with an individual-based model that separates encounter from capture, derived closed-form approximations for the underlying mechanisms and checked their robustness to alternative movement rules. We then treated two parameterised scenarios, a light and eye-size scenario and a literature-based mackerel–clupeid pair, as further tests that could support or refute the predictions. Table 3 summarises the evidence for and against each prediction.

# Material and methods

## Model overview

We describe the model following the ODD protocol in Appendix S1 and summarise it here [@grimm2020]. Predators and prey move in a cube with periodic boundaries, and the model computes every distance by the minimum-image convention. We scale lengths by the predator's detection radius $R$ and time by $R/u$, where $u$ is the predator's pursuit speed, so all results are non-dimensional (Table 1). Predators search with a correlated random walk at cruise speed, pursue the nearest detected prey at burst speed and strike on contact. Prey cruise with a correlated random walk and flee at escape speed $\nu$ once a predator comes within their flight-initiation radius $\rho R$. By default, a fleeing prey moves along the inverse-square risk gradient of all predators within that radius, and we tested fleeing from the nearest predator as an alternative. Every agent chooses its heading from the state at the start of a step, and all agents then move simultaneously. We detect captures in continuous time by testing whether the straight-line relative path of each predator–prey pair passes within the capture radius $r_c$ during the step. This swept test makes encounter counts independent of the time step, and without behaviour the model reproduced the mass-action encounter kernel within 10% (Appendix S2, Fig. S1).

**Table 1.** Model parameters in non-dimensional units (length $R$, time $R/u$).

| Symbol | Meaning | Values |
|---|---|---|
| $\nu$ | prey escape speed / predator pursuit speed | 0–1.5 |
| $\rho$ | prey flight-initiation radius / predator detection radius | 0 (blind), 0.25, 0.5, 1, 2 |
| $r_c$ | capture (strike) radius | 0.05 (0.2 in sensitivity runs) |
| $\tau_h$ | physiological handling time | 2 |
| $n$ | prey density | 0.01–2 |
| $N_Z$ | predators per $10^3 R^3$ | 20 (1–80) |
| $\Delta t$ | time step | 0.025 |
| $T$ | measurement window after 20-unit burn-in | 200 |

## Linking behaviour to functional-response parameters

We split predator time into searching, pursuing and handling, and we logged every pursuit episode from the first detection to its end in capture or escape (Fig. 1). Let $\lambda$ be the rate at which episodes begin per unit search time, $p$ the probability that an episode ends in capture and $\bar t_p$ the mean episode duration. Over a long interval the time budget gives the intake rate as

$$f = \frac{\lambda p}{1 + \lambda \bar t_p + \lambda p \tau_h}. \qquad (1)$$

When $\lambda = \beta n$ and neither $p$ nor $\bar t_p$ depends on prey density, Eq. (1) is a type II response with

$$a = \beta p, \qquad h = \tau_h + \bar t_p / p, \qquad (2)$$

which links each functional-response parameter to a measurable component of predation. Avoidance by prey that flee before detection can lower the detection kernel $\beta$ and therefore the attack rate (P1). Evasion after detection lowers $p$ and raises $\bar t_p$, so it can lower the attack rate slightly and raise the effective handling time (P2). If $p$ or $\bar t_p$ changes with prey density, Eq. (1) departs from type II, which provides the test of P3. We define an encounter as the start of a pursuit episode, which corresponds to a first encounter in the classification of @gurarie2013. At moderate and high prey density, successive detections merge into single episodes, so we estimated encounter rates only at low density ($n \le 0.05$). We compared every result with simulations of blind prey of the same speed, which isolates the effect of reacting from the effect of moving.

![](../figures/fig1_schematic.png)

**Figure 1.** (a) The predation sequence in the model, showing where prey avoidance and evasion act and how the measured components combine into the type II parameters (Eq. 2). (b) Geometry of predator detection radius $R$, capture radius $r_c$ and prey flight-initiation radius $\rho_{\text{eff}}R$.

## Closed-form approximations

We derived approximations for the two mechanisms behind P1 and P2. Consider a predator that searches in a straight line at speed $u$ and enters a prey's flight radius at angle $\alpha$ between its heading and the line of sight. If the prey then flees radially at speed $\nu$, the separation obeys $\dot d = -(u\cos\alpha - \nu)$ and $\dot\alpha = u\sin\alpha/d$. Integration gives $d(\alpha) \propto \tan(\alpha/2)^{\nu/u}/\sin\alpha$, whose minimum lies at $\cos\alpha^* = \nu/u$. The predator detects the prey only if it entered at an angle below a critical $\alpha_c$ that satisfies $G(\alpha_c) = G(\alpha^*)/\rho$, where $G(\alpha) = \sin\alpha/\tan(\alpha/2)^{\nu/u}$. Entry angles through a sphere follow $2\sin\alpha\cos\alpha$, so avoidance scales the attack rate by

$$A(\nu,\rho) = \rho^2\sin^2\alpha_c \quad (\rho > 1,\ \nu < u), \qquad A = 0 \quad (\rho > 1,\ \nu \ge u). \qquad (3)$$

Pure pursuit closes at about $u$ until prey react and at $u - \nu$ thereafter, which gives the pursuit time that enters the effective handling time,

$$\bar t_p \approx \frac{1-\rho}{u} + \frac{\rho - r_c}{u-\nu}\ (0<\rho<1), \qquad \bar t_p \approx \frac{1-r_c}{u-\nu}\ (\rho \ge 1). \qquad (4)$$

For blind prey we averaged the closing speed over the prey's random heading, which gives $\bar t_p \approx (1-r_c)\ln[(1+\nu)/(1-\nu)]/(2\nu)$ when $u = 1$. These approximations assume straight-line search, radial flight and a single predator, and neither contains a fitted parameter. They therefore provide an independent check on the simulated changes in attack rate and handling time. The second case of Eq. (3) predicts that a predator searching more slowly than prey escape cannot detect prey that flee first, so its attack rate on such prey is zero.

## Experiments

We ran seven experiments, all seeded and reproducible. The factorial experiment, our primary test of P1–P3, crossed nine prey speeds (0–1.5), five flight radii (0–2) and eight prey densities with four replicates, for 1,440 runs. We fitted type II and generalised functional responses $f = an^q/(1 + ahn^q)$ to mean intake rates for each combination of speed and flight radius [@real1977]. A generalised exponent $q$ near one supports a type II shape, whereas $q > 1$ would indicate a sigmoid response and support P3. We estimated encounter and capture rates relative to blind prey at low density with bootstrap 95% confidence intervals, to identify the mechanism behind any change in the curves. The sensitivity experiment repeated the low-density comparison with six replicates under seven model variants that changed the flight rule, movement persistence (1 and infinite), capture radius (0.2) and predator density (5 and 80 per $10^3R^3$). The light experiment tested whether sensory conditions modulate intake by coupling the model to the Aksnes–Utne visual-range model, $r^2 e^{cr} = C_0 A_t E' I/(K_e + I)$, with beam attenuation $c$, target contrast $C_0$, target area $A_t$ and irradiance $I$ [@aksnes1997; @aksnes1993]. We let eye size enter through the half-saturation constant, $K_e \propto A^{-2}$, an approximation motivated by photon catch scaling with pupil area in dim light [@nilsson2014], and we crossed eight relative light levels with equal or 3.2-fold larger predator pupils, conspicuous or half-contrast prey, two flight-initiation fractions and clear or turbid water ($c$ = 0 or 0.5 m⁻¹).

## Mackerel–clupeid parameterisation

We tested the predictions with realistic parameters by converting a generic 0.9 m mackerel and 0.15 m clupeid to model units with published swimming, strike and handling values (Table 2). Visual ranges followed the visual model implemented in the SwimmingIndividuals ecosystem model, which gives a predator detection distance of 0.84 m and a prey detection distance of 4.5 m at surface light [@woodstock2026; @aksnes1997]. Because prey see the larger predator farther than the predator sees them, we varied the flight-initiation fraction $\varphi$ so that the effective flight radius $\rho_{\text{eff}} = \varphi\rho$ spanned one detection radius [@cooper2014]. A strike at contact succeeded with probability $p_s = 1/(1 + \Omega^k)$, where $\Omega = \nu L_{\text{pred}}/L_{\text{prey}}$ approximates the prey's turning rate relative to the predator's [@howland1974; @domenici2011]. We calibrated the steepness $k$ so that $p_s = 0.25$ per strike, within the range reported for piscivores [@juanes2002]. Handling time was 120 s, the 10th percentile of fish-on-fish handling times in the FoRAGE database, which sets a conservative test of P2 [@uiterwaal2022]. A missed strike let the prey escape that contact and paused the predator for 1 s, a value we assumed because we found no published estimate. Predators and prey could burst for 15 s and needed 40 min to recover, following burst-endurance and repeat-swimming studies [@beamish1978; @farrell1998].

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

## Prey behaviour modulated functional-response parameters but not their shape

Prey escape behaviour changed the functional response curves substantially (Fig. 2a). For blind prey, curves for prey speeds of 0–0.75 nearly overlapped, because faster prey slightly raised encounter rates as the mass-action kernel predicts. When prey could react, both the initial slope and the plateau of the curves declined with prey speed, and the pattern of decline depended on the flight-initiation radius. With a flight radius of twice the predator's detection radius, the fitted attack rate fell from 3.22 for stationary prey to 1.38, 0.39 and 0.04 at prey speeds of 0.25, 0.5 and 0.75, which supports P1 (Fig. 2b). With flight radii of 1 or less, the fitted attack rate stayed between 3.13 and 3.70 up to prey speed 0.75 and fell only to 2.61 at speed 0.9. In these cases the fitted handling time rose instead, from 2.3 to 3.2, 3.9, 5.8 and 11.2 at prey speeds of 0–0.9 with a flight radius of 1, while the physiological handling time stayed at 2 (Fig. 2c). This increase supports P2, although its size depends on physiological handling being comparable to chase duration, which we test with realistic parameters below. Generalised fits gave exponents of 0.95–1.10 whenever prey were slower than predators and reacted no earlier than predators detected them, so behaviour did not produce sigmoid responses and P3 was not supported.

![](../figures/fig2_functional_responses.png)

**Figure 2.** Modulation of functional responses by prey escape behaviour. (a) Intake rate against prey density for prey escape speeds $\nu$ (colours) and flight-initiation radii $\rho$ (panels); points are means of four replicates and lines are fitted type II responses for $\nu < 1$. (b) Fitted attack rate and (c) fitted handling time against prey escape speed for each flight radius; handling time is omitted for $\rho = 2$, where intake did not approach saturation and the parameter was poorly constrained. The dashed line in (c) marks the physiological handling time.

Prey faster than predators produced responses that the type II model could not describe. Sighted prey at least as fast as predators were never captured, in any replicate or at any density, so their functional response was zero. Blind prey faster than predators were captured when their random headings carried them toward a predator, and their intake rose almost linearly with density without saturating (generalised exponents of 0.65–0.79). Their capture probability rose from 0.05–0.17 at the lowest density to 1.0 at the highest, because pursuits increasingly involved several prey. This density dependence altered the shape of the response, but it produced a sublinear rather than sigmoid curve. At exactly equal speeds, sighted prey and pure-pursuit predators locked into chases that never closed, which suppressed intake entirely (Appendix S2). These cases show that escape speed relative to predator speed sets a limit beyond which prey behaviour removes predation rather than modulating it. Within the range where predation occurred, the type II form remained a good description.

## Mechanism: avoidance acted on encounters and evasion on capture

Separating encounters from captures identified the mechanism behind the changes in attack rate and handling time (Fig. 3). With flight radii of 0.25 and 0.5, encounter rates of sighted prey were 0.85–1.00 times those of blind prey of the same speed. With a flight radius equal to the detection radius, encounter rates fell to 0.83 and 0.69 at prey speeds of 0.75 and 0.9. With a flight radius of twice the detection radius, encounter rates fell to 0.46, 0.13, 0.02 and 0.001 times the blind rate as prey speed rose from 0.25 to 0.9, which matches the decline in attack rate in Fig. 2b. Capture rates declined more than encounter rates at every flight radius, because evasion lowered capture probability even when detection was little changed. Sighted prey faster than predators were encountered up to 2.9 times as often as blind prey but never captured, because they repeatedly entered and left the predator's detection radius. Attack rates and handling times computed from the measured components (Eq. 2) matched the fitted values within 8% and 11%, respectively (Fig. S3). Avoidance therefore modulated the attack rate through encounters, whereas evasion modulated the handling time through capture probability and pursuit time.

![](../figures/fig3_encounter_vs_capture.png)

**Figure 3.** Mechanism behind the modulation of functional responses. (a) Encounter (detection) and (b) capture rates of sighted prey relative to blind prey of the same speed, at prey densities of 0.01–0.05 (four replicates per density), for four flight-initiation radii $\rho$. Bars are bootstrap 95% confidence intervals; the horizontal line marks no effect and the dotted line marks equal predator and prey speeds.

The sensitivity analysis showed that this mechanism did not depend on a particular modelling choice, although its magnitude did (Table S1). With six replicates per variant, a flight radius of 0.5 reduced encounter rates to 0.88–0.97 of the blind rate across all seven variants, which indicates a small but consistent effect. A flight radius equal to the detection radius reduced encounter rates to 0.70–0.84 across variants. A flight radius of twice the detection radius reduced them to 0.01–0.29, the widest range of any comparison. High predator density weakened avoidance most (0.29 at prey speed 0.5), plausibly because prey fleeing one predator moved toward another. Short movement persistence strengthened avoidance (0.06), because predators that turned frequently rarely approached fleeing prey head-on. Fleeing from the nearest predator rather than along the risk gradient changed ratios by at most 0.04. The modulation of attack rate by avoidance was therefore robust in direction, whereas its strength depended on movement rules and predator density.

## Closed-form approximations reproduced the modulation

The closed-form approximations reproduced the simulated changes in both functional-response parameters without fitted parameters (Fig. 4). At a flight radius of 2, the geometric avoidance factor (Eq. 3) predicted attack-rate reductions to 0.44 and 0.107 of the mass-action kernel at prey speeds of 0.25 and 0.5, against 0.42 and 0.112 in the baseline simulations. At prey speed 0.75 both theory and simulation gave near-total avoidance (0.003 and 0.010). The pursuit-time approximation (Eq. 4), which sets the evasion component of handling time, fell within 20% of simulated values for sighted prey up to speed 0.75. It overestimated pursuit time by up to 22% at speed 0.9, where prey turning and competition among predators shortened chases. For blind prey, averaging the closing speed over random prey headings reproduced simulated pursuit times at low and moderate speeds. Because the approximations assume a single predator and straight-line search, they did not capture the variation in avoidance among sensitivity variants. They nevertheless predict the direction and approximate size of the modulation from prey speed and flight-initiation distance alone.

![](../figures/fig4_closed_form_theory.png)

**Figure 4.** Closed-form predictions of the modulation. (a) Attack-rate reduction by avoidance relative to the mass-action kernel (Eq. 3; lines) for several flight radii, with baseline simulations for $\rho = 2$ (points). (b) Simulated against closed-form pursuit times (Eq. 4) for blind and sighted prey.

## Example 1: sensory conditions modulated intake through the attack rate

The light scenario tested whether sensory conditions, by changing the relative distances of detection and flight, modulate predator intake as P1 predicts (Fig. 5). In clear water with equal predator and prey pupils, the prey's relative flight radius stayed at 1.07 at all light levels, and predators captured at most 0.8 prey per hour at the fixed prey density. With a 3.2-fold larger predator pupil, the prey's relative flight radius fell from 1.07 in bright light to 0.35 at the lowest light simulated. Intake then rose from 7.2 captures per hour at the lowest light to 26.2 at intermediate light and fell to 0.2 in bright light, which forms a window of predation at low light. Lower prey contrast shortened predator detection and moved this window to lower light, where intake peaked at 17.2 captures per hour. Turbidity shortened long sighting distances proportionally more than short ones and reduced the prey's relative flight radius from 1.07 to 0.70, which removed the window. When prey fled late, turbidity instead slightly reduced intake (26.2 to 24.2 per hour in bright light), because predator detection then limited encounters. These outcomes support P1 under the stated assumptions, but they depend on the assumed pupil ratio and on our approximation linking pupil size to light sensitivity.

![](../figures/fig5_crepuscular_window.png)

**Figure 5.** Example 1: intake (captures per predator per hour at fixed prey density) across relative irradiance for prey that begin fleeing at 20% of their detection distance, in (a) clear and (b) turbid water. Lines combine equal or 3.2-fold larger predator pupils with conspicuous or lower-contrast prey. Visual ranges follow the Aksnes–Utne model, with eye size entering through an approximate photon-catch scaling.

## Example 2: a mackerel–clupeid pair supported P1 but not P2

The literature-parameterised mackerel–clupeid pair tested both predictions with realistic speeds, strike success and handling time (Fig. 6). Clupeids that began fleeing within 0.81 predator detection radii were captured at every density, and their functional responses were type II. Clupeids that began fleeing at 1.07 or 2.68 radii yielded one capture across all densities, so their effective attack rate was near zero, as Eq. (3) predicts and P1 requires. This outcome arose because clupeids escape at 2.7 m s⁻¹, which exceeds the 0.9 m s⁻¹ at which mackerel search. With per-strike success calibrated to 0.25, 54–70% of chases ended in capture, within the wide range reported for piscivores [@turesson2004; @juanes2002]. Missed strikes lowered intake by 29% at the lowest clupeid density and by 4% near saturation, so evasion lowered the initial slope of the curve more than its plateau. Chases lasted 1.5–2.2 s and added 2.7–3.1 s of pursuit per capture, only 2–3% of the 120 s handling time. With realistic handling times, the evasion pathway to handling time (P2) was therefore negligible, and prey behaviour modulated intake mainly through the attack rate.

![](../figures/fig6_mackerel_clupeid.png)

**Figure 6.** Example 2: functional responses of a mackerel feeding on clupeids for flight-initiation distances (FID) in units of the predator's detection range, with (a) every strike succeeding or (b) per-strike success calibrated to 0.25. Crosses mark (almost) no captures.

Laboratory functional responses agreed with this conclusion about P2. In the FoRAGE database, fish-on-fish handling times had a median of 603 s, far longer than modelled chases (Appendix S3) [@uiterwaal2022]. Comparative tests of 2,393 functional responses found no consistent difference in handling time between mobile and immobile prey, even after accounting for arena size. Because pursuit would add about 1% or less to the median handling time, these data cannot detect the evasion pathway even if it operates. The absence of a signal is therefore consistent with the model rather than evidence against the mechanism. It does, however, refute the expectation that evasion measurably raises handling times in fish functional responses. Table 3 summarises the evidence for each prediction. Across all tests, the attack-rate pathway received consistent support, the handling-time pathway was supported only when physiological handling was short, and changes in curve shape were not supported.

**Table 3.** Evidence for and against the predictions of the hypothesis that prey escape behaviour modulates predator functional responses.

| Prediction | Evidence | Verdict |
|---|---|---|
| P1: prey that flee before detection lower the attack rate | Factorial fits (Fig. 2b); encounter rates (Fig. 3a); closed-form theory (Fig. 4a); sensitivity analysis (Table S1); light scenario (Fig. 5); mackerel–clupeid pair (Fig. 6) | Supported; magnitude depends on movement rules and predator density |
| P2: evasion raises the effective handling time | Factorial fits with short handling (Fig. 2c); pursuit-time theory (Fig. 4b) | Supported when physiological handling is comparable to chase duration |
| | Mackerel–clupeid pair with 120 s handling (Fig. 6); FoRAGE handling times (Appendix S3) | Not supported for digestion-limited fish; effect ≤3% of handling time |
| P3: behaviour changes the shape of the response | Generalised exponents 0.95–1.10 for prey slower than predators (Fig. 2a) | Not supported; sublinear responses only for blind prey faster than predators |

# Discussion

Our results support the hypothesis that prey escape behaviour modulates predator functional response curves, but they also limit it. Prey behaviour changed the parameters of the curves rather than their shape, which remained type II whenever predation occurred and prey were slower than predators. Avoidance by prey that began fleeing before detection lowered the attack rate, and this effect was robust to alternative movement rules, although its strength varied. Evasion after detection raised the effective handling time, but this pathway mattered only when physiological handling was as short as a chase. With realistic handling times for fish, and in laboratory functional-response data, the handling-time pathway was negligible. The attack rate is therefore the main route by which prey escape behaviour modulates functional responses in digestion-limited predators. This conclusion extends classical encounter theory, which treats prey as passive targets [@gerritsen1977; @hutchinson2007], and links the kinematic distinction between avoidance and evasion [@weihs1984; @domenici2011] to specific functional-response parameters. It also identifies the behavioural quantity most worth measuring: the distance at which prey begin to flee relative to the distance at which predators detect them.

The dependence of the attack rate on that relative distance offers an explanation for some of the variation in fitted attack rates among predator–prey pairs. Attack rates vary widely even after accounting for body mass [@kalinkat2013], and our results suggest that differences in prey vigilance and flight timing could contribute to this variation. Prey that delay flight to keep feeding, as economic escape theory predicts [@ydenberg1986; @cooper2014], would experience attack rates close to the mass-action value. Prey that flee as soon as they detect a predator would experience much lower attack rates when they detect predators first. Because prey usually detect larger predators farther than predators detect them [@aksnes1997], prey vigilance could strongly reduce attack rates in many visual predator–prey pairs. Predators may offset this through larger or warmer eyes, stealth or ambush [@fritsches2005; @nilsson2012; @johnsen2014]. Testing this explanation requires paired measurements of predator detection distance and prey flight-initiation distance, together with encounter and capture rates. Such measurements would also allow Eq. (3) to be tested directly.

The weak support for the handling-time pathway is an informative negative result. In our general experiments, evasion raised effective handling time as much as fivefold, because physiological handling was comparable to chase duration. For fish, handling and digestion typically take minutes to hours [@jeschke2002], whereas chases take seconds, so pursuit adds little to handling time. This conclusion agrees with the absence of a pursuit signal in FoRAGE handling times [@uiterwaal2022]. The pathway may nevertheless matter for predators with short handling relative to chases, such as raptorial zooplankton or predators feeding on many small, evasive prey [@kiorboe2018]. It may also matter for short-term intake within a foraging bout, before digestion limits consumption. Functional responses estimated from short laboratory trials, which often truncate chases, are unlikely to capture this effect. Separating handling from digestion, as @jeschke2002 recommend, would clarify when evasion contributes to handling time.

The two examples tested the hypothesis under conditions closer to natural systems. The light scenario showed that sensory conditions could modulate the attack rate by shifting which animal detects the other first. Under our assumptions, a predator with larger pupils gained a window of predation at low light, which is consistent with reports that some visual piscivores forage most successfully at low light [@hansen2013]. Turbidity could increase or decrease intake, depending on whether prey vigilance or predator detection limited encounters, which may help reconcile reports of reduced capture in turbid water [@derobertis2003] with encounter rates that increase with transparency [@turesson2007]. The mackerel–clupeid pair supported the attack-rate pathway with literature-based parameters and showed that strike success lowers the initial slope of the response more than its plateau. Its per-chase success fell within the observed range, although that range is too wide to provide a strong test. Both examples rest on assumptions, notably the eye-size scaling and one unsourced strike parameter, and should be treated as illustrations of how the hypothesis can be tested. Field data on detection and flight distances would provide stronger tests.

Behaviour-dependent functional responses have consequences for models that use them. Food-web and ecosystem models that fix attack rates for a predator–prey pair cannot represent changes in prey vigilance, light or water clarity [@blanchard2017; @kalinkat2013]. Our results suggest that the attack rate could instead be expressed as the mass-action kernel multiplied by an avoidance factor and a capture probability (Eqs. 2–3), parameterised from body size, speed and detection distances. Individual-based ecosystem models, such as SwimmingIndividuals, currently treat prey as passive during each time step [@woodstock2026], and the same terms could be added there at little computational cost. Such terms would allow models to represent how warming changes relative speeds [@dell2014] or how light and turbidity change detection distances. Spatial structure adds a further consideration, because evasion created a zone of reduced prey density around predators (Appendix S2) [@barraquand2013]. Independent predators did not capture prey faster than themselves, even at high predator density, which suggests that cooperative hunting is needed for such captures [@janosov2017]. These implications follow from the modulation of the attack rate and are the main reason the hypothesis matters beyond the model.

Several simplifications limit our conclusions. Prey did not school, so the model omits confusion effects and collective vigilance, which can lower attack success further [@landeau1986; @nottestad1999]. Prey lacked refuges, and captured prey reappeared at random positions, which holds prey density constant but differs from the depletion designs of most functional-response experiments. Refuges and density-dependent vigilance are among the mechanisms most likely to produce type III responses, so our test of P3 does not exclude other behavioural routes to sigmoid curves [@kiorboe2018]. We modelled vision alone, although fish also detect predators with the lateral line at short range [@milton2023]. The light scenario used an approximate eye-size scaling rather than the full radiance and noise model of Nilsson and colleagues [@nilsson2014]. The mackerel–clupeid parameters combine values from several species and include one assumed parameter. Testing the predictions with paired field measurements of detection distance, flight-initiation distance, encounter rate and capture success is the most direct next step.

# Acknowledgements

[To be completed.]

# Data and code availability

All code (the EncounterABM model, experiment scripts, analyses and figures) is available at https://github.com/mattwoodstock/EncounterRates. Every simulation is seeded and reproducible. FoRAGE data are available from the database authors [@uiterwaal2022] and are not redistributed.

# References

::: {#refs}
:::

# Supporting Information

## Appendix S1. ODD protocol

**Purpose and patterns.** The model tests whether and how prey escape behaviour modulates predator functional responses, by separating the detection, pursuit, capture and handling components of predation. We designed it to be as simple as possible while still allowing prey behaviour to be varied independently of everything else, following the ODD guidance to describe purpose before structure [@grimm2020]. We evaluate it against two patterns that an encounter model should reproduce. The first is the mass-action encounter kernel for agents that move in straight lines without reacting [@gerritsen1977; @hutchinson2007]. The second is convergence of encounter counts as the time step shrinks. We also compare emergent capture success with field estimates for piscivores, although the wide range of those estimates makes this a weak test [@turesson2004; @juanes2002]. These patterns constrain movement, detection and capture separately. Meeting them does not validate the behavioural rules, which we therefore varied in a sensitivity analysis.

**Entities, state variables and scales.** The model contains predators and prey in a cubic domain with periodic boundaries, so no agent meets an edge. Each predator carries a position, a unit heading, a handling timer, a burst timer, a recovery timer and the start time of its current pursuit episode. Each prey carries a position, a unit heading, a burst timer and a recovery timer. Global parameters set the speeds, radii, handling time, endurance limits, strike success and densities (Tables 1–2). We scale lengths by the predator's detection radius and time by that radius divided by the predator's pursuit speed, which makes results independent of absolute body size. A time step of 0.025 units resolves pursuit paths finely, and the swept capture test removes the remaining dependence on step length. Simulations run for a burn-in of 20 units followed by a measurement window of 200 units in the general experiments. The mackerel–clupeid and light experiments use real-time windows of 55 and 30 minutes.

**Process overview and scheduling.** Each step begins by computing all predator–prey displacement vectors with the minimum-image convention. Handling predators stay still and count down their handling time. Other predators find the nearest prey; if it lies within the detection radius and the predator is not recovering, the predator heads straight toward it at burst speed, and otherwise it cruises. Prey with any predator inside their flight radius flee at escape speed until their burst endurance runs out, and other prey cruise. The model then tests every non-handling predator–prey pair for contact along straight-line relative paths during the step and resolves contacts in order of their time. A contact triggers a strike that succeeds with probability $p_s$, success starts handling, and the captured prey reappears at a random position, which holds prey density constant. Finally, all agents move simultaneously, which prevents either predators or prey from reacting to moves made within the same step. This synchronous schedule avoids the information advantage that sequential updating gives whichever group moves second.

**Design concepts.** Functional responses, encounter rates, capture rates and spatial structure emerge from individual rules rather than being imposed. Agents adapt only through fixed rules that respond to current perception, and they have no memory, learning or prediction. Predators sense prey within their detection radius, and prey sense predators within their flight-initiation radius, both without error. Predators interact indirectly by competing for the same prey and directly when one predator captures another's target. Stochasticity enters through random reorientation during cruising, random initial positions, random reappearance of captured prey and the strike-success draw. Prey do not form groups, so any spatial structure in the prey arises from flight alone. We observe captures, misses, pursuit episodes, time budgets, local prey counts and the predator–prey pair-correlation function after the burn-in. These observations support the decomposition in Eq. (1) and the diagnostics in Appendices S2–S3.

**Initialisation, input and submodels.** Each run places predators and prey uniformly at random with random headings, using a seeded random-number generator. The model uses no external input data during a run, because all forcing enters through parameters. Cruising follows a correlated random walk in which each agent draws a new isotropic heading with probability $1 - e^{-\Delta t/\tau}$ per step. Pursuit follows pure pursuit, in which the predator heads toward the current position of its nearest detected prey. Flight follows either the negative gradient of an inverse-square risk field, which weights near predators more than distant ones, or a heading directly away from the nearest predator. The swept capture test solves for the earliest time within a step at which the relative path enters the capture radius. Strike success follows $p_s = 1/(1 + \Omega^k)$, where $\Omega$ approximates the prey's turning rate relative to the predator's [@howland1974]. The light experiment computes visual ranges from the Aksnes–Utne equation by bisection at each light level and rescales every parameter to model units [@aksnes1997].

## Appendix S2. Supporting results

Without behaviour, simulated encounter rates matched the mass-action kernel within 10% across prey speeds of 0–2, and most combinations fell within 4% (Fig. S1a). Diffusive movement lowered encounter rates to 36–88% of the straight-line value, as theory for tortuous movement predicts [@visser2006]. The swept capture test gave capture rates within 4% of the converged value over a 32-fold range of time steps (Fig. S1b). A test of end-of-step positions lost 12%, 39% and 69% of encounters at time steps of 0.1, 0.2 and 0.4 when predators did not pursue. Pursuing predators masked the error, because a chase continues until contact whichever test is used. Models that check encounters only at the end of each step may therefore underestimate passive encounters most. This validation matters for the hypothesis test, because a time-step artefact could otherwise masquerade as a behavioural effect on the attack rate. The swept test removes this bias at small computational cost.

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

The components of the functional response behaved as Eq. (2) requires (Fig. S2). The detection kernel followed the mass-action curve for prey that reacted no earlier than predators detected them, and it fell sharply for prey that reacted first. Capture probability stayed above 0.75 whenever prey were slower than predators, so evasion acted mainly through pursuit time. Pursuit time rose steeply as prey speed approached predator speed, because the closing speed $u - \nu$ approached zero. At equal speeds, sighted prey and pure-pursuit predators locked into chases that never closed, and predators spent more than 99% of their time pursuing. Endurance limits or abandoned chases, which we included only in the mackerel–clupeid experiment, would break this lock. Component-based attack rates and handling times matched fitted parameters within 8% and 11% (Fig. S3). The decomposition is therefore quantitatively consistent with the fitted functional responses.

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

We compared the model with independent information at several levels. The model matched the mass-action kernel and converged with time step (Appendix S2). The time budget reconstructed from measured components matched simulated intake in every run. The FoRAGE database supplied a comparative test of prediction P2 [@uiterwaal2022]. We regressed log handling time on log predator mass, log prey:predator mass ratio, prey mobility and their interaction for 2,393 functional responses, with standard errors clustered by source (`analysis/forage_diagnostic.py`; Fig. S7). The difference between mobile and immobile prey slopes was −0.10 (95% CI −0.29 to 0.09) across all predators and +0.09 (−0.16 to 0.33) for aquatic predators. It was +1.60 (0.16 to 3.03) for fish predators, but that subset contained only 18 immobile-prey curves. Adding arena size relative to predator length did not reveal the predicted effect, and the largest arenas showed a difference in the opposite direction (−0.28, p = 0.002).

![](../figures/figS7_forage_handling.png)

**Figure S7.** Handling time in FoRAGE functional responses against relative prey size, adjusted for predator mass, for mobile and immobile prey.

The FoRAGE results do not support a detectable pursuit cost in laboratory handling times, and a simple calculation suggests why. Fish-on-fish handling times had a median of 603 s (10th–90th percentiles 120–10,126 s), whereas modelled chases lasted 0.1–4 s. Pursuit would therefore add about 1% or less to the median handling time, which is below what fitted functional responses can resolve. Laboratory arenas also truncate chases, which further reduces any pursuit cost. The mackerel–clupeid comparison provided a consistency check rather than a strong test, because the observed range of per-chase success is wide. Calibrating per-strike success to 0.25 produced per-chase success of 0.54–0.70, within the reported range [@turesson2004; @juanes2002]. The model's maximum intake of about 30 clupeids per hour exceeds realistic daily rations, which shows that encounter-limited rates must be combined with gut- and digestion-limited rates in applications [@jeschke2002]. Paired field measurements of detection distance, flight-initiation distance, chase duration and capture success would provide a stronger test of the hypothesis.
