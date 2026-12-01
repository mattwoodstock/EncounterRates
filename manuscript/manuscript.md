---
title: "Prey evasion reshapes the functional response: an individual-based decomposition of detection, pursuit and capture"
author:
  - Matthew S. Woodstock
  - Jann Paul Mattern
  - Gregory L. Britten
date: "Working draft — December 2026"
bibliography: references.bib
link-citations: true
---

<!--
DRAFT STATUS
- Author list and affiliations carried over from the 2024 draft; confirm before circulating.
- Results paragraphs marked [UPDATE] quote numbers from results/*.csv and must be
  regenerated if the experiments are re-run.
- TARGET JOURNALS (see docs/publication_strategy.md): Ecology Letters or The American
  Naturalist (primary); Nature Ecology & Evolution / PNAS if the analytic approximations,
  a stronger data test and an ecosystem-scale demonstration (SwimmingIndividuals closure)
  are added; Methods in Ecology and Evolution / PLoS Comput Biol as fallback.
- GAPS FOR HIGH IMPACT: (1) cleaner empirical test (FoRAGE result is mixed; see
  Appendix S3); (2) closed-form approximations for p and t̄ₚ; (3) demonstrated
  ecosystem consequence; (4) literature-sourced swimming and escape parameters.
-->

# Abstract

Functional responses link individual foraging to population and food-web dynamics. They are almost always parameterised with an attack rate and a handling time that treat prey as passive particles. Yet prey detect predators and flee, and the outcome depends on who sees whom first and who is faster. We built a minimal, non-dimensional, three-dimensional individual-based model in which predators search, detect, pursue, capture and handle prey, and prey detect and evade predators. It has three properties that previous encounter models lacked together. Capture is detected in continuous time, so results do not depend on the time step. Without behaviour, the model reproduces the analytic mass-action encounter kernel exactly. And every pursuit is logged, so the emergent intake rate decomposes into a detection rate, a capture probability and a pursuit time. The decomposition gives a mechanistic Holling disc equation in which evasion enters through two channels: it lowers the effective attack rate by the capture probability p, and it lengthens the effective handling time by the pursuit cost per successful capture, t̄ₚ/p. Across a factorial design of prey escape speed, prey detection range and prey density, responses remained type II whenever prey were slower than predators. Which parameter changed depended on who detected whom first. When predators out-detected prey, evasion left the attack rate nearly unchanged but inflated the effective handling time by the pursuit cost per capture, which was up to five-fold here but is negligible for digestion-limited predators. When prey out-detected predators, avoidance collapsed the attack rate by up to 99%, and a closed-form geometric approximation with no fitted parameters predicted this reduction. Sighted prey as fast as predators were never caught. Evasion also produced a predator-centred depletion halo in the prey field. Mean-field densities therefore overestimate the prey a predator actually experiences, a spatial-moment effect distinct from the variance (Jensen's inequality) effect. Raising predator density allowed groups of predators to capture prey faster than any single predator, a predator-dependent facilitation with no explicit cooperation. For king mackerel feeding on clupeids, predation persisted only when fish delayed flight until within the predator's detection range, a sharp threshold set by flight-initiation distance. Finally, the same mechanics predict opposite consequences of prey behaviour for ambush and cruising foragers. Equivalently, they predict opposite consequences of fish behaviour for passive and active fishing gear. Because these quantities are non-dimensional and trait-based, they provide a time-step-independent sub-grid closure for agent-based ecosystem models and ocean digital twins. Prey behaviour is therefore not a nuisance term for the functional response. It sets the response's two parameters in predictable ways.

**Keywords:** functional response; encounter rate; predator–prey; pursuit–evasion; individual-based model; agent-based model; foraging mode; catchability

# Introduction

The functional response, the intake rate of a consumer as a function of resource density, is the hinge between individual behaviour and the dynamics of populations and food webs [@holling1959; @holling1965]. In its most common (type II) form, $f(n) = an/(1 + ahn)$, it has two parameters: an attack rate $a$, the volume cleared per unit search time, and a handling time $h$. Food-web, size-spectrum and ecosystem models inherit these parameters, usually as fixed constants or allometric functions of body size [@blanchard2017; @kalinkat2013]. Where do $a$ and $h$ come from mechanistically, and what happens to them when prey are not passive?

Classical encounter theory answers the first question for passive targets. If predators and prey move in straight lines at constant speeds $u$ and $v$ with random headings, the rate at which a predator comes within a radius $R$ of prey at density $n$ is $\beta n$, with $\beta = \pi R^2 \bar{w}(u,v)$, where $\bar{w}$ is the mean relative speed [@gerritsen1977]. We refer to this as the *mass-action encounter kernel*: it is the individual-level basis of the mass-action (law of mass action) encounter term in population models, and is the same result as Maxwell's collision rate for an ideal gas, an analogy reviewed by @hutchinson2007. It has been rederived across ecology, extended to diffusive and home-ranging movement, and used as a null model for encounter rates [@hutchinson2007; @visser2006; @gurarie2013; @martinezgarcia2020]. Under it, the attack rate increases with prey speed: fast prey run into predators more often.

Real prey are not passive. Antipredator behaviour is ubiquitous, and its non-consumptive costs can rival direct predation [@lima1990; @preisser2005]. Kinematic analyses distinguish *avoidance*, positioning to stay out of a predator's sight before an attack, from *evasion*, escaping once attacked [@weihs1984; @domenici2011]. Both depend on the same two traits: how far each party can perceive the other, and their relative speed [@domenici2001]. Fast prey that detect predators early should be caught less often, the opposite of the mass-action prediction. How the passive and active effects of prey speed combine, and which functional-response parameter each one changes, has not been worked out. Statistical fits of functional responses to feeding data absorb behaviour into $a$ and $h$ without identifying it [@jeschke2002; @kiorboe2018].

Individual-based (agent-based) models can represent these behaviours explicitly. Physics-inspired "group chase and escape" models show that collective pursuit produces rich spatial structure and can capture prey that outrun individual pursuers [@kamimura2010; @angelani2012; @janosov2017]. These studies focus on catch times in closed systems, not on functional responses at steady prey density. Ecological agent-based models, in turn, are often built so that encounter outcomes depend on the time step and spatial discretisation, and so cannot be compared with analytic theory. A model that is to say anything general about how behaviour shapes $a$ and $h$ must meet three requirements. It must reduce to the mass-action kernel when behaviour is switched off. Its encounter counts must converge as the time step shrinks. And its outputs must be decomposable into the steps of the predation sequence [@endler1991].

Here we build such a model. We then use it to ask: (1) how prey escape speed and detection range change the functional response; (2) whether the change is captured by a type II response whose parameters follow from measurable components of the predation sequence; (3) how evasion structures the prey field around predators, and what this implies for predictions of intake from mean prey density; and (4) how these results scale to multiple predators and to the contrast between stationary and cruising foraging modes, which in fisheries corresponds to passive and active fishing gear.

# Theory: a mechanistic disc equation for evasive prey

Consider a predator that alternates between three states: searching (no prey within its detection radius $R$), pursuing (at least one prey within $R$), and handling (for a fixed time $\tau_h$ after each capture). Let $\lambda$ be the rate at which pursuit episodes begin per unit search time, $p$ the probability that an episode ends in capture rather than in the prey escaping beyond $R$, and $\bar t_p$ the mean episode duration. Over a long interval $T$ with $E$ episodes and $C = pE$ captures, $T = T_s + E\bar t_p + C\tau_h$ and $E = \lambda T_s$. The intake rate is therefore

$$
f \;=\; \frac{C}{T} \;=\; \frac{\lambda p}{1 + \lambda \bar t_p + \lambda p \tau_h}. \qquad (1)
$$

If $\lambda = \beta n$ is proportional to prey density, and $p$ and $\bar t_p$ do not depend on $n$, Eq. (1) is exactly a type II response,

$$
f(n) = \frac{a n}{1 + a h n}, \qquad a = \beta p, \qquad h = \tau_h + \frac{\bar t_p}{p}. \qquad (2)
$$

Eq. (2) separates the routes by which prey behaviour can act:

* **Avoidance** (prey detect the predator first, $\rho = R_{\text{prey}}/R > 1$, and move away before being detected) lowers the detection kernel $\beta$ below its mass-action value.
* **Evasion** (flight after detection) lowers the capture probability $p$, which lowers $a$.
* **Failed and prolonged chases** add pursuit time. Each successful capture costs $\bar t_p/p$ in pursuit, so evasion *raises* the effective handling time and lowers maximum intake, $1/h$, even when the physiological handling time $\tau_h$ is unchanged.
* **Prey speed when undisturbed** raises $\beta$ through the mean relative speed [@gerritsen1977]. Prey speed therefore has opposing effects on $a$: a passive (encounter) effect and an active (escape) effect.

Departures from Eq. (2) diagnose density-dependent behaviour. If $p$ increases with $n$, for example because a predator chasing one prey runs into another, the response accelerates at low density, a behavioural route to a sigmoid, type III-like response [@real1977]. If $\lambda/n$ falls with $n$, prey are spatially segregated from predators.

**Closed-form approximations.** Two components have simple approximations that need no fitted parameters. *Avoidance.* Consider a predator searching in a straight line at speed $u$ toward prey that flee radially at speed $\nu$ once it comes within $\rho R$. Let $\alpha$ be the angle between the predator's heading and the line of sight. The separation obeys $\dot d = -(u\cos\alpha - \nu)$ and $\dot\alpha = u\sin\alpha/d$, which integrates to $d(\alpha) \propto \tan(\alpha/2)^{\nu/u}/\sin\alpha$. The separation is smallest at $\cos\alpha^* = \nu/u$, so the predator detects the prey only if it entered the flight radius at an angle below a critical $\alpha_c$, defined by $G(\alpha_c) = G(\alpha^*)/\rho$ with $G(\alpha) = \sin\alpha/\tan(\alpha/2)^{\nu/u}$. Entry angles through a sphere are distributed as $2\sin\alpha\cos\alpha$. The attack rate is therefore reduced, relative to the mass-action kernel, by

$$
A(\nu,\rho) = \rho^2 \sin^2\alpha_c \quad (\rho > 1,\ \nu < u), \qquad A = 0 \quad (\rho > 1,\ \nu \ge u). \qquad (3)
$$

The second case is a sharp threshold: a predator that searches more slowly than prey escape can never detect prey that flee first. *Pursuit time.* With pure pursuit, a chase that begins at the detection radius closes at speed close to $u$ until the prey reacts, and at $u - \nu$ thereafter. This gives

$$
\bar t_p \approx \frac{1-\rho}{u} + \frac{\rho - r_c}{u-\nu}\ (0<\rho<1), \qquad \bar t_p \approx \frac{1-r_c}{u-\nu}\ (\rho \ge 1). \qquad (4)
$$

For blind prey, $\bar t_p \approx (1-r_c)\,\ln[(1+\nu)/(1-\nu)]/(2\nu)$ (taking $u = 1$), averaging over the prey's random heading.

# Methods

The model is described following the ODD protocol [@grimm2020]; the complete ODD is in Appendix S1 (to be written). Code: `EncounterABM` (Julia, standard library only), with a test suite and scripts that reproduce every figure.

## Purpose and patterns

The model generates functional responses from explicit search, detection, pursuit, evasion, capture and handling. It is evaluated against two patterns: the mass-action encounter kernel when behaviour is absent, and convergence of encounter counts as the time step decreases.

## Entities, state variables and scales

Two kinds of agents, predators and prey, move in a cubic domain of side $L$ with periodic boundaries, using minimum-image distances throughout. All quantities are non-dimensional. Length is scaled by the predator's detection radius $R$ and time by $R/u$, where $u$ is predator speed, so $R = u = 1$. Predators have position, heading and remaining handling time. Prey have position and heading. Parameters and default values are in Table 1.

**Table 1.** Model parameters (non-dimensional; length unit $R$, time unit $R/u$).

| Symbol | Meaning | Value(s) |
|---|---|---|
| $L$ | domain side | 10 |
| $N_Z$ | predators | 20 (1–80 in E3) |
| $N_P$ | prey (constant) | 10–2000 ($n$ = 0.01–2) |
| $u$ | predator speed | 1 |
| $\nu$ | prey speed / predator speed | 0–1.5 |
| $\rho$ | prey detection radius / $R$ | 0 (blind), 0.25, 0.5, 1, 2 |
| $r_c$ | capture radius | 0.05 |
| $\tau_h$ | handling time | 2 |
| $\tau_z,\tau_p$ | persistence time of cruising (predator, prey) | 5 |
| $\Delta t$ | time step | 0.025 |
| $T_{\text{burn}}, T$ | burn-in, measurement window | 20, 200 |

## Process overview and scheduling

Each step, every agent first chooses a heading from the state at time $t$ (synchronous update):

1. *Handling predators* do not move.
2. *Searching predators* follow a correlated random walk: with probability $1-e^{-\Delta t/\tau_z}$ they draw a new isotropic heading. *Pursuing predators* (a prey within $R$) head straight at the nearest prey (pure pursuit).
3. *Prey* with at least one predator within $\rho R$ flee along $-\sum_j \hat{\mathbf d}_j/d_j^2$, the negative gradient of an inverse-distance risk field, so that near and multiple threats are weighed. Other prey follow a correlated random walk. In experiments E0–E4, all agents use a single speed. In E5 (below), agents have separate cruise and burst speeds and limited endurance. Predators search at cruise speed and pursue at burst speed; after a maximum continuous burst they abandon the chase and cannot pursue again until a recovery time has passed. Prey flee at burst speed; once exhausted, they keep fleeing but only at cruise speed until recovered. Prey begin fleeing at a flight-initiation distance, a fraction $\varphi$ of their detection distance [@cooper2014], so the effective flee radius is $\rho_{\text{eff}} = \varphi\rho$.
4. *Capture.* For every non-handling predator–prey pair, the separation is treated as moving linearly over the step. A capture occurs at the earliest time $s \in [0,\Delta t]$ at which the separation is $\le r_c$ (a swept-sphere test). Candidate captures are resolved in order of $s$, so each predator and each prey takes part in at most one capture per step. In E5, contact triggers a strike that succeeds with probability $p_s = 1/(1+\Omega^k)$. Here $\Omega = \nu\, r_{\text{turn,pred}}/r_{\text{turn,prey}}$ is the prey's turning rate relative to the predator's, following the speed–manoeuvrability trade-off of @howland1974, with turning radius proportional to body length [@domenici2011]. After a miss, the prey escapes that contact and the predator cannot strike or pursue for a recovery time.
5. *Movement.* All agents move at their speed along their heading. A capturing predator stops at the contact point and begins handling. A captured prey is removed and reinserted at a uniformly random position, which holds prey density constant (a chemostat assumption).

## Observation

After burn-in, we record captures per predator; the time each predator spends searching, pursuing and handling; and every pursuit episode (start, end, outcome). At unit intervals we also record the number of prey within $R$ of each predator, and a histogram of predator–prey distances, from which we compute the pair-correlation function $g(r)$. From these we estimate $\lambda$ (episodes per search time), $p$ (successes/episodes) and $\bar t_p$ (mean duration of all episodes).

## Experiments

* **E0 Validation.** No pursuit, evasion or handling ($\tau_h = 0$). Capture radius $r_c = 0.2$. Ballistic ($\tau = \infty$) and diffusive ($\tau = 0.2$) motion. Stationary ($u = 0$) and cruising ($u = 1$) collectors. $\nu = 0$–2. Compared with $\pi r_c^2 \bar w(u,\nu) n$.
* **E1 Time-step convergence.** $\Delta t$ = 0.0125–0.4, swept vs. endpoint capture tests, with and without pursuit.
* **E2 Factorial.** $\nu \in$ {0, 0.25, 0.5, 0.75, 0.9, 1, 1.1, 1.25, 1.5} × $\rho \in$ {0, 0.25, 0.5, 1, 2} × eight prey densities, four replicates each (1440 runs).
* **E3 Predator density.** $N_Z$ = 1–80 at $n = 0.25$, $\rho = 1$, $\nu \in$ {0.5, 0.9, 1.1, 1.5}.
* **E4 Foraging mode / fishing gear.** Collectors that do not pursue and have no handling time, with $r_c = 0.25$. Either stationary (ambush predator or passive gear such as gillnets and traps) or moving in straight lines at unit speed (cruising predator or towed gear). Prey ("fish") cruise and flee at speed $\nu$ and detect collectors at $\rho \in$ {0, 0.5, 1}.

* **E5 King mackerel–clupeid pair.** A 0.9 m king mackerel (*Scomberomorus cavalla*) and a 0.15 m clupeid at surface daylight, scaled to model units with the visual model used in SwimmingIndividuals, and literature swimming speeds (Table 2). Flight-initiation fraction $\varphi \in$ {0.05, 0.1, 0.15, 0.2, 0.5}, bracketing the threshold $\rho_{\text{eff}} = 1$. Five prey densities. Strike success either calibrated to field observations or set to 1. Three replicates.

**Table 2.** The king mackerel–clupeid pair in model units (`analysis/fish_scaling.py`). Visual ranges follow the Aksnes–Giske model as implemented in SwimmingIndividuals [@woodstock2026; @aksnes1997] (contrast 0.3, surface irradiance 450 W m⁻²). Entries marked † are illustrative and need species-specific values.

| Quantity | Value (source) | Model units |
|---|---|---|
| Predator / prey length | 0.90 m / 0.15 m | — |
| Predator detects prey | 0.84 m (visual model) | $R = 1$ |
| Prey detects predator | 4.5 m (visual model; capped at 30 BL) | $\rho = 5.37$ (6.0 below the cap) |
| Predator strike (burst) speed | 8.5 BL s⁻¹; range 3.3–15.8 in king mackerel strikes [@habegger2015] | $u = 1$ |
| Predator cruise speed | 1 BL s⁻¹; scombrid travel 0.33–2.2 BL s⁻¹ [@magnuson1978] | 0.118 |
| Prey escape (burst) speed | 18 BL s⁻¹, schooling herring [@domenici1994] | $\nu = 0.353$ |
| Prey cruise speed | 1 BL s⁻¹ † | 0.020 |
| Time unit $R/u$ | 0.11 s | 1 |
| Strike distance | 0.2 predator BL † | $r_c$ = 0.215 |
| Ingestion time | 3 s † | $\tau_h$ = 27 |
| Burst endurance / recovery, predator | 5 s / 30 s † | 46 / 274 |
| Burst endurance / recovery, prey | 1 s / 10 s † | 9 / 91 |
| Turning-rate ratio $\Omega$ | $\nu L_{\text{pred}}/L_{\text{prey}}$ | 2.12 |
| Strike success $p_s$ | 0.25, calibrated to field estimates of piscivore attack success (under 25% to about 50%) [@juanes2002; @turesson2004] | $k = 1.46$ |
| Prey density | 0.005–0.5 m⁻³ | $nR^3$ = 0.003–0.3 |

## Analysis

For each $(\nu, \rho)$ combination we fitted Eq. (2) to the mean intake rates across densities by weighted least squares. We also fitted the generalised response $f = an^q/(1 + ahn^q)$ [@real1977] to test for acceleration ($q > 1$). We compared fitted $a$ and $h$ with the mechanistic values $a = \lambda p/n$ (low densities) and $h = \tau_h + \bar t_p/p$ (high densities).

# Results

## The model reproduces encounter theory and is time-step robust

With behaviour switched off and straight-line motion, simulated encounter rates matched the mass-action prediction $\pi r_c^2 \bar w n$ across prey speeds of 0–2, for both stationary and cruising collectors. Most combinations were within 4% of theory, and all were within 10% (Fig. 2a). With tortuous motion (persistence time 0.2, comparable to the encounter radius), rates fell to 36–88% of the ballistic value, as expected for diffusive encounters [@visser2006]. The swept capture test gave the same capture rate, within 4%, for time steps spanning a 32-fold range. A conventional endpoint test, which checks only positions at the end of each step, lost 12%, 39% and 69% of encounters at $\Delta t$ = 0.1, 0.2 and 0.4 (Fig. 2b). When predators pursued, both tests converged, because a chase continues until contact. The endpoint error is therefore largest for passive encounters, such as towed gear passing through fish, which are where it is hardest to detect.

## Evasion reshapes the functional response along two distinct axes

Whenever prey were slower than predators ($\nu < 1$), the emergent functional response was type II (Fig. 3). Fitting the generalised response gave exponents $q$ = 0.95–1.10 for all combinations in which predators detected prey at least as far away as prey detected predators ($\rho \le 1$). There was no evidence of a behaviourally induced type III response. Which parameter evasion altered depended on who saw whom first.

*Predator sees first ($\rho \le 1$): evasion acts on handling time.* With $\rho = 1$, the effective attack rate stayed within 3% of its value for stationary prey (3.13–3.30 vs. 3.22) up to $\nu$ = 0.75, and fell only to 2.61 at $\nu$ = 0.9. The effective handling time, however, rose from 2.3 (stationary prey) to 3.2, 3.9, 5.8 and 11.2 at $\nu$ = 0.25, 0.5, 0.75 and 0.9. That is a 4.9-fold increase with the physiological handling time unchanged ($\tau_h = 2$). The maximum intake rate fell correspondingly, from 0.40 to 0.087 captures per unit time. The decomposition shows why (Fig. 4). Capture probability stayed high ($p$ ≥ 0.75), but pursuit time increased steeply as the closing speed $1-\nu$ approached zero, and each successful capture carried the cost $\bar t_p/p$.

*Prey see first ($\rho = 2$): avoidance acts on the attack rate.* When prey detected predators at twice the predators' detection range, they moved away before being detected. The detection kernel, and with it the attack rate, collapsed: $a$ = 1.38, 0.39 and 0.04 at $\nu$ = 0.25, 0.5 and 0.75, against 3.2 for passive prey. These are reductions of 57%, 88% and 99%. Prey speed thus has opposing effects. For blind prey it raised the detection kernel along the mass-action curve (Fig. 4a). For sighted prey it lowered capture probability and lengthened pursuit.

For $\nu < 1$ the attack rate and handling time computed from the measured components ($a = \lambda p/n$ at low density; $h = \tau_h + \bar t_p/p$ at high density) matched the fitted type II parameters. The attack-rate discrepancy was 8% at most (median 2%), and the handling-time discrepancy 11% at most (Fig. S1). The exception was $\rho = 2$, where intake was far from saturation and $h$ was poorly constrained by the fits.

## Prey as fast as predators: escape, chase lock, and density-dependent capture

Sighted prey that were at least as fast as predators ($\nu \ge 1$, $\rho > 0$) were never captured, in any replicate or at any density. At exact speed parity ($\nu = 1$), pure pursuit against straight-line flight neither closes nor opens the gap, so each predator locked onto one prey indefinitely: more than 99% of predator time was spent in pursuit, with zero captures. Blind fast prey *were* captured, when their random heading carried them into a predator's path. Their capture probability rose steeply with density, from 0.05–0.17 at $n$ = 0.01 to 1.0 at $n$ = 2, as episodes increasingly involved several prey. The resulting functional responses were sub-linear and did not saturate within the simulated range ($q$ = 0.65–0.79).

## Closed-form approximations reproduce the simulations

The geometric avoidance factor (Eq. 3), which has no fitted parameters, predicted the reduction in attack rate when prey detect predators first: 0.44 vs. 0.42 simulated at $\nu$ = 0.25 ($\rho = 2$), and 0.107 vs. 0.112 at $\nu$ = 0.5 (Fig. 9a). At $\nu$ = 0.75, both are near zero (0.003 vs. 0.010). The pursuit-time approximation (Eq. 4) was within 20% of simulated values for sighted prey up to $\nu$ = 0.75. It overestimated by up to 22% at $\nu$ = 0.9, where prey turning and multiple-predator interference shorten chases (Fig. 9b).

## Evasion generates a depletion halo around predators

Evasion structured the prey field around predators (Fig. 5). At high prey density ($n = 1$, $\rho = 1$), the predator–prey pair-correlation function fell to 0.14–0.23 between 0.5 and 0.85 detection radii, a depletion halo. It rose above 1 (1.08–1.41) just outside the detection radius, where fleeing prey accumulated. Close to predators, $g(r)$ was high because of the prey currently being chased. Predators therefore saw far fewer prey than mean-field density implies. At $n = 2$ the number of prey within $R$ was 28–42% of the uniform expectation for evading prey, against 88% for stationary prey. At low density the ratio exceeded 1 (up to 5.2), because the prey being pursued sits inside the detection radius. Local density is therefore not a fixed fraction of global density; it depends on density and on behaviour.

## More predators bring interference, not cooperation

Increasing predator density 80-fold did not enable capture of faster prey: capture probability for $\nu$ = 1.1 and 1.5 stayed at zero (Fig. 6). For slower prey it brought mild interference. Per-capita intake declined by 4% ($\nu$ = 0.5) and 11% ($\nu$ = 0.9), and capture probability fell from 1.0 to 0.88 and 0.66, because competitors removed the target mid-chase.

## Opposite effects of prey behaviour on stationary and cruising collectors

For collectors that do not pursue, the encounter rate of undetecting prey (fish) rose with prey speed, as the mass-action kernel predicts. The rise was 20-fold for stationary collectors and 1.9-fold for cruising collectors between $\nu$ = 0.1 and 1.5 (Fig. 7). Detection reversed the effect for cruising collectors: catch fell from 0.03 at $\nu$ = 0.1 to zero at $\nu \ge 0.75$. Prey that detected stationary collectors were never caught, at any speed.

## King mackerel and clupeids: flight-initiation distance sets a predation threshold

For a king mackerel feeding on clupeids (Table 2; Fig. 8), the outcome was governed by the threshold predicted by Eq. (3). With $\rho_{\text{eff}} \le 0.81$, captures occurred at every density. With $\rho_{\text{eff}}$ = 1.07, none occurred, and at 2.68 there were four in 150 simulated predator-hours. The clupeids escape at 2.7 m s⁻¹, faster than a king mackerel cruising at 0.9 m s⁻¹, so fish that start fleeing before the predator detects them are never detected.

Below the threshold, strike success determined the shape of the response. When every strike succeeded, chases lasted 0.07–0.12 s and intake approached the ingestion limit (about 990 captures per predator per hour at 0.5 fish m⁻³). With strike success calibrated to field estimates (observed per-strike success 0.20–0.30), predators made repeated strikes. The probability that a chase ended in a capture was 0.35–0.65, chases lasted 1.9–4.0 s, and maximum intake fell 2.7-fold (about 360 h⁻¹). The fall comes from the pursuit cost per capture, which roughly doubled the effective handling time (3 s ingestion plus about 6 s pursuit). The calibration targeted per-strike success only. Per-chase success, which was not calibrated, fell within the range reported for piscivore attack sequences [@turesson2004].

# Discussion

## Behaviour sets the functional-response parameters predictably

The functional response of a predator facing evasive prey remained type II, but its two parameters responded to prey behaviour in a structured and largely predictable way (Eqs. 2–4). When prey detect predators first, avoidance removes encounters before they begin. The resulting fall in the attack rate follows from geometry alone (Eq. 3; Fig. 9a), and it becomes total once prey escape faster than predators search. When predators detect prey first, the attack rate barely changes; evasion instead lengthens chases and lowers capture probability, which inflates the effective handling time by the pursuit cost per capture, $\bar t_p/p$. This maps directly onto the distinction between avoidance and evasion in the kinematic literature [@weihs1984; @domenici2011]. The relative perception ranges of predator and prey (more precisely, the prey's flight-initiation distance relative to the predator's detection distance) determine which parameter is behaviourally labile. The relative speeds determine by how much.

How much the handling-time effect matters depends on what else handling time contains. Pursuit cost is comparable to chase duration, seconds or less for fish, whereas handling times in laboratory functional responses of fish eating fish have a median of 10 minutes (FoRAGE; Appendix S3, D4). Where handling time is dominated by ingestion and digestion, as it is for most fish, pursuit cost is a negligible addition. Comparative functional-response data showed no consistent signature of it, even when we accounted for arena size. The evasion → handling-time pathway is therefore relevant where physiological handling is fast relative to chases: raptorial zooplankton, filter-feeders switching to motile prey, and short-term (within-bout) intake. For fish and other digestion-limited predators, prey behaviour acts on intake mainly through the attack rate, via avoidance, flight-initiation distance and strike success. That is the channel ecosystem models need to represent.

The response remained type II across all slower-than-predator scenarios. A behavioural route to type III, in which capture probability rises with prey density, did appear, but only for blind prey that outran predators, where it produced a sub-linear rather than sigmoid response. Type III responses therefore probably require mechanisms outside this model, such as prey switching, learning, refuges or adaptive foraging effort [@kiorboe2018].

## When can a visual piscivore catch anything?

Under the visual model used in SwimmingIndividuals, a forage fish sees a predator $L_{\text{pred}}/L_{\text{prey}}$ times farther than the predator sees the fish, at every light level, because both ranges scale with $\sqrt{I}$. If fish fled at first sight, cruising piscivores would never feed (Fig. 8). The model reduces this paradox to a simple condition. Predation requires that the predator either detects prey before they decide to flee ($\rho_{\text{eff}} < 1$), or searches faster than prey can escape. Real predators meet the first condition through crypsis and countershading, which lower their own contrast; through stalking and ambush; and by exploiting prey whose flight-initiation distance is economically shortened, by feeding, by schooling or because they misjudge risk [@ydenberg1986; @cooper2014]. These are all testable mechanisms. They also show that the flight-initiation distance, rather than detection distance, is the behavioural parameter that ecosystem models most need to estimate.

## Speed parity is a singular point

At speed parity, pure pursuit against straight-line flight locks predators into endless chases. In nature such chases are broken by endurance limits, protean escape, giving up, or refuge use, none of which are in the present model. Near parity, then, the outcome depends on behavioural rules the model does not yet contain, and parameter estimates should be treated with caution. The transition from capture to complete escape is sharp, which is consistent with the steep dependence of escape success on speed ratio reported in kinematic studies [@domenici2011].

## Local density, pair correlation, and Jensen's inequality

The earlier formulation of this work argued that local prey density should replace global density in consumption estimates, invoking Jensen's inequality. Our results refine that argument. Two distinct effects are involved. The first is a *variance* effect: because the type II response is concave, heterogeneity in prey density among predators lowers mean intake even when mean local density equals global density [@ruel1999; @chesson2012]. The second, larger effect here is a *covariance* effect. Evasion makes the mean density experienced by predators smaller than the global mean, by a factor $g(r \le R)$ that fell to about 0.3 at high density. This is the predator–prey spatial covariance that spatial-moment theory identifies as the correction to mass-action encounter rates [@barraquand2013]. Because both $g(r)$ and the components of Eq. (1) are emergent, the mechanistic parameters already include this effect. A consumption model that uses mean-field density with the mechanistic $a$ and $h$ is consistent. One that uses mean-field density with parameters estimated from passive-prey trials is not.

## Group chase without cooperation does not emerge in open three-dimensional space

Collective capture of faster prey requires that pursuers surround or cut off the target [@kamimura2010; @angelani2012; @janosov2017]. With independent pure pursuit in three-dimensional open water, and predator densities up to 80 per $10^3 R^3$, this never occurred. More predators instead produced exploitation interference of the Beddington–DeAngelis kind [@beddington1975; @deangelis1975]. The capture of faster prey reported in the earlier version of this model is better attributed to two artefacts: directed movement within a box exceeding nominal speed, and an update order that gave predators information about prey moves. Cooperative tactics, such as interception, encirclement and herding, are therefore needed to explain captures of faster prey, not merely more predators.

## Foraging mode and fishing gear

The same mechanics apply to any collector of mobile targets. For stationary collectors (ambush predators, and passive gear such as gillnets and traps), encounters are generated entirely by target movement, so more active prey are more catchable, unless they detect the collector. For cruising collectors (active foragers, towed gear), encounters are dominated by collector speed. Target speed contributes little when targets do not react, and strongly reduces catch when they do. This reproduces the classical contrast between sit-and-wait and widely foraging predators [@huey1981]. In fisheries terms, it predicts behaviourally opposite selectivity for passive and active gear: passive gear selects for activity and boldness [@arlinghaus2017], while active gear selects against individuals that are slow or detect the gear late. Since body size sets both swimming speed and detection range, this behavioural selectivity should combine with mesh-based size selectivity. Developing that link, together with catchability that changes with density, is the subject of a companion study.

## From encounters to ecosystems: a sub-grid closure for agent-based ecosystem models and digital twins

Agent-based ecosystem models are becoming fast enough to represent whole marine communities as super-individuals with explicit perception, movement and bioenergetics [@woodstock2026]. They cannot, however, resolve individual chases. Their time steps are minutes, their spatial cells are kilometres, and each agent represents a school. Encounter outcomes are therefore *sub-grid* processes, which must be parameterised in the same way that ocean models parameterise unresolved turbulence. SwimmingIndividuals illustrates the current state of the art. A predator detects prey within a visual range given by the Aksnes–Giske model, selects the most profitable target, and captures it if the travel time $d/(vL)$ fits within the time remaining in the step. Prey are passive in this step, so effectively $p = 1$ and the pursuit time is that of a stationary target. Yet the same visual model implies that a forage fish sees a predator five times longer than itself five times farther than the predator sees it (ρ = $L_{\text{pred}}/L_{\text{prey}}$; Table 2). In our results, that is exactly the regime in which avoidance collapses the attack rate.

The decomposition in Eq. (1) supplies the missing closure, in three layers:

1. **Availability:** the fraction of encounters lost to avoidance, $\lambda/\beta n$, which is a function of $(\nu, \rho_{\text{eff}})$.
2. **Capture probability:** $p(\nu, \rho_{\text{eff}})$, replacing the implicit $p = 1$.
3. **Pursuit cost:** $\bar t_p(\nu, \rho_{\text{eff}})$, replacing straight-line travel time.

All three are non-dimensional, so a single pre-computed table (or a fitted emulator) applies to any predator–prey pair once body size, light and water clarity set $R$ and the speeds. A fourth term, the pair-correlation factor $g(r \le R)$, corrects the cell-mean prey density that grid-based components use: here, the mid-trophic resource groups that consume through a type II response. The closure is cheap (a table lookup per predator–prey pair per step) and time-step-independent by construction. It is also verifiable, because every entry traces back to an explicit simulation that reduces to the mass-action kernel.

This matters most where ecosystem models are being pushed hardest: digital twins of the ocean. A digital twin couples a mechanistic model to continuous observations so that it can be updated, interrogated and used for scenario analysis [@dekoning2023]. That ambition places three requirements on every sub-model. It must be mechanistic, so that it extrapolates to novel conditions such as warming, shifted light regimes or altered size structure, rather than relying on statistically fitted constants. It must be scale-aware, so that it gives the same answer whatever time step and grid the twin runs at. And its states must be comparable with what is observed. Fixed functional-response parameters fail the first requirement. Endpoint-checked encounter rules fail the second (Fig. 2b). Trait-based closures built from explicit pursuit–evasion simulations meet all three. Their inputs (body length, swimming speed, light, water clarity) are themselves observable or modelled by the twin. Their intermediate quantities (capture success, chase duration, the depletion halo) are measurable with biologging, video and active acoustics. Encounter closures of this kind are therefore a necessary component of ecosystem digital twins that resolve individuals, not an optional refinement.

## Further implications

Because swimming speed and detection range scale with body size, Eq. (2) predicts how attack rate and handling time should vary with predator–prey size ratio. This is a mechanistic basis for the allometric functional responses used in food-web models [@kalinkat2013]. Because predator and prey speeds can respond differently to temperature [@dell2014], warming should shift the speed ratio, with consequences that Eq. (2) makes explicit. Because handling time controls the stability of predator–prey dynamics [@rosenzweig1963], evasion-driven increases in effective handling time are predicted to be stabilising. Each of these is a direct, analytically tractable extension.

## Limitations

The model omits prey grouping, burst–coast swimming, endurance limits, protean escape, predator interception and capture success below one at contact. It also holds prey density constant by random replacement. Each of these can be added within the same framework and decomposed in the same way. The quantitative values reported here are for a single predator search mode (correlated random walk with persistence 5) and handling time ($\tau_h = 2$). The qualitative partition (avoidance → $a$, evasion → $h$) follows from Eq. (1) and should be general.

# Acknowledgements

[To be completed. The 2024 draft noted that the concept originated at a JuliaOcean workshop.]

# Data and code availability

All code, including the model (`EncounterABM`), experiment scripts, analysis and figures, is available at https://github.com/mattwoodstock/EncounterRates. Every simulation is seeded and reproducible.

# Appendix S3. Model–data diagnostics

This appendix collects the checks of the model against independent information. They are ordered from analytic theory to field data. Each states what was compared, the result, and what remains to be done.

**D1. Analytic encounter theory.** Without behaviour, simulated encounter rates match the mass-action (Gerritsen–Strickler) kernel within 10% (mostly within 4%) for prey speeds 0–2, for both stationary and cruising collectors (Fig. 2a; `results/validation.csv`). Diffusive motion lowers rates as predicted for diffusive encounters [@visser2006].

**D2. Numerical convergence.** Capture rates are independent of the time step within 4% over a 32-fold range when the swept test is used. An endpoint test loses up to 69% of encounters (Fig. 2b). This diagnostic applies to any ecosystem model that checks encounters only at the end of each step.

**D3. Time-budget closure.** The intake rate rebuilt from the measured detection rate, capture probability and pursuit time (Eq. 1) matches the simulated rate in every run (unit test `time-budget identity`). Type II parameters derived from these components match fitted parameters within 8% (attack rate) and 11% (handling time) (Fig. S1).

**D4. Comparative functional-response data (FoRAGE).** Eq. (2) predicts that pursuit cost inflates handling time only for prey that can flee, and increasingly so as prey approach predator size. We tested this with 2,393 type II fits from the FoRAGE database [@uiterwaal2022] (version 6). We regressed log handling time on log predator mass, log prey:predator mass ratio, prey mobility (mobile animal prey vs. eggs, pupae, algae and non-living food) and their interaction, plus arena dimensionality, with standard errors clustered by source (`analysis/forage_diagnostic.py`; Fig. S2). The difference in slopes between mobile and immobile prey was not significant across all predators (−0.10, 95% CI −0.29 to 0.09; 489 sources) or aquatic predators (+0.09, −0.16 to 0.33). It was positive, as predicted, for fish predators (+1.60, 0.16 to 3.03; p = 0.03), but that subset contains only 18 immobile-prey curves. If pursuit cost were detectable, it should appear only in arenas large enough for chases. We therefore added arena linear size relative to predator body length (arena size from FoRAGE; predator length from mass) as a covariate. The three-way interaction was not significant (−0.12, −0.42 to 0.17; n = 2,299). Splitting arenas into terciles of relative size gave slope differences of −0.13 (small arenas, 0.3–5 body lengths), +0.33 (medium, 5.5–11; p = 0.11) and −0.28 (large, more than 11; p = 0.002). The last is opposite to the prediction. The reason is quantitative. Fitted handling times for fish eating fish have a median of 603 s (10th–90th percentile 120–10,100 s), whereas modelled chases last 0.1–4 s (D5). Pursuit therefore adds at most about 1% to handling time, and the effect cannot be resolved from laboratory functional responses. This result constrains the scope of the handling-time pathway (Discussion). It is not evidence against the pursuit mechanics themselves; testing those requires field data on chase duration and capture success (D5).

**D5. Emergent behaviour in real units (king mackerel–clupeid pair, E5).** One parameter, the strike-success steepness $k$, was calibrated to one observed pattern: per-strike success of about 0.25. Everything else is a prediction.

| Emergent quantity | Model, $\rho_{\text{eff}} \le 0.81$ (strikes calibrated) | Observations |
|---|---|---|
| Success per strike | 0.20–0.30 (calibrated) | under 25% to about 50% per attack [@juanes2002] |
| Success per chase (attack sequence) | 0.35–0.65 (predicted) | 74% of sequences in perch; 15% of attacks in pike [@turesson2004] |
| Chase duration | 1.9–4.0 s (predicted) | To be compiled (high-speed video of scombrid strikes) |
| Strike speed (input) | 8.5 BL s⁻¹ | 3.3–15.8 BL s⁻¹ in king mackerel [@habegger2015] |
| Fish within predator detection range, relative to uniform | 1.1–2.2 with misses; 0.06–0.57 without | Predator-centred "vacuoles" in schools (to be compiled) |
| Maximum intake (ingestion-limited) | about 360 fish h⁻¹ | Gut-limited ration is far lower; supplied by bioenergetics in SwimmingIndividuals |

Two further diagnostics follow. First, the per-chase success predicted without fitting falls within the observed range, an independent check of the pursuit–strike mechanics. Second, the predicted ingestion-limited intake is orders of magnitude above realistic daily rations. Encounter-limited rates must therefore be combined with gut- and digestion-limited rates [@jeschke2002]; SwimmingIndividuals already does this through gut fullness [@woodstock2026].

![](../figures/figS2_forage_handling.png)

**Figure S2.** Handling time in FoRAGE functional responses against relative prey size, after adjusting for predator mass, for mobile (orange) and immobile (blue) prey. Lines are least-squares fits.

# Figure captions

**Figure 1.** [To be drawn] The predation sequence in the model: search, detection, pursuit, capture or escape, and handling, with the points at which prey avoidance and evasion act, and the components $\lambda$, $p$, $\bar t_p$ and $\tau_h$ of Eq. (1).

![](../figures/fig2_validation.png)

**Figure 2.** Model validation. (a) Encounter rates of non-reacting agents, normalised by $\pi r_c^2 n$, compared with the mass-action prediction (lines) for cruising (blue) and stationary (orange) collectors; filled symbols ballistic, open symbols diffusive motion. (b) Capture rate relative to the converged value as a function of time step, for the swept and endpoint capture tests, with and without pursuit.

![](../figures/fig3_functional_responses.png)

**Figure 3.** Emergent functional responses for prey speeds $\nu$ (colours) and prey detection ranges $\rho$ (panels). Points are means of four replicates; lines are fitted type II responses (shown for $\nu < 1$).

![](../figures/fig4_decomposition.png)

**Figure 4.** Decomposition of the functional response at low prey density ($n$ = 0.05): (a) detection kernel $\lambda/n$, with the mass-action kernel (dashed); (b) capture probability; (c) mean pursuit time; (d) effective attack rate relative to the mass-action kernel. Colours are prey detection ranges.

![](../figures/fig5_spatial_structure.png)

**Figure 5.** Spatial structure generated by evasion ($\rho = 1$). (a) Predator–prey pair-correlation function at $n = 1$; dotted line marks the predator detection radius. (b) Mean number of prey within a predator's detection radius relative to the uniform expectation, as a function of prey density.

![](../figures/fig6_predator_density.png)

**Figure 6.** Effect of predator density on (a) per-capita intake and (b) capture probability ($n$ = 0.25, $\rho$ = 1).

![](../figures/fig7_foraging_mode_gear.png)

**Figure 7.** Catch rates of non-pursuing collectors that are (a) stationary (ambush predators, passive gear) or (b) cruising (active foragers, towed gear), as functions of prey speed and prey detection range. The dashed line is the mass-action prediction without avoidance.

![](../figures/figS1_mechanistic_vs_fitted.png)

![](../figures/fig8_fish_pair.png)

**Figure 8.** Captures per king mackerel per hour as a function of clupeid density (Table 2), for flight-initiation distances (FID) in units of the predator's detection range. (a) Every strike succeeds; (b) strike success calibrated to field estimates. Crosses: (almost) no captures, at FID > R.

![](../figures/fig9_closed_form_theory.png)

**Figure 9.** Closed-form approximations. (a) Reduction of the attack rate by avoidance, relative to the mass-action kernel, as a function of prey escape speed for several flight radii $\rho$ (Eq. 3; lines), with simulated values for $\rho = 2$ (points). (b) Simulated vs. closed-form pursuit times (Eq. 4) for blind and sighted prey.

**Figure S1.** Attack rates and handling times computed from the measured components of Eq. (1), compared with fitted type II parameters ($\nu < 1$).

# References
