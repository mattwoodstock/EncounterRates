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
- Target journal not yet chosen (candidates: Theoretical Ecology, The American Naturalist,
  Ecological Modelling, Oikos). Length and format follow no journal yet.
-->

# Abstract

Functional responses link individual foraging to population and food-web dynamics. They are almost always parameterised with an attack rate and a handling time that treat prey as passive particles. Yet prey detect predators and flee, and the outcome depends on who sees whom first and who is faster. We built a minimal, non-dimensional, three-dimensional individual-based model in which predators search, detect, pursue, capture and handle prey, and prey detect and evade predators. It has three properties that previous encounter models lacked together. Capture is detected in continuous time, so results do not depend on the time step. Without behaviour, the model reproduces the analytic ideal-gas encounter kernel exactly. And every pursuit is logged, so the emergent intake rate decomposes into a detection rate, a capture probability and a pursuit time. The decomposition gives a mechanistic Holling disc equation in which evasion enters through two channels: it lowers the effective attack rate by the capture probability p, and it lengthens the effective handling time by the pursuit cost per successful capture, t̄ₚ/p. Across a factorial design of prey escape speed, prey detection range and prey density, responses remained type II whenever prey were slower than predators. Which parameter changed depended on who detected whom first. When predators out-detected prey, evasion left the attack rate nearly unchanged but inflated the effective handling time up to five-fold. When prey out-detected predators, avoidance collapsed the attack rate by up to 99%. Sighted prey as fast as predators were never caught. Evasion also produced a predator-centred depletion halo in the prey field. Mean-field densities therefore overestimate the prey a predator actually experiences, a spatial-moment effect distinct from the variance (Jensen's inequality) effect. Raising predator density allowed groups of predators to capture prey faster than any single predator, a predator-dependent facilitation with no explicit cooperation. Finally, the same mechanics predict opposite consequences of prey behaviour for ambush and cruising foragers. Equivalently, they predict opposite consequences of fish behaviour for passive and active fishing gear. Prey behaviour is therefore not a nuisance term for the functional response. It sets the response's two parameters in predictable ways.

**Keywords:** functional response; encounter rate; predator–prey; pursuit–evasion; individual-based model; agent-based model; foraging mode; catchability

# Introduction

The functional response, the intake rate of a consumer as a function of resource density, is the hinge between individual behaviour and the dynamics of populations and food webs [@holling1959; @holling1965]. In its most common (type II) form, $f(n) = an/(1 + ahn)$, it has two parameters: an attack rate $a$, the volume cleared per unit search time, and a handling time $h$. Food-web, size-spectrum and ecosystem models inherit these parameters, usually as fixed constants or allometric functions of body size [@blanchard2017; @kalinkat2013]. Where do $a$ and $h$ come from mechanistically, and what happens to them when prey are not passive?

Classical encounter theory answers the first question for passive targets. If predators and prey move in straight lines at constant speeds $u$ and $v$ with random headings, the rate at which a predator comes within a radius $R$ of prey at density $n$ is $\beta n$, with $\beta = \pi R^2 \bar{w}(u,v)$, where $\bar{w}$ is the mean relative speed [@gerritsen1977]. This "ideal gas" model has been rederived across ecology, extended to diffusive and home-ranging movement, and used as a null model for encounter rates [@hutchinson2007; @visser2006; @gurarie2013; @martinezgarcia2020]. Under it, the attack rate increases with prey speed: fast prey run into predators more often.

Real prey are not passive. Antipredator behaviour is ubiquitous, and its non-consumptive costs can rival direct predation [@lima1990; @preisser2005]. Kinematic analyses distinguish *avoidance*, positioning to stay out of a predator's sight before an attack, from *evasion*, escaping once attacked [@weihs1984; @domenici2011]. Both depend on the same two traits: how far each party can perceive the other, and their relative speed [@domenici2001]. Fast prey that detect predators early should be caught less often, the opposite of the ideal-gas prediction. How the passive and active effects of prey speed combine, and which functional-response parameter each one changes, has not been worked out. Statistical fits of functional responses to feeding data absorb behaviour into $a$ and $h$ without identifying it [@jeschke2002; @kiorboe2018].

Individual-based (agent-based) models can represent these behaviours explicitly. Physics-inspired "group chase and escape" models show that collective pursuit produces rich spatial structure and can capture prey that outrun individual pursuers [@kamimura2010; @angelani2012; @janosov2017]. These studies focus on catch times in closed systems, not on functional responses at steady prey density. Ecological agent-based models, in turn, are often built so that encounter outcomes depend on the time step and spatial discretisation, and so cannot be compared with analytic theory. A model that is to say anything general about how behaviour shapes $a$ and $h$ must meet three requirements. It must reduce to the ideal-gas kernel when behaviour is switched off. Its encounter counts must converge as the time step shrinks. And its outputs must be decomposable into the steps of the predation sequence [@endler1991].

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

* **Avoidance** (prey detect the predator first, $\rho = R_{\text{prey}}/R > 1$, and move away before being detected) lowers the detection kernel $\beta$ below its ideal-gas value.
* **Evasion** (flight after detection) lowers the capture probability $p$, which lowers $a$.
* **Failed and prolonged chases** add pursuit time. Each successful capture costs $\bar t_p/p$ in pursuit, so evasion *raises* the effective handling time and lowers maximum intake, $1/h$, even when the physiological handling time $\tau_h$ is unchanged.
* **Prey speed when undisturbed** raises $\beta$ through the mean relative speed [@gerritsen1977]. Prey speed therefore has opposing effects on $a$: a passive (encounter) effect and an active (escape) effect.

Departures from Eq. (2) diagnose density-dependent behaviour. If $p$ increases with $n$, for example because a predator chasing one prey runs into another, the response accelerates at low density, a behavioural route to a sigmoid, type III-like response [@real1977]. If $\lambda/n$ falls with $n$, prey are spatially segregated from predators.

# Methods

The model is described following the ODD protocol [@grimm2020]; the complete ODD is in Appendix S1 (to be written). Code: `EncounterABM` (Julia, standard library only), with a test suite and scripts that reproduce every figure.

## Purpose and patterns

The model generates functional responses from explicit search, detection, pursuit, evasion, capture and handling. It is evaluated against two patterns: the ideal-gas encounter kernel when behaviour is absent, and convergence of encounter counts as the time step decreases.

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
3. *Prey* with at least one predator within $\rho R$ flee along $-\sum_j \hat{\mathbf d}_j/d_j^2$, the negative gradient of an inverse-distance risk field, so that near and multiple threats are weighed. Other prey follow a correlated random walk. Prey flee at speed $\nu$ and cruise at speed $\nu$; separating cruise speed from escape speed is a planned extension.
4. *Capture.* For every non-handling predator–prey pair, the separation is treated as moving linearly over the step. A capture occurs at the earliest time $s \in [0,\Delta t]$ at which the separation is $\le r_c$ (a swept-sphere test). Candidate captures are resolved in order of $s$, so each predator and each prey takes part in at most one capture per step.
5. *Movement.* All agents move at their speed along their heading. A capturing predator stops at the contact point and begins handling. A captured prey is removed and reinserted at a uniformly random position, which holds prey density constant (a chemostat assumption).

## Observation

After burn-in, we record captures per predator; the time each predator spends searching, pursuing and handling; and every pursuit episode (start, end, outcome). At unit intervals we also record the number of prey within $R$ of each predator, and a histogram of predator–prey distances, from which we compute the pair-correlation function $g(r)$. From these we estimate $\lambda$ (episodes per search time), $p$ (successes/episodes) and $\bar t_p$ (mean duration of all episodes).

## Experiments

* **E0 Validation.** No pursuit, evasion or handling ($\tau_h = 0$). Capture radius $r_c = 0.2$. Ballistic ($\tau = \infty$) and diffusive ($\tau = 0.2$) motion. Stationary ($u = 0$) and cruising ($u = 1$) collectors. $\nu = 0$–2. Compared with $\pi r_c^2 \bar w(u,\nu) n$.
* **E1 Time-step convergence.** $\Delta t$ = 0.0125–0.4, swept vs. endpoint capture tests, with and without pursuit.
* **E2 Factorial.** $\nu \in$ {0, 0.25, 0.5, 0.75, 0.9, 1, 1.1, 1.25, 1.5} × $\rho \in$ {0, 0.25, 0.5, 1, 2} × eight prey densities, four replicates each (1440 runs).
* **E3 Predator density.** $N_Z$ = 1–80 at $n = 0.25$, $\rho = 1$, $\nu \in$ {0.5, 0.9, 1.1, 1.5}.
* **E4 Foraging mode / fishing gear.** Collectors that do not pursue and have no handling time, with $r_c = 0.25$. Either stationary (ambush predator or passive gear such as gillnets and traps) or moving in straight lines at unit speed (cruising predator or towed gear). Prey ("fish") cruise and flee at speed $\nu$ and detect collectors at $\rho \in$ {0, 0.5, 1}.

## Analysis

For each $(\nu, \rho)$ combination we fitted Eq. (2) to the mean intake rates across densities by weighted least squares. We also fitted the generalised response $f = an^q/(1 + ahn^q)$ [@real1977] to test for acceleration ($q > 1$). We compared fitted $a$ and $h$ with the mechanistic values $a = \lambda p/n$ (low densities) and $h = \tau_h + \bar t_p/p$ (high densities).

# Results

## The model reproduces encounter theory and is time-step robust

With behaviour switched off and straight-line motion, simulated encounter rates matched the ideal-gas prediction $\pi r_c^2 \bar w n$ across prey speeds of 0–2, for both stationary and cruising collectors. Most combinations were within 4% of theory, and all were within 10% (Fig. 2a). With tortuous motion (persistence time 0.2, comparable to the encounter radius), rates fell to 36–88% of the ballistic value, as expected for diffusive encounters [@visser2006]. The swept capture test gave the same capture rate, within 4%, for time steps spanning a 32-fold range. A conventional endpoint test, which checks only positions at the end of each step, lost 12%, 39% and 69% of encounters at $\Delta t$ = 0.1, 0.2 and 0.4 (Fig. 2b). When predators pursued, both tests converged, because a chase continues until contact. The endpoint error is therefore largest for passive encounters, such as towed gear passing through fish, which are where it is hardest to detect.

## Evasion reshapes the functional response along two distinct axes

Whenever prey were slower than predators ($\nu < 1$), the emergent functional response was type II (Fig. 3). Fitting the generalised response gave exponents $q$ = 0.95–1.10 for all combinations in which predators detected prey at least as far away as prey detected predators ($\rho \le 1$). There was no evidence of a behaviourally induced type III response. Which parameter evasion altered depended on who saw whom first.

*Predator sees first ($\rho \le 1$): evasion acts on handling time.* With $\rho = 1$, the effective attack rate stayed within 3% of its value for stationary prey (3.13–3.30 vs. 3.22) up to $\nu$ = 0.75, and fell only to 2.61 at $\nu$ = 0.9. The effective handling time, however, rose from 2.3 (stationary prey) to 3.2, 3.9, 5.8 and 11.2 at $\nu$ = 0.25, 0.5, 0.75 and 0.9. That is a 4.9-fold increase with the physiological handling time unchanged ($\tau_h = 2$). The maximum intake rate fell correspondingly, from 0.40 to 0.087 captures per unit time. The decomposition shows why (Fig. 4). Capture probability stayed high ($p$ ≥ 0.75), but pursuit time increased steeply as the closing speed $1-\nu$ approached zero, and each successful capture carried the cost $\bar t_p/p$.

*Prey see first ($\rho = 2$): avoidance acts on the attack rate.* When prey detected predators at twice the predators' detection range, they moved away before being detected. The detection kernel, and with it the attack rate, collapsed: $a$ = 1.38, 0.39 and 0.04 at $\nu$ = 0.25, 0.5 and 0.75, against 3.2 for passive prey. These are reductions of 57%, 88% and 99%. Prey speed thus has opposing effects. For blind prey it raised the detection kernel along the ideal-gas curve (Fig. 4a). For sighted prey it lowered capture probability and lengthened pursuit.

For $\nu < 1$ the attack rate and handling time computed from the measured components ($a = \lambda p/n$ at low density; $h = \tau_h + \bar t_p/p$ at high density) matched the fitted type II parameters. The attack-rate discrepancy was 8% at most (median 2%), and the handling-time discrepancy 11% at most (Fig. S1). The exception was $\rho = 2$, where intake was far from saturation and $h$ was poorly constrained by the fits.

## Prey as fast as predators: escape, chase lock, and density-dependent capture

Sighted prey that were at least as fast as predators ($\nu \ge 1$, $\rho > 0$) were never captured, in any replicate or at any density. At exact speed parity ($\nu = 1$), pure pursuit against straight-line flight neither closes nor opens the gap, so each predator locked onto one prey indefinitely: more than 99% of predator time was spent in pursuit, with zero captures. Blind fast prey *were* captured, when their random heading carried them into a predator's path. Their capture probability rose steeply with density, from 0.05–0.17 at $n$ = 0.01 to 1.0 at $n$ = 2, as episodes increasingly involved several prey. The resulting functional responses were sub-linear and did not saturate within the simulated range ($q$ = 0.65–0.79).

## Evasion generates a depletion halo around predators

Evasion structured the prey field around predators (Fig. 5). At high prey density ($n = 1$, $\rho = 1$), the predator–prey pair-correlation function fell to 0.14–0.23 between 0.5 and 0.85 detection radii, a depletion halo. It rose above 1 (1.08–1.41) just outside the detection radius, where fleeing prey accumulated. Close to predators, $g(r)$ was high because of the prey currently being chased. Predators therefore saw far fewer prey than mean-field density implies. At $n = 2$ the number of prey within $R$ was 28–42% of the uniform expectation for evading prey, against 88% for stationary prey. At low density the ratio exceeded 1 (up to 5.2), because the prey being pursued sits inside the detection radius. Local density is therefore not a fixed fraction of global density; it depends on density and on behaviour.

## More predators bring interference, not cooperation

Increasing predator density 80-fold did not enable capture of faster prey: capture probability for $\nu$ = 1.1 and 1.5 stayed at zero (Fig. 6). For slower prey it brought mild interference. Per-capita intake declined by 4% ($\nu$ = 0.5) and 11% ($\nu$ = 0.9), and capture probability fell from 1.0 to 0.88 and 0.66, because competitors removed the target mid-chase.

## Opposite effects of prey behaviour on stationary and cruising collectors

For collectors that do not pursue, the encounter rate of undetecting prey (fish) rose with prey speed, as ideal-gas theory predicts. The rise was 20-fold for stationary collectors and 1.9-fold for cruising collectors between $\nu$ = 0.1 and 1.5 (Fig. 7). Detection reversed the effect for cruising collectors: catch fell from 0.03 at $\nu$ = 0.1 to zero at $\nu \ge 0.75$. Prey that detected stationary collectors were never caught, at any speed.

# Discussion

## Behaviour sets the functional-response parameters predictably

The functional response of a predator facing evasive prey remained type II, but its two parameters responded to prey behaviour in a structured way. Eq. (2) partitions prey behaviour into two effects. When predators detect prey first, evasion lengthens chases and lowers capture probability; its main effect is to inflate the effective handling time by the pursuit cost per capture, $\bar t_p/p$. The response then saturates earlier and lower, while its initial slope barely changes. When prey detect predators first, avoidance removes encounters before they begin, collapsing the attack rate. This maps directly onto the distinction between avoidance and evasion in the kinematic literature [@weihs1984; @domenici2011]. It implies that the relative perception ranges of predator and prey determine which parameter is behaviourally labile, and the relative speeds determine by how much.

Two practical consequences follow. First, a handling time estimated from feeding trials with confined or passive prey will underestimate the field value whenever prey can flee. The discrepancy is largest when prey are nearly as fast as their predators, which is precisely the case for many size-matched pelagic interactions [@domenici2001]. Second, behavioural differences among prey types should appear in fitted functional responses as differences in the maximum intake rate if predators out-detect prey, and as differences in the attack rate if prey out-detect predators. That is a testable prediction for comparative functional-response data [@jeschke2002; @kiorboe2018].

The response remained type II across all slower-than-predator scenarios. A behavioural route to type III, in which capture probability rises with prey density, did appear, but only for blind prey that outran predators, where it produced a sub-linear rather than sigmoid response. Type III responses therefore probably require mechanisms outside this model, such as prey switching, learning, refuges or adaptive foraging effort [@kiorboe2018].

## Speed parity is a singular point

At speed parity, pure pursuit against straight-line flight locks predators into endless chases. In nature such chases are broken by endurance limits, protean escape, giving up, or refuge use, none of which are in the present model. Near parity, then, the outcome depends on behavioural rules the model does not yet contain, and parameter estimates should be treated with caution. The transition from capture to complete escape is sharp, which is consistent with the steep dependence of escape success on speed ratio reported in kinematic studies [@domenici2011].

## Local density, pair correlation, and Jensen's inequality

The earlier formulation of this work argued that local prey density should replace global density in consumption estimates, invoking Jensen's inequality. Our results refine that argument. Two distinct effects are involved. The first is a *variance* effect: because the type II response is concave, heterogeneity in prey density among predators lowers mean intake even when mean local density equals global density [@ruel1999; @chesson2012]. The second, larger effect here is a *covariance* effect. Evasion makes the mean density experienced by predators smaller than the global mean, by a factor $g(r \le R)$ that fell to about 0.3 at high density. This is the predator–prey spatial covariance that spatial-moment theory identifies as the correction to mass-action encounter rates [@barraquand2013]. Because both $g(r)$ and the components of Eq. (1) are emergent, the mechanistic parameters already include this effect. A consumption model that uses mean-field density with the mechanistic $a$ and $h$ is consistent. One that uses mean-field density with parameters estimated from passive-prey trials is not.

## Group chase without cooperation does not emerge in open three-dimensional space

Collective capture of faster prey requires that pursuers surround or cut off the target [@kamimura2010; @angelani2012; @janosov2017]. With independent pure pursuit in three-dimensional open water, and predator densities up to 80 per $10^3 R^3$, this never occurred. More predators instead produced exploitation interference of the Beddington–DeAngelis kind [@beddington1975; @deangelis1975]. The capture of faster prey reported in the earlier version of this model is better attributed to two artefacts: directed movement within a box exceeding nominal speed, and an update order that gave predators information about prey moves. Cooperative tactics, such as interception, encirclement and herding, are therefore needed to explain captures of faster prey, not merely more predators.

## Foraging mode and fishing gear

The same mechanics apply to any collector of mobile targets. For stationary collectors (ambush predators, and passive gear such as gillnets and traps), encounters are generated entirely by target movement, so more active prey are more catchable, unless they detect the collector. For cruising collectors (active foragers, towed gear), encounters are dominated by collector speed. Target speed contributes little when targets do not react, and strongly reduces catch when they do. This reproduces the classical contrast between sit-and-wait and widely foraging predators [@huey1981]. In fisheries terms, it predicts behaviourally opposite selectivity for passive and active gear: passive gear selects for activity and boldness [@arlinghaus2017], while active gear selects against individuals that are slow or detect the gear late. Since body size sets both swimming speed and detection range, this behavioural selectivity should combine with mesh-based size selectivity. Developing that link, together with catchability that changes with density, is the subject of a companion study.

## Further implications

Because swimming speed and detection range scale with body size, Eq. (2) predicts how attack rate and handling time should vary with predator–prey size ratio. This is a mechanistic basis for the allometric functional responses used in food-web models [@kalinkat2013]. Because predator and prey speeds can respond differently to temperature [@dell2014], warming should shift the speed ratio, with consequences that Eq. (2) makes explicit. Because handling time controls the stability of predator–prey dynamics [@rosenzweig1963], evasion-driven increases in effective handling time are predicted to be stabilising. Each of these is a direct, analytically tractable extension.

## Limitations

The model omits prey grouping, burst–coast swimming, endurance limits, protean escape, predator interception and capture success below one at contact. It also holds prey density constant by random replacement. Each of these can be added within the same framework and decomposed in the same way. The quantitative values reported here are for a single predator search mode (correlated random walk with persistence 5) and handling time ($\tau_h = 2$). The qualitative partition (avoidance → $a$, evasion → $h$) follows from Eq. (1) and should be general.

# Acknowledgements

[To be completed. The 2024 draft noted that the concept originated at a JuliaOcean workshop.]

# Data and code availability

All code, including the model (`EncounterABM`), experiment scripts, analysis and figures, is available at https://github.com/mattwoodstock/EncounterRates. Every simulation is seeded and reproducible.

# Figure captions

**Figure 1.** [To be drawn] The predation sequence in the model: search, detection, pursuit, capture or escape, and handling, with the points at which prey avoidance and evasion act, and the components $\lambda$, $p$, $\bar t_p$ and $\tau_h$ of Eq. (1).

![](../figures/fig2_validation.png)

**Figure 2.** Model validation. (a) Encounter rates of non-reacting agents, normalised by $\pi r_c^2 n$, compared with the ideal-gas prediction (lines) for cruising (blue) and stationary (orange) collectors; filled symbols ballistic, open symbols diffusive motion. (b) Capture rate relative to the converged value as a function of time step, for the swept and endpoint capture tests, with and without pursuit.

![](../figures/fig3_functional_responses.png)

**Figure 3.** Emergent functional responses for prey speeds $\nu$ (colours) and prey detection ranges $\rho$ (panels). Points are means of four replicates; lines are fitted type II responses (shown for $\nu < 1$).

![](../figures/fig4_decomposition.png)

**Figure 4.** Decomposition of the functional response at low prey density ($n$ = 0.05): (a) detection kernel $\lambda/n$, with the ideal-gas kernel (dashed); (b) capture probability; (c) mean pursuit time; (d) effective attack rate relative to the ideal-gas kernel. Colours are prey detection ranges.

![](../figures/fig5_spatial_structure.png)

**Figure 5.** Spatial structure generated by evasion ($\rho = 1$). (a) Predator–prey pair-correlation function at $n = 1$; dotted line marks the predator detection radius. (b) Mean number of prey within a predator's detection radius relative to the uniform expectation, as a function of prey density.

![](../figures/fig6_predator_density.png)

**Figure 6.** Effect of predator density on (a) per-capita intake and (b) capture probability ($n$ = 0.25, $\rho$ = 1).

![](../figures/fig7_foraging_mode_gear.png)

**Figure 7.** Catch rates of non-pursuing collectors that are (a) stationary (ambush predators, passive gear) or (b) cruising (active foragers, towed gear), as functions of prey speed and prey detection range. The dashed line is the ideal-gas prediction without avoidance.

![](../figures/figS1_mechanistic_vs_fitted.png)

**Figure S1.** Attack rates and handling times computed from the measured components of Eq. (1), compared with fitted type II parameters ($\nu < 1$).

# References
