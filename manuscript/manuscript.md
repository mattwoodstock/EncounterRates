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

Functional responses link individual foraging to population and food-web dynamics. They are almost always parameterised with an attack rate and a handling time that treat prey as passive particles. Yet prey detect predators and flee, and the outcome depends on who sees whom first and who is faster. We built a minimal, non-dimensional, three-dimensional individual-based model in which predators search, detect, pursue, capture and handle prey, and prey detect and evade predators. It has three properties that previous encounter models lacked together. Capture is detected in continuous time, so results do not depend on the time step. Without behaviour, the model reproduces the analytic ideal-gas encounter kernel exactly. And every pursuit is logged, so the emergent intake rate decomposes into a detection rate, a capture probability and a pursuit time. The decomposition gives a mechanistic Holling disc equation in which evasion enters through two channels: it lowers the effective attack rate by the capture probability p, and it lengthens the effective handling time by the pursuit cost per successful capture, t̄ₚ/p. Across a factorial design of prey escape speed, prey detection range and prey density, [UPDATE: summary of main result]. Evasion also produced a predator-centred depletion halo in the prey field. Mean-field densities therefore overestimate the prey a predator actually experiences, a spatial-moment effect distinct from the variance (Jensen's inequality) effect. Raising predator density allowed groups of predators to capture prey faster than any single predator, a predator-dependent facilitation with no explicit cooperation. Finally, the same mechanics predict opposite consequences of prey behaviour for ambush and cruising foragers. Equivalently, they predict opposite consequences of fish behaviour for passive and active fishing gear. Prey behaviour is therefore not a nuisance term for the functional response. It sets the response's two parameters in predictable ways.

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

[Results section is written after experiments complete — see below.]

# Discussion

[Discussion drafted after results.]

# References
