# Questions for the author

Each question names the decision it controls and the default I've used for now, so the
draft can keep moving while you decide.

## A. Scope and framing

1. **Target journal and audience.** Theory-first (*Theoretical Ecology*, *Am Nat*,
   *Oikos*) or modelling and methods (*Ecological Modelling*, *Methods in Ecology &
   Evolution*)? This decides how much of the algorithm (swept capture, ODD) goes in the main
   text versus the supplement. *Default: theory-first, with algorithms in the supplement.*
2. **Main message.** The draft's thesis is "prey behaviour sets the two functional-response
   parameters predictably (a = βp, h = τh + t̄ₚ/p)". The 2024 draft's thesis was "local
   prey density beats global density for consumption estimates". The new framework
   supports both, but one has to lead. *Default: the decomposition leads; local density
   (depletion halo, pair correlation) is a secondary result.*
3. **Applications.** Main text has ambush vs. cruise foraging (= passive vs. active gear)
   and predator density / group chase. Body size, temperature and stability are in the
   Discussion only. Is that the split you want?
4. **Co-authors.** The 2024 author list (Woodstock, Mattern, Britten) is carried over.
   Is that still correct, and did the JuliaOcean workshop leads need an acknowledgement?

## B. Biology of the agents

5. **Cruise vs. escape speed.** At present prey cruise at the same speed they flee
   (ν). Many prey cruise slowly and burst briefly. Separating them would let us separate the
   passive (encounter) and active (escape) effects of speed cleanly, and it is a single
   parameter (`nu_cruise`, already implemented). Should a burst-speed / endurance limit
   also be added, as a maximum flight duration? *Default: equal speeds in the main
   experiment; cruise ≠ escape as a planned sensitivity analysis.*
6. **Prey escape rule.** Implemented options: flee the nearest predator, or follow the
   inverse-square risk gradient over all visible predators (default). Weihs & Webb (1984)
   and Domenici's work suggest escape angles and protean (unpredictable) escape matter.
   Do you want an escape-angle or protean option?
7. **Predator pursuit rule.** Pure pursuit (head at the prey's current position) is
   implemented. Interception (lead the target), giving up after a maximum chase time, and
   attack/strike success probabilities below 1 are each one line. Which matter for your
   system?
8. **What is a "predator" in your mind?** A pelagic piscivore chasing forage fish, or
   zooplankton/larval fish? It sets realistic values of ρ (prey and predator detection
   ranges are similar for fish vision, but very different for copepods) and of τh.
9. **Prey grouping.** Schooling (dilution and confusion effects) is the biggest behaviour
   left out. I recommend keeping it for a separate paper. Agree?

## C. Methods

10. **Prey replacement.** Captured prey respawn uniformly (constant density). The
    alternative is the classic depletion design (no replacement, short trials, as in
    lab functional-response experiments). The chemostat design is cleaner for theory,
    but the depletion design is what empiricists fit. Include both?
11. **Dimensionality.** 3D only (pelagic). A 2D run (benthic or terrestrial) is cheap and
    connects to Pawar et al. (2012). Worth including?
12. **Parameter ranges.** Are ρ = 0–2 and ν = 0–1.5 the right space? Are there empirical
    anchors you want to cite (e.g., reaction distances and burst speeds for your study
    taxa)?
13. **PlanktonIndividuals.jl.** The new core does not use it; positions are integrated
    directly. If you want to keep the package's ocean-flow coupling for a future
    advection–encounter study, it can be re-attached. Is that a goal, or should the
    dependency be dropped for good?

## D. Fisheries follow-up (Paper 2)

14. Which gear(s) and data would anchor Paper 2: trawl survey selectivity, gillnet
    catch-per-unit-effort, longline hook competition (hook saturation is a handling-time
    analogue)?
15. Is compensation (population-level response to removals) in scope for Paper 2, or
    for a third paper coupling the ABM to a size-structured population model?

## E. Added after the realism review (Dec 2026)

16. **Speeds and endurance for the focal pair.** Table 2 uses rules of thumb (predator
    burst 5 BL/s, prey burst 10 BL/s, cruise 1 BL/s, 15 s bursts, 60 s recovery). Do
    you have species-specific values or preferred sources (e.g., for king mackerel and
    a clupeid, to match SwimmingIndividuals' Gulf of America configuration)?
17. **Flight-initiation fraction φ.** Under the SwimmingIndividuals visual model, prey see
    predators L_pred/L_prey times farther than predators see prey, so whether predators
    succeed depends almost entirely on φ. Are you aware of FID/alert-distance data for
    forage fishes?
18. **Contrast.** Predators are often countershaded (lower contrast than prey), which
    lowers ρ. Should predator and prey contrasts differ in Table 2?
19. **SwimmingIndividuals integration.** Should the closure (availability, capture
    probability, pursuit time) be implemented in SwimmingIndividuals for this paper (the
    ecosystem-consequence demonstration recommended in docs/publication_strategy.md),
    or kept for the companion paper?
