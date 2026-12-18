# Run all simulation experiments for the manuscript.
#
#   julia -t auto --project=EncounterABM experiments/run_experiments.jl [names...]
#
# names ∈ validation, timestep, factorial, predators, gear (default: all).
# Results are written to results/*.csv. Every run is seeded, so results are reproducible.

using EncounterABM
using Printf, Base.Threads

const OUT = joinpath(@__DIR__, "..", "results")
mkpath(OUT)

"Run a vector of Params in parallel; return summary rows and g(r) rows."
function run_batch(ps::Vector{Params}; tag = "")
    rows = Vector{Any}(undef, length(ps))
    grs = Vector{Any}(undef, length(ps))
    done = Atomic{Int}(0)
    t0 = time()
    # hand out one run at a time: `@threads :dynamic` splits the list into nthreads() blocks in
    # some Julia versions, which leaves one thread working through the slowest block alone
    ch = Channel{Int}(length(ps)); foreach(k -> put!(ch, k), eachindex(ps)); close(ch)
    @sync for _ in 1:nthreads(); Threads.@spawn for k in ch
        res = simulate(ps[k])
        rows[k] = merge((run_id = k,), summary_row(res))
        r, g = pair_correlation(res)
        grs[k] = [(run_id = k, r = r[b], g = g[b]) for b in eachindex(r)]
        c = atomic_add!(done, 1) + 1
        if c % max(1, length(ps) ÷ 10) == 0
            @printf("  [%s] %d/%d runs (%.0f s)\n", tag, c, length(ps), time() - t0); flush(stdout)
        end
    end; end
    return rows, reduce(vcat, grs)
end

function save(name, rows, grs = nothing)
    write_csv(joinpath(OUT, "$name.csv"), rows)
    grs === nothing || write_csv(joinpath(OUT, "$(name)_gr.csv"), grs)
    println("wrote results/$name.csv ($(length(rows)) runs)")
end

const NP_LEVELS = [10, 25, 50, 100, 250, 500, 1000, 2000]
const REPS = 1:4

# E0. Validation against the ballistic (Gerritsen–Strickler) encounter kernel, and the
# departure expected when motion becomes diffusive (short persistence time).
function exp_validation()
    ps = Params[]
    for uz in (0.0, 1.0), nu in 0.0:0.25:2.0, tau in (Inf, 0.2), s in REPS
        uz == 0 && nu == 0 && continue
        push!(ps, Params(NZ = 50, NP = 500, uz = uz, nu = nu, tau_z = tau, tau_p = tau,
                         rc = 0.2, tau_h = 0.0, pursuit = false, evasion = :none,
                         dt = 0.02, T_burn = 5.0, T_meas = 100.0, seed = s))
    end
    rows, _ = run_batch(ps; tag = "validation")
    save("validation", rows)
end

# E1. Time-step convergence: swept-sphere vs endpoint capture tests.
function exp_timestep()
    ps = Params[]
    # (a) pursuit + evasion: chases continue until contact, so the capture test matters less
    # (b) no pursuit (pure kinetic encounters, as for towed gear): the test matters a lot
    for dt in (0.0125, 0.025, 0.05, 0.1, 0.2, 0.4), swept in (true, false), s in REPS
        push!(ps, Params(NP = 250, nu = 0.75, rho = 1.0, dt = dt, swept = swept, seed = s))
        push!(ps, Params(NZ = 50, NP = 500, nu = 0.5, rho = 0.0, dt = dt, swept = swept,
                         seed = s, rc = 0.1, pursuit = false, evasion = :none, tau_h = 0.0,
                         tau_z = Inf, tau_p = Inf))
    end
    rows, _ = run_batch(ps; tag = "timestep")
    rows = [merge(r, (scenario = r.pursuit ? "pursuit_evasion" : "kinetic",)) for r in rows]
    save("timestep", rows)
end

# E2. Main factorial: prey escape speed × prey detection range × prey density.
function exp_factorial()
    ps = Params[]
    for nu in (0.0, 0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25, 1.5),
        rho in (0.0, 0.25, 0.5, 1.0, 2.0), np in NP_LEVELS, s in REPS
        push!(ps, Params(NP = np, nu = nu, rho = rho, seed = 1000s + np))
    end
    rows, grs = run_batch(ps; tag = "factorial")
    save("factorial", rows, grs)
end

# E3. Predator density and collective ("group chase") capture of fast prey.
function exp_predators()
    ps = Params[]
    for nz in (1, 2, 5, 10, 20, 40, 80), nu in (0.5, 0.9, 1.1, 1.5), s in REPS
        push!(ps, Params(NZ = nz, NP = 250, nu = nu, rho = 1.0, seed = 100s + nz))
    end
    rows, _ = run_batch(ps; tag = "predators")
    save("predators", rows)
end

# E4. Foraging mode / fishing gear: stationary (ambush, passive gear) vs cruising
# (towed, active gear) collectors that do not pursue. Prey (fish) cruise at speed nu and
# flee at speed nu when within rho of a collector. tau_h = 0 (no gear saturation).
function exp_gear()
    ps = Params[]
    for mode in (:passive, :active), nu in (0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5),
        rho in (0.0, 0.5, 1.0), s in REPS
        uz = mode === :passive ? 0.0 : 1.0
        push!(ps, Params(NZ = 10, NP = 250, uz = uz, tau_z = Inf, nu = nu, tau_p = 5.0,
                         rho = rho, rc = 0.25, tau_h = 0.0, pursuit = false,
                         evasion = :nearest, seed = 10s))
    end
    rows, _ = run_batch(ps; tag = "gear")
    rows = [merge(r, (mode = r.uz == 0 ? "passive" : "active",)) for r in rows]
    save("gear", rows)
end

# E5. Generic mackerel (0.9 m) – clupeid (0.15 m) at surface daylight, scaled by
# analysis/fish_scaling.py (SwimmingIndividuals visual model; literature parameters, Table 2).
# Prey detect predators 5.4× farther than vice versa; flight-initiation fraction phi sets
# rho_eff. Strike success p_s = 1/(1+Ω^k), Ω = 2.12, k = 1.46 (calibrated to p_s = 0.25).
# Handling 120 s (FoRAGE fish-on-fish 10th percentile) ⇒ long runs (T_meas ≈ 55 min).
function exp_fish()
    ps = Params[]
    L = 15.0
    for phi in (0.1, 0.15, 0.2, 0.5), nR3 in (0.003, 0.01, 0.03, 0.1, 0.3),
        strike in (true, false), s in 1:2
        np = max(2, round(Int, nR3 * L^3))
        push!(ps, Params(L = L, NZ = 10, NP = np, uz = 1.0, uz_cruise = 0.118,
                         nu = 0.353, nu_cruise = 0.0588, rho = 5.367, phi = phi,
                         rc = 0.751, tau_h = 1094.8, tau_z = 20.0, tau_p = 20.0,
                         burst_z = 136.8, rest_z = 21896.0, burst_p = 136.8, rest_p = 21896.0,
                         omega = strike ? 2.118 : 0.0, k_strike = 1.464,
                         rest_miss = strike ? 9.12 : 0.0,
                         dt = 0.1, T_burn = 2000.0, T_meas = 30000.0, sample_every = 20.0,
                         seed = 7000s + np + round(Int, 100phi)))
    end
    rows, _ = run_batch(ps; tag = "fish")
    save("fish", rows)
end

# E6. Light, eye size, camouflage and turbidity (crepuscular scenario). Mackerel–clupeid pair
# as in E5. Visual range r follows Aksnes & Utne (1997):
#     r² exp(c r) = C₀ A_target E′ · I / (K_e + I)
# with beam attenuation c (m⁻¹), irradiance I in units of the PREY's half-saturation
# irradiance, and eye size entering through K_e ∝ 1/A² (photon catch ∝ pupil area A²;
# Nilsson et al. 2014): K_e,pred = 1/a_ratio², a_ratio = predator/prey pupil diameter.
# Saturating ranges in clear water are calibrated to the SwimmingIndividuals visual model:
# predator sees prey at 0.839 m · √c_prey (camouflage lowers C₀), prey see predator at 4.50 m.
# A strike requires detection, so the strike radius is capped at the detection range.
function visrange(rsat2, c, I, K)
    S = rsat2 * I / (K + I)
    c == 0 && return sqrt(S)
    lo, hi = 0.0, sqrt(S)                 # r² e^{cr} = S has a unique root in (0, √S]
    for _ in 1:80
        m = (lo + hi) / 2
        (m^2 * exp(c * m) < S) ? (lo = m) : (hi = m)
    end
    return (lo + hi) / 2
end

const LIGHTS = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0)

function exp_light()
    ps = Params[]; meta = NamedTuple[]
    u = 7.65                                   # predator burst speed, m/s
    for I in LIGHTS, a_ratio in (1.0, 3.16), c_prey in (1.0, 0.5), phi in (0.1, 0.2),
        c_att in (0.0, 0.5), s in 1:2
        Kpred = 1 / a_ratio^2
        R = visrange(0.839^2 * c_prey, c_att, I, Kpred)
        r = visrange(4.50^2, c_att, I, 1.0)
        T = R / u                              # model time unit, s
        push!(ps, Params(L = 15.87 / R, NZ = 5, NP = 200, uz = 1.0, uz_cruise = 0.118,
                         nu = 0.353, nu_cruise = 0.0588, rho = r / R, phi = phi,
                         rc = min(0.63, R) / R, tau_h = 120 / T, tau_z = 2 / T, tau_p = 2 / T,
                         burst_z = 15 / T, rest_z = 2400 / T, burst_p = 15 / T,
                         rest_p = 2400 / T, omega = 2.118, k_strike = 1.464,
                         rest_miss = 1 / T, dt = 0.02 / T, T_burn = 120 / T,
                         T_meas = 1800 / T, sample_every = 10 / T,
                         seed = 9000s + round(Int, 100phi) + round(Int, 10a_ratio) +
                                round(Int, 1000I) + round(Int, 100c_att)))
        push!(meta, (I = I, pupil_ratio = a_ratio, c_prey = c_prey, phi = phi,
                     c_att = c_att, R_m = R, r_prey_m = r))
    end
    rows, _ = run_batch(ps; tag = "light")
    rows = [merge(r, m, (captures_per_h = r.captures / (r.NZ * 1800) * 3600,))
            for (r, m) in zip(rows, meta)]
    save("light", rows)
end

# E7. Sensitivity of the encounter-vs-capture result to modeling choices. Low prey density
# (n = 0.05), where encounters are well defined. Each variant changes one rule relative to the
# baseline: flee rule, movement persistence, capture radius, predator density.
function exp_sensitivity()
    ps = Params[]; meta = NamedTuple[]
    variants = [("baseline", (;)),
                ("flee nearest predator", (evasion = :nearest,)),
                ("short persistence (tau = 1)", (tau_z = 1.0, tau_p = 1.0)),
                ("straight-line search", (tau_z = Inf, tau_p = Inf)),
                ("large capture radius (0.2)", (rc = 0.2,)),
                ("low predator density (5)", (NZ = 5,)),
                ("high predator density (80)", (NZ = 80,))]
    for (name, kw) in variants, nu in (0.5, 0.75), rho in (0.0, 0.5, 1.0, 2.0), s in 1:6
        push!(ps, with(Params(NP = 50, nu = nu, rho = rho, seed = 500s + round(Int, 100nu)); kw...))
        push!(meta, (variant = name,))
    end
    rows, _ = run_batch(ps; tag = "sensitivity")
    save("sensitivity", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E8. Trait screen: one-at-a-time variation of predator and prey traits around a common
# baseline (prey escape speed 0.75, flight radius 1), across eight prey densities, to measure
# each trait's effect on the fitted functional-response parameters.
function exp_traits()
    base = (nu = 0.75, rho = 1.0)
    refuge = (refuge_time = 5.0,)
    sch = (school = true,)
    conf = (confusion = 1.0, confusion_radius = 0.3)
    traits = [
        # reference levels
        ("baseline", "—", "reference", (;)),
        ("blind prey", "—", "reference", (rho = 0.0,)),
        # prey traits
        ("prey escape speed", "0.5", "prey", (nu = 0.5,)),
        ("prey escape speed", "0.9", "prey", (nu = 0.9,)),
        ("prey flight-initiation radius", "0.5", "prey", (rho = 0.5,)),
        ("prey flight-initiation radius", "2", "prey", (rho = 2.0,)),
        ("prey cruise speed", "0.1", "prey", (nu_cruise = 0.1,)),
        ("prey burst endurance", "1", "prey", (burst_p = 1.0, rest_p = 10.0)),
        ("prey burst endurance", "5", "prey", (burst_p = 5.0, rest_p = 10.0)),
        ("prey reaction latency", "0.25", "prey", (react_delay = 0.25,)),
        ("prey reaction latency", "1", "prey", (react_delay = 1.0,)),
        ("protean escape", "0.5", "prey", (protean = 0.5,)),
        ("protean escape", "1.5", "prey", (protean = 1.5,)),
        ("prey flight rule", "nearest", "prey", (evasion = :nearest,)),
        ("refuge (constant number)", "10", "prey", (; refuge_slots = 10, refuge...)),
        ("refuge (constant number)", "50", "prey", (; refuge_slots = 50, refuge...)),
        ("refuge (constant proportion)", "0.25", "prey", (; refuge_frac = 0.25, refuge...)),
        ("refuge (constant proportion)", "0.5", "prey", (; refuge_frac = 0.5, refuge...)),
        ("schooling", "cohesive flight", "prey", sch),
        ("schooling", "solitary flight", "prey", (; sch..., cohesive_flight = false)),
        ("schooling + confusion", "—", "prey", (; sch..., conf...)),
        ("schooling + alarm", "—", "prey", (; sch..., alarm = true)),
        ("schooling + alarm + confusion", "—", "prey", (; sch..., alarm = true, conf...)),
        # predator traits
        ("predator chase endurance", "1", "predator", (burst_z = 1.0, rest_z = 5.0)),
        ("predator chase endurance", "3", "predator", (burst_z = 3.0, rest_z = 5.0)),
        ("strike success", "0.5", "predator", (omega = 1.0, k_strike = 1.0, rest_miss = 1.0)),
        ("strike success", "0.25", "predator", (omega = 3.0, k_strike = 1.0, rest_miss = 1.0)),
        ("predator search persistence", "0.5", "predator", (tau_z = 0.5,)),
        ("predator search persistence", "straight", "predator", (tau_z = Inf,)),
        ("interception pursuit", "—", "predator", (intercept = true,)),
        ("handling time", "0.5", "predator", (tau_h = 0.5,)),
        ("handling time", "10", "predator", (tau_h = 10.0,)),
        ("predator density", "5", "predator", (NZ = 5,)),
        ("predator density", "80", "predator", (NZ = 80,)),
        # environment
        ("planar (2D) space", "sighted", "environment", (dims = 2,)),
        ("planar (2D) space", "blind", "environment", (dims = 2, rho = 0.0)),
    ]
    ps = Params[]; meta = NamedTuple[]
    for (trait, level, group, kw) in traits, np in NP_LEVELS, s in 1:3
        push!(ps, with(Params(NP = np, seed = 3000s + np); base..., kw...))
        push!(meta, (trait = trait, level = level, group = group))
    end
    rows, _ = run_batch(ps; tag = "traits")
    save("traits", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E8b. Corrections to the trait screen: burst endurance only matters when prey cruise more
# slowly than they flee, so it is tested with cruise speed 0.1 against that reference; and
# constant-proportion refuges now use one draw per threat. Constant-number refuges are rerun
# at the same seeds for completeness.
function exp_traits_fix()
    base = (nu = 0.75, rho = 1.0)
    slow = (nu_cruise = 0.1,)
    refuge = (refuge_time = 5.0,)
    traits = [
        ("prey cruise speed", "0.1", "prey", slow),
        ("prey burst endurance", "1", "prey", (; slow..., burst_p = 1.0, rest_p = 10.0)),
        ("prey burst endurance", "5", "prey", (; slow..., burst_p = 5.0, rest_p = 10.0)),
        ("refuge (constant number)", "10", "prey", (; refuge_slots = 10, refuge...)),
        ("refuge (constant number)", "50", "prey", (; refuge_slots = 50, refuge...)),
        ("refuge (constant proportion)", "0.25", "prey", (; refuge_frac = 0.25, refuge...)),
        ("refuge (constant proportion)", "0.5", "prey", (; refuge_frac = 0.5, refuge...)),
    ]
    ps = Params[]; meta = NamedTuple[]
    for (trait, level, group, kw) in traits, np in NP_LEVELS, s in 1:3
        push!(ps, with(Params(NP = np, seed = 3000s + np); base..., kw...))
        push!(meta, (trait = trait, level = level, group = group))
    end
    rows, _ = run_batch(ps; tag = "traits_fix")
    save("traits_fix", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E8c. Alarm propagation with decay: alarms are relayed only within alarm_memory (0.5) of a
# direct sighting, which prevents self-sustaining alarm waves within schools.
function exp_traits_alarm()
    base = (nu = 0.75, rho = 1.0)
    sch = (school = true,)
    conf = (confusion = 1.0, confusion_radius = 0.3)
    traits = [
        ("schooling + alarm", "—", "prey", (; sch..., alarm = true)),
        ("schooling + alarm + confusion", "—", "prey", (; sch..., alarm = true, conf...)),
    ]
    ps = Params[]; meta = NamedTuple[]
    for (trait, level, group, kw) in traits, np in NP_LEVELS, s in 1:3
        push!(ps, with(Params(NP = np, seed = 3000s + np); base..., kw...))
        push!(meta, (trait = trait, level = level, group = group))
    end
    rows, _ = run_batch(ps; tag = "traits_alarm")
    save("traits_alarm", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E8d. Confusion effect with the same 1-unit pause after a missed strike as the strike-success
# trait, so that confused strikes cost the predator time.
function exp_traits_confusion()
    base = (nu = 0.75, rho = 1.0)
    traits = [("schooling + confusion", "miss pause 1", "prey",
               (school = true, confusion = 1.0, confusion_radius = 0.3, rest_miss = 1.0))]
    ps = Params[]; meta = NamedTuple[]
    for (trait, level, group, kw) in traits, np in NP_LEVELS, s in 1:3
        push!(ps, with(Params(NP = np, seed = 3000s + np); base..., kw...))
        push!(meta, (trait = trait, level = level, group = group))
    end
    rows, _ = run_batch(ps; tag = "traits_confusion")
    save("traits_confusion", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E9. Realism traits: turning limits (Howland 1974), satiation (gut capacity and digestion;
# Jeschke et al. 2002), school maneuvers (flash expansion, fountain/optimal-angle escape) and
# selected interactions, one at a time from the trait-screen baseline.
function exp_realism()
    base = (nu = 0.75, rho = 1.0)
    turn = (turn_rz = 0.3, turn_rp = 0.03)
    giveup = (burst_z = 3.0, rest_z = 5.0)
    gut = (gut_cap = 3.0, digest_time = 20.0, T_burn = 100.0)
    sch = (school = true,)
    traits = [
        ("predator turning radius", "0.1", "maneuverability", (turn_rz = 0.1,)),
        ("predator turning radius", "0.3", "maneuverability", (turn_rz = 0.3,)),
        ("turning radii 0.3 / 0.03", "—", "maneuverability", turn),
        ("turning radii + protean escape", "—", "maneuverability", (; turn..., protean = 1.5)),
        ("turning radii + chase give-up", "—", "maneuverability", (; turn..., giveup...)),
        ("optimal-angle escape", "instant turns", "maneuverability", (evasion = :optimal,)),
        ("optimal-angle escape", "turning radii + give-up", "maneuverability",
         (; evasion = :optimal, turn..., giveup...)),
        ("satiation", "—", "satiation", gut),
        ("satiation", "escape speed 0.9", "satiation", (; gut..., nu = 0.9)),
        ("satiation", "blind prey", "satiation", (; gut..., rho = 0.0)),
        ("satiation", "refuge 10", "satiation", (; gut..., refuge_slots = 10, refuge_time = 5.0)),
        ("schooling", "flash expansion", "school maneuvers", (; sch..., flash_radius = 0.3)),
        ("schooling", "fountain", "school maneuvers", (; sch..., evasion = :optimal)),
        ("schooling", "full repertoire", "school maneuvers",
         (; sch..., flash_radius = 0.3, evasion = :optimal, alarm = true)),
        ("schooling", "turning radii", "school maneuvers", (; sch..., turn...)),
        ("schooling", "refuge 10", "school maneuvers", (; sch..., refuge_slots = 10, refuge_time = 5.0)),
    ]
    ps = Params[]; meta = NamedTuple[]
    for (trait, level, group, kw) in traits, np in NP_LEVELS, s in 1:3
        push!(ps, with(Params(NP = np, seed = 3000s + np); base..., kw...))
        push!(meta, (trait = trait, level = level, group = group))
    end
    rows, _ = run_batch(ps; tag = "realism")
    save("realism", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E10. Laboratory-style depletion trials: one predator, prey not replaced, fixed trial length,
# many replicates; fitted with the Rogers random-predator equation and compared with the
# replacement design.
function exp_depletion()
    settings = [
        ("baseline", (;)),
        ("blind prey", (rho = 0.0,)),
        ("refuge (constant number) 10", (refuge_slots = 10, refuge_time = 5.0)),
        ("schooling", (school = true,)),
        ("satiation", (gut_cap = 3.0, digest_time = 20.0)),
    ]
    ps = Params[]; meta = NamedTuple[]
    for (lab, kw) in settings, np in (5, 10, 25, 50, 100, 250, 500, 1000), s in 1:10
        push!(ps, with(Params(NZ = 1, NP = np, nu = 0.75, rho = 1.0, replace_prey = false,
                              T_burn = 0.0, T_meas = 100.0, seed = 9000s + np); kw...))
        push!(meta, (setting = lab,))
    end
    rows, _ = run_batch(ps; tag = "depletion")
    save("depletion", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E11. Group-size-dependent vigilance ("many eyes"): each prey is vigilant (able to detect
# predators) with probability 1/(1 + g·k), k neighbors within 0.4, re-drawn every 1 time unit
# on average; with and without schooling and alarm propagation.
function exp_vigilance()
    base = (nu = 0.75, rho = 1.0)
    traits = [
        ("vigilance (solitary prey)", "g = 2", (vig_g = 2.0,)),
        ("vigilance (solitary prey)", "g = 10", (vig_g = 10.0,)),
        ("vigilance (schooling)", "g = 0.5", (school = true, vig_g = 0.5)),
        ("vigilance (schooling)", "g = 0.5 + alarm", (school = true, vig_g = 0.5, alarm = true)),
    ]
    ps = Params[]; meta = NamedTuple[]
    for (trait, level, kw) in traits, np in NP_LEVELS, s in 1:3
        push!(ps, with(Params(NP = np, seed = 3000s + np); base..., kw...))
        push!(meta, (trait = trait, level = level, group = "vigilance"))
    end
    rows, _ = run_batch(ps; tag = "vigilance")
    save("vigilance", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E12. Ten replicates of the headline settings (new seeds) for bootstrap confidence intervals.
function exp_replicates()
    base = (nu = 0.75, rho = 1.0)
    traits = [
        ("baseline", "—", (;)),
        ("blind prey", "—", (rho = 0.0,)),
        ("prey flight-initiation radius", "2", (rho = 2.0,)),
        ("refuge (constant number)", "10", (refuge_slots = 10, refuge_time = 5.0)),
        ("refuge (constant number)", "50", (refuge_slots = 50, refuge_time = 5.0)),
        ("refuge (constant proportion)", "0.5", (refuge_frac = 0.5, refuge_time = 5.0)),
        ("schooling", "cohesive flight", (school = true,)),
        ("schooling + confusion", "miss pause 1",
         (school = true, confusion = 1.0, confusion_radius = 0.3, rest_miss = 1.0)),
        ("strike success", "0.25", (omega = 3.0, k_strike = 1.0, rest_miss = 1.0)),
        ("predator chase endurance", "1", (burst_z = 1.0, rest_z = 5.0)),
        ("satiation", "—", (gut_cap = 3.0, digest_time = 20.0, T_burn = 100.0)),
    ]
    ps = Params[]; meta = NamedTuple[]
    for (trait, level, kw) in traits, np in NP_LEVELS, s in 1:10
        push!(ps, with(Params(NP = np, seed = 50_000 + 1000s + np); base..., kw...))
        push!(meta, (trait = trait, level = level))
    end
    rows, _ = run_batch(ps; tag = "replicates")
    save("replicates", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E13. Two prey types and predator switching (search image): diet composition across the
# proportion of type 1, and the functional response for type 1 at fixed type-2 density.
function exp_switching()
    base = (nu = 0.75, rho = 1.0)
    ps = Params[]; meta = NamedTuple[]
    for simg in (1.0, 0.5), f1 in (0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95), s in 1:5
        push!(ps, with(Params(NP = 500, frac_type2 = 1 - f1, search_image = simg,
                              seed = 11_000s + round(Int, 100 * f1)); base...))
        push!(meta, (design = "diet", search_image = simg, n1 = round(Int, 500 * f1), n2 = 500 - round(Int, 500 * f1)))
    end
    for simg in (1.0, 0.5), n1 in (10, 25, 50, 100, 250, 500, 1000), s in 1:5
        np = n1 + 250
        push!(ps, with(Params(NP = np, frac_type2 = 250 / np, search_image = simg,
                              seed = 12_000s + n1); base...))
        push!(meta, (design = "fr", search_image = simg, n1 = n1, n2 = 250))
    end
    rows, _ = run_batch(ps; tag = "switching")
    save("switching", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E14. Fishing gear and prey response: stationary (passive: traps, hooks, gillnets) and towed
# (active: trawls) collectors that do not pursue, with prey that ignore, avoid or are attracted
# to the gear (bait, light, fish-aggregating devices) within a response distance rho.
function exp_gear_response()
    ps = Params[]; meta = NamedTuple[]
    for mode in (:passive, :active), (resp, rho, ev) in (("none", 0.0, :none),
            ("avoid", 0.5, :nearest), ("avoid", 1.0, :nearest),
            ("attract", 0.5, :attract), ("attract", 1.0, :attract)),
        nu in (0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5), s in REPS
        uz = mode === :passive ? 0.0 : 1.0
        push!(ps, Params(NZ = 10, NP = 250, uz = uz, tau_z = Inf, nu = nu, tau_p = 5.0,
                         rho = rho, rc = 0.25, tau_h = 0.0, pursuit = false,
                         evasion = ev, seed = 10s))
        push!(meta, (mode = String(mode), response = resp))
    end
    rows, _ = run_batch(ps; tag = "gear_response")
    save("gear_response", [merge(r, m) for (r, m) in zip(rows, meta)])
end


# E15. Pattern check against Landeau & Terborgh (1986): one predator attacking a school of
# 1–15 prey in a small arena, with or without the confusion effect (and a 1-unit pause after
# a missed strike). Per-strike success and captures per time unit are compared across school
# sizes.
function exp_school_size()
    ps = Params[]; meta = NamedTuple[]
    for (lab, kw) in (("no confusion", (;)),
                      ("confusion", (confusion = 1.0, confusion_radius = 0.3)),
                      ("confusion, miss pause 1", (confusion = 1.0, confusion_radius = 0.3, rest_miss = 1.0))),
        np in (1, 2, 4, 8, 15), s in 1:6
        push!(ps, with(Params(L = 4.0, NZ = 1, NP = np, nu = 0.75, rho = 1.0, school = np > 1,
                              T_burn = 20.0, T_meas = 2000.0, seed = 11_000s + np); kw...))
        push!(meta, (setting = lab,))
    end
    rows, _ = run_batch(ps; tag = "school_size")
    save("school_size", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E16. Mackerel–clupeid pair with digestion (E5 parameters plus satiation). Daily rations of
# 5.8–14.2% of body mass (Nakatsuka et al. 2010) for a 7.3 kg predator eating 34 g prey
# (W = 0.01 L³, Froese 2006) give 12.5–30.7 prey per day, i.e. digestion times of 2,814–6,912 s
# per prey (25,676–63,066 time units of 0.1096 s). Gut capacity 5 prey. Runs cover 10 h.
function exp_fish_gut()
    ps = Params[]; meta = NamedTuple[]
    L = 15.0
    for (ration, dig) in (("low ration", 63066.0), ("high ration", 25676.0)),
        phi in (0.1, 0.15, 0.2), nR3 in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3), s in 1:2
        np = max(2, round(Int, nR3 * L^3))
        push!(ps, Params(L = L, NZ = 10, NP = np, uz = 1.0, uz_cruise = 0.118,
                         nu = 0.353, nu_cruise = 0.0588, rho = 5.367, phi = phi,
                         rc = 0.751, tau_h = 1094.8, tau_z = 20.0, tau_p = 20.0,
                         burst_z = 136.8, rest_z = 21896.0, burst_p = 136.8, rest_p = 21896.0,
                         omega = 2.118, k_strike = 1.464, rest_miss = 9.12,
                         gut_cap = 5.0, digest_time = dig,
                         dt = 0.1, T_burn = 20000.0, T_meas = 328_500.0, sample_every = 500.0,
                         seed = 12_000s + np + round(Int, 100phi)))
        push!(meta, (ration = ration,))
    end
    rows, _ = run_batch(ps; tag = "fish_gut")
    save("fish_gut", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E17. Sensitivity of the mackerel–clupeid pair to the assumed pause after a missed strike
# (0, 1 s = 9.12 units, 5 s = 45.6 units), with per-strike success 0.25.
function exp_fish_pause()
    ps = Params[]; meta = NamedTuple[]
    L = 15.0
    for pause in (0.0, 9.12, 45.6), phi in (0.1, 0.15), nR3 in (0.003, 0.03, 0.3), s in 1:2
        np = max(2, round(Int, nR3 * L^3))
        push!(ps, Params(L = L, NZ = 10, NP = np, uz = 1.0, uz_cruise = 0.118,
                         nu = 0.353, nu_cruise = 0.0588, rho = 5.367, phi = phi,
                         rc = 0.751, tau_h = 1094.8, tau_z = 20.0, tau_p = 20.0,
                         burst_z = 136.8, rest_z = 21896.0, burst_p = 136.8, rest_p = 21896.0,
                         omega = 2.118, k_strike = 1.464, rest_miss = pause,
                         dt = 0.1, T_burn = 2000.0, T_meas = 30000.0, sample_every = 20.0,
                         seed = 13_000s + np + round(Int, 100phi)))
        push!(meta, (pause_s = pause * 0.1096,))
    end
    rows, _ = run_batch(ps; tag = "fish_pause")
    save("fish_pause", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E18. Rerun of every satiation setting after the fix that stops full predators from capturing
# prey they contact (same seeds as E9, E10 and E12). Rows replace the satiation rows in
# realism.csv, depletion.csv and replicates.csv (analysis/splice_satiation.py).
function exp_satiation_rerun()
    base = (nu = 0.75, rho = 1.0)
    gut = (gut_cap = 3.0, digest_time = 20.0, T_burn = 100.0)
    traits = [("satiation", "—", "satiation", gut),
              ("satiation", "escape speed 0.9", "satiation", (; gut..., nu = 0.9)),
              ("satiation", "blind prey", "satiation", (; gut..., rho = 0.0)),
              ("satiation", "refuge 10", "satiation", (; gut..., refuge_slots = 10, refuge_time = 5.0))]
    ps = Params[]; meta = NamedTuple[]
    for (trait, level, group, kw) in traits, np in NP_LEVELS, s in 1:3
        push!(ps, with(Params(NP = np, seed = 3000s + np); base..., kw...))
        push!(meta, (trait = trait, level = level, group = group))
    end
    rows, _ = run_batch(ps; tag = "realism_gut")
    save("realism_gut", [merge(r, m) for (r, m) in zip(rows, meta)])
    ps = Params[]; meta = NamedTuple[]
    for np in NP_LEVELS, s in 1:10
        push!(ps, with(Params(NP = np, seed = 50_000 + 1000s + np); base..., gut...))
        push!(meta, (trait = "satiation", level = "—"))
    end
    rows, _ = run_batch(ps; tag = "replicates_gut")
    save("replicates_gut", [merge(r, m) for (r, m) in zip(rows, meta)])
    ps = Params[]; meta = NamedTuple[]
    for np in (5, 10, 25, 50, 100, 250, 500, 1000), s in 1:10
        push!(ps, with(Params(NZ = 1, NP = np, nu = 0.75, rho = 1.0, replace_prey = false,
                              T_burn = 0.0, T_meas = 100.0, seed = 9000s + np);
                       gut_cap = 3.0, digest_time = 20.0))
        push!(meta, (setting = "satiation",))
    end
    rows, _ = run_batch(ps; tag = "depletion_gut")
    save("depletion_gut", [merge(r, m) for (r, m) in zip(rows, meta)])
end

# E21. Fishing gear across stock abundance (catchability and hyperstability). Collectors that do
# not pursue act as a towed trawl (speed 1, straight tows) or as stationary gear (hooks, traps or
# gillnets), with or without saturation (a hook or trap that holds a fish is unavailable for
# tau_h). Fish ignore the gear (night, turbid water or no detection) or school without reacting to
# it. Fish facing a trawl may also avoid it (detection at 1 R, a 0.5 reaction delay and 5 units
# of escape swimming before 20 units of fatigue, as when fish swim ahead of a net and tire), avoid
# it while schooling with alarm propagation, or avoid it and hide in structure the trawl cannot
# fish. Fish near stationary gear may be attracted to bait, alone or while schooling. Stationary
# gear avoidance is omitted because perfect detection makes it absolute (Fig. 7). Prey numbers span
# 40-fold, so catch per unit effort can be regressed on abundance: CPUE = q N^beta, beta < 1 is
# hyperstability.
const FISH_NP = [25, 50, 100, 250, 500, 1000]
const FISH_BEH = Dict("trawl" => ["unaware", "school", "avoid", "avoid + school", "avoid + refuge"],
                      "stationary" => ["unaware", "school", "attracted (bait)", "attracted + school"],
                      "stationary, saturating" => ["unaware", "school", "attracted (bait)", "attracted + school"])
function fishing_params(gear, behavior, dims, NP, s)
    L = dims == 3 ? 10.0 : 30.0
    n = NP / L^dims
    towed = gear == "trawl"
    NZ = towed ? 5 : 20
    uz = towed ? 1.0 : 0.0
    w = EncounterABM.gs_mean_speed(uz, 0.25)
    lam0 = (dims == 3 ? π * 0.25^2 : 2 * 0.25) * w * n
    Tm = clamp(400 / (NZ * lam0), 200.0, 3000.0)
    p = Params(L = L, NZ = NZ, NP = NP, dims = dims, uz = uz, tau_z = Inf, nu = 0.5,
               nu_cruise = 0.25, tau_p = 5.0, rho = 0.0, rc = 0.25,
               tau_h = gear == "stationary, saturating" ? 20.0 : 0.0, pursuit = false,
               evasion = :none, dt = 0.025, T_burn = 20.0, T_meas = Tm, sample_every = 5.0,
               seed = 21_000 + 100s + NP)
    sch = (school = true, alarm = true)
    behavior == "unaware" && return p
    behavior == "school" && return with(p; sch...)
    behavior == "attracted (bait)" && return with(p; rho = 1.0, evasion = :attract)
    behavior == "attracted + school" && return with(p; rho = 1.0, evasion = :attract, sch...)
    p = with(p; rho = 1.0, evasion = :nearest, react_delay = 0.5, burst_p = 5.0, rest_p = 20.0)
    behavior == "avoid + school" && return with(p; sch...)
    behavior == "avoid + refuge" && return with(p; refuge_frac = 0.5, refuge_time = 10.0)
    return p
end
function exp_fishing()
    ps = Params[]; meta = NamedTuple[]
    for gear in ("trawl", "stationary", "stationary, saturating"), dims in (3, 2), NP in FISH_NP, s in 1:3,
        b in FISH_BEH[gear]
        push!(ps, fishing_params(gear, b, dims, NP, s))
        push!(meta, (gear = gear, behavior = b, rep = s))
    end
    # longest runs first so threads finish together
    o = sortperm([p.NP * (p.school ? 10 : 1) for p in ps]; rev = true)
    rows, _ = run_batch(ps[o]; tag = "fishing")
    save("fishing", [merge(r, m) for (r, m) in zip(rows, meta[o])])
end

# E22. Predator crowding. Chase success falls in a smaller arena because predators and prey
# are packed together. Four designs separate the causes: arena size with fixed numbers (as in
# the simulator), predator number alone, prey number alone, and arena size at fixed densities.
const CROWD_BEH = [
    ("unaware", (rho = 0.0, nu = 0.5)),
    ("flight", (rho = 1.0, nu = 0.75)),
    ("flight, predator gives up", (rho = 1.0, nu = 0.75, burst_z = 3.0, rest_z = 5.0)),
    ("flight + school", (rho = 1.0, nu = 0.75, school = true, alarm = true)),
    ("flight + refuge", (rho = 1.0, nu = 0.75, refuge_frac = 0.5, refuge_time = 5.0)),
]
function exp_crowding()
    designs = NamedTuple[]
    for L in (4.0, 5.0, 6.0, 8.0, 10.0, 14.0, 20.0)
        push!(designs, (design = "arena, fixed numbers", L = L, NZ = 20, NP = 100))
    end
    for nz in (1, 2, 5, 10, 20, 40, 80)
        push!(designs, (design = "predator number", L = 10.0, NZ = nz, NP = 100))
    end
    for np in (25, 50, 100, 250, 500, 1000)
        push!(designs, (design = "prey number", L = 10.0, NZ = 20, NP = np))
    end
    for L in (5.0, 6.0, 8.0, 10.0, 14.0)    # 20 predators and 100 prey per 1000 R^3
        push!(designs, (design = "arena, fixed densities", L = L, NZ = max(1, round(Int, 0.02L^3)),
                        NP = max(2, round(Int, 0.1L^3))))
    end
    ps = Params[]; meta = NamedTuple[]
    for (k, d) in enumerate(designs), (b, kw) in CROWD_BEH, s in 1:3
        push!(ps, with(Params(L = d.L, NZ = d.NZ, NP = d.NP, seed = 22_000 + 100k + s); kw...))
        push!(meta, (design = d.design, behavior = b, rep = s))
    end
    o = sortperm([p.NZ * p.NP * (p.school ? 10 : 1) for p in ps]; rev = true)
    rows, _ = run_batch(ps[o]; tag = "crowding")
    save("crowding", [merge(r, m) for (r, m) in zip(rows, meta[o])])
end

const EXPERIMENTS = Dict("satiation_rerun" => exp_satiation_rerun, "fish_pause" => exp_fish_pause, "school_size" => exp_school_size, "fish_gut" => exp_fish_gut, "gear_response" => exp_gear_response, "fishing" => exp_fishing, "crowding" => exp_crowding, "depletion" => exp_depletion, "vigilance" => exp_vigilance,
                         "replicates" => exp_replicates, "switching" => exp_switching, "realism" => exp_realism, "traits_confusion" => exp_traits_confusion, "traits_alarm" => exp_traits_alarm, "traits_fix" => exp_traits_fix, "traits" => exp_traits, "sensitivity" => exp_sensitivity, "fish" => exp_fish, "light" => exp_light,"validation" => exp_validation, "timestep" => exp_timestep,
                         "factorial" => exp_factorial, "predators" => exp_predators,
                         "gear" => exp_gear)

names = isempty(ARGS) ? ["validation", "timestep", "factorial", "predators", "gear"] : ARGS
println("threads: ", nthreads())
for n in names
    t = @elapsed EXPERIMENTS[n]()
    @printf("%s finished in %.1f s\n", n, t)
end
