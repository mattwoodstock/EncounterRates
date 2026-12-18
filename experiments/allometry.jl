# E19. Allometric and thermal scaling of the functional response for fish predators and prey.
#
#   julia -t auto --project=EncounterABM experiments/allometry.jl [ndraws]
#
# Each Monte Carlo draw takes a predator–prey species pair, body sizes, masses, caudal-fin
# aspect ratios and water temperature from data/fishlife_pairs.csv (species-level FishLife
# predictions; see analysis/fishlife_pairs.py), plus residual variation in every other trait. Published fish allometries (below) turn
# the draw into dimensional traits, which are then scaled to model units (length R = predator
# detection distance, time R/U_burst,pred). The same draw is run with four prey behavior classes
# (unaware, flight, flight + schooling, flight + refuge) in 3D (pelagic) and 2D (benthic) space.
#
# Each run measures the behavioral components of Eq. 1 at low prey density: the encounter rate
# per unit search time λ, the capture probability per pursuit p and the pursuit duration t_p.
# Eq. 2 then gives the attack rate a = λp/n and handling time h = τ_h + t_p/p, which are
# converted back to SI units. This avoids simulating to saturation at real handling times,
# which can be 10⁵–10⁶ model time units; E20 checks the shortcut against full functional
# responses.
#
# Trait relationships (L in m, M in g, T in °C, T0 = 15 °C, k = Boltzmann constant in eV/K).
# Coefficients marked [fit] are read from data/trait_fits.csv (analysis/trait_database.py).
#   species, sizes      documented fish–fish diet link (FishBase), life-stage size ranges,
#   and temperature     predator:prey length ratio 1.5–50, T = predator habitat T + N(0, 2 °C)
#   mass                M = W∞ (L/L∞)³ with species-level W∞ and L∞ (FishLife)
#   burst speed         log10 U = b0 + b1 log10 L + ε  [fit, FishBase speed records, burst]
#   cruise speed        min(U_opt L, U_sustained), U_opt = 1/(b ln 10) body lengths per second
#                       minimizes the cost of transport of the metabolic fit MR = SMR·10^(bU)
#                       [fit, FishBase oxygen]; log10 U_sustained = c0 + c1 log10 L + ε [fit];
#                       as a fraction of burst speed, clipped to 0.02–0.6
#   thermal response     A(E) = exp(E (1/kT0 − 1/kT)), E lognormal, median 0.55 eV, mean 0.66 eV,
#                        drawn independently for predator, prey and handling/digestion
#                        (Dell et al. 2011; asymmetries: Dell et al. 2014)
#   detection distance   r = κ L_target, κ lognormal (median 5.6, SD 0.2 log10), r ≤ 30 L_observer
#                        (SwimmingIndividuals visual model, Woodstock et al. 2026; Aksnes &
#                        Giske 1993); κ = 5.6 gives 0.84 m for a 0.15 m clupeid
#   flight initiation    φ ~ logU(0.1, 0.5) of prey detection distance
#   strike distance      min(0.7 L_pred, R)                          Porter & Motta 2004
#   turning radius       r_t = c_t L, c_t lognormal (median 0.1, SD 0.15 log10)  Domenici 2001
#   strike success       p_s = 1/(1 + Ω^1.464), Ω = ν r_t,pred / r_t,prey     (model rule)
#   burst endurance      15 s, recovery 40 min, temperature-independent      Beamish 1978;
#                        Jain et al. 1998; Kieffer et al. 1994
#   heading persistence  2 body lengths at cruise speed (assumed)
#   handling time        log10 τ_h = 2.724 − 0.681 log10 M_pred + 0.637 log10 M_prey + ε(0, 0.3),
#                        × A(E_h)⁻¹                                  FoRAGE V6 fish predators
#   ration cap          C = (Q/B)/365 · W∞ (M/W∞)^g g/day, log10 Q/B = q0 + q1 log10 W∞
#                       + q2 (1/kT0 − 1/kT) + ε  [fit, FishBase Q/B of fish-eating species];
#                       g = gill-area mass exponent [fit, FishBase gill areas];
#                       τ_d = 86 400 M_prey / C s per prey
#   miss pause           ~ U(0.5, 2) s (assumed)
#   school zones         repulsion 1, orientation 3, attraction 8 prey lengths; confusion
#                        radius 2 prey lengths (nearest-neighbor distance ≈ 1 BL, Pitcher &
#                        Parrish 1993)
#   refuge               constant proportion 0.5, hide 10 s (assumed)

using EncounterABM
using Printf, Random, Base.Threads, Statistics

const OUT = joinpath(@__DIR__, "..", "results")
const KB = 8.617e-5
const T0 = 15.0

arrh(E, T) = exp(E * (1 / (KB * (T0 + 273.15)) - 1 / (KB * (T + 273.15))))
invkT(T) = 1 / (KB * (T0 + 273.15)) - 1 / (KB * (T + 273.15))
lognorm(rng, med, sd10) = med * 10^(sd10 * randn(rng))
logunif(rng, lo, hi) = exp(log(lo) + rand(rng) * (log(hi) - log(lo)))

"Read a CSV written by analysis/trait_database.py (numbers parsed, other fields kept as text)."
function read_table(path)
    lines = readlines(path)
    hdr = Tuple(Symbol.(split(lines[1], ',')))
    cell(x) = (v = tryparse(Float64, x); v === nothing ? String(x) : v)
    return [NamedTuple{hdr}(Tuple(cell.(split(l, ',')))) for l in lines[2:end]]
end

const DATA = joinpath(@__DIR__, "..", "data")
read_pairs() = read_table(joinpath(DATA, "trait_pairs.csv"))
"Fitted coefficients, keyed by (trait, term) => (estimate, residual SD)."
fits() = Dict((r.trait, r.term) => (r.estimate, r.resid_sd)
              for r in read_table(joinpath(DATA, "trait_fits.csv")))

"Draw the traits of one predator–prey pair (dimensional, SI units). Species, body sizes,
masses and water temperature come from a documented trophic link (data/trait_pairs.csv);
swimming speeds and consumption follow allometries fitted to FishBase records
(data/trait_fits.csv); the rest are drawn from the distributions listed above."
function draw_traits(rng, id, pr, F)
    Lz, Lp, ratio, T = pr.Lz, pr.Lp, pr.ratio, pr.T
    Eae = 0.604                                           # σ of ln E: mean/median = 0.66/0.55
    drawE() = clamp(0.55 * exp(Eae * randn(rng)), 0.05, 2.0)
    Ez, Ep, Eh = drawE(), drawE(), drawE()
    speed(L, k) = 10^(F[(k, "Intercept")][1] + F[(k, "lL")][1] * log10(L) + F[(k, "lL")][2] * randn(rng))
    Uz = speed(Lz, "burst_speed") * arrh(Ez, T)
    Up = speed(Lp, "burst_speed") * arrh(Ep, T)
    # search speed: the cost-of-transport optimum of the metabolic fit, U_opt = 1/(b ln 10)
    # body lengths per second, unless the maximum sustained speed is lower
    Uopt = 1 / (F[("MR_speed", "U")][1] * log(10))
    cruise(L, E) = min(Uopt * L, speed(L, "sustained_speed") * arrh(E, T))
    cz = clamp(cruise(Lz, Ez) / Uz, 0.02, 0.6)
    cp = clamp(cruise(Lp, Ep) / Up, 0.02, 0.6)
    κz, κp = lognorm(rng, 5.6, 0.2), lognorm(rng, 5.6, 0.2)
    R = min(κz * Lp, 30Lz)                                # predator detects prey
    rp = min(κp * Lz, 30Lp)                               # prey detects predator
    ctz, ctp = lognorm(rng, 0.1, 0.15), lognorm(rng, 0.1, 0.15)
    Mz, Mp = pr.Mz, pr.Mp
    τh = 10^(2.724 - 0.681log10(Mz) + 0.637log10(Mp) + 0.3randn(rng)) / arrh(Eh, T)
    # ration: population Q/B of fish-eating species at the predator's W∞ and T, spread over
    # sizes with the gill-area exponent (supply-limited intake), g/day
    qb = F[("QB", "Intercept_nekton")]
    QB = 10^(qb[1] + F[("QB", "lW")][1] * log10(pr.Winf_z) + F[("QB", "invkT")][1] * invkT(T) +
             qb[2] * randn(rng))
    Cmax = QB / 365 * pr.Winf_z * (Mz / pr.Winf_z)^F[("gill_area", "lM")][1]
    τd = 86400 * Mp / Cmax
    return (draw = id, pred_species = pr.pred_species, prey_species = pr.prey_species,
            pelagic_z = pr.pelagic_z, zone_z = pr.zone_z, Lz = Lz, Lp = Lp, ratio = ratio, Mz = Mz, Mp = Mp, T = T,
            invkT = invkT(T), Ez = Ez, Ep = Ep, Eh = Eh, Uz = Uz, Up = Up,
            cz = cz, cp = cp, R = R, rp = rp, phi = logunif(rng, 0.1, 0.5),
            ctz = ctz, ctp = ctp, tau_h_s = τh, Cmax_g_day = Cmax, QB = QB, tau_d_s = τd,
            miss_s = 0.5 + 1.5rand(rng))
end

const BEHAVIORS = ("unaware", "flight", "flight + school", "flight + refuge")

"Model parameters for one draw, behavior class and dimensionality."
function to_params(tr, behavior, dims, seed)
    R, Tu = tr.R, tr.R / tr.Uz                            # length and time units
    nu = tr.Up / tr.Uz
    n = dims == 3 ? 0.05 : 0.2
    L = 10.0; NZ = 20
    NP = max(4, round(Int, n * L^dims))
    nucr = tr.cp * nu; uzc = tr.cz
    # expected encounter rate of searching predators, to set the run length
    w = EncounterABM.gs_mean_speed(uzc, nucr)
    lam0 = dims == 3 ? π * w * n : 2 * w * n
    Tmeas = clamp(800 / (NZ * lam0), 300.0, 40_000.0)
    s(x) = x / Tu
    base = (L = L, NZ = NZ, NP = NP, dims = dims, uz = 1.0, uz_cruise = uzc, nu = nu,
            nu_cruise = nucr, rho = 0.0, phi = 1.0, rc = min(0.7tr.Lz, R) / R,
            tau_h = 2.0, tau_z = s(2tr.Lz / (tr.cz * tr.Uz)), tau_p = s(2tr.Lp / (tr.cp * tr.Up)),
            burst_z = s(15.0), rest_z = s(2400.0), burst_p = s(15.0), rest_p = s(2400.0),
            omega = nu * tr.ctz * tr.Lz / (tr.ctp * tr.Lp), k_strike = 1.464,
            rest_miss = s(tr.miss_s), turn_rz = tr.ctz * tr.Lz / R, turn_rp = tr.ctp * tr.Lp / R,
            dt = 0.05, T_burn = 50.0, T_meas = Tmeas, sample_every = 5.0, seed = seed)
    p = Params(; base...)
    behavior == "unaware" && return p
    p = with(p; rho = tr.rp / R, phi = tr.phi)
    if behavior == "flight + school"
        lp = tr.Lp / R
        p = with(p; school = true, r_rep = lp, r_ori = 3lp, r_att = 8lp,
                 confusion = 1.0, confusion_radius = 2lp)
    elseif behavior == "flight + refuge"
        p = with(p; refuge_frac = 0.5, refuge_time = s(10.0))
    end
    return p
end

function main(ndraws)
    rng = Xoshiro(19_000)
    pairs = read_pairs()
    F = fits()
    draws = [draw_traits(rng, k, pairs[k], F) for k in 1:ndraws]
    jobs = [(tr, b, d) for tr in draws, b in BEHAVIORS, d in (3, 2)]
    jobs = vec(jobs)
    rows = Vector{Any}(undef, length(jobs))
    done = Atomic{Int}(0); t0 = time()
    # hand out one run at a time (`@threads :dynamic` can split the list into nthreads() blocks)
    ch = Channel{Int}(length(jobs)); foreach(k -> put!(ch, k), eachindex(jobs)); close(ch)
    @sync for _ in 1:nthreads(); Threads.@spawn for k in ch
        tr, b, d = jobs[k]
        p = to_params(tr, b, d, 19_000 + tr.draw)
        res = simulate(p)
        r = summary_row(res)
        Tu = tr.R / tr.Uz
        unitV = d == 3 ? tr.R^3 : tr.R^2
        a_nd = r.lambda * r.p_capture / r.n
        h_beh = r.t_pursuit / r.p_capture * Tu               # s
        rows[k] = merge(tr, (behavior = b, dims = d, nu = p.nu, rho = p.rho, rc = p.rc,
            omega = p.omega, p_strike = strike_success(p), T_unit_s = Tu, n_nd = r.n,
            n_SI = r.n / unitV, episodes = r.episodes, successes = r.successes, captures = r.captures,
            T_search_nd = r.frac_search * r.NZ * r.T_meas, T_meas = r.T_meas,
            lambda = r.lambda, p_capture = r.p_capture, t_pursuit = r.t_pursuit,
            active_episodes = r.active_episodes, active_successes = r.active_successes,
            p_capture_active = r.p_capture_active, giveups = r.giveups,
            a_nd = a_nd, a_SI = a_nd * unitV / Tu, h_behav_s = h_beh,
            h_s = tr.tau_h_s + h_beh, frac_fleeing = r.prey_frac_fleeing))
        c = atomic_add!(done, 1) + 1
        c % max(1, length(jobs) ÷ 20) == 0 &&
            @printf("  [allometry] %d/%d runs (%.0f s)\n", c, length(jobs), time() - t0)
    end; end
    write_csv(joinpath(OUT, "allometry.csv"), rows)
    println("wrote results/allometry.csv ($(length(rows)) runs)")
end

# E20. Check of the component shortcut: full functional responses (real handling time, prey
# replaced, eight densities spanning a·h·n = 0.1–10) for draws listed in
# results/allometry_validation_plan.csv (columns draw, dims, behavior, a_nd, h_nd), chosen by
# analysis/allometry.py. Fitted a and h are compared with the Eq. 2 values from E19.
function validate(ndraws)
    rng = Xoshiro(19_000)
    pairs = read_pairs()
    F = fits()
    draws = [draw_traits(rng, k, pairs[k], F) for k in 1:ndraws]
    lines = readlines(joinpath(OUT, "allometry_validation_plan.csv"))
    hdr = split(lines[1], ",")
    col(x) = findfirst(==(x), hdr)
    jobs = Tuple{Any,Int,String,Float64,Int}[]
    for ln in lines[2:end]
        f = split(ln, ",")
        id = parse(Int, f[col("draw")]); d = parse(Int, f[col("dims")]); b = String(f[col("behavior")])
        ah = parse(Float64, f[col("a_nd")]) * parse(Float64, f[col("h_nd")])
        for c in (0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 7.0, 10.0)
            push!(jobs, (draws[id], d, b, c / ah, 0))
        end
    end
    rows = Vector{Any}(undef, length(jobs))
    done = Atomic{Int}(0); t0 = time()
    @threads :dynamic for k in eachindex(jobs)
        tr, d, b, n, _ = jobs[k]
        p0 = to_params(tr, b, d, 20_000 + tr.draw)
        Tu = tr.R / tr.Uz
        τh = tr.tau_h_s / Tu
        NZ = 10
        L = clamp((2000 / n)^(1 / d), 4.0, 10.0)            # at most 2000 prey
        NP = max(2, round(Int, n * L^d))
        Tm = clamp(60 * (τh + 20), 500.0, 60_000.0)          # about 60 captures at saturation
        p = with(p0; NZ = NZ, NP = NP, L = L, tau_h = τh, dt = 0.1, T_burn = min(2τh + 50, 5000.0),
                 T_meas = Tm, sample_every = 50.0)
        r = summary_row(simulate(p))
        rows[k] = (draw = tr.draw, dims = d, behavior = b, n = r.n, NP = NP, L = L,
                   tau_h_nd = τh, T_meas = Tm, captures = r.captures, f = r.f, NZ = NZ)
        c = atomic_add!(done, 1) + 1
        c % max(1, length(jobs) ÷ 20) == 0 &&
            @printf("  [validation] %d/%d runs (%.0f s)\n", c, length(jobs), time() - t0)
    end
    write_csv(joinpath(OUT, "allometry_validation.csv"), rows)
    println("wrote results/allometry_validation.csv ($(length(rows)) runs)")
end

if abspath(PROGRAM_FILE) == @__FILE__
    if !isempty(ARGS) && ARGS[1] == "validate"
        validate(parse(Int, ARGS[2]))
    else
        main(isempty(ARGS) ? 300 : parse(Int, ARGS[1]))
    end
end
