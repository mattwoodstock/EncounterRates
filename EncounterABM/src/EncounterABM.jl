"""
    EncounterABM

A minimal, dependency-free individual-based model of predator–prey encounters in a
three-dimensional periodic domain, built to ask how prey behaviour (escape speed and
detection range) changes the parameters of the emergent functional response.

All quantities are non-dimensional:

* length unit  = predator detection (perception) radius `R` (default 1)
* time unit    = `R / v₀`, where v₀ is the reference predator speed (default `uz = 1`)

Core algorithmic choices (see docs/framework_review.md for the rationale):

1. Synchronous update: every agent chooses a heading from the state at time t, then all
   agents move.
2. Constant-speed kinematics: headings are unit vectors, so speeds are exact.
3. Continuous-time ("swept-sphere") capture detection: a capture occurs if the
   predator–prey separation falls below the capture radius at any instant within the
   step, assuming straight-line motion. Encounter counts therefore converge as Δt → 0
   and do not depend on the step length the way endpoint checks do.
4. Minimum-image periodic geometry everywhere (perception, pursuit, evasion, capture).
5. Event logging of pursuit episodes, which decomposes the functional response into
   detection rate λ, capture probability p, and pursuit time t̄ₚ.
"""
module EncounterABM

using Random, Statistics, LinearAlgebra, Printf

export Params, Result, simulate, summary_row, write_csv,
       gs_mean_speed, gs_kernel, holling_from_components, type2

# ----------------------------------------------------------------------------
# Parameters
# ----------------------------------------------------------------------------

"""
    Params(; kwargs...)

Non-dimensional model parameters. Predators double as fishing gear: a passive gear is a
predator with `uz = 0, pursuit = false, tau_h = 0`; an active (towed) gear is a predator
with `uz > 0, tau_z = Inf, pursuit = false, tau_h = 0` and a large capture radius.
"""
Base.@kwdef struct Params
    L::Float64 = 10.0          # side of periodic cube (units of R)
    NZ::Int = 20               # number of predators (or gear units)
    NP::Int = 100              # number of prey (held constant; captured prey respawn)
    uz::Float64 = 1.0          # predator speed (search and pursuit)
    tau_z::Float64 = 5.0       # predator persistence time while searching (Inf = straight)
    nu::Float64 = 0.5          # prey escape speed (relative to reference predator speed)
    nu_cruise::Float64 = -1.0  # prey cruising speed when not threatened (<0 ⇒ = nu)
    tau_p::Float64 = 5.0       # prey persistence time while cruising
    R::Float64 = 1.0           # predator detection radius
    rho::Float64 = 1.0         # prey detection radius, as a multiple of R (0 = blind)
    rc::Float64 = 0.05         # capture radius
    tau_h::Float64 = 2.0       # handling time (predator immobile, cannot capture)
    pursuit::Bool = true       # predators chase the nearest detected prey
    evasion::Symbol = :weighted # :none | :nearest | :weighted (inverse-square risk)
    swept::Bool = true         # continuous-time capture test (false = endpoint test)
    fear_handling::Bool = true # prey flee handling predators too
    dt::Float64 = 0.025
    T_burn::Float64 = 20.0
    T_meas::Float64 = 200.0
    sample_every::Float64 = 1.0
    gr_rmax::Float64 = 3.0
    gr_nbins::Int = 30
    seed::Int = 1
    # --- swimming physiology (defaults reproduce the single-speed model) ----------
    uz_cruise::Float64 = -1.0  # predator search speed (<0 ⇒ uz); uz is the burst/pursuit speed
    burst_z::Float64 = Inf     # max continuous pursuit (burst) time before the predator gives up
    rest_z::Float64 = 0.0      # recovery after giving up: predator cannot pursue, cruises
    burst_p::Float64 = Inf     # max continuous flight at escape speed nu
    rest_p::Float64 = 0.0      # prey recovery: may only flee at cruise speed
    phi::Float64 = 1.0         # flight-initiation distance as a fraction of prey detection radius
    # --- strike success (manoeuvrability) -----------------------------------------
    omega::Float64 = 0.0       # prey/predator turning-rate ratio Ω = ν·(r_turn,pred/r_turn,prey); 0 ⇒ strikes always succeed
    k_strike::Float64 = 4.0    # steepness of strike success p_s = 1/(1 + Ω^k)
    rest_miss::Float64 = 0.0   # time after a missed strike during which the predator cannot strike or pursue
end

"""Probability that a strike at contact succeeds, given turning-rate ratio Ω."""
strike_success(p::Params) = p.omega <= 0 ? 1.0 : 1 / (1 + p.omega^p.k_strike)
export strike_success

"""
    with(p::Params; kwargs...)

Copy of `p` with the given fields replaced.
"""
with(p::Params; kw...) = Params(; (f => getfield(p, f) for f in fieldnames(Params))..., kw...)
export with

prey_cruise(p::Params) = p.nu_cruise < 0 ? p.nu : p.nu_cruise
pred_cruise(p::Params) = p.uz_cruise < 0 ? p.uz : p.uz_cruise
"Effective flight-initiation radius of prey (units of R)."
flee_radius(p::Params) = p.phi * p.rho * p.R
density(p::Params) = p.NP / p.L^3

# ----------------------------------------------------------------------------
# Analytical benchmarks
# ----------------------------------------------------------------------------

"""
    gs_mean_speed(u, v)

Mean relative speed of two particles moving at constant speeds `u` and `v` in
independent, isotropic random directions (Gerritsen & Strickler 1977).
"""
function gs_mean_speed(u::Real, v::Real)
    u, v = float(u), float(v)
    (u == 0 && v == 0) && return 0.0
    u >= v ? (v^2 + 3u^2) / (3u) : (u^2 + 3v^2) / (3v)
end

"""
    gs_kernel(R, u, v)

Ballistic mass-action encounter kernel β = π R² ū (volume cleared per unit time;
Gerritsen & Strickler 1977; the ideal-gas collision rate of Hutchinson & Waser 2007).
"""
gs_kernel(R, u, v) = π * R^2 * gs_mean_speed(u, v)

"""
    holling_from_components(λ, p, tp, th)

Per-predator intake rate implied by the time budget of a predator that detects prey at
rate λ while searching, converts a pursuit into a capture with probability `p`, spends
mean time `tp` per pursuit episode, and `th` handling each capture:

    f = λp / (1 + λ tp + λ p th)  =  a n / (1 + a h n)

with effective attack rate a = λp/n and effective handling time h = th + tp/p.
"""
holling_from_components(λ, p, tp, th) = λ * p / (1 + λ * tp + λ * p * th)

"""Holling type II: f(n) = a n / (1 + a h n)."""
type2(n, a, h) = a * n / (1 + a * h * n)

# ----------------------------------------------------------------------------
# Geometry helpers
# ----------------------------------------------------------------------------

@inline minimg(d, L) = d - L * round(d / L)

@inline function randdir!(e, k, rng)
    x, y, z = randn(rng), randn(rng), randn(rng)
    s = sqrt(x * x + y * y + z * z)
    e[1, k] = x / s; e[2, k] = y / s; e[3, k] = z / s
    return nothing
end

"""
Earliest time s ∈ [0, dt] at which |d0 + w s| ≤ rc (straight-line relative motion).
Returns -1 if no contact during the step.
"""
@inline function first_contact(dx, dy, dz, wx, wy, wz, rc, dt)
    c = dx * dx + dy * dy + dz * dz - rc * rc
    c <= 0 && return 0.0
    a = wx * wx + wy * wy + wz * wz
    b = dx * wx + dy * wy + dz * wz
    (a == 0 || b >= 0) && return -1.0
    disc = b * b - a * c
    disc < 0 && return -1.0
    s = (-b - sqrt(disc)) / a
    return s <= dt ? s : -1.0
end

@inline function endpoint_contact(dx, dy, dz, wx, wy, wz, rc, dt)
    ex, ey, ez = dx + wx * dt, dy + wy * dt, dz + wz * dt
    return ex * ex + ey * ey + ez * ez <= rc * rc ? dt : -1.0
end

# ----------------------------------------------------------------------------
# Results
# ----------------------------------------------------------------------------

mutable struct Result
    params::Params
    captures::Int                 # captures during measurement window
    captures_by_pred::Vector{Int}
    episodes::Int                 # pursuit episodes started (and finished) in window
    successes::Int
    failures::Int
    t_episode_sum::Float64        # summed duration of finished episodes
    t_success_sum::Float64
    T_search::Float64             # predator-time searching (no prey in range, not handling)
    T_pursuit::Float64            # predator-time with ≥1 prey in range
    T_handle::Float64
    local_counts::Vector{Int}     # prey within R of each predator at sample times
    gr_counts::Vector{Float64}
    gr_pred_samples::Int
    prey_flee_time::Float64       # prey-time spent fleeing (fraction diagnostic)
    prey_time::Float64
    misses::Int                   # failed strikes during measurement window
end

# ----------------------------------------------------------------------------
# Simulation
# ----------------------------------------------------------------------------

"""
    simulate(p::Params) -> Result

Run one replicate. Statistics are accumulated only during the measurement window
(after `T_burn`).
"""
function simulate(p::Params)
    rng = Xoshiro(p.seed)
    L, NZ, NP, dt = p.L, p.NZ, p.NP, p.dt
    R, Rp, rc = p.R, flee_radius(p), p.rc
    vcr = prey_cruise(p)
    pturn_z = isfinite(p.tau_z) ? 1 - exp(-dt / p.tau_z) : 0.0
    pturn_p = isfinite(p.tau_p) ? 1 - exp(-dt / p.tau_p) : 0.0

    xz = rand(rng, 3, NZ) .* L;  ez = zeros(3, NZ)
    xp = rand(rng, 3, NP) .* L;  ep = zeros(3, NP)
    for k in 1:NZ; randdir!(ez, k, rng); end
    for k in 1:NP; randdir!(ep, k, rng); end
    hz = zeros(NZ)                       # handling time remaining
    zb = zeros(NZ); zr = zeros(NZ)       # predator burst duration / rest remaining
    pb = zeros(NP); pr = zeros(NP)       # prey flight duration / rest remaining
    uzc = pred_cruise(p)
    vz = zeros(3, NZ); vp = zeros(3, NP) # velocities this step
    ep_on = falses(NZ); ep_t0 = zeros(NZ); ep_counted = falses(NZ)

    D = zeros(3, NZ, NP)                 # prey minus predator (minimum image)
    dist = zeros(NZ, NP)

    nb = p.gr_nbins; dr = p.gr_rmax / nb
    res = Result(p, 0, zeros(Int, NZ), 0, 0, 0, 0.0, 0.0, 0.0, 0.0, 0.0,
                 Int[], zeros(nb), 0, 0.0, 0.0, 0)

    nsteps = round(Int, (p.T_burn + p.T_meas) / dt)
    nburn = round(Int, p.T_burn / dt)
    sample_stride = max(1, round(Int, p.sample_every / dt))
    cand = Tuple{Float64,Int,Int}[]
    captured_p = falses(NP); captured_z = falses(NZ); missed_z = falses(NZ)
    ps_strike = strike_success(p)

    for step in 1:nsteps
        t = step * dt
        measuring = step > nburn

        # --- pairwise geometry at time t ---------------------------------------
        @inbounds for i in 1:NP, j in 1:NZ
            dx = minimg(xp[1, i] - xz[1, j], L)
            dy = minimg(xp[2, i] - xz[2, j], L)
            dzz = minimg(xp[3, i] - xz[3, j], L)
            D[1, j, i] = dx; D[2, j, i] = dy; D[3, j, i] = dzz
            dist[j, i] = sqrt(dx * dx + dy * dy + dzz * dzz)
        end

        # --- sampling of spatial structure -------------------------------------
        if measuring && (step - nburn) % sample_stride == 0
            @inbounds for j in 1:NZ
                c = 0
                for i in 1:NP
                    d = dist[j, i]
                    d <= R && (c += 1)
                    if d < p.gr_rmax
                        res.gr_counts[floor(Int, d / dr) + 1] += 1
                    end
                end
                push!(res.local_counts, c)
            end
            res.gr_pred_samples += NZ
        end

        # --- predator decisions ------------------------------------------------
        @inbounds for j in 1:NZ
            if hz[j] > 0
                vz[1, j] = vz[2, j] = vz[3, j] = 0.0
                measuring && (res.T_handle += dt)
                continue
            end
            inear = 0; dmin = Inf
            for i in 1:NP
                if dist[j, i] < dmin
                    dmin = dist[j, i]; inear = i
                end
            end
            inrange = dmin <= R
            # episode bookkeeping
            if inrange && !ep_on[j]
                ep_on[j] = true; ep_t0[j] = t; ep_counted[j] = measuring
            elseif !inrange && ep_on[j]
                ep_on[j] = false
                if ep_counted[j] && measuring
                    res.episodes += 1; res.failures += 1
                    res.t_episode_sum += t - ep_t0[j]
                end
            end
            if measuring
                ep_on[j] ? (res.T_pursuit += dt) : (res.T_search += dt)
            end
            chasing = p.pursuit && inrange && dmin > 0 && zr[j] <= 0
            if chasing
                zb[j] += dt
                if zb[j] > p.burst_z          # exhausted: give up and recover
                    chasing = false; zr[j] = p.rest_z; zb[j] = 0.0
                end
            else
                zb[j] = 0.0
            end
            zr[j] > 0 && (zr[j] = max(0.0, zr[j] - dt))
            if chasing
                ez[1, j] = D[1, j, inear] / dmin
                ez[2, j] = D[2, j, inear] / dmin
                ez[3, j] = D[3, j, inear] / dmin
            elseif pturn_z > 0 && rand(rng) < pturn_z
                randdir!(ez, j, rng)
            end
            sz = chasing ? p.uz : uzc
            vz[1, j] = sz * ez[1, j]; vz[2, j] = sz * ez[2, j]; vz[3, j] = sz * ez[3, j]
        end

        # --- prey decisions ----------------------------------------------------
        @inbounds for i in 1:NP
            fleeing = false
            if p.evasion !== :none && Rp > 0 && p.nu > 0
                ax = ay = az = 0.0; dbest = Inf
                for j in 1:NZ
                    d = dist[j, i]
                    (d > Rp || d == 0) && continue
                    (!p.fear_handling && hz[j] > 0) && continue
                    if p.evasion === :weighted
                        w = 1 / (d * d * d)       # unit vector × 1/d²
                        ax += D[1, j, i] * w; ay += D[2, j, i] * w; az += D[3, j, i] * w
                    elseif d < dbest
                        dbest = d
                        ax = D[1, j, i] / d; ay = D[2, j, i] / d; az = D[3, j, i] / d
                    end
                end
                s = sqrt(ax * ax + ay * ay + az * az)
                if s > 0
                    fleeing = true
                    ep[1, i] = ax / s; ep[2, i] = ay / s; ep[3, i] = az / s
                end
            end
            if !fleeing && pturn_p > 0 && rand(rng) < pturn_p
                randdir!(ep, i, rng)
            end
            sp = vcr
            if fleeing
                if pr[i] <= 0
                    sp = p.nu
                    pb[i] += dt
                    if pb[i] > p.burst_p          # exhausted: flee only at cruise speed
                        pr[i] = p.rest_p; pb[i] = 0.0
                    end
                end
            else
                pb[i] = 0.0
            end
            pr[i] > 0 && (pr[i] = max(0.0, pr[i] - dt))
            vp[1, i] = sp * ep[1, i]; vp[2, i] = sp * ep[2, i]; vp[3, i] = sp * ep[3, i]
            if measuring
                res.prey_time += dt
                fleeing && (res.prey_flee_time += dt)
            end
        end

        # --- capture detection (before moving) ---------------------------------
        empty!(cand)
        reach = rc + (max(p.uz, uzc) + max(p.nu, vcr)) * dt
        @inbounds for i in 1:NP, j in 1:NZ
            hz[j] > 0 && continue
            (ps_strike < 1 && zr[j] > 0) && continue
            dist[j, i] > reach && continue
            wx = vp[1, i] - vz[1, j]; wy = vp[2, i] - vz[2, j]; wz = vp[3, i] - vz[3, j]
            s = p.swept ?
                first_contact(D[1, j, i], D[2, j, i], D[3, j, i], wx, wy, wz, rc, dt) :
                endpoint_contact(D[1, j, i], D[2, j, i], D[3, j, i], wx, wy, wz, rc, dt)
            s >= 0 && push!(cand, (s, j, i))
        end
        sort!(cand; by = first)
        fill!(captured_p, false); fill!(captured_z, false); fill!(missed_z, false)
        for (s, j, i) in cand
            (captured_p[i] || captured_z[j] || missed_z[j]) && continue
            if ps_strike < 1 && rand(rng) > ps_strike   # missed strike: prey escapes this contact
                missed_z[j] = true
                zr[j] = max(zr[j], p.rest_miss)
                measuring && (res.misses += 1)
                continue
            end
            captured_p[i] = true; captured_z[j] = true
            # predator advances to the contact point, then stops to handle
            @inbounds for k in 1:3
                xz[k, j] = mod(xz[k, j] + vz[k, j] * s, L)
                vz[k, j] = 0.0
            end
            hz[j] = p.tau_h + dt     # +dt because it is decremented below this step
            if measuring
                res.captures += 1; res.captures_by_pred[j] += 1
            end
            if ep_on[j]
                if ep_counted[j] && measuring
                    res.episodes += 1; res.successes += 1
                    dur = t - ep_t0[j] + s
                    res.t_episode_sum += dur; res.t_success_sum += dur
                end
                ep_on[j] = false
            end
        end

        # --- move ----------------------------------------------------------------
        @inbounds for j in 1:NZ, k in 1:3
            captured_z[j] && continue
            xz[k, j] = mod(xz[k, j] + vz[k, j] * dt, L)
        end
        @inbounds for i in 1:NP
            if captured_p[i]           # respawn uniformly (constant prey density)
                for k in 1:3; xp[k, i] = rand(rng) * L; end
                randdir!(ep, i, rng)
                pb[i] = 0.0; pr[i] = 0.0
            else
                for k in 1:3; xp[k, i] = mod(xp[k, i] + vp[k, i] * dt, L); end
            end
        end
        @inbounds for j in 1:NZ
            hz[j] > 0 && (hz[j] = max(0.0, hz[j] - dt))
        end
    end
    return res
end

# ----------------------------------------------------------------------------
# Summaries and output
# ----------------------------------------------------------------------------

"""
    summary_row(res) -> NamedTuple

Per-replicate summary. Rates are per predator per unit time.
"""
function summary_row(res::Result)
    p = res.params
    n = density(p)
    T = p.T_meas
    f = res.captures / (p.NZ * T)
    λ = res.T_search > 0 ? res.episodes / res.T_search : NaN       # per search time
    pc = res.episodes > 0 ? res.successes / res.episodes : NaN
    tp = res.episodes > 0 ? res.t_episode_sum / res.episodes : NaN
    lc = res.local_counts
    expected_local = n * 4π / 3 * p.R^3
    cbp = res.captures_by_pred
    return (
        NZ = p.NZ, NP = p.NP, n = n, L = p.L, uz = p.uz, tau_z = p.tau_z,
        nu = p.nu, nu_cruise = prey_cruise(p), rho = p.rho, rc = p.rc,
        uz_cruise = pred_cruise(p), burst_z = p.burst_z, rest_z = p.rest_z,
        burst_p = p.burst_p, rest_p = p.rest_p, phi = p.phi,
        omega = p.omega, k_strike = p.k_strike, rest_miss = p.rest_miss,
        misses = res.misses,
        strike_success_obs = res.captures + res.misses > 0 ?
                             res.captures / (res.captures + res.misses) : NaN,
        tau_h = p.tau_h, pursuit = p.pursuit, evasion = String(p.evasion),
        swept = p.swept, dt = p.dt, T_meas = T, seed = p.seed,
        captures = res.captures, f = f,
        episodes = res.episodes, successes = res.successes, failures = res.failures,
        lambda = λ, p_capture = pc, t_pursuit = tp,
        frac_search = res.T_search / (p.NZ * T),
        frac_pursuit = res.T_pursuit / (p.NZ * T),
        frac_handle = res.T_handle / (p.NZ * T),
        f_identity = isnan(λ) || isnan(pc) ? NaN :
                     holling_from_components(λ, pc, tp, p.tau_h),
        beta_ma = gs_kernel(p.R, pred_cruise(p), prey_cruise(p)),
        local_mean = isempty(lc) ? NaN : mean(lc),
        local_var = isempty(lc) ? NaN : var(lc),
        local_expected = expected_local,
        cv_captures_among_pred = mean(cbp) > 0 ? std(cbp) / mean(cbp) : NaN,
        prey_frac_fleeing = res.prey_time > 0 ? res.prey_flee_time / res.prey_time : NaN,
    )
end

"""Pair-correlation function g(r) between predators and prey (bin centres, values)."""
function pair_correlation(res::Result)
    p = res.params
    nb = p.gr_nbins; dr = p.gr_rmax / nb
    n = density(p)
    r = [(k - 0.5) * dr for k in 1:nb]
    shell = [4π / 3 * ((k * dr)^3 - ((k - 1) * dr)^3) for k in 1:nb]
    g = res.gr_counts ./ (res.gr_pred_samples .* n .* shell)
    return r, g
end
export pair_correlation

"""Write a vector of NamedTuples to CSV (no external dependencies)."""
function write_csv(path::AbstractString, rows::AbstractVector)
    isempty(rows) && return
    ks = keys(first(rows))
    open(path, "w") do io
        println(io, join(String.(ks), ","))
        for r in rows
            println(io, join((v isa AbstractFloat ? @sprintf("%.6g", v) : string(v) for v in values(r)), ","))
        end
    end
end

end # module
