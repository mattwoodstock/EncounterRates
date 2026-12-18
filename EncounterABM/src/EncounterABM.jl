"""
    EncounterABM

A minimal, dependency-free individual-based model of predator–prey encounters in a
three-dimensional periodic domain, built to ask how prey behavior (escape speed and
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
    evasion::Symbol = :weighted # :none | :nearest | :weighted (inverse-square risk) | :optimal | :attract
                                # (:optimal = escape at arccos(ν/u) to the nearest predator's heading;
                                #  :attract = move toward the nearest collector, e.g. baited gear)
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
    # --- strike success (maneuverability) -----------------------------------------
    omega::Float64 = 0.0       # prey/predator turning-rate ratio Ω = ν·(r_turn,pred/r_turn,prey); 0 ⇒ strikes always succeed
    k_strike::Float64 = 4.0    # steepness of strike success p_s = 1/(1 + Ω^k)
    rest_miss::Float64 = 0.0   # time after a missed strike during which the predator cannot strike or pursue
    # --- additional traits (all off by default) -------------------------------------
    intercept::Bool = false    # predator aims at the predicted interception point (constant bearing)
    react_delay::Float64 = 0.0 # prey reaction latency: threat must persist this long before flight
    protean::Float64 = 0.0     # erratic (protean) escape: weight of a random unit vector added to flight
    refuge_slots::Int = 0      # number of refuge places; threatened prey hide if one is free
    refuge_time::Float64 = 0.0 # time a prey stays hidden (invisible and uncatchable)
    confusion::Float64 = 0.0   # confusion effect: p_s / (1 + confusion·(k − 1)), k prey near target
    confusion_radius::Float64 = 0.0
    dims::Int = 3              # 3 = pelagic volume; 2 = planar (benthic/terrestrial-like) space
    refuge_frac::Float64 = 0.0 # constant-proportion refuge: probability a threatened prey hides
                               # (used when refuge_slots == 0; McNair 1986)
    # --- schooling (Couzin et al. 2002 zones) and alarm propagation (Trafalgar effect) ---
    school::Bool = false       # prey align with and are attracted to neighbors when not fleeing
    r_rep::Float64 = 0.05      # zone of repulsion radius
    r_ori::Float64 = 0.15      # zone of orientation radius
    r_att::Float64 = 0.4       # zone of attraction radius
    alarm::Bool = false        # prey flee when a neighbor within r_ori was fleeing last step
    alarm_memory::Float64 = 0.5 # alarm decays: relayed only within this time of a direct sighting
    cohesive_flight::Bool = true # schooling prey keep social forces while fleeing (cohesive escape)
    flash_radius::Float64 = 0.0  # flash expansion: schooling prey this close to a predator drop social forces
    # --- maneuverability (Howland 1974): minimum turning radius; 0 ⇒ instantaneous turns ---
    turn_rz::Float64 = 0.0     # predator minimum turning radius (units of R)
    turn_rp::Float64 = 0.0     # prey minimum turning radius
    # --- satiation (gut capacity and digestion; Jeschke et al. 2002) -----------------
    gut_cap::Float64 = Inf     # gut capacity in prey; predators ignore prey when the gut cannot take one more
    digest_time::Float64 = 0.0 # time to digest one prey (gut empties at 1/digest_time)
    # --- experimental design: prey depletion (no replacement), as in laboratory trials ---
    replace_prey::Bool = true  # false ⇒ captured prey are removed
    # --- group-size-dependent vigilance ("many eyes"; Pulliam 1973) ---------------------
    vig_g::Float64 = 0.0       # vigilance fraction v = 1/(1 + vig_g·k), k neighbors within vig_r
    vig_r::Float64 = 0.4
    vig_tau::Float64 = 1.0     # mean time between vigilance re-draws
    # --- two prey types and predator switching (search image; Murdoch 1969) -------------
    frac_type2::Float64 = 0.0  # fraction of prey that are type 2 (identical otherwise)
    search_image::Float64 = 1.0 # detection radius multiplier for the type not in the search image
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
density(p::Params) = p.NP / p.L^p.dims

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

@inline function randdir!(e, k, rng, dims = 3)
    x, y, z = randn(rng), randn(rng), randn(rng)
    dims == 2 && (z = 0.0)
    s = sqrt(x * x + y * y + z * z)
    e[1, k] = x / s; e[2, k] = y / s; e[3, k] = z / s
    return nothing
end

"""Rotate heading column k of e from old heading (ox,oy,oz) toward its current value by at most
`maxang` radians (spherical interpolation); planar runs keep z = 0."""
@inline function turn_limit!(e, k, ox, oy, oz, maxang, dims)
    bx, by, bz = e[1, k], e[2, k], e[3, k]
    c = clamp(ox * bx + oy * by + oz * bz, -1.0, 1.0)
    φ = acos(c)
    φ <= maxang && return nothing
    if φ > π - 1e-6                       # reversal: turn about any perpendicular axis
        if dims == 2
            px, py, pz = -oy, ox, 0.0
        else
            px, py, pz = abs(ox) < 0.9 ? (0.0, -oz, oy) : (-oz, 0.0, ox)
        end
        pn = sqrt(px^2 + py^2 + pz^2)
        nx, ny, nz = cos(maxang) * ox + sin(maxang) * px / pn, cos(maxang) * oy + sin(maxang) * py / pn,
                     cos(maxang) * oz + sin(maxang) * pz / pn
    else
        sφ = sin(φ); w1 = sin(φ - maxang) / sφ; w2 = sin(maxang) / sφ
        nx, ny, nz = w1 * ox + w2 * bx, w1 * oy + w2 * by, w1 * oz + w2 * bz
    end
    n = sqrt(nx^2 + ny^2 + nz^2)
    e[1, k] = nx / n; e[2, k] = ny / n; e[3, k] = nz / n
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

@inline function cellindex(x, i, csz, ncell)
    cx = min(ncell - 1, floor(Int, x[1, i] / csz))
    cy = min(ncell - 1, floor(Int, x[2, i] / csz))
    cz = min(ncell - 1, floor(Int, x[3, i] / csz))
    return 1 + cx + ncell * (cy + ncell * cz)
end

"""Iterate prey neighbors of i (excluding i) within radius r using the cell list."""
@inline function foreach_neighbor(f, x, hd, i, cellhead, cnext, csz, ncell, L, r)
    cx = min(ncell - 1, floor(Int, x[1, i] / csz))
    cy = min(ncell - 1, floor(Int, x[2, i] / csz))
    cz = min(ncell - 1, floor(Int, x[3, i] / csz))
    span = ncell >= 3 ? (-1:1) : (0:ncell - 1)
    r2 = r * r
    for ddz in span, ddy in span, ddx in span
        if ncell >= 3
            nx = mod(cx + ddx, ncell); ny = mod(cy + ddy, ncell); nz = mod(cz + ddz, ncell)
        else
            nx = ddx; ny = ddy; nz = ddz
        end
        k = cellhead[1 + nx + ncell * (ny + ncell * nz)]
        while k != 0
            if k != i && hd[k] <= 0
                rx = minimg(x[1, k] - x[1, i], L); ry = minimg(x[2, k] - x[2, i], L)
                rz = minimg(x[3, k] - x[3, i], L)
                d2 = rx * rx + ry * ry + rz * rz
                d2 <= r2 && d2 > 0 && f(k, rx, ry, rz, sqrt(d2))
            end
            k = cnext[k]
        end
    end
    return nothing
end

"""Couzin et al. (2002) social heading: repulsion overrides orientation + attraction."""
function social_heading(x, e, hd, i, cellhead, cnext, csz, ncell, L, r_rep, r_ori, r_att)
    rpx = rpy = rpz = 0.0; nrep = 0
    ox = oy = oz = 0.0; atx = aty = atz = 0.0; nsoc = 0
    foreach_neighbor(x, hd, i, cellhead, cnext, csz, ncell, L, r_att) do k, rx, ry, rz, d
        if d < r_rep
            rpx -= rx / d; rpy -= ry / d; rpz -= rz / d; nrep += 1
        elseif d < r_ori
            ox += e[1, k]; oy += e[2, k]; oz += e[3, k]; nsoc += 1
        else
            atx += rx / d; aty += ry / d; atz += rz / d; nsoc += 1
        end
    end
    nrep > 0 && return rpx, rpy, rpz
    nsoc > 0 && return ox + atx, oy + aty, oz + atz
    return 0.0, 0.0, 0.0
end

"""Mean heading of neighbors within r that were fleeing in the previous step."""
function social_alarm(x, e, fl, age, hd, i, cellhead, cnext, csz, ncell, L, r, maxage)
    ax = ay = az = 0.0; amin = Inf
    foreach_neighbor(x, hd, i, cellhead, cnext, csz, ncell, L, r) do k, rx, ry, rz, d
        if fl[k] && age[k] < maxage
            ax += e[1, k]; ay += e[2, k]; az += e[3, k]
            amin = min(amin, age[k])
        end
    end
    return ax, ay, az, amin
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
    crowd_sum::Float64            # summed neighbor counts within r_ori (social runs)
    crowd_n::Int
    strike_k_sum::Float64         # summed prey count within confusion radius of targets at strikes
    strike_n::Int
    captures_type2::Int           # captures of prey type 2
    # chase diagnostics for predator crowding (counted only; they do not change behavior)
    chase_starts::Int             # chases begun during measurement
    chases_prealerted::Int        # chases begun on a prey already reacting to a threat
    target_losses::Int            # chased prey captured by another predator
    fail_stolen::Int              # failed chases that ended because a competitor took the target
    target_switches::Int          # chases that switched to a different nearest prey mid-chase
    giveups::Int                  # chases abandoned because the predator ran out of endurance
    # active chases: episodes in which the predator pursued for at least one step. Episodes also
    # include time a resting or non-pursuing predator merely has prey within R.
    active_episodes::Int
    active_successes::Int
    prealerted_active::Int        # active chases begun on a prey already reacting to a threat
    prealerted_successes::Int     # ... and how many of them ended in a capture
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
    for k in 1:NZ; randdir!(ez, k, rng, p.dims); end
    for k in 1:NP; randdir!(ep, k, rng, p.dims); end
    if p.dims == 2                       # planar space: all agents share one plane
        xz[3, :] .= L / 2; xp[3, :] .= L / 2
    end
    hz = zeros(NZ)                       # handling time remaining
    hd = zeros(NP)                       # refuge time remaining (hidden prey)
    social = p.school || p.alarm || p.vig_g > 0
    ncell = social ? max(1, floor(Int, L / p.r_att)) : 1
    csz = L / ncell
    cellhead = zeros(Int, social ? ncell^3 : 1); cnext = zeros(Int, NP)
    ep_prev = zeros(3, NP); fl_prev = falses(NP); fl_now = falses(NP)
    age_prev = fill(Inf, NP); age_now = fill(Inf, NP)   # time since the alarm left a direct sighting
    threat_t = zeros(NP)                 # time a threat has been continuously present
    turning_z = p.turn_rz > 0; turning_p = p.turn_rp > 0
    ezo = copy(ez); epo = copy(ep)       # headings at the start of the step (turn limits)
    gz = copy(ez); gp = copy(ep)         # cruising goal headings (used with turn limits)
    ezh = copy(ez)                       # predator headings seen by prey (previous step)
    gut = zeros(NZ)                      # gut content (prey)
    vig = trues(NP)                      # prey currently vigilant (able to detect predators)
    n2 = round(Int, p.frac_type2 * NP)
    ptype = [i > NP - n2 ? 2 : 1 for i in 1:NP]
    switching = p.search_image < 1 && n2 > 0
    simg = ones(Int, NZ)                 # predator search image (prey type)
    if switching                         # first image in proportion to availability (no lock-in)
        for j in 1:NZ; simg[j] = rand(rng) < n2 / NP ? 2 : 1; end
    end
    zb = zeros(NZ); zr = zeros(NZ)       # predator burst duration / rest remaining
    pb = zeros(NP); pr = zeros(NP)       # prey flight duration / rest remaining
    uzc = pred_cruise(p)
    vz = zeros(3, NZ); vp = zeros(3, NP) # velocities this step
    ep_on = falses(NZ); ep_t0 = zeros(NZ); ep_counted = falses(NZ); ep_act = falses(NZ); ep_pre = falses(NZ)

    D = zeros(3, NZ, NP)                 # prey minus predator (minimum image)
    dist = zeros(NZ, NP)

    nb = p.gr_nbins; dr = p.gr_rmax / nb
    res = Result(p, 0, zeros(Int, NZ), 0, 0, 0, 0.0, 0.0, 0.0, 0.0, 0.0,
                 Int[], zeros(nb), 0, 0.0, 0.0, 0, 0.0, 0, 0.0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
    tgt = zeros(Int, NZ)                 # prey each predator chased in the previous step
    capby = zeros(Int, NP)               # predator that captured each prey in the previous step

    nsteps = round(Int, (p.T_burn + p.T_meas) / dt)
    nburn = round(Int, p.T_burn / dt)
    sample_stride = max(1, round(Int, p.sample_every / dt))
    cand = Tuple{Float64,Int,Int}[]
    captured_p = falses(NP); captured_z = falses(NZ); missed_z = falses(NZ)
    ps_strike = strike_success(p)

    for step in 1:nsteps
        t = step * dt
        measuring = step > nburn
        copyto!(ezh, ez)
        turning_z && copyto!(ezo, ez)
        turning_p && copyto!(epo, ep)
        if p.digest_time > 0
            @inbounds for j in 1:NZ; gut[j] = max(0.0, gut[j] - dt / p.digest_time); end
        end

        # --- pairwise geometry at time t ---------------------------------------
        @inbounds for i in 1:NP, j in 1:NZ
            dx = minimg(xp[1, i] - xz[1, j], L)
            dy = minimg(xp[2, i] - xz[2, j], L)
            dzz = minimg(xp[3, i] - xz[3, j], L)
            D[1, j, i] = dx; D[2, j, i] = dy; D[3, j, i] = dzz
            dist[j, i] = hd[i] > 0 ? Inf : sqrt(dx * dx + dy * dy + dzz * dzz)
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
            inear = 0; dmin = Inf; demin = Inf
            for i in 1:NP
                de = (switching && ptype[i] != simg[j]) ? dist[j, i] / p.search_image : dist[j, i]
                if de < demin
                    demin = de; inear = i
                end
            end
            inear > 0 && (dmin = dist[j, inear])
            hungry = gut[j] <= p.gut_cap - 1
            inrange = demin <= R && hungry
            # episode bookkeeping
            lost = ep_on[j] && tgt[j] > 0 && capby[tgt[j]] > 0 && capby[tgt[j]] != j
            lost && measuring && (res.target_losses += 1)
            (measuring && ep_on[j] && inrange && !lost && tgt[j] > 0 && inear != tgt[j]) &&
                (res.target_switches += 1)
            if inrange && !ep_on[j]
                ep_on[j] = true; ep_t0[j] = t; ep_counted[j] = measuring; ep_act[j] = false
                ep_pre[j] = threat_t[inear] > 0
                if measuring
                    res.chase_starts += 1
                    threat_t[inear] > 0 && (res.chases_prealerted += 1)
                end
            elseif !inrange && ep_on[j]
                ep_on[j] = false
                if ep_counted[j] && measuring
                    res.episodes += 1; res.failures += 1
                    res.t_episode_sum += t - ep_t0[j]
                    lost && (res.fail_stolen += 1)
                    if ep_act[j]
                        res.active_episodes += 1
                        ep_pre[j] && (res.prealerted_active += 1)
                    end
                end
            end
            tgt[j] = inrange ? inear : 0
            if measuring
                ep_on[j] ? (res.T_pursuit += dt) : (res.T_search += dt)
            end
            chasing = p.pursuit && inrange && dmin > 0 && zr[j] <= 0
            if chasing
                zb[j] += dt
                if zb[j] > p.burst_z          # exhausted: give up and recover
                    chasing = false; zr[j] = p.rest_z; zb[j] = 0.0
                    measuring && (res.giveups += 1)
                end
            else
                zb[j] = 0.0
            end
            zr[j] > 0 && (zr[j] = max(0.0, zr[j] - dt))
            chasing && (ep_act[j] = true)
            if chasing && p.intercept
                # constant-bearing interception: |d + v t| = u t for the prey's last velocity
                dx, dy, dzz = D[1, j, inear], D[2, j, inear], D[3, j, inear]
                vx, vy, vzz = vp[1, inear], vp[2, inear], vp[3, inear]
                aq = vx * vx + vy * vy + vzz * vzz - p.uz^2
                bq = 2 * (dx * vx + dy * vy + dzz * vzz)
                cq = dmin^2
                ti = -1.0
                if abs(aq) < 1e-12
                    bq < 0 && (ti = -cq / bq)
                else
                    disc = bq * bq - 4 * aq * cq
                    if disc >= 0
                        r1 = (-bq - sqrt(disc)) / (2aq); r2 = (-bq + sqrt(disc)) / (2aq)
                        ti = min(r1 > 0 ? r1 : Inf, r2 > 0 ? r2 : Inf)
                        isfinite(ti) || (ti = -1.0)
                    end
                end
                if ti > 0
                    ax_, ay_, az_ = dx + vx * ti, dy + vy * ti, dzz + vzz * ti
                    nrm = sqrt(ax_^2 + ay_^2 + az_^2)
                    ez[1, j] = ax_ / nrm; ez[2, j] = ay_ / nrm; ez[3, j] = az_ / nrm
                else
                    ez[1, j] = dx / dmin; ez[2, j] = dy / dmin; ez[3, j] = dzz / dmin
                end
            elseif chasing
                ez[1, j] = D[1, j, inear] / dmin
                ez[2, j] = D[2, j, inear] / dmin
                ez[3, j] = D[3, j, inear] / dmin
            elseif turning_z
                pturn_z > 0 && rand(rng) < pturn_z && randdir!(gz, j, rng, p.dims)
                ez[1, j] = gz[1, j]; ez[2, j] = gz[2, j]; ez[3, j] = gz[3, j]
            elseif pturn_z > 0 && rand(rng) < pturn_z
                randdir!(ez, j, rng, p.dims)
            end
            sz = chasing ? p.uz : uzc
            turning_z && turn_limit!(ez, j, ezo[1, j], ezo[2, j], ezo[3, j], sz * dt / p.turn_rz, p.dims)
            vz[1, j] = sz * ez[1, j]; vz[2, j] = sz * ez[2, j]; vz[3, j] = sz * ez[3, j]
        end

        # --- prey decisions ----------------------------------------------------
        nhid = p.refuge_slots > 0 ? count(x -> 0 < x < Inf, hd) : 0
        if social                              # rebuild prey cell list
            fill!(cellhead, 0)
            copyto!(ep_prev, ep); copyto!(fl_prev, fl_now); fill!(fl_now, false)
            copyto!(age_prev, age_now); fill!(age_now, Inf)
            @inbounds for i in 1:NP
                hd[i] > 0 && continue
                c = cellindex(xp, i, csz, ncell)
                cnext[i] = cellhead[c]; cellhead[c] = i
            end
        end
        @inbounds for i in 1:NP
            if hd[i] > 0                       # hidden in a refuge: immobile, invisible
                hd[i] = max(0.0, hd[i] - dt)
                vp[1, i] = vp[2, i] = vp[3, i] = 0.0
                continue
            end
            fleeing = false
            if p.vig_g > 0 && rand(rng) < dt / p.vig_tau   # re-draw vigilance from neighbor count
                kv = Ref(0)
                foreach_neighbor(xp, hd, i, cellhead, cnext, csz, ncell, L, p.vig_r) do k, rx, ry, rz, d
                    kv[] += 1
                end
                vig[i] = rand(rng) < 1 / (1 + p.vig_g * kv[])
            end
            if p.evasion !== :none && Rp > 0 && p.nu > 0 && (vig[i] || threat_t[i] > 0)
                ax = ay = az = 0.0; dbest = Inf; jbest = 0
                for j in 1:NZ
                    d = dist[j, i]
                    (d > Rp || d == 0) && continue
                    (!p.fear_handling && hz[j] > 0) && continue
                    if p.evasion === :weighted
                        w = 1 / (d * d * d)       # unit vector × 1/d²
                        ax += D[1, j, i] * w; ay += D[2, j, i] * w; az += D[3, j, i] * w
                    elseif d < dbest
                        dbest = d; jbest = j
                        ax = D[1, j, i] / d; ay = D[2, j, i] / d; az = D[3, j, i] / d
                    end
                    p.evasion === :weighted && d < dbest && (dbest = d)
                end
                if p.evasion === :attract           # attraction to gear, bait or light: move toward
                    ax, ay, az = -ax, -ay, -az
                end
                if p.evasion === :optimal && jbest > 0
                    # escape at angle θ to the predator's heading, cos θ = ν/u, on the prey's side
                    # (Weihs & Webb 1984; Domenici 2002): the fountain effect in schools
                    hx, hy, hzz = ezh[1, jbest], ezh[2, jbest], ezh[3, jbest]
                    pr_ = ax * hx + ay * hy + az * hzz
                    qx, qy, qz = ax - pr_ * hx, ay - pr_ * hy, az - pr_ * hzz
                    qn = sqrt(qx^2 + qy^2 + qz^2)
                    if qn > 1e-9
                        ct = min(1.0, p.nu / p.uz); st = sqrt(1 - ct^2)
                        ax = ct * hx + st * qx / qn; ay = ct * hy + st * qy / qn
                        az = ct * hzz + st * qz / qn
                    end
                end
                s = sqrt(ax * ax + ay * ay + az * az)
                if s > 0
                    threat_t[i] += dt
                    if threat_t[i] >= p.react_delay
                        fleeing = true
                        ex_, ey_, ez_ = ax / s, ay / s, az / s
                        if p.protean > 0           # erratic escape
                            rx, ry, rz = randn(rng), randn(rng), p.dims == 2 ? 0.0 : randn(rng)
                            rn = sqrt(rx^2 + ry^2 + rz^2)
                            ex_ += p.protean * rx / rn; ey_ += p.protean * ry / rn
                            ez_ += p.protean * rz / rn
                            en = sqrt(ex_^2 + ey_^2 + ez_^2)
                            ex_ /= en; ey_ /= en; ez_ /= en
                        end
                        if p.school && p.cohesive_flight && !(dbest < p.flash_radius)   # flee as a group
                            sx, sy, sz = social_heading(xp, ep_prev, hd, i, cellhead, cnext, csz,
                                                        ncell, L, p.r_rep, p.r_ori, p.r_att)
                            sn = sqrt(sx^2 + sy^2 + sz^2)
                            if sn > 0
                                ex_ += sx / sn; ey_ += sy / sn
                                ez_ += p.dims == 2 ? 0.0 : sz / sn
                                en = sqrt(ex_^2 + ey_^2 + ez_^2)
                                ex_ /= en; ey_ /= en; ez_ /= en
                            end
                        end
                        ep[1, i] = ex_; ep[2, i] = ey_; ep[3, i] = ez_
                    end
                else
                    threat_t[i] = 0.0
                end
            end
            # alarm propagation: flee with fleeing neighbors (collective vigilance)
            if !fleeing && p.alarm && p.nu > 0
                axn, ayn, azn, amin = social_alarm(xp, ep_prev, fl_prev, age_prev, hd, i, cellhead,
                                                   cnext, csz, ncell, L, p.r_ori, p.alarm_memory)
                sn = sqrt(axn^2 + ayn^2 + azn^2)
                if sn > 0
                    fleeing = true; age_now[i] = amin + dt
                    ep[1, i] = axn / sn; ep[2, i] = ayn / sn; ep[3, i] = azn / sn
                end
            end
            social && (fl_now[i] = fleeing)
            if social && fleeing && threat_t[i] > 0
                age_now[i] = 0.0               # direct sighting starts a fresh alarm
            end
            if social && measuring && (step - nburn) % sample_stride == 0
                cnt = Ref(0)
                foreach_neighbor(xp, hd, i, cellhead, cnext, csz, ncell, L, p.r_ori) do k, rx, ry, rz, d
                    cnt[] += 1
                end
                res.crowd_sum += cnt[]; res.crowd_n += 1
            end
            # constant number: hide whenever a refuge place is free; constant proportion: one
            # draw at the start of each threat (McNair 1986). The draw happens on the step when
            # flight begins, which follows the reaction latency when one is set.
            new_threat = threat_t[i] > 0 && threat_t[i] - dt < max(p.react_delay, 1e-4 * dt)
            hide = fleeing && ((p.refuge_slots > 0 && nhid < p.refuge_slots) ||
                               (p.refuge_slots == 0 && p.refuge_frac > 0 && new_threat &&
                                rand(rng) < p.refuge_frac))
            if hide                               # hide in a refuge
                hd[i] = p.refuge_time; nhid += 1
                vp[1, i] = vp[2, i] = vp[3, i] = 0.0
                if measuring
                    res.prey_time += dt; res.prey_flee_time += dt
                end
                continue
            end
            schooled = false
            if !fleeing && p.school
                sx, sy, sz = social_heading(xp, ep_prev, hd, i, cellhead, cnext, csz, ncell, L,
                                            p.r_rep, p.r_ori, p.r_att)
                sn = sqrt(sx^2 + sy^2 + sz^2)
                if sn > 0
                    schooled = true
                    hx = 0.5 * ep[1, i] + sx / sn; hy = 0.5 * ep[2, i] + sy / sn
                    hz_ = p.dims == 2 ? 0.0 : 0.5 * ep[3, i] + sz / sn
                    hn = sqrt(hx^2 + hy^2 + hz_^2)
                    if hn > 0
                        ep[1, i] = hx / hn; ep[2, i] = hy / hn; ep[3, i] = hz_ / hn
                    end
                end
            end
            if !fleeing && !schooled && turning_p
                pturn_p > 0 && rand(rng) < pturn_p && randdir!(gp, i, rng, p.dims)
                ep[1, i] = gp[1, i]; ep[2, i] = gp[2, i]; ep[3, i] = gp[3, i]
            elseif !fleeing && !schooled && pturn_p > 0 && rand(rng) < pturn_p
                randdir!(ep, i, rng, p.dims)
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
            if turning_p
                turn_limit!(ep, i, epo[1, i], epo[2, i], epo[3, i], sp * dt / p.turn_rp, p.dims)
                (fleeing || schooled) && (gp[1, i] = ep[1, i]; gp[2, i] = ep[2, i]; gp[3, i] = ep[3, i])
            end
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
            gut[j] > p.gut_cap - 1 && continue   # a full predator does not strike
            ((ps_strike < 1 || p.confusion > 0) && zr[j] > 0) && continue
            dist[j, i] > reach && continue
            wx = vp[1, i] - vz[1, j]; wy = vp[2, i] - vz[2, j]; wz = vp[3, i] - vz[3, j]
            s = p.swept ?
                first_contact(D[1, j, i], D[2, j, i], D[3, j, i], wx, wy, wz, rc, dt) :
                endpoint_contact(D[1, j, i], D[2, j, i], D[3, j, i], wx, wy, wz, rc, dt)
            s >= 0 && push!(cand, (s, j, i))
        end
        sort!(cand; by = first)
        fill!(captured_p, false); fill!(captured_z, false); fill!(missed_z, false)
        fill!(capby, 0)
        for (s, j, i) in cand
            (captured_p[i] || captured_z[j] || missed_z[j]) && continue
            p_eff = ps_strike
            if p.confusion > 0                 # confusion effect from prey near the target
                kc = 0
                @inbounds for i2 in 1:NP
                    hd[i2] > 0 && continue
                    ddx = minimg(xp[1, i2] - xp[1, i], L); ddy = minimg(xp[2, i2] - xp[2, i], L)
                    ddz = minimg(xp[3, i2] - xp[3, i], L)
                    (ddx^2 + ddy^2 + ddz^2 <= p.confusion_radius^2) && (kc += 1)
                end
                p_eff = ps_strike / (1 + p.confusion * (kc - 1))
                if measuring
                    res.strike_k_sum += kc; res.strike_n += 1
                end
            end
            if p_eff < 1 && rand(rng) > p_eff   # missed strike: prey escapes this contact
                missed_z[j] = true
                zr[j] = max(zr[j], p.rest_miss)
                measuring && (res.misses += 1)
                continue
            end
            captured_p[i] = true; captured_z[j] = true; capby[i] = j
            # predator advances to the contact point, then stops to handle
            @inbounds for k in 1:3
                xz[k, j] = mod(xz[k, j] + vz[k, j] * s, L)
                vz[k, j] = 0.0
            end
            hz[j] = p.tau_h + dt     # +dt because it is decremented below this step
            gut[j] += 1.0
            simg[j] = ptype[i]
            measuring && ptype[i] == 2 && (res.captures_type2 += 1)
            if measuring
                res.captures += 1; res.captures_by_pred[j] += 1
            end
            if ep_on[j]
                if ep_counted[j] && measuring
                    res.episodes += 1; res.successes += 1
                    dur = t - ep_t0[j] + s
                    res.t_episode_sum += dur; res.t_success_sum += dur
                    # a capture is always an attack, even when it came without a step of
                    # pursuit (a lunge at the end of a rest, when strike distance equals R)
                    res.active_episodes += 1; res.active_successes += 1
                    if ep_pre[j]
                        res.prealerted_active += 1; res.prealerted_successes += 1
                    end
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
            if captured_p[i] && !p.replace_prey    # depletion: remove the prey
                hd[i] = Inf; vp[1, i] = vp[2, i] = vp[3, i] = 0.0
            elseif captured_p[i]           # respawn uniformly (constant prey density)
                if p.school && NP > 1           # replacement joins the schooled population
                    m = rand(rng, 1:NP)
                    m == i && (m = mod1(i + 1, NP))
                    for k in 1:3
                        xp[k, i] = mod(xp[k, m] + p.r_ori * (rand(rng) - 0.5), L)
                        ep[k, i] = ep[k, m]
                    end
                else
                    for k in 1:3; xp[k, i] = rand(rng) * L; end
                end
                p.dims == 2 && (xp[3, i] = L / 2)
                threat_t[i] = 0.0
                p.school || randdir!(ep, i, rng, p.dims)
                turning_p && (gp[1, i] = ep[1, i]; gp[2, i] = ep[2, i]; gp[3, i] = ep[3, i])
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
    expected_local = p.dims == 2 ? n * π * p.R^2 : n * 4π / 3 * p.R^3
    cbp = res.captures_by_pred
    return (
        NZ = p.NZ, NP = p.NP, n = n, L = p.L, uz = p.uz, tau_z = p.tau_z,
        nu = p.nu, nu_cruise = prey_cruise(p), rho = p.rho, rc = p.rc,
        uz_cruise = pred_cruise(p), burst_z = p.burst_z, rest_z = p.rest_z,
        burst_p = p.burst_p, rest_p = p.rest_p, phi = p.phi,
        omega = p.omega, k_strike = p.k_strike, rest_miss = p.rest_miss,
        misses = res.misses,
        intercept = p.intercept, react_delay = p.react_delay, protean = p.protean,
        refuge_slots = p.refuge_slots, refuge_time = p.refuge_time, refuge_frac = p.refuge_frac,
        confusion = p.confusion, confusion_radius = p.confusion_radius, dims = p.dims,
        school = p.school, alarm = p.alarm, alarm_memory = p.alarm_memory, flash_radius = p.flash_radius,
        replace_prey = p.replace_prey, vig_g = p.vig_g, frac_type2 = p.frac_type2, search_image = p.search_image,
        turn_rz = p.turn_rz, turn_rp = p.turn_rp, gut_cap = p.gut_cap, digest_time = p.digest_time, cohesive_flight = p.cohesive_flight,
        crowding = res.crowd_n > 0 ? res.crowd_sum / res.crowd_n : NaN,
        prey_near_target = res.strike_n > 0 ? res.strike_k_sum / res.strike_n : NaN,
        strike_success_obs = res.captures + res.misses > 0 ?
                             res.captures / (res.captures + res.misses) : NaN,
        tau_h = p.tau_h, pursuit = p.pursuit, evasion = String(p.evasion),
        swept = p.swept, dt = p.dt, T_meas = T, seed = p.seed,
        captures = res.captures, f = f, captures_type2 = res.captures_type2,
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
        chase_starts = res.chase_starts, chases_prealerted = res.chases_prealerted,
        target_losses = res.target_losses, fail_stolen = res.fail_stolen,
        target_switches = res.target_switches, giveups = res.giveups,
        active_episodes = res.active_episodes, active_successes = res.active_successes,
        prealerted_active = res.prealerted_active, prealerted_successes = res.prealerted_successes,
        p_capture_active = res.active_episodes > 0 ? res.active_successes / res.active_episodes : NaN,
    )
end

"""Pair-correlation function g(r) between predators and prey (bin centers, values)."""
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

csvfield(s) = occursin(',', s) || occursin('"', s) ? "\"" * replace(s, "\"" => "\"\"") * "\"" : s

"""Write a vector of NamedTuples to CSV (no external dependencies)."""
function write_csv(path::AbstractString, rows::AbstractVector)
    isempty(rows) && return
    ks = keys(first(rows))
    open(path, "w") do io
        println(io, join(String.(ks), ","))
        for r in rows
            println(io, join((v isa AbstractFloat ? @sprintf("%.6g", v) : csvfield(string(v))
                              for v in values(r)), ","))
        end
    end
end

end # module
