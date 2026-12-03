using Test, Statistics
using EncounterABM
using EncounterABM: first_contact, minimg

@testset "geometry" begin
    @test minimg(0.9, 1.0) ≈ -0.1
    @test minimg(-0.6, 1.0) ≈ 0.4
    # head-on approach: separation 1, closing speed 2, rc 0.1 → contact at s = 0.45
    @test first_contact(1.0, 0, 0, -2.0, 0, 0, 0.1, 1.0) ≈ 0.45
    # moving apart: no contact
    @test first_contact(1.0, 0, 0, 2.0, 0, 0, 0.1, 1.0) == -1.0
    # tunnelling: passes straight through within one step → swept test catches it
    @test first_contact(1.0, 0, 0, -3.0, 0, 0, 0.1, 1.0) ≈ 0.3
    # miss by impact parameter larger than rc
    @test first_contact(1.0, 0.2, 0, -3.0, 0, 0, 0.1, 1.0) == -1.0
    @test gs_mean_speed(1, 0) ≈ 1
    @test gs_mean_speed(0, 2) ≈ 2
    @test gs_mean_speed(1, 1) ≈ 4 / 3
end

@testset "Gerritsen–Strickler benchmark (ballistic, no behaviour)" begin
    # Passive capture only: kinetic-theory flux must equal π rc² ū n.
    for (uz, nu) in ((1.0, 0.0), (1.0, 0.5), (0.0, 1.0))
        rows = [summary_row(simulate(Params(NZ = 50, NP = 500, uz = uz, nu = nu,
                    tau_z = Inf, tau_p = Inf, rc = 0.2, tau_h = 0.0, pursuit = false,
                    evasion = :none, dt = 0.05, T_burn = 0.0, T_meas = 100.0, seed = s)))
                for s in 1:4]
        f = mean(r.f for r in rows)
        theory = gs_kernel(0.2, uz, nu) * 500 / 1000
        @test isapprox(f, theory; rtol = 0.08)
    end
end

@testset "time-budget identity" begin
    r = summary_row(simulate(Params(NP = 200, nu = 0.5, rho = 0.5, T_meas = 100.0)))
    # captures/time reconstructed from λ, p, t̄p and τh (edge episodes cause small error)
    @test isapprox(r.f_identity, r.f; rtol = 0.1)
    @test isapprox(r.frac_search + r.frac_pursuit + r.frac_handle, 1.0; atol = 1e-6)
end

@testset "evasion reduces captures" begin
    base = Params(NP = 200, nu = 0.8, T_meas = 100.0)
    blind = mean(summary_row(simulate(with(base; rho = 0.0, seed = s))).f for s in 1:2)
    sighted = mean(summary_row(simulate(with(base; rho = 1.0, seed = s))).f for s in 1:2)
    @test sighted < blind
end

@testset "swimming physiology" begin
    # defaults reproduce the single-speed model exactly (same RNG stream)
    a = summary_row(simulate(Params(NP = 100, nu = 0.75, rho = 1.0, seed = 7, T_meas = 50.0)))
    b = summary_row(simulate(Params(NP = 100, nu = 0.75, rho = 1.0, seed = 7, T_meas = 50.0,
                                    uz_cruise = 1.0, burst_z = Inf, burst_p = Inf, phi = 1.0)))
    @test a.captures == b.captures
    # chase lock at speed parity is broken when predators give up
    base = Params(NP = 50, nu = 1.0, rho = 1.0, T_meas = 100.0)
    lock = summary_row(simulate(base))
    giveup = summary_row(simulate(with(base; burst_z = 2.0, rest_z = 2.0)))
    @test lock.frac_pursuit > 0.95
    @test giveup.frac_pursuit < 0.9
    # fast prey that tire (and cruise slowly) become catchable
    fast = with(base; nu = 1.5, nu_cruise = 0.3)
    @test summary_row(simulate(fast)).captures == 0
    @test summary_row(simulate(with(fast; burst_p = 1.0, rest_p = 5.0))).captures > 0
    # flight-initiation distance rescales the flee radius
    @test EncounterABM.flee_radius(Params(rho = 2.0, phi = 0.25)) ≈ 0.5
end

@testset "strike success" begin
    base = Params(NP = 200, nu = 0.5, rho = 0.5, T_meas = 100.0, seed = 3)
    @test strike_success(base) == 1.0
    @test strike_success(with(base; omega = 1.0)) ≈ 0.5
    r0 = summary_row(simulate(base))
    @test r0.misses == 0
    r1 = summary_row(simulate(with(base; omega = 1.0, rest_miss = 1.0)))
    @test r1.misses > 0
    @test isapprox(r1.strike_success_obs, 0.5; atol = 0.08)
    @test r1.f < r0.f
end

@testset "additional traits" begin
    base = Params(NP = 100, nu = 0.75, rho = 1.0, seed = 11, T_meas = 60.0)
    r0 = summary_row(simulate(base))
    # all new traits off reproduce the baseline exactly
    @test summary_row(simulate(with(base; intercept = false, react_delay = 0.0, protean = 0.0,
                                         refuge_slots = 0, refuge_frac = 0.0, confusion = 0.0,
                                         school = false, alarm = false))).captures == r0.captures
    # interception shortens chases relative to pure pursuit
    ri = summary_row(simulate(with(base; intercept = true)))
    @test ri.t_pursuit < r0.t_pursuit
    # reaction latency reduces time spent fleeing
    @test summary_row(simulate(with(base; react_delay = 1.0))).prey_frac_fleeing < r0.prey_frac_fleeing
    # refuges (constant number and constant proportion) reduce captures
    @test summary_row(simulate(with(base; refuge_slots = 50, refuge_time = 5.0))).captures < r0.captures
    @test summary_row(simulate(with(base; refuge_frac = 0.5, refuge_time = 5.0))).captures < r0.captures
    # protean escape and the confusion effect run and change outcomes
    @test summary_row(simulate(with(base; protean = 1.0))).captures != r0.captures
    # confusion needs neighbours near the target: test it with schooling prey
    @test summary_row(simulate(with(base; NP = 300, school = true, confusion = 1.0,
                                          confusion_radius = 0.3))).misses > 0
    # schooling forms groups (crowding far above the uniform expectation)
    @test summary_row(simulate(with(base; NP = 300, school = true))).crowding > 1
    # alarm propagation lowers captures, and alarms decay rather than sustain themselves
    sch = summary_row(simulate(with(base; NP = 300, school = true)))
    alm = summary_row(simulate(with(base; NP = 300, school = true, alarm = true)))
    @test alm.captures < sch.captures
    @test alm.prey_frac_fleeing < 0.5
    # planar space reproduces the 2D mass-action kernel 2 r_c ū n
    p2 = Params(NZ = 50, NP = 500, L = 30.0, dims = 2, uz = 1.0, nu = 0.5, tau_z = Inf, tau_p = Inf,
                rc = 0.2, tau_h = 0.0, pursuit = false, evasion = :none, dt = 0.05, T_burn = 0.0,
                T_meas = 100.0, seed = 3)
    f2 = mean(summary_row(simulate(with(p2; seed = s))).f for s in 1:3)
    ubar2 = 1.0 + 0.5^2 / 4                       # ≈ 2D mean relative speed (exact: elliptic integral)
    @test isapprox(f2, 2 * 0.2 * ubar2 * 500 / 30^2; rtol = 0.1)
end

@testset "manoeuvrability, satiation and school manoeuvres" begin
    # turn limit rotates by at most the allowed angle, within the plane of the two headings
    e = reshape([0.0, 1.0, 0.0], 3, 1)
    EncounterABM.turn_limit!(e, 1, 1.0, 0.0, 0.0, 0.1, 3)
    @test acos(e[1, 1]) ≈ 0.1 atol = 1e-9
    @test abs(e[3, 1]) < 1e-12
    e = reshape([-1.0, 0.0, 0.0], 3, 1)          # reversal
    EncounterABM.turn_limit!(e, 1, 1.0, 0.0, 0.0, 0.2, 2)
    @test e[1, 1] ≈ cos(0.2) && abs(e[3, 1]) < 1e-12
    base = Params(NP = 100, nu = 0.75, rho = 1.0, seed = 5, T_meas = 100.0)
    r0 = summary_row(simulate(base))
    # all new traits off reproduce the baseline exactly
    @test summary_row(simulate(with(base; turn_rz = 0.0, turn_rp = 0.0, gut_cap = Inf,
                                         flash_radius = 0.0))).captures == r0.captures
    # a wide predator turning circle lowers capture probability
    @test summary_row(simulate(with(base; turn_rz = 0.3))).p_capture < r0.p_capture
    # satiation caps intake at the digestion rate (gut of one prey, 20 units to digest)
    rs = summary_row(simulate(with(base; NP = 500, gut_cap = 1.0, digest_time = 20.0, T_burn = 50.0)))
    @test rs.f <= 1 / 20 + 0.005
    # a full predator cannot capture prey it bumps into (large strike radius, prey that react late)
    rb = summary_row(simulate(with(base; NP = 500, rc = 0.75, rho = 0.2, gut_cap = 1.0,
                                         digest_time = 20.0, T_burn = 50.0)))
    @test rb.f <= 1 / 20 + 0.005
    # flash expansion and fountain escape run within schools
    @test summary_row(simulate(with(base; NP = 200, school = true, flash_radius = 0.3,
                                          evasion = :optimal))).captures > 0
end

@testset "depletion, vigilance and prey switching" begin
    base = Params(NP = 100, nu = 0.75, rho = 1.0, seed = 9, T_meas = 100.0)
    r0 = summary_row(simulate(base))
    @test summary_row(simulate(with(base; replace_prey = true, vig_g = 0.0, frac_type2 = 0.0,
                                         search_image = 1.0))).captures == r0.captures
    # depletion: captured prey are removed, so captures cannot exceed the initial number
    rd = summary_row(simulate(with(base; NP = 20, replace_prey = false, T_burn = 0.0, T_meas = 400.0)))
    @test 0 < rd.captures <= 20
    # less vigilant prey (large groups) are caught more often
    @test summary_row(simulate(with(base; NP = 300, school = true, vig_g = 5.0))).captures >
          summary_row(simulate(with(base; NP = 300, school = true))).captures
    # search images bias the diet toward the type eaten last; equal types without images ≈ 50:50
    rs = summary_row(simulate(with(base; NP = 400, frac_type2 = 0.5)))
    @test isapprox(rs.captures_type2 / rs.captures, 0.5; atol = 0.1)
    rr = summary_row(simulate(with(base; NP = 400, frac_type2 = 0.2, search_image = 0.5)))
    @test rr.captures_type2 / rr.captures < 0.2
end

@testset "gear attraction" begin
    g = Params(NZ = 10, NP = 250, uz = 0.0, tau_z = Inf, nu = 0.5, rc = 0.25, tau_h = 0.0,
               pursuit = false, T_meas = 100.0, seed = 4)
    none = summary_row(simulate(with(g; rho = 0.0, evasion = :none))).captures
    @test summary_row(simulate(with(g; rho = 1.0, evasion = :attract))).captures > none
    @test summary_row(simulate(with(g; rho = 1.0, evasion = :nearest))).captures < none
end
