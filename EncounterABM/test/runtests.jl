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
