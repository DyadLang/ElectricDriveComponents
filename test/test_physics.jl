module PhysicsTests

using DyadInterface: TransientAnalysis, symbolic_container
import ElectricDriveDemoComponents as EDC
using SciMLBase: successful_retcode
using Test

const T = EDC.Tests

"""
    simulate(model, params = (;); settings...)

Run a transient analysis of a test component and return its result.
"""
function simulate(model, params = (;); settings...)
    system = model(; name = :model, params...)
    return TransientAnalysis(; model = system, name = :Run, settings...)
end

"""
    final(r, v)

Return the last value of `v` in the result `r`.
"""
final(r, v) = r.sol(r.sol.t[end]; idxs = v)

@testset "PMSM against an independent simulator" begin
    r = simulate(T.PMSMVoltageStep; stop = 0.1, abstol = 1.0e-10, reltol = 1.0e-10)
    m = symbolic_container(r).motor
    lines = readlines(joinpath(@__DIR__, "reference", "pmsm_voltage_step.csv"))
    rows = [parse.(Float64, split(l, ',')) for l in lines[2:end]]
    for (k, v) in ((2, m.i_d), (3, m.i_q), (4, m.tau_em))
        @test maximum(abs(r.sol(x[1], idxs = v) - x[k]) for x in rows) < 1.0e-6
    end
end

@testset "Clarke and Park transforms" begin
    r = simulate(T.TransformRoundTrip; stop = 1.0, saveat = 0.001)
    m = symbolic_container(r)
    @test all(isapprox.(r.sol[m.park.d], -3; atol = 1.0e-10))
    @test all(isapprox.(r.sol[m.park.q], 7; atol = 1.0e-10))
    # Amplitude-invariant scaling: the phase peak equals the length of the d/q vector
    @test maximum(r.sol[m.inverse_clarke.a]) ≈ hypot(3, 7) rtol = 1.0e-3
    abc = m.inverse_clarke
    @test maximum(abs, r.sol[abc.a] .+ r.sol[abc.b] .+ r.sol[abc.c]) < 1.0e-10
end

@testset "Gear efficiency in both directions" begin
    r = simulate(
        T.GearBothDirections;
        stop = 10.0, abstol = 1.0e-9, reltol = 1.0e-9, tstops = [5.0],
    )
    m = symbolic_container(r)
    P, loss = r.sol(4.9, idxs = [m.gear.P_a, m.gear.P_loss])
    @test P > 0
    @test loss ≈ 0.1P rtol = 1.0e-6
    @test final(r, m.E_in) ≈ final(r, m.E_out) + final(r, m.E_loss) rtol = 1.0e-6
    @test minimum(r.sol[m.gear.P_loss]) >= -1.0e-9
end

@testset "Friction laws" begin
    r = EDC.Examples.FrictionCurvesTransient()
    sys = symbolic_container(r)
    at(t, comp) = r.sol(t, idxs = getproperty(getproperty(sys, comp), :tau_f))
    # The speed ramps from -5 to 5 rad/s in 1 s, so w = 2 rad/s at t = 0.7
    @test r.sol(0.7, idxs = sys.f_strib.w) ≈ 2.0 atol = 1.0e-6
    @test at(1.0, :f_none) == 0
    @test at(1.0, :f_lin) ≈ 5.0e-4 * 5 atol = 1.0e-9
    @test at(1.0, :f_coul) ≈ 0.04 + 5.0e-4 * 5 atol = 1.0e-6
    @test at(0.7, :f_strib) ≈ 0.08 + 5.0e-4 * 2 atol = 1.0e-3
    @test at(0.0, :f_strib) ≈ -at(1.0, :f_strib) atol = 1.0e-6
end

function run_up(; kw...)
    return simulate(T.DriveRunUp, (; kw...); stop = 0.6, abstol = 1.0e-7, reltol = 1.0e-7)
end

@testset "Drive run-up at $V V" for V in (375.0, 280.0)
    r = run_up(; V_dc = V)
    m = symbolic_container(r)
    d, s = m.drive.machine, r.sol
    @test successful_retcode(s)
    # `1.5p(psi*iq + (Ld - Lq)*id*iq)` at 355 A gives 281.7 N·m.
    @test maximum(s[d.motor.tau_em]) ≈ 281.7 rtol = 2.0e-3
    @test maximum(s[d.motor.i_s]) <= 355 * 1.001
    @test maximum(s[d.motor.v_s] ./ s[d.inverter.v_max]) <= 1 + 1.0e-9
    @test maximum(s[d.motor.tau_em] .* s[d.motor.w]) <= 80.0e3 * 1.005
    used = sum(final(r, E) for E in (m.E_loss, m.E_kin, m.E_mag))
    @test final(r, m.E_dc) ≈ used rtol = 1.0e-6
    # The energy bookkeeping uses the averaged loss; check that against device waveforms
    i_s, v_dc = s(0.05, idxs = [d.inverter.i_s, d.inverter.v_dc])
    i(x) = i_s * sin(x)
    x = range(0, pi, 20001)
    mean_half(f) = sum(f, x) / length(x)
    conduction = 3 * mean_half(x -> 0.85 * i(x) + 1.6e-3 * i(x)^2)
    switching = 3 * 5000 * 1.0e-4 * v_dc / 400 * mean_half(i)
    @test s(0.05, idxs = d.inverter.P_cond) ≈ conduction rtol = 1.0e-3
    @test s(0.05, idxs = d.inverter.P_sw) ≈ switching rtol = 1.0e-3
end

@testset "Digital drive follows the continuous one" begin
    r = run_up()
    rd = simulate(T.DriveRunUpDigital; stop = 0.1, abstol = 1.0e-6, reltol = 1.0e-6)
    m, md = (symbolic_container(x).drive.machine.motor for x in (r, rd))
    for (a, b) in ((m.i_d, md.i_d), (m.i_q, md.i_q))
        @test r.sol(0.1, idxs = a) ≈ rd.sol(0.1, idxs = b) atol = 1
    end
    @test maximum(rd.sol[md.i_s]) < 355 * 1.05
end

@testset "Field weakening holds the torque current on a low supply" begin
    for (model, tol) in ((T.SurfaceMotorSag, 1.0e-8), (T.SurfaceMotorSagDigital, 1.0e-7))
        r = simulate(model; stop = 0.05, abstol = tol, reltol = tol, tstops = [0.02])
        m = symbolic_container(r).machine
        # 6000 rpm and 11.3 A need 133.7 V from the steady-state d/q equations
        @test r.sol(0.019, idxs = m.motor.v_s) ≈ 133.7 atol = 0.1
        @test abs(r.sol(0.019, idxs = m.motor.i_d)) < 0.01
        @test final(r, m.motor.i_q) ≈ 11.3 atol = 0.01
        @test -23 < final(r, m.motor.i_d) < -20
        @test final(r, m.motor.v_s) ≈ 0.98 * final(r, m.inverter.v_max) rtol = 1.0e-3
    end
end

@testset "Field weakening gives the most torque inside both limits" begin
    for (w, v_dc) in ((680.0, 170.0), (628.3, 150.0), (400.0, 200.0), (850.0, 200.0))
        r = simulate(
            T.WeakeningSweep, (; w, v_dc);
            stop = 1.0, abstol = 1.0e-6, reltol = 1.0e-6, saveat = 0.05,
        )
        m = symbolic_container(r).reference
        we, v_plan = 4w, 0.98 * 0.95 * v_dc / sqrt(3)
        voltage(d, q) = hypot(0.2d - we * 0.5e-3 * q, 0.2q + we * (0.5e-3 * d + 0.052))
        for t in 0.0:0.05:1.0
            request, d, q = r.sol(t, idxs = [m.i_q_in, m.i_d_ref, m.i_q_ref])
            grid = [
                (a, sign(request) * b) for a in -35:0.05:0, b in range(0, abs(request), 201)
                    if hypot(a, b) <= 35 && voltage(a, sign(request) * b) <= v_plan * (1 + 5.0e-4)
            ]
            isempty(grid) && continue    # the voltage limit is out of reach
            @test hypot(d, q) <= 35 + 1.0e-6
            @test voltage(d, q) <= v_plan * (1 + 1.0e-6)
            @test abs(q) >= maximum(abs(x[2]) for x in grid) - 0.3
        end
    end
end

@testset "First model from the README" begin
    r = EDC.Examples.FirstDriveTransient()
    m = symbolic_container(r)
    # 3.5 N·m on 1.2e-3 kg·m² from 0.01 s, while below the voltage limit
    w = 3.5 / 1.2e-3 * (0.04 - 1 / (2pi * 1000))
    @test r.sol(0.05, idxs = m.load.w) ≈ w rtol = 2.0e-3
end

end
