module CurrentReferenceTests

import ElectricDriveDemoComponents as EDC
using Test

"Least-current feasible point and largest torque found on a grid."
function search(T, w, v, imax, p, Rs, Ld, Lq, psi; n = 1500)
    best, top = (Inf, 0.0, 0.0), 0.0
    s, we = T * w < 0 ? -1 : 1, p * abs(w)
    for id in range(-imax, 0, n)
        q_circle = sqrt(max(imax^2 - id^2, 0))
        kt = 1.5p * (psi + (Ld - Lq) * id)
        volts(q) = hypot(Rs * id - s * we * Lq * q, s * Rs * q + we * (Ld * id + psi))
        for q in range(0, q_circle, 500)
            volts(q) <= v && (top = max(top, kt * q))
        end
        q = abs(T) / kt
        if q <= q_circle && volts(q) <= v && hypot(id, q) < best[1]
            best = (hypot(id, q), id, q)
        end
    end
    return best[1], top
end

@testset "Current references against a grid search" begin
    interior = (4, 0.012, 0.3e-3, 0.7e-3, 0.08)
    surface = (4, 0.2, 0.5e-3, 0.5e-3, 0.052)
    cases = (
        (
            interior, 355.0, (280.0, 375.0),
            (0.0, 50.0, 300.0, 440.0, 600.0, 733.0, 1088.0, -733.0),
            (280.0, 120.0, 30.0, 0.0, -3.0, -30.0, -120.0, -280.0),
        ),
        (
            surface, 40.0, (200.0, 270.0), (100.0, 628.0, 700.0, 900.0, -700.0),
            (12.0, 3.5, 0.5, 0.0, -0.5, -3.5, -12.0),
        ),
    )
    for (motor, imax, V_dc, speeds, torques) in cases,
            V in V_dc, w in speeds, tau in torques

        p, Rs, Ld, Lq, psi = motor
        v = 0.95V / sqrt(3)
        r = EDC.Components.pmsm_reference(tau, w, v, imax, 1.0e9, motor...)
        i_grid, tau_grid = search(tau, w, v, imax, motor...)
        i_s = hypot(r.id, r.iq)
        tau_r = 1.5p * (psi + (Ld - Lq) * r.id) * r.iq
        v_s = hypot(Rs * r.id - p * w * Lq * r.iq, Rs * r.iq + p * w * (Ld * r.id + psi))
        @test i_s <= imax * (1 + 1.0e-6)
        @test r.tau_max ≈ tau_grid atol = max(0.01tau_grid, 0.02)
        r.tau_max > 0 && @test v_s <= v * (1 + 1.0e-6)
        if isfinite(i_grid)
            @test tau_r ≈ tau atol = 1.0e-5
            @test i_s ≈ i_grid atol = 0.01i_grid + 0.05
        else
            @test abs(tau_r) ≈ r.tau_max atol = 1.0e-4
        end
    end
    # Shaft power limit, motoring and braking
    function limited(tau)
        return EDC.Components.pmsm_reference(tau, 500.0, 200.0, 355.0, 8.0e4, interior...)
    end
    @test limited(280.0).tau_max ≈ 160
    @test limited(-280.0).iq < 0
end

end
