# Steady-state operating points of a PMSM (Lq >= Ld) in the rotor frame.
#
# Everything is written for a positive torque amplitude `q = |i_q|`; `s` is +1 when the
# machine motors and -1 when it brakes, which only changes the sign of the resistive drop.

using ModelingToolkit: @register_symbolic

"Torque per ampere of q-axis current at a given d-axis current."
_pmsm_kt(id, p, Ld, Lq, psi) = 1.5p * (psi + (Ld - Lq) * id)

"Largest `|i_q|` within the current and voltage limits. Negative if there is none."
function _pmsm_q_limit(id, s, we, v, imax, Rs, Ld, Lq, psi)
    a = Rs^2 + (we * Lq)^2
    e = we * (Ld * id + psi)
    b = s * Rs * (e - id * we * Lq)
    c = (Rs * id)^2 + e^2 - v^2
    d = b^2 - a * c
    q_circle = sqrt(max(imax^2 - id^2, zero(id)))
    # When braking, the resistive drop can make a point feasible that isn't at zero torque
    (d < 0 || (c > 0 && (b >= 0 || (-b - sqrt(d)) / a > q_circle))) && return -abs(c) / v^2
    return min(q_circle, (sqrt(d) - b) / a)
end

"Maximum-torque-per-ampere point `(id, |iq|)` for the torque amplitude `T`."
function _pmsm_mtpa(T, p, Ld, Lq, psi)
    dL = Lq - Ld
    q = T / (1.5p * psi)
    # Torque is convex in q, so Newton's method converges from above
    for _ in 1:12
        r = sqrt(psi^2 + (2dL * q)^2)
        id = -2dL * q^2 / (psi + r)
        did = -2dL * q / r
        g = 1.5p * (psi - dL * id) * q - T
        dg = 1.5p * (psi - dL * id - dL * did * q)
        q -= g / dg
    end
    return -2dL * q^2 / (psi + sqrt(psi^2 + (2dL * q)^2)), q
end

"One Newton step on the largest-torque point, so that it varies smoothly."
function _pmsm_polish_top(id, s, we, v, imax, p, Rs, Ld, Lq, psi)
    qv(x) = _pmsm_q_limit(x, s, we, v, Inf, Rs, Ld, Lq, psi)
    qc(x) = sqrt(max(imax^2 - x^2, zero(x)))
    h = 1.0e-3 * imax
    (id - h <= -imax || id + h >= 0 || qv(id - h) <= 0 || qv(id + h) <= 0) && return id
    if abs(qc(id) - qv(id)) < 1.0e-3 * imax
        # Corner: the current and voltage limits meet
        d(x) = qc(x) - qv(x)
        step = d(id) * 2h / (d(id + h) - d(id - h))
    else
        # Smooth maximum along the active limit
        q = qv(id) < qc(id) ? qv : qc
        T(x) = _pmsm_kt(x, p, Ld, Lq, psi) * q(x)
        step = (T(id + h) - T(id - h)) * h / 2 / (T(id + h) - 2T(id) + T(id - h))
    end
    return abs(step) < h ? id - step : id
end

"""
    pmsm_reference(T, w, v, imax, Pmax, p, Rs, Ld, Lq, psi)

Least-current steady operating point of a PMSM for the electromagnetic torque `T` at the
mechanical speed `w`, with peak phase voltage at most `v`, peak phase current at most `imax`
and shaft power at most `Pmax`. Returns `(; id, iq, tau_max)`. If `T` can't be reached,
the point is the one with the largest torque, `tau_max`, in the direction of `T`.
"""
function pmsm_reference(T, w, v, imax, Pmax, p, Rs, Ld, Lq, psi)
    we = p * abs(w)
    s = T * w < 0 ? -1 : 1
    qlim(id) = _pmsm_q_limit(id, s, we, v, imax, Rs, Ld, Lq, psi)
    torque(id) = (q = qlim(id); q < 0 ? q : _pmsm_kt(id, p, Ld, Lq, psi) * q)

    # Largest torque within the current and voltage limits (golden-section search over id)
    lo, hi = -one(T * w * v) * imax, zero(T * w * v)
    g = (sqrt(5) - 1) / 2
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
    f1, f2 = torque(x1), torque(x2)
    for _ in 1:55
        if f1 < f2
            lo, x1, f1 = x1, x2, f2
            x2 = lo + g * (hi - lo)
            f2 = torque(x2)
        else
            hi, x2, f2 = x2, x1, f1
            x1 = hi - g * (hi - lo)
            f1 = torque(x1)
        end
    end
    id_top = _pmsm_polish_top((lo + hi) / 2, s, we, v, imax, p, Rs, Ld, Lq, psi)
    T_top = max(torque(id_top), zero(id_top))
    tau_max = min(T_top, Pmax / max(abs(w), 1.0e-3))

    Ta = min(abs(T), tau_max)
    id, _ = _pmsm_mtpa(Ta, p, Ld, Lq, psi)
    # Smallest relative distance to the current and voltage limits at the torque Ta
    function margin(id)
        q = Ta / _pmsm_kt(id, p, Ld, Lq, psi)
        vd, vq = Rs * id - s * we * Lq * q, s * Rs * q + we * (Ld * id + psi)
        return min(1 - (id^2 + q^2) / imax^2, 1 - (vd^2 + vq^2) / v^2)
    end
    if Ta >= T_top * (1 - 1.0e-9)
        id = id_top
    elseif margin(id) < 0
        # Weaken the field: the root lies between the MTPA point and a point well inside the
        # voltage limit, the largest-torque point or the one that cancels the magnet flux
        q_top = Ta / _pmsm_kt(id_top, p, Ld, Lq, psi)
        id_low = max(-psi / Ld, -sqrt(max(imax^2 - q_top^2, zero(q_top))))
        a = margin(id_top) >= 0 ? id_top : id_low
        b = id
        for _ in 1:50
            m = (a + b) / 2
            margin(m) < 0 ? (b = m) : (a = m)
        end
        id = a
        # One Newton step carries derivatives through the bisection
        h = 1.0e-4 * imax
        slope = (margin(id + h) - margin(id - h)) / 2h
        slope < 0 && (id -= margin(id) / slope)
    end
    iq = Ta / _pmsm_kt(id, p, Ld, Lq, psi)
    return (; id, iq = T < 0 ? -iq : iq, tau_max)
end

# Scalar versions called from CurrentReference.dyad, with
# `motor = [imax, Pmax, p, Rs, Ld, Lq, psi]`. Each symbolic argument multiplies the number of
# methods that `@register_symbolic` generates, so the motor data travel in one array.
function _pmsm_reference(T, w, v, m)
    return pmsm_reference(T, w, v, m[1], m[2], m[3], m[4], m[5], m[6], m[7])
end
pmsm_reference_id(T, w, v, motor) = _pmsm_reference(T, w, v, motor).id
pmsm_reference_iq(T, w, v, motor) = _pmsm_reference(T, w, v, motor).iq
pmsm_torque_limit(T, w, v, motor) = _pmsm_reference(T, w, v, motor).tau_max

@register_symbolic pmsm_reference_id(T, w, v, motor::AbstractVector)
@register_symbolic pmsm_reference_iq(T, w, v, motor::AbstractVector)
@register_symbolic pmsm_torque_limit(T, w, v, motor::AbstractVector)
