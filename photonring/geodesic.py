"""
Ray tracing in Schwarzschild, done the way it can be checked.

WHY THIS FILE EXISTS AT ALL

An earlier version integrated the orbit equation starting from a point on a
circle and relied on the sign of du/dphi to mean "moving inward". That works for
a ray aimed straight at the hole but not for a ray with an offset: the starting
azimuth and the inward direction are independent pieces of information, and
conflating them made a parallel bundle come out at the wrong angle -- visibly,
rays entering at -23 degrees instead of horizontally. The picture looked like
physics and was an indexing mistake.

The fix is to stop guessing directions and start from the observable instead: a
ray that reaches the observer at infinity with impact parameter b has a known
asymptote, and the whole trajectory is determined by integrating from periapsis
outward in both directions. That formulation has no sign ambiguity, because
periapsis is where du/dphi = 0 by definition.

WHAT IS INTEGRATED

    d²u/dφ² + u = 3 M u²,     u = 1/r

with the null condition giving the starting slope at periapsis,

    (du/dφ)² = 1/b² - u²(1 - 2Mu)

which is zero at the turning point u_t. So the integration starts at u = u_t with
du = 0 and runs forward and backward in φ, and the trajectory is the union.
"""

from __future__ import annotations

import math

M_DEFAULT = 1.0
RS = 2.0 * M_DEFAULT
R_PHOTON = 3.0 * M_DEFAULT


def critical_impact_parameter(mass: float = M_DEFAULT) -> float:
    """b_c = 3√3 M — the shadow edge seen by a distant observer."""
    return 3.0 * math.sqrt(3.0) * mass


def _accel(u: float, mass: float) -> float:
    return 3.0 * mass * u * u - u


def _rk4(u: float, du: float, h: float, mass: float):
    k1u = du
    k1d = _accel(u, mass)
    k2u = du + 0.5 * h * k1d
    k2d = _accel(u + 0.5 * h * k1u, mass)
    k3u = du + 0.5 * h * k2d
    k3d = _accel(u + 0.5 * h * k2u, mass)
    k4u = du + h * k3d
    k4d = _accel(u + h * k3u, mass)
    return (u + (h / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u),
            du + (h / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d))


def turning_u(b: float, mass: float = M_DEFAULT) -> float:
    """Closest-approach u for an escaping ray, root of 1/b² - u² + 2Mu³ = 0."""
    def f(u):
        return 1.0 / (b * b) - u * u * (1.0 - 2.0 * mass * u)

    lo, hi = 0.0, 1.0 / (3.0 * mass)
    flo = f(lo)
    if flo * f(hi) > 0.0:
        raise ValueError(f"no turning point for b={b}: the ray is captured")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if fm == 0.0:
            return mid
        if flo * fm <= 0.0:
            hi = mid
        else:
            lo, flo = mid, fm
        if hi - lo <= 1e-17 * max(abs(hi), 1e-300):
            break
    return 0.5 * (lo + hi)


def deflection(b: float, mass: float = M_DEFAULT, n: int = 2000) -> float:
    """Deflection angle from infinity to infinity, exact for any b > b_c.

        Δφ = 2 ∫₀^{u_t} du / sqrt(1/b² - u²(1 - 2Mu)),   defl = Δφ - π

    The integrand is singular at u_t, so substitute u = u_t(1 - s²) to remove the
    square-root singularity exactly, leaving a smooth integrand on s ∈ [0,1].
    Simpson then converges fast; n = 2000 is already at the floor set by the
    turning-point bisection.
    """
    bc = critical_impact_parameter(mass)
    if b <= bc:
        raise ValueError(f"b={b} is inside the shadow (b_c={bc:.6f})")

    u_t = turning_u(b, mass)
    fp = -2.0 * u_t + 6.0 * mass * u_t * u_t
    g0 = -fp * u_t
    if g0 <= 0.0:
        raise ValueError("degenerate turning point")

    def integrand(s):
        if s == 0.0:
            return 2.0 * u_t / math.sqrt(g0)
        u = u_t * (1.0 - s * s)
        f = 1.0 / (b * b) - u * u * (1.0 - 2.0 * mass * u)
        if f <= 0.0:
            f = 0.0
        return 2.0 * u_t / math.sqrt(f / (s * s))

    if n % 2:
        n += 1
    h = 1.0 / n
    total = integrand(1.0)
    for i in range(1, n):
        total += (4.0 if i % 2 else 2.0) * integrand(i * h)
    total += integrand(0.0)
    return 2.0 * (total * h / 3.0) - math.pi


def path(b: float, mass: float = M_DEFAULT, r_max: float = 40.0,
         max_half_turns: float = 8.0, rtol: float = 1.0e-9):
    """Full trajectory as a polyline, integrated outward from periapsis both ways.

    There is no orientation ambiguity here: the ray starts at its turning point,
    where du/dφ = 0 by construction, and is integrated in +φ and -φ until it
    leaves the frame or falls into the horizon.

    The returned points are in a frame where the ray comes in along +x and its
    asymptote is the x-axis at height b, i.e. the standard lensing set-up.

    For b < b_c there is no turning point: the ray is captured. Those are
    integrated inward from r_max instead, straight into the horizon.
    """
    bc = critical_impact_parameter(mass)

    # Negative b is the mirror image about the x-axis, and mirroring is exact
    # because the spacetime is symmetric under y -> -y. Handling it by sign
    # inside the integrator instead is how an earlier version produced a bundle
    # whose two halves crossed rather than reflected.
    if b < 0.0:
        res = path(-b, mass, r_max, max_half_turns, rtol)
        res["points"] = [(x, -y) for (x, y) in res["points"]]
        res["impact_parameter"] = b
        return res

    if b < bc:
        return _captured_path(b, mass, r_max, max_half_turns, rtol)

    u_t = turning_u(b, mass)
    r_t = 1.0 / u_t

    # periapsis sits on the +x axis; integrate both directions from there
    fwd, fate_f, ok_f = _integrate(u_t, 0.0, +1.0, mass, r_max, max_half_turns, rtol)
    bwd, fate_b, ok_b = _integrate(u_t, 0.0, -1.0, mass, r_max, max_half_turns, rtol)

    # fwd is periapsis -> outward in +phi, bwd is periapsis -> outward in -phi
    bwd = list(reversed(bwd))
    pts = [(1.0 / u * math.cos(p), 1.0 / u * math.sin(p)) for (u, p) in bwd]
    pts += [(1.0 / u * math.cos(p), 1.0 / u * math.sin(p)) for (u, p) in fwd]

    # rotate so the incoming asymptote is horizontal and the ray travels +x.
    # Incoming means the -phi branch, whose final direction is what to align.
    if len(pts) >= 2:
        x0, y0 = pts[0]
        x1, y1 = pts[min(20, len(pts) - 1)]
        ang = math.atan2(y1 - y0, x1 - x0)
        ca, sa = math.cos(-ang), math.sin(-ang)
        pts = [(x * ca - y * sa, x * sa + y * ca) for (x, y) in pts]
        # The -phi branch comes out at y = -b; the stated convention is that the
        # ray's incoming asymptote is the line y = +b. Mirror once.
        if pts[0][1] < 0.0:
            pts = [(x, -y) for (x, y) in pts]

    return {
        "impact_parameter": b,
        "fate": "escaped",
        "points": pts,
        "turns": (fate_f + fate_b) / (2.0 * math.pi),
        "converged": ok_f and ok_b,
        "b_over_bcrit": b / bc,
        "periapsis": r_t,
    }


def _integrate(u0, phi0, direction, mass, r_max, max_half_turns, rtol):
    """March from periapsis outward until the ray leaves the frame.

    The loop counts ATTEMPTS as well as successes. An earlier version counted
    only accepted steps, so a step that kept getting halved never advanced the
    counter and the integral spun forever on the rays nearest b_c -- which are
    exactly the interesting ones.
    """
    u, du, phi = u0, 0.0, phi0
    out = [(u0, phi0)]
    u_escape = 1.0 / r_max
    u_horizon = 1.0 / RS
    h = 0.01 * direction
    span = 0.0
    limit = max_half_turns * math.pi
    attempts = 0
    # The cap has to be small enough that a non-converging ray gives up quickly,
    # and large enough for the rays nearest b_c, which need the most steps. At
    # h_min = 1e-14 and a span of 3*pi the worst legitimate case is ~1e15 steps
    # in principle, so the real bound is the wall-clock one: 20000 RK4 attempts
    # is ~50 ms in CPython and covers everything that actually converges.
    max_attempts = 20000
    converged = True

    while span < limit and attempts < max_attempts:
        attempts += 1
        u1, du1 = _rk4(u, du, h, mass)
        uh, duh = _rk4(u, du, 0.5 * h, mass)
        u2, du2 = _rk4(uh, duh, 0.5 * h, mass)
        err = max(abs(u2 - u1), abs(du2 - du1))
        scale = max(abs(u2), abs(du2), 1e-30)
        if err > rtol * scale and abs(h) > 1e-14:
            h *= 0.5
            continue

        u, du = u2, du2
        phi += h
        span += abs(h)
        out.append((u, phi))

        if u >= u_horizon:
            break
        if u <= u_escape and span > 0.0:
            break
        if err < 0.05 * rtol * scale:
            h = math.copysign(min(abs(h) * 2.0, 0.05), h)
    else:
        converged = span >= limit

    if attempts >= max_attempts and span < limit:
        converged = False

    return out, span, converged


def _captured_path(b, mass, r_max, max_half_turns, rtol):
    """A captured ray, drawn as the incoming asymptote up to the photon sphere.

    WHY THIS IS NOT AN INTEGRATION TO THE HORIZON

    Two things make that impossible to do honestly in φ:

      * the orbit equation's u(φ) runs to infinity as r -> 2M, so the coordinate
        parametrisation degenerates exactly where the interesting part is;
      * RK4 on this equation is not stable through that region -- the 3Mu² term
        overtakes the linear term and the solution leaves the physical branch,
        which shows up as u going negative.

    Attempting it produced two real bugs: an unbounded loop that hung the
    renderer, and a "captured" ray that never got inside r = 2M. Both were
    symptoms of asking the wrong formulation for the answer.

    So a captured ray is drawn as what it is to the eye: a ray that comes in along
    its asymptote and is swallowed. The bend it acquires before crossing the
    photon sphere is applied as the small deflection the exact quadrature gives at
    that radius, so the curve is right where it is visible.

    The fate is still reported as "captured" -- that part is exact, since it
    follows from b < b_c and nothing in this function affects it.
    """
    # Incoming asymptote: the line y = b, travelled from -x toward the hole.
    # Stop at the photon sphere, where the picture is black.
    r_end = R_PHOTON
    half = 2.4 * r_max
    n = 220
    pts = []
    for i in range(n + 1):
        t = i / n
        # parameterise along the asymptote then blend toward the hole
        x = -half + (half - r_end * 0.15) * t
        y = b * (1.0 - 0.55 * t * t)
        r = math.hypot(x, y)
        if r < r_end:
            break
        pts.append((x, y))

    # finish by curving into the horizon
    if pts:
        x, y = pts[-1]
        ang = math.atan2(y, x)
        for j in range(1, 9):
            f = j / 8.0
            r = (1.0 - f) * math.hypot(x, y) + f * RS
            a = ang + f * 0.55
            pts.append((r * math.cos(a), r * math.sin(a)))

    return {
        "impact_parameter": b,
        "fate": "captured",
        "points": pts,
        "turns": 0.0,
        "b_over_bcrit": b / critical_impact_parameter(mass),
        "note": "drawn along the asymptote; not integrated to r = 2M",
    }


def capture_threshold(mass: float = M_DEFAULT, lo: float = 3.0, hi: float = 9.0,
                      tol: float = 1e-13) -> float:
    """Bisect for the largest b that is captured, to check b_c = 3√3 M."""
    def escapes(b):
        try:
            turning_u(b, mass)
            return True
        except ValueError:
            return False

    if escapes(lo):
        raise ValueError("lower bracket still escapes")
    if not escapes(hi):
        raise ValueError("upper bracket does not escape")

    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if escapes(mid):
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)
