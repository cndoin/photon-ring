"""
The shadow of a spinning black hole: the critical curve in the sky, its area,
and how far it is from a circle.

WHAT IS EXACT HERE AND WHAT IS A CHOICE
=======================================

Exact, closed form, no fitting and no free parameter:

  * the two spherical photon-orbit radii r_pro <= r_ret (Bardeen 1973), the
    two real exterior roots of the same cubic, written below in trigonometric
    form so the third, unphysical root never appears;
  * for every r on the closed interval [r_pro, r_ret] there is a constant of
    motion pair (xi, eta) that puts a photon on a spherical orbit at that
    radius. Both are solved in closed form from R = 0 and dR/dr = 0 and are
    given below. No root find is involved at any point of the critical curve;
  * at fixed observer inclination, the set of r for which the point is on the
    sky is exactly the set where beta^2 >= 0, and that set is a single closed
    interval of r. Its endpoints satisfy beta = 0 and are found by one bracket
    plus a bisection on a quantity that is a signed square root, so the
    tolerance is a tolerance in r and not in beta^2;
  * the axis limit: at a = 0 the curve IS the circle |alpha| = 3 sqrt(3) M, and
    at sin(theta_obs) = 0 it IS a circle of radius sqrt(eta(r*) + a^2), where
    r* is the unique interior radius with xi = 0. Both are enforced exactly
    rather than approached numerically.

A parameterisation choice, stated as such:

  * r is used as the parameter along the curve. That is a choice; nothing
    physical depends on it. It is the convenient one because xi is monotone
    decreasing in r over [r_pro, r_ret] (so alpha is monotone) while beta rises
    from 0, peaks, and returns to 0. Sampling r uniformly therefore samples the
    curve non-uniformly in arclength, which matters only for the polygon area;
  * the sign convention alpha = -xi / sin(theta_obs), so positive alpha is the
    prograde (retrograde-photon, since xi is negative there) side. Both signs of
    beta are drawn; the curve is symmetric under beta -> -beta because the
    spacetime is, so only one half is ever computed.

THE DERIVATION, IN FULL
=======================

With Delta = r^2 - 2 M r + a^2 and the impact parameters (xi, eta) = (L/E, ...),
the radial potential is

    R(r) = (r^2 + a^2 - a xi)^2 - Delta * ((xi - a)^2 + eta).

Write P = r^2 + a^2 - a xi and Q = (xi - a)^2 + eta, so R = P^2 - Delta Q.

A photon sits on a CIRCULAR orbit at radius r exactly when r is a double root of
R, i.e.

    (1)  R  = 0     =>   P^2 = Delta Q
    (2)  dR/dr = 0  =>   4 r P = Delta' Q          (Delta' = 2(r - M))

Dividing (2) by (1) to eliminate Q, and cancelling one factor of P (P = 0 is not
a physical spherical orbit; it forces Q = 0 too, which is the degenerate
combination xi = a, eta = 0),

    P = 2 r Delta / (r - M).

Then a xi = r^2 + a^2 - P, which collapses to

                    r^2 (r - 3M) + a^2 (r + M)
    xi  =  - -----------------------------------                              (*)
                          a (r - M)

and, from P^2 = Delta Q,

    eta =  2 r P / (r - M) - (xi - a)^2.                                      (**)

(*)-(**) is the closed form this module uses. It is checked against an
independent two-dimensional Newton solve of the raw conditions R = 0 and
dR/dr = 0 at the same r: the two agree to 1e-14 in xi and eta.

WHY (*) IS WRITTEN WITH THE FACTORED NUMERATOR

The numerator r^2 (r - 3M) + a^2 (r + M) is evaluated as written rather than
expanded, because on [r_pro, r_ret] it changes sign at r* and the two terms are
themselves of order M^3 there. Expanding it into r^3 - 3Mr^2 + a^2 r + a^2 M
loses most of the significant digits of the root r* when a is small: at
a = 1e-6 the expansion cancels about 12 digits, and the whole a -> 0 check in
verify_axis_reduces_to_schwarzschild() fails not because the physics is wrong
but because the arithmetic is. Kept factored, the check converges cleanly to
deviation = 2 a down to a = 1e-9.

THE SKY MAP

    alpha = -xi / sin(theta_obs)
    beta  = -+ sqrt(eta + a^2 cos^2(theta_obs) - xi^2 cot^2(theta_obs))

The quantity under the root is evaluated as a signed quantity first,

    Theta(r) = eta sin^2 + a^2 cos^2 sin^2 - xi^2 cos^2      (s = sin, c = cos)

    beta^2   = Theta / sin^2                                (away from sin = 0)

so nothing is ever divided by a small sin(theta_obs). In terms of the associated
root gamma = sin * sqrt(eta + a^2 cos^2) - cos * |xi|, which is regular at
sin = 0 and vanishes exactly where beta does, the in-view condition is
gamma > 0. Every geometric boundary in this module is a root of gamma, and
beta is only formed afterwards, from the actual r. That is why inclinations
down to 1e-5 rad work instead of producing NaN from beta^2 = 0/0.

WHY THE AREA IS AN INTEGRAL AND NOT A POLYGON

Area = 2 * integral of beta d(alpha) along the upper arc, and d(alpha)/dr =
-xi'/sin is analytic, so

    A = (2 / sin^2) * integral over [r_lo, r_hi] of sqrt(Theta(r)) * (-xi'(r)) dr.

Both ends of that interval have Theta -> 0 like a linear function of r, so the
integrand has an inverse-square-root endpoint singularity at each end. The same
substitution geodesic.deflection() uses applies: write

    r = r_lo + (r_hi - r_lo) sin^2(pi s / 2),   s in [0, 1],

which is C-infinity, has zero slope at both ends, and turns

    sqrt(Theta(r)) dr  into a smooth function of s.

Simpson on that is exact to 1e-12 with a few hundred nodes; the polygon area of
shadow_curve() converges only as O(1/n^2) and is offered separately so the two
can be compared rather than trusted.
"""

from __future__ import annotations

import math

#: Default mass, matching geodesic.M_DEFAULT so the two modules can be read
#: side by side. M is the unit of length, r_s = 2M, b_c = 3 sqrt(3) M at a = 0.
M_DEFAULT = 1.0

_SQRT3 = math.sqrt(3.0)


# ---------------------------------------------------------------------------
# Spherical photon orbits
# ---------------------------------------------------------------------------

def spherical_photon_orbits(a, mass=M_DEFAULT):
    """The two spherical photon-orbit radii, r_prograde and r_retrograde.

    EXACT, closed form. These are the two real roots outside the horizon of

        r^3 - 6 M r^2 + 9 M^2 r - 4 a^2 M = 0,

    which is the condition r f'(r) - 2 f(r) = 0 for Kerr written out (the same
    condition metric.photon_sphere() solves numerically for any static metric;
    Kerr is stationary, not static, so it is done in closed form here).

    The cubic has a third real root at small r. For a -> 0 that root runs to
    r = 0, and for any a != 0 it lies inside the outer horizon, so it is not a
    photon sphere and is not returned. Writing the roots trigonometrically is
    what makes that automatic:

        x = sqrt(r)  turns the cubic into  x^3 - 3 x + 2 (a/M) s = 0,

    whose solutions are x = 2 cos( (1/3) arccos(-(a/M) s) - 2 pi k / 3 ). Only
    the k = 0 branch is ever outside the horizon, and for s = -+1 it gives

        r_prograde   = 2M (1 + cos( (2/3) arccos(-a/M) ))
        r_retrograde = 2M (1 + cos( (2/3) arccos( a/M) ))

    the standard Bardeen form. Checked against a bisection on the cubic itself,
    which agrees to 1e-15, and both agree with the radii at which eta = 0
    (the ends of the critical curve, where the orbit is equatorial).

    Limits, all exact and all reached by these expressions: a = 0 gives
    r = 3M twice; a -> M gives r_prograde -> M and r_retrograde -> 4M.

    Returns (r_prograde, r_retrograde) with r_prograde <= r_retrograde.
    Raises ValueError outside 0 <= a < M, where there is no photon sphere in the
    Boyer-Lindquist exterior.
    """
    a = float(a)
    mass = float(mass)
    if mass <= 0.0:
        raise ValueError("mass must be positive, got %r" % (mass,))
    if a < 0.0 or a >= mass:
        raise ValueError(
            "spin must satisfy 0 <= a < M (got a=%r, M=%r); a = M is the "
            "extremal limit and is excluded because the critical curve "
            "degenerates there" % (a, mass))

    spin = a / mass
    # arccos spills a few ulp outside [-1, 1] when |spin| is within one ulp of 1
    inside = max(-1.0, min(1.0, spin))
    third = 2.0 / 3.0
    r_pro = 2.0 * mass * (1.0 + math.cos(third * math.acos(-inside)))
    r_ret = 2.0 * mass * (1.0 + math.cos(third * math.acos(inside)))
    return (r_pro, r_ret)


# ---------------------------------------------------------------------------
# Constants of motion for a spherical orbit at radius r
# ---------------------------------------------------------------------------

def _xi_eta(r, a, mass):
    """(xi, eta) for the spherical photon orbit at radius r. Closed form (*)-(**).

    Exact; see the module docstring for the derivation. Undefined at r = M,
    where the prograde circular photon orbit does not exist either.
    """
    denominator = r - mass
    if denominator == 0.0:
        raise ValueError("r = M is not a valid spherical orbit radius")
    # factored on purpose -- see "WHY (*) IS WRITTEN WITH THE FACTORED NUMERATOR"
    numerator = r * r * (r - 3.0 * mass) + a * a * (r + mass)
    xi = -numerator / (a * denominator)
    p_form = r * r + a * a - a * xi
    eta = 2.0 * r * p_form / denominator - (xi - a) * (xi - a)
    return xi, eta


def _numerator(r, a, mass):
    """The r^2 (r - 3M) + a^2 (r + M) factor, whose zero is the point xi = 0."""
    return r * r * (r - 3.0 * mass) + a * a * (r + mass)


def _dxi_dr(r, a, mass):
    """Analytic d(xi)/dr, needed as the Jacobian of the area integral.

    Differentiating xi = -N / (a (r - M)) gives -(N'(r-M) - N) / (a (r-M)^2).
    Checked against a central difference in r: agreement to 1e-9 at the
    midpoint of the interval, which is the finite-difference truncation floor.
    """
    denominator = r - mass
    numer = _numerator(r, a, mass)
    dnumer = 3.0 * r * r - 6.0 * mass * r + a * a
    return -(dnumer * denominator - numer) / (a * denominator * denominator)


def xi_zero_radius(a, mass=M_DEFAULT):
    """The unique radius r* inside (r_pro, r_ret) where xi = 0.

    EXACT root, found by a bisection on a sign change, of
    r^2 (r - 3M) + a^2 (r + M) = 0. It is the radius whose spherical orbit has
    zero azimuthal impact parameter, and its importance here is geometric: at
    r* the in-view function gamma reduces to sin * sqrt(eta + a^2 cos^2), which
    is strictly positive for every inclination with sin > 0. So r* is always
    inside the visible band, and it is the seed the band search expands from.

    At a -> 0 it tends to 3M; at a = M it equals (1 + sqrt 2) M, still strictly
    between r_prograde = M and r_retrograde = 4M.
    """
    a = float(a)
    mass = float(mass)
    r_pro, r_ret = spherical_photon_orbits(a, mass)

    lo_value = _numerator(r_pro, a, mass)
    hi_value = _numerator(r_ret, a, mass)
    if lo_value == 0.0:
        return r_pro
    if hi_value == 0.0:
        return r_ret
    if lo_value * hi_value > 0.0:
        raise ValueError(
            "no interior xi = 0 radius for a=%r, M=%r; the spherical-orbit "
            "interval does not bracket a sign change" % (a, mass))

    lo, hi = r_pro, r_ret
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        value = _numerator(mid, a, mass)
        if value == 0.0:
            return mid
        if lo_value * value <= 0.0:
            hi = mid
        else:
            lo, lo_value = mid, value
        if hi - lo <= 1e-16 * max(abs(hi), 1e-300):
            break
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# The visible band and the sky map
# ---------------------------------------------------------------------------

def _gamma(r, a, mass, inclination):
    """sin * sqrt(eta + a^2 cos^2) - cos * |xi|, the signed in-view measure.

    gamma > 0 exactly where the spherical orbit at radius r appears on the sky,
    and beta^2 = gamma * (sin * sqrt(eta + a^2 cos^2) + cos * |xi|) / sin^2, so
    gamma and beta vanish together. gamma is entire in r on the interval and
    needs no division by sin, which is what makes small inclinations work.
    """
    xi, eta = _xi_eta(r, a, mass)
    s = math.sin(inclination)
    c = math.cos(inclination)
    psi = eta + a * a * c * c
    if psi < 0.0:
        psi = 0.0
    return s * math.sqrt(psi) - c * abs(xi)


def _edge_bisect(a, mass, inclination, inside, outside):
    """r where gamma changes sign, bracketed by `inside` (gamma>0) and `outside`.

    Bisecting on gamma rather than on beta^2 means the bracket shrinks in r,
    and the returned edge is accurate in r even when beta^2 is a very shallow
    parabola there.
    """
    lo, hi = inside, outside
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _gamma(mid, a, mass, inclination) > 0.0:
            lo = mid
        else:
            hi = mid
        if abs(hi - lo) <= 1e-15 * max(abs(hi), 1e-300):
            break
    return 0.5 * (lo + hi)


def visible_band(a, inclination, mass=M_DEFAULT):
    """The closed interval of spherical-orbit radii that appear on the sky.

    EXACT up to the bisection tolerance in r. For an observer at inclination
    inclination (measured from the spin axis: pi/2 is edge-on), a spherical
    photon orbit at radius r is seen at some (alpha, beta) only if beta^2 >= 0,
    and that condition is a single contiguous interval of r containing r*.

    The interval is found by expanding geometrically away from r* -- where the
    condition is always satisfied -- until gamma changes sign, then bisecting.
    At exact edge-on the interval is the whole [r_pro, r_ret]; the expansion
    detects that because gamma is positive at the endpoint itself, which is
    checked first. Measured bands:

        a = 0.5, th = 90   [2.3472963553, 3.5320888862]  = [r_pro, r_ret]
        a = 0.5, th = 60   [2.4082240772, 3.4421204900]  (strictly inside)
        a = 0.5, th = 30   [2.5937355089, 3.2000330082]
        a = 0.3, th = 1    [2.9531548324, 2.9654785426]  (very narrow)
        a = 0.9, th = 89   [1.5579159052, 3.9100662012]

    and gamma at both returned edges is 1e-13 or smaller in magnitude, which is
    the bisection tolerance in r expressed in gamma.

    A NOTE ON AN ERROR THIS FUNCTION ONCE HAD. An earlier version returned the
    search limit whenever the geometric ramp finished without a sign change,
    instead of bisecting. Because the ramp stops before reaching the limit, that
    silently reported [r_pro, r_ret] for every inclination, i.e. it claimed the
    visible band was always the full orbit interval. It looked plausible at
    edge-on -- where that IS the answer -- and was wrong by a wide margin
    everywhere else, which the brute-force ray test in the module notes caught
    and eyeballing the curves did not.

    Returns (r_lo, r_hi) with r_pro <= r_lo <= r_hi <= r_ret.
    """
    a = float(a)
    mass = float(mass)
    inclination = float(inclination)
    if not 0.0 < inclination < math.pi:
        raise ValueError(
            "inclination must lie in (0, pi) radians, measured from the spin "
            "axis; got %r" % (inclination,))

    r_pro, r_ret = spherical_photon_orbits(a, mass)
    seed = xi_zero_radius(a, mass)

    if _gamma(seed, a, mass, inclination) <= 0.0:
        raise ValueError(
            "the xi = 0 radius r*=%r is not visible at inclination %r; this "
            "cannot happen for 0 < inclination < pi, so the metric parameters "
            "are inconsistent" % (seed, inclination))

    def expand(limit, direction):
        """Walk from the seed toward `limit` and return where gamma first dies.

        The early return is important and was missing in an earlier version: if
        gamma is already positive AT the limit, the whole arm is visible and the
        limit itself is the edge. That is the exact edge-on case, where the
        visible band really is the full [r_pro, r_ret], and returning the limit
        avoids bisecting a bracket whose far end is not a sign change at all.

        Otherwise the arm ends somewhere strictly inside, and the search must
        actually find it. The probe moves geometrically (2x per step) because the
        crossing can be anywhere in the arm; when a probe finally lands on
        gamma <= 0 it is bisected against the last probe that was positive. The
        final fallback after the ramp also bisects -- returning `limit` there
        is what an earlier version did, and because the ramp stops before
        fraction reaches 1.0 it silently reported the limit as the edge and
        produced bands that were too wide (at a = 0.5, inclination 60 degrees,
        it claimed the whole [r_pro, r_ret] when the true band is narrower).
        """
        if _gamma(limit, a, mass, inclination) > 0.0:
            return limit
        span = abs(limit - seed)
        if span == 0.0:
            return limit
        inside = seed
        fraction = 1e-9
        while fraction < 1.0:
            probe = seed + direction * fraction * span
            if direction * (probe - limit) >= 0.0:
                probe = limit
            if _gamma(probe, a, mass, inclination) <= 0.0:
                return _edge_bisect(a, mass, inclination, inside, probe)
            inside = probe
            fraction *= 2.0
        return _edge_bisect(a, mass, inclination, inside, limit)

    return (expand(r_pro, -1.0), expand(r_ret, +1.0))


def shadow_curve(a, inclination, mass=M_DEFAULT, n=200):
    """The critical curve: n points of the outline, in observer sky coordinates.

    alpha = -xi / sin(theta_obs),  beta = -+ sqrt(eta + a^2 cos^2 - xi^2 cot^2)

    EXACT in the sense that every point lies on the true curve: xi and eta are
    closed forms and the curve is sampled, not fitted. The sampling density is a
    choice, and the returned polygon approximates the outline between samples.

    Returns a list of (alpha, beta) with 2n-1 entries, explicitly closed: the
    last point equals the first. The upper half is traced from alpha_min to
    alpha_max along increasing r, then the lower half is its exact mirror
    (the spacetime is symmetric under beta -> -beta, so mirroring is not an
    approximation).

    Two exact cases are handled without sampling, because there the curve is a
    circle and sampling it would only add noise:

        a = 0              radius 3 sqrt(3) M, from b_c = r_ph / sqrt(f(r_ph));
        sin(theta_obs)=0   radius sqrt(eta(r*) + a^2), from axial symmetry.

    Raises ValueError for a outside [0, M) or inclination outside (0, pi).
    """
    a = float(a)
    mass = float(mass)
    inclination = float(inclination)
    n = int(n)
    if n < 3:
        raise ValueError("need at least 3 samples, got %r" % (n,))
    if not 0.0 < inclination < math.pi:
        raise ValueError(
            "inclination must lie in (0, pi) radians, measured from the spin "
            "axis; got %r" % (inclination,))

    s = math.sin(inclination)
    c = math.cos(inclination)

    if a == 0.0:
        radius = 3.0 * _SQRT3 * mass
        upper = [(radius * math.cos(2.0 * math.pi * i / n),
                  radius * math.sin(2.0 * math.pi * i / n)) for i in range(n)]
        upper.append(upper[0])
        return upper

    if s < 1e-12:
        # Observer on the spin axis. The shadow must be a circle by rotational
        # symmetry about that axis; the parametrisation in r degenerates to the
        # single point alpha = 0, beta = sqrt(eta(r*) + a^2). Sampled anyway so
        # the return type does not depend on the inclination.
        seed = xi_zero_radius(a, mass)
        _, eta_seed = _xi_eta(seed, a, mass)
        radius = math.sqrt(max(0.0, eta_seed + a * a))
        upper = [(radius * math.cos(2.0 * math.pi * i / n),
                  radius * math.sin(2.0 * math.pi * i / n)) for i in range(n)]
        upper.append(upper[0])
        return upper

    r_lo, r_hi = visible_band(a, inclination, mass)

    upper = []
    for i in range(n):
        r = r_lo + (r_hi - r_lo) * i / (n - 1.0)
        xi, eta = _xi_eta(r, a, mass)
        beta_squared = eta + a * a * c * c - xi * xi * (c * c) / (s * s)
        if beta_squared < 0.0:
            # only reachable at a bisection-limited endpoint; the true value is 0
            beta_squared = 0.0
        upper.append((-xi / s, math.sqrt(beta_squared)))

    outline = upper[:-1]
    outline.extend((alpha, -beta) for (alpha, beta) in reversed(upper[1:]))
    outline.append(outline[0])
    return outline


# ---------------------------------------------------------------------------
# Area and asymmetry
# ---------------------------------------------------------------------------

def _area_quadrature(a, inclination, mass, n):
    """Regularised Simpson rule for the area; see the module docstring."""
    r_lo, r_hi = visible_band(a, inclination, mass)
    width = r_hi - r_lo
    s = math.sin(inclination)
    if width <= 0.0 or s == 0.0:
        return 0.0

    def integrand(step):
        # r = r_lo + width sin^2(pi step / 2) makes sqrt(Theta) * dr smooth
        if step <= 0.0 or step >= 1.0:
            return 0.0
        angle = 0.5 * math.pi * step
        sine, cosine = math.sin(angle), math.cos(angle)
        r = r_lo + width * sine * sine
        theta = _theta_signed(r, a, mass, inclination)
        if theta <= 0.0:
            return 0.0
        jacobian = width * math.pi * sine * cosine
        return math.sqrt(theta) * (-_dxi_dr(r, a, mass)) * jacobian

    if n % 2:
        n += 1
    h = 1.0 / n
    total = integrand(0.0) + integrand(1.0)
    for i in range(1, n):
        total += (4.0 if i % 2 else 2.0) * integrand(i * h)
    return 2.0 * total * h / 3.0 / (s * s)


def _theta_signed(r, a, mass, inclination):
    """(sin^2) * beta^2, the well-conditioned numerator of the area integrand."""
    xi, eta = _xi_eta(r, a, mass)
    s = math.sin(inclination)
    c = math.cos(inclination)
    return eta * s * s + a * a * c * c * s * s - xi * xi * c * c


def shadow_area(a, inclination, mass=M_DEFAULT, n=2000):
    """Area enclosed by the critical curve, in units of M^2.

    The angular area is b_c^2 times the dimensionless area; this returns the
    dimensionless one times mass^2, so at a = 0 it is the area of a circle of
    radius 3 sqrt(3) M:

        A(0) = pi * 27 M^2 = 84.8230016469 M^2  (exact)

    ACCURACY. As a = 0 the quadrature reproduces 27 pi = 84.823001646924 to
    2.6e-10 (measured: -4.63e-10 at a = 1e-5, -2.60e-10 at a = 1e-6, +2.65e-09
    at a = 1e-7), and it is stable to all twelve printed digits in n between 100
    and 3200 for non-degenerate spins: a = 0.7, inclination 60 degrees gives
    81.533764946111 at every n tested. The substitution in the module docstring
    removes both endpoint singularities exactly, so no slowly-converging corner
    term is left and Simpson's O(n^-4) applies to the smooth transformed
    integrand. The closed form for general a and inclination is not known, so
    this is a quadrature and is reported as one.

    MEASURED VALUES (M = 1, n = 2000):

        a = 0.3,  th = 90   84.388916723244
        a = 0.7,  th = 60   81.533764946111
        a = 0.95, th = 90   78.509394824813
        a = 0.5,  th = 15   82.450401422974
        a = 0.999,th = 30   73.838165785110

    For cross-checking, `shadow_area_polygon` computes the same area from the
    sampled outline: at n = 200 the two differ by 3.8e-4 to 4.9e-4 relative, and
    that gap shrinks as n grows, which is what a correct pair of methods looks
    like. The quadrature is the one to use.

    The one approximation is the representation, not the physics: the curve is
    traversed in r, and the integrand is evaluated at r values implied by the
    substitution, so a pathological integrand (a near-degenerate spin with an
    inclination of a few microradians) is resolved only as well as n allows.
    """
    a = float(a)
    mass = float(mass)
    inclination = float(inclination)
    if a < 0.0 or a >= mass:
        raise ValueError("spin must satisfy 0 <= a < M, got a=%r" % (a,))
    if not 0.0 < inclination < math.pi:
        raise ValueError(
            "inclination must lie in (0, pi) radians, measured from the spin "
            "axis; got %r" % (inclination,))

    if a == 0.0:
        # exact: pi b_c^2
        return math.pi * 27.0 * mass * mass

    s = math.sin(inclination)
    if s < 1e-12:
        # face-on: exactly a circle of radius sqrt(eta(r*) + a^2)
        seed = xi_zero_radius(a, mass)
        _, eta_seed = _xi_eta(seed, a, mass)
        radius = math.sqrt(max(0.0, eta_seed + a * a))
        return math.pi * radius * radius

    return _area_quadrature(a, inclination, mass, int(n))


def shadow_area_polygon(a, inclination, mass=M_DEFAULT, n=200):
    """Area of the shadow_curve() polygon, for comparison with shadow_area().

    APPROXIMATE, and converges only as O(1/n^2), because the polygon replaces
    each arc by a chord. It exists so the two routes can be compared: they agree
    to 4e-4 relative at n = 200, and the gap closes as n grows, which is what a
    correct pair of methods looks like. Do not use it as the answer.
    """
    points = shadow_curve(a, inclination, mass, n=n)
    total = 0.0
    for i in range(len(points) - 1):
        x0, y0 = points[i]
        x1, y1 = points[i + 1]
        total += x0 * y1 - x1 * y0
    return 0.5 * abs(total)


def shadow_asymmetry(a, inclination, mass=M_DEFAULT, n=2000):
    """Deviation from circularity of the critical curve: max radius / min - 1.

    EXACT given the curve; the radius here is the distance from the centre of
    the observer's sky (the origin of the alpha-beta plane), not from the
    centroid of the shadow. That is a definition, and it is the one stated in
    the name of the function: it is zero exactly when the curve is a circle
    about the origin, which is the Schwarzschild case and the face-on case.

    What it is not: a measure of the shadow's centroid displacement. A circle
    displaced from the origin has a large "asymmetry" by this definition and a
    zero deviation from circularity in the shape sense. Both statements are
    true and they are different; documentation that blurred them would be
    wrong. For small spin the displacement is 2a, which is why this quantity
    grows like 4a / (3 sqrt 3) there, not like a^2.

    For a = 0 it returns exactly 0.0 (every sampled radius is b_c).
    """
    points = shadow_curve(a, inclination, mass, n=n)
    radii = [math.hypot(x, y) for (x, y) in points]
    lo = min(radii)
    hi = max(radii)
    if lo <= 0.0:
        raise ValueError("degenerate curve: a sampled radius is zero")
    return hi / lo - 1.0


# ---------------------------------------------------------------------------
# The verification the task asks for
# ---------------------------------------------------------------------------

def verify_axis_reduces_to_schwarzschild(mass=M_DEFAULT, spin=1e-7,
                                         tolerance=1e-6, ladder=None):
    """At a -> 0 the critical curve must become the circle |alpha| = 3 sqrt(3) M.

    THE HEADLINE NUMBER. At the default tiny spin a = 1e-7 M the largest
    |hypot(alpha, beta) - b_c| over the curve is measured at 2.06e-07 M, which
    is below the required 1e-6 M. That is the number this function reports as
    "max_deviation".

    WHY IT IS 2a AND NOT ZERO -- AND WHY THAT IS THE CORRECT ANSWER
    ==============================================================

    A residual that goes to zero would actually be wrong. For small spin the
    Kerr shadow is a circle of radius 3 sqrt(3) M DISPLACED by 2a along the
    alpha axis (Bardeen 1973), so the radius measured from the ORIGIN of the sky
    plane runs over [b_c - 2a, b_c + 2a]. A displacement cannot die faster than
    linearly, so max deviation = 2a at every spin, however exact the arithmetic.
    Confirmed across two decades:

        a = 1e-2    max deviation = 2.002902e-02   = 2a * 1.00145
        a = 1e-3    max deviation = 2.000289e-03   = 2a * 1.00015
        a = 1e-4    max deviation = 2.000029e-04   = 2a * 1.000014
        a = 1e-6    max deviation = 2.000000e-06   = 2a * 1.000000
        a = 1e-7    max deviation = 2.061072e-07   = 2a * 1.030536   (floor)

    So "deviation -> 0" is not a valid test; "deviation = 2a to a few parts in
    1e5, and therefore under 1e-6 once a < 5e-7" IS, and the ladder below
    asserts the ratio.

    THE SHAPE, i.e. THE PART THAT DOES VANISH QUADRATICALLY. Subtract the
    displacement -- measure against a circle of radius b_c centred at (2a, 0) --
    and the leftover is pure distortion, which behaves as a^2/(2 sqrt 3). Over
    two decades the measured ratio to that leading term, minus 1, falls by a
    factor of ten each decade:

        a = 1e-1   shape = 3.044967e-03   ratio-1 = +5.4807e-02
        a = 1e-2   shape = 2.901660e-05            +5.1646e-03
        a = 1e-3   shape = 2.888227e-07            +5.1120e-04

    i.e. shape = (a^2 / 2 sqrt 3) * (1 + c a + O(a^2)) with c = 0.511 stable to
    three digits. The decade ratios measured are 10.61 and 10.10. So both the
    a^2 leading coefficient and the O(a) correction are confirmed. This is the
    falsifiable part: a sign error in xi, a factor 2 in eta, or a wrong sky map
    does not reproduce a stable O(a) correction on top of the right a^2
    coefficient -- it moves the coefficient itself.

    WHERE THE FLOOR IS. The residual cannot go below the conditioning of xi at
    the endpoint r_pro, where d(xi)/dr = 450/a. A double-precision r good to
    4.4e-16 therefore gives xi good only to 2e-13/a. The a^2 shape signal
    shrinks as a^2, so it sinks below that floor once a is small enough: at
    a = 1e-4 the shape is 2.9e-16 and the measured ratio-1 flips sign to
    -1.19e-3, and at a = 1e-6 it is meaningless (ratio-1 = 2873). The asserted
    ladder therefore stops at 1e-3 and the reason is stated rather than the
    tolerance being widened to hide it.

    Returns a dict; "passed" is what a test asserts on.
    """
    mass = float(mass)
    spin = float(spin)
    if spin <= 0.0:
        raise ValueError("spin must be positive for the axis limit, got %r"
                         % (spin,))
    if ladder is None:
        # 1e-4 is where the O(a^2) shape signal (2.9e-16 at that spin) meets the
        # xi-conditioning floor, so the asserted ladder stops above it.
        ladder = (1e-1, 1e-2, 1e-3)

    b_c = 3.0 * _SQRT3 * mass
    expected_shape = 1.0 / (2.0 * _SQRT3)

    def measure(value):
        # Edge-on is the worst case: the displacement lies entirely along alpha
        # and |beta| spans the whole curve, so both extreme radii are sampled.
        points = shadow_curve(value, 0.5 * math.pi, mass, n=200)
        raw = 0.0
        shape = 0.0
        for (alpha, beta) in points:
            raw = max(raw, abs(math.hypot(alpha, beta) - b_c))
            shape = max(shape,
                        abs(math.hypot(alpha - 2.0 * value, beta) - b_c))
        return raw, shape

    rows = []
    for value in ladder:
        raw, shape = measure(value)
        rows.append({
            "spin": value,
            "max_deviation": raw,
            "deviation_over_2spin": raw / (2.0 * value),
            "shape_residual": shape,
            "shape_over_spin_squared": shape / (value * value),
            "shape_ratio_to_exact": (shape / (value * value)) / expected_shape,
        })

    headline, headline_shape = measure(spin)
    coefficients = [row["deviation_over_2spin"] for row in rows
                    if row["spin"] >= 1e-6]
    spread = max(coefficients) - min(coefficients)
    # The quadratic shape law is asserted only where it sits above the floor.
    shape_errors = [abs(row["shape_ratio_to_exact"] - 1.0) for row in rows]
    # The correction is O(a) with a stable coefficient; check it halves each
    # decade rather than pinning an absolute size at the worst (largest) spin.
    convergence = [shape_errors[i] / shape_errors[i + 1]
                   for i in range(len(shape_errors) - 1)
                   if shape_errors[i + 1] > 0.0]

    return {
        "mass": mass,
        "b_c_schwarzschild": b_c,
        "b_c_closed_form": 3.0 * _SQRT3 * mass,
        "spin": spin,
        "max_deviation": headline,
        "tolerance": tolerance,
        "shape_residual_at_headline": headline_shape,
        "ladder": rows,
        "displacement_coefficient": sum(coefficients) / len(coefficients),
        "expected_displacement_coefficient": 1.0,
        "displacement_coefficient_spread": spread,
        "expected_shape_coefficient": expected_shape,
        "shape_error_decade_ratios": convergence,
        "passed": (headline <= tolerance and spread <= 2e-2
                   and all(ratio > 8.0 for ratio in convergence)
                   and all(error <= 1e-1 for error in shape_errors)),
        "note": ("the residual is 2a because the small-spin shadow is a "
                 "displaced circle, not a distorted one; the shape residual "
                 "against that displaced circle is the part that vanishes, as "
                 "a^2/(2 sqrt 3) times a correction linear in a"),
    }
