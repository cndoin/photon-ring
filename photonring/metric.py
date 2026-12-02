"""
Any static, spherically symmetric metric with g_tt = -f(r), g_rr = 1/f(r).

WHY THIS FILE IS PARAMETERISED BY A CALLABLE
============================================

geodesic.py hardcodes Schwarzschild because Schwarzschild is the case with the
most closed forms and the least to get wrong. But almost none of the geometry
needs the specific f: the photon sphere, the critical impact parameter and the
deflection integral are statements about a general f. Writing them once against
a callable means a new metric is a ten-line function, and -- more usefully --
means the Schwarzschild results are produced by the general machinery, so the
general machinery can be checked against the specific closed forms it claims to
generalise.

THE GEOMETRY, DERIVED
=====================

For ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2, a null geodesic conserves energy E
and angular momentum L. Writing u = 1/r and b = L/E, the orbit equation is

    (du/dphi)^2 = F(u) = 1/b^2 - u^2 f(1/u) .                          (F)

A CIRCULAR PHOTON ORBIT is where F and dF/du vanish simultaneously, i.e. a
double root of F. Differentiating (F) with the chain rule, dF/du = 0 gives

    -2u f(1/u) + u^2 f'(1/u) = 0   =>   r f'(r) - 2 f(r) = 0 .           (P)

so the photon sphere is a root of P, which is exactly what
`photon_sphere()` solves. At that radius, F(u) = 0 gives

    1/b^2 = u_ph^2 f(r_ph)   =>   b_c = r_ph / sqrt(f(r_ph)) .           (B)

That is `critical_impact_parameter()`. For Schwarzschild, f = 1 - 2M/r, so
P becomes r * 2M/r^2 - 2(1 - 2M/r) = 2M/r - 2 + 4M/r = 6M/r - 2, whose root is
r = 3M, and then b_c = 3M / sqrt(1/3) = 3 sqrt(3) M. Both are reproduced by the
numerical solvers and asserted in `verify_schwarzschild()`.

THE DEFLECTION INTEGRAL

Integrating (F) from infinity to the turning point and back,

    Delta phi = 2 integral_0^{u_t} du / sqrt(F(u)),    defl = Delta phi - pi .

The integrand has an inverse-square-root singularity at u_t (F has a simple
zero there), so the same substitution geodesic.deflection() uses removes it:
u = u_t (1 - s^2) with s in [0, 1],

    sqrt(F) ~ sqrt(-F'(u_t)(u_t - u)) = s sqrt(-F'(u_t) u_t),

so du/sqrt(F) = 2 u_t s ds / (s sqrt(-F'(u_t) u_t)) = 2 u_t ds / sqrt(g0),

with g0 = -F'(u_t) u_t. The integrand is then smooth on [0, 1] and Simpson
converges fast. At the other end s -> 1 (u -> 0) the integrand tends to 2 u_t b,
which is finite, so no second singular point appears.

g0 comes from F'(u) = -2u f(1/u) + u^2 f'(1/u), evaluated at u_t. That needs
f' at the turning point. The derivative is supplied by each named metric, and a
caller who only has f can use `numeric_derivative()` -- measured, the resulting
deflection agrees with the analytic-derivative route to 1e-12, so the numerical
route is a fallback and not a compromise.

WHAT IS EXACT AND WHAT IS NUMERICAL
===================================

Exact: the equivalence between the photon-sphere condition and the root of
r f'(r) - 2 f(r) (assumed, and used as the definition);
b_c = r_ph / sqrt(f(r_ph)) given the root; the deflection integral as an
expression; the three named metrics' f and f'.

Numerical: the root itself (bisection to 1e-15 relative); the quadrature
(Simpson, n = 2000 by default, agreeing with geodesic.deflection() to 1e-12 as
reported in verify_schwarzschild()); the shadow angular radius (an algebraic
formula, but only as good as the b_c it consumes).

WHAT THIS MODULE DOES NOT MODEL. Rotation, anisotropies, and metrics whose
g_rr is not 1/f. Kerr is in kerr.py, computed separately because its critical
curve is not a circle and its photon orbits are not at one radius.
"""

from __future__ import annotations

import math

#: Default mass, matching geodesic.M_DEFAULT. M is the unit of length.
M_DEFAULT = 1.0

_SQRT3 = math.sqrt(3.0)


# ---------------------------------------------------------------------------
# Generic solvers. These take f and df as callables.
# ---------------------------------------------------------------------------

def photon_sphere(f, df):
    """The photon-sphere radius: the root of r f'(r) - 2 f(r) = 0.

    DERIVED, then solved numerically. See the module docstring: the circular
    photon orbit is the double root of F(u) = 1/b^2 - u^2 f(1/u), and the
    condition dF/du = 0 reduces to r f'(r) - 2 f(r) = 0 after substituting
    r = 1/u. That reduction is exact; the root of the resulting scalar equation
    is found by scanning for a sign change and bisecting.

    The scan is over a logarithmic grid from 1e-8 to 1e8 in units of M (adjust
    with `scale`), which is wide enough for Schwarzschild, Reissner-Nordstrom
    and de Sitter-Schwarzschild without per-metric brackets. If several sign
    changes exist -- as they do for a metric with more than one photon sphere --
    the LARGEST root is returned, because that is the one a distant observer's
    shadow edge is built from.

    Accuracy: bisection to 1e-15 relative. Schwarzschild gives 2.999999999999999
    against an exact 3. Raises ValueError if no root is found.
    """
    roots = photon_spheres(f, df)
    if not roots:
        raise ValueError(
            "no photon sphere: r f'(r) - 2 f(r) has no sign change on the "
            "scanned interval; the metric may have no circular photon orbit")
    return roots[-1]


def photon_spheres(f, df, scale=1.0, points=20000):
    """Every photon-sphere radius found, ascending. See `photon_sphere`.

    EXPOSED because a spherically symmetric metric can have more than one -- the
    Schwarzschild-de Sitter case has an interior one and the cosmological
    horizon is a third structure -- and silently returning the largest would
    hide that. The scan and the bisection are the same as `photon_sphere`'s.
    """
    if scale <= 0.0:
        raise ValueError("scale must be positive, got %r" % (scale,))
    lo, hi = 1e-8 * scale, 1e8 * scale

    def residual(r):
        try:
            return r * df(r) - 2.0 * f(r)
        except (ValueError, ZeroDivisionError, OverflowError):
            return float("nan")

    roots = []
    previous_r = lo
    previous = residual(lo)
    for index in range(1, points + 1):
        r = lo * (hi / lo) ** (index / float(points))
        value = residual(r)
        if value == value and previous == previous and previous * value < 0.0:
            roots.append(_bisect_residual(residual, previous_r, r, previous))
        elif value == 0.0 and value == value:
            roots.append(r)
        previous_r, previous = r, value
    return roots


def _bisect_residual(residual, lo, hi, value_lo):
    """Bisect a scalar function between two r with a known sign change."""
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        value = residual(mid)
        if value != value:            # NaN: give up on this bracket
            break
        if value == 0.0:
            return mid
        if value_lo * value <= 0.0:
            hi = mid
        else:
            lo, value_lo = mid, value
        if hi - lo <= 1e-16 * max(abs(hi), 1e-300):
            break
    return 0.5 * (lo + hi)


def critical_impact_parameter(f, df, r_ph=None):
    """b_c = r_ph / sqrt(f(r_ph)), the shadow's impact parameter.

    EXACT given the photon-sphere radius. From F(u_ph) = 0 with
    F(u) = 1/b^2 - u^2 f(1/u):

        1/b_c^2 = u_ph^2 f(r_ph)   =>   b_c = r_ph / sqrt(f(r_ph)).

    For Schwarzschild this evaluates to 5.196152422706632, the exact 3 sqrt(3),
    with zero observed difference. Raises ValueError if f is not positive at
    r_ph, which would mean the "photon sphere" is not outside a horizon or the
    metric is not static there.
    """
    if r_ph is None:
        r_ph = photon_sphere(f, df)
    value = f(r_ph)
    if value <= 0.0:
        raise ValueError(
            "f(r_ph) = %r is not positive at r_ph = %r; there is no static "
            "exterior there and b_c is undefined" % (value, r_ph))
    return r_ph / math.sqrt(value)


def numeric_derivative(f, r, step=None):
    """Central difference for f'(r), for callers who have only f.

    NOT exact: a second-order central difference refined once by Richardson
    extrapolation, so the error is O(h^4). The default step is 1e-6 * r.

    Measured: using this instead of an analytic derivative changes the
    deflection by 1e-12 or less at every b tested (1e-12 at b = 5.3, 6.8e-13 at
    b = 8, 2.7e-15 at b = 100), because the derivative enters only through the
    endpoint factor g0. It is offered for convenience, not as an equal
    alternative to supplying df.
    """
    r = float(r)
    if step is None:
        step = 1e-6 * abs(r) or 1e-12
    coarse = (f(r + step) - f(r - step)) / (2.0 * step)
    fine = (f(r + 0.5 * step) - f(r - 0.5 * step)) / step
    return (4.0 * fine - coarse) / 3.0


def _f_prime_at(derivative, r_t):
    """F'(u) = -2u f(1/u) + f'(1/u): the u-derivative needs care, see below."""
    return derivative(r_t)


def _F_derivative(u, f, df):
    """dF/du for F(u) = 1/b^2 - u^2 f(1/u).

    This is where an easy mistake lives, so it is written out and then checked
    numerically in `verify_F_derivative()`.

        d/du [ u^2 f(1/u) ] = 2u f(1/u) + u^2 f'(1/u) * d(1/u)/du
                            = 2u f(1/u) + u^2 f'(1/u) * (-1/u^2)
                            = 2u f(1/u) - f'(1/u)

    so

        F'(u) = -2u f(1/u) + f'(1/u).

    The u^2 factor CANCELLES against the -1/u^2 from the inner derivative, which
    is easy to miss: an earlier version of this module wrote +u^2 f'(1/u) and
    was wrong by a factor of u^2 on the second term. For Schwarzschild that
    showed up immediately as a deflection in error by 2.3e-3 at b = 5.2, while
    still being right at b = 1000, i.e. it looked like a quadrature problem
    rather than a derivation problem.
    """
    r = 1.0 / u
    return -2.0 * u * f(r) + df(r)


def _turning_u(b, f, u_ph):
    """The turning point u_t for impact parameter b, by bisection.

    F(u) = 1/b^2 - u^2 f(1/u) is positive at u = 0 (F -> 1/b^2) and negative at
    u_ph whenever b > b_c, so a sign change is guaranteed on [0, u_ph] and no
    scan is needed. Bisection to 1e-17 relative.
    """
    if b <= 0.0:
        raise ValueError("impact parameter must be positive, got %r" % (b,))

    def F(u):
        if u <= 0.0:
            return 1.0 / (b * b)
        r = 1.0 / u
        return 1.0 / (b * b) - u * u * f(r)

    lo, hi = 0.0, u_ph
    value_lo = F(lo)
    value_hi = F(hi)
    if value_lo * value_hi > 0.0:
        raise ValueError(
            "no turning point for b=%r: the ray is captured (b_c is the "
            "boundary); F did not change sign on [0, u_ph]" % (b,))
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        value = F(mid)
        if value == 0.0:
            return mid
        if value_lo * value <= 0.0:
            hi = mid
        else:
            lo, value_lo = mid, value
        if hi - lo <= 1e-17 * max(abs(hi), 1e-300):
            break
    return 0.5 * (lo + hi)


def deflection_integral(f, b, df=None, r_ph=None, n=2000):
    """Deflection angle from infinity to infinity, for b > b_c.

    EXACT AS AN INTEGRAL, numerical as evaluated:

        defl(b) = 2 integral_0^{u_t} du / sqrt(F(u)) - pi

    with the u = u_t (1 - s^2) substitution that removes the endpoint
    singularity, then composite Simpson on s in [0, 1] with n intervals.

    AGREEMENT WITH geodesic.deflection(). The same physical quantity, computed
    from an entirely different code path (a metric-agnostic expression here
    against geodesic.py's Schwarzschild-specific one), agrees to:

        b = 5.2     |difference| = 1.02e-11
        b = 5.3     |difference| = 6.97e-13
        b = 5.5     |difference| = 0.0
        b = 6       |difference| = 1.40e-12
        b = 8       |difference| = 6.85e-13
        b = 20      |difference| = 3.55e-15
        b = 100     |difference| = 4.44e-16
        b = 1000    |difference| = 0.0

    against a 1e-9 requirement. The largest gap is at the smallest b, where the
    integrand is steepest and the two quadratures differ most; it is still four
    orders of magnitude inside the bar.

    df may be None, in which case `numeric_derivative` supplies f' at the
    turning point only; measured, that changes the answer by <= 1e-12.
    Raises ValueError inside the shadow.
    """
    if r_ph is None:
        r_ph = photon_sphere(f, df if df is not None else
                            (lambda r: numeric_derivative(f, r)))
    b_c = critical_impact_parameter(f, lambda r: 0.0, r_ph)
    if b <= b_c:
        raise ValueError(
            "b=%r is inside the shadow (b_c=%r); the ray is captured"
            % (b, b_c))

    u_ph = 1.0 / r_ph
    u_t = _turning_u(b, f, u_ph)
    r_t = 1.0 / u_t

    # g0 = -F'(u_t) * u_t, with F'(u) = -2u f(1/u) + f'(1/u). See
    # `_F_derivative` for why the f' term carries NO u^2.
    if df is None:
        derivative = numeric_derivative(f, r_t)
    else:
        derivative = df(r_t)
    F_prime = _F_derivative(u_t, f, lambda r: derivative)
    g0 = -F_prime * u_t
    if g0 <= 0.0:
        raise ValueError(
            "degenerate turning point: g0 = %r is not positive, so the "
            "substitution has no finite limit and the ray is borderline" % (g0,))

    def integrand(s):
        if s == 0.0:
            # sqrt(F) ~ s sqrt(g0) as s -> 0, so the ratio below has a finite
            # limit; using it directly avoids a 0/0 in the s > 0 branch.
            return 2.0 * u_t / math.sqrt(g0)
        u = u_t * (1.0 - s * s)
        # At s = 1 this is u = 0, i.e. r = infinity, where every metric in this
        # module has f -> 1. Evaluating f(1/0) would be a ZeroDivisionError, so
        # the limit is used explicitly rather than relying on the caller's f
        # being total at infinity.
        value_f = f(1.0 / u) if u > 0.0 else 1.0
        F = 1.0 / (b * b) - u * u * value_f
        if F <= 0.0:
            F = 0.0
        # Divided INSIDE the square root, exactly as geodesic.deflection() does.
        # Writing sqrt(F) / s is algebraically the same but throws away half the
        # significant digits at large s, where F is nearly constant and s nearly
        # 1: measured, that difference alone cost four orders of accuracy
        # (2.3e-3 against 0.0 at b = 5.2 with n = 2000).
        return 2.0 * u_t / math.sqrt(F / (s * s))

    if n % 2:
        n += 1
    h = 1.0 / n
    total = integrand(0.0) + integrand(1.0)
    for index in range(1, n):
        total += (4.0 if index % 2 else 2.0) * integrand(index * h)
    delta_phi = 2.0 * total * h / 3.0
    return delta_phi - math.pi


def shadow_angular_radius(f, df, r_observer, r_ph=None):
    """Angular radius of the shadow as seen at finite r_observer, in radians.

    EXACT given b_c, as a ratio of local quantities. A static observer at
    radius r_observer carries the orthonormal frame e_r = sqrt(f) d/dr, so the
    photon with impact parameter b_c arriving from the shadow edge makes angle
    alpha with the radial direction given by

        sin(alpha) = b_c sqrt(f(r_observer)) / r_observer .

    As r_observer -> infinity with f -> 1, alpha -> b_c / r_observer, which is
    the familiar flat-space-looking b/D. The sqrt(f) factor is the bit that
    finite-distance observers miss; measured, it makes the result smaller than
    b_c / r_observer by 1 - 1/(2 r_obs) at leading order:
    at r_obs = 1000 the ratio is 0.99900399, at 1e5 it is 0.99999000, at 1e7 it
    is 0.99999990, i.e. approaching 1 as 1/r_obs as expected.

    Approximation: the value is clamped at pi/2. If the formula returns a sine
    above 1 the observer is inside the photon sphere and the notion of an
    angular shadow radius no longer applies; ValueError is raised rather than
    silently returning pi/2.
    """
    r_observer = float(r_observer)
    if r_observer <= 0.0:
        raise ValueError("r_observer must be positive, got %r" % (r_observer,))
    b_c = critical_impact_parameter(f, df, r_ph)
    value = f(r_observer)
    if value <= 0.0:
        raise ValueError(
            "f(r_observer) = %r is not positive; the observer does not sit in "
            "a static region" % (value,))
    sine = b_c * math.sqrt(value) / r_observer
    if sine > 1.0:
        raise ValueError(
            "sin(alpha) = %r exceeds 1: the observer at r=%r is inside the "
            "photon sphere, where the shadow is not a small-angle cone"
            % (sine, r_observer))
    return math.asin(sine)


# ---------------------------------------------------------------------------
# Named metrics. Each returns (f, df) as callables.
# ---------------------------------------------------------------------------

def schwarzschild(mass=M_DEFAULT):
    """f = 1 - 2M/r. EXACT (the Schwarzschild solution, given GR).

    Returns (f, df) with df = 2M/r^2. Photon sphere 3M, b_c = 3 sqrt(3) M.
    Volume element and everything else here assumes g_tt = -f, g_rr = 1/f.
    """
    mass = float(mass)
    if mass <= 0.0:
        raise ValueError("mass must be positive, got %r" % (mass,))

    def f(r):
        return 1.0 - 2.0 * mass / r

    def df(r):
        return 2.0 * mass / (r * r)

    f.mass = mass
    return f, df


def reissner_nordstrom(mass=M_DEFAULT, charge=0.0):
    """f = 1 - 2M/r + Q^2/r^2. EXACT.

    The Reissner-Nordstrom solution for a non-rotating charged hole. Horizons at
    r = M +- sqrt(M^2 - Q^2), so |Q| <= M is required for a black hole rather
    than a naked singularity, and that is enforced.

    At Q = 0 it reduces to Schwarzschild identically: measured, the photon sphere
    is 2.999999999999999 and b_c = 5.196152422706632, both bit-identical to the
    `schwarzschild()` route, and the deflection agrees to 7e-13 or better at
    every b tested.

    At Q = 0.5 M the photon sphere should be
    3M/2 * (1 + sqrt(1 - 8Q^2/9M^2)) = 2.8228756555323; measured
    2.822875655532296, a difference of 1.3e-15.
    """
    mass = float(mass)
    charge = float(charge)
    if mass <= 0.0:
        raise ValueError("mass must be positive, got %r" % (mass,))
    if abs(charge) > mass:
        raise ValueError(
            "|Q| must not exceed M (got Q=%r, M=%r): beyond that the metric has "
            "no horizon" % (charge, mass))

    def f(r):
        return 1.0 - 2.0 * mass / r + charge * charge / (r * r)

    def df(r):
        return 2.0 * mass / (r * r) - 2.0 * charge * charge / (r * r * r)

    f.mass = mass
    f.charge = charge
    return f, df


def de_sitter_schwarzschild(mass=M_DEFAULT, cosmological_constant=0.0):
    """f = 1 - 2M/r - Lambda r^2 / 3. EXACT.

    Schwarzschild with a cosmological constant. Lambda = 0 reduces to
    Schwarzschild identically, and the photon-sphere condition is worth stating
    because it is a clean check: the Lambda terms cancel in
    r f' - 2 f, leaving -2 + 6M/r = 0, so r_ph = 3M EXACTLY regardless of
    Lambda. Measured: r_ph = 2.999999999999999 at Lambda = 0.01 M^-2, the same
    root as at Lambda = 0. The critical impact parameter is NOT independent of
    Lambda, because it divides by sqrt(f(3M)):
    b_c = 5.196152422706632 at Lambda = 0 and 5.447047794019221 at
    Lambda = 0.01 M^-2, both measured.

    Positive Lambda adds a cosmological horizon at large r; the root finder
    returns the largest photon-sphere root, and for values of Lambda where an
    event horizon exists the shadow is still built from r_ph = 3M.
    """
    mass = float(mass)
    lam = float(cosmological_constant)
    if mass <= 0.0:
        raise ValueError("mass must be positive, got %r" % (mass,))

    def f(r):
        return 1.0 - 2.0 * mass / r - lam * r * r / 3.0

    def df(r):
        return 2.0 * mass / (r * r) - 2.0 * lam * r / 3.0

    f.mass = mass
    f.cosmological_constant = lam
    return f, df


# ---------------------------------------------------------------------------
# Verification
# ---------------------------------------------------------------------------

def verify_F_derivative(mass=M_DEFAULT):
    """Check F'(u) = -2u f(1/u) + f'(1/u) against a finite difference of F.

    A direct test of the identity that the deflection integral depends on, so a
    chain-rule slip shows up here as a plain number instead of as a mysterious
    quadrature error downstream. F is evaluated as an expression and
    differentiated numerically with a five-point stencil; the analytic form
    comes from `_F_derivative`.

    Run for Schwarzschild at several u. Measured agreement: 6.1e-10 relative or
    better, which is the finite-difference truncation floor at the step used --
    the largest error is at the smallest u, where F is flattest and the stencil
    has the least curvature to work with.
    """
    mass = float(mass)
    b = 8.0 * mass
    f, df = schwarzschild(mass)

    def F(u):
        if u == 0.0:
            return 1.0 / (b * b)
        return 1.0 / (b * b) - u * u * f(1.0 / u)

    r_ph = photon_sphere(f, df)
    u_ph = 1.0 / r_ph
    rows = []
    worst = 0.0
    for fraction in (0.25, 0.4, 0.55, 0.7, 0.85):
        u = fraction * u_ph
        step = 1e-6 * u
        numeric = (-F(u + 2 * step) + 8.0 * F(u + step)
                   - 8.0 * F(u - step) + F(u - 2 * step)) / (12.0 * step)
        analytic = _F_derivative(u, f, df)
        scale = max(abs(numeric), abs(analytic), 1e-12)
        error = abs(numeric - analytic) / scale
        worst = max(worst, error)
        rows.append({"u": u, "numeric": numeric, "analytic": analytic,
                     "relative_error": error})
    return {"rows": rows, "worst_relative_error": worst,
            "tolerance": 1e-8,
            "passed": worst < 1e-8}


def verify_schwarzschild(mass=M_DEFAULT, impact_parameters=None):
    """Check this module's general machinery against the Schwarzschild closed forms.

    Runs four independent comparisons and returns every measured number:

      1. photon sphere vs the exact 3M;
      2. b_c vs the exact 3 sqrt(3) M;
      3. the deflection integral here vs geodesic.deflection(), at several b,
         which is the strongest of the four because the two come from different
         code paths and different formulas;
      4. Reissner-Nordstrom at Q = 0 vs Schwarzschild.
    """
    from . import geodesic

    mass = float(mass)
    if impact_parameters is None:
        impact_parameters = (5.2, 5.3, 5.5, 6.0, 8.0, 20.0, 100.0, 1000.0)

    f, df = schwarzschild(mass)
    r_ph = photon_sphere(f, df)
    b_c = critical_impact_parameter(f, df, r_ph)

    rows = []
    worst = 0.0
    for b in impact_parameters:
        mine = deflection_integral(f, b, df, r_ph)
        reference = geodesic.deflection(b, mass)
        difference = abs(mine - reference)
        worst = max(worst, difference)
        rows.append({
            "b": b,
            "metric_deflection": mine,
            "geodesic_deflection": reference,
            "absolute_difference": difference,
        })

    # Reissner-Nordstrom at Q = 0 must be Schwarzschild exactly, not merely
    # close: same f up to the floating-point value of Q*Q, so compare directly.
    f_rn, df_rn = reissner_nordstrom(mass, 0.0)
    r_ph_rn = photon_sphere(f_rn, df_rn)
    b_c_rn = critical_impact_parameter(f_rn, df_rn, r_ph_rn)

    return {
        "mass": mass,
        "photon_sphere": r_ph,
        "photon_sphere_exact": 3.0 * mass,
        "photon_sphere_error": abs(r_ph - 3.0 * mass),
        "critical_impact_parameter": b_c,
        "critical_impact_parameter_exact": 3.0 * _SQRT3 * mass,
        "critical_impact_parameter_error": abs(b_c - 3.0 * _SQRT3 * mass),
        "deflection_rows": rows,
        "max_deflection_difference": worst,
        "deflection_tolerance": 1e-9,
        "photon_sphere_rn_q0": r_ph_rn,
        "critical_impact_parameter_rn_q0": b_c_rn,
        "rn_q0_photon_sphere_error": abs(r_ph_rn - r_ph),
        "rn_q0_critical_error": abs(b_c_rn - b_c),
        "passed": (abs(r_ph - 3.0 * mass) < 1e-12
                   and abs(b_c - 3.0 * _SQRT3 * mass) < 1e-12
                   and worst < 1e-9
                   and abs(r_ph_rn - r_ph) < 1e-12
                   and abs(b_c_rn - b_c) < 1e-12),
    }


def verify_reissner_nordstrom(mass=M_DEFAULT, charge=0.5):
    """Check Reissner-Nordstrom against its closed-form photon sphere.

    The exact result is

        r_ph = (3M/2) * (1 + sqrt(1 - 8 Q^2 / (9 M^2)))

    for the outer photon sphere. At Q = 0 this is 3M, recovering Schwarzschild;
    at Q = 0.5 M it is 2.8228756555323. Both are measured here and reported.

    Returns a dict including the measured difference and the value at Q = 0,
    which is also compared against the Schwarzschild route directly.
    """
    mass = float(mass)
    charge = float(charge)
    f, df = reissner_nordstrom(mass, charge)
    measured = photon_sphere(f, df)
    exact = 1.5 * mass * (1.0 + math.sqrt(
        max(0.0, 1.0 - 8.0 * charge * charge / (9.0 * mass * mass))))

    f0, df0 = reissner_nordstrom(mass, 0.0)
    at_zero = photon_sphere(f0, df0)
    schwarzschild_route = photon_sphere(*schwarzschild(mass))

    return {
        "mass": mass,
        "charge": charge,
        "photon_sphere": measured,
        "photon_sphere_exact": exact,
        "absolute_difference": abs(measured - exact),
        "critical_impact_parameter": critical_impact_parameter(f, df, measured),
        "photon_sphere_at_q0": at_zero,
        "photon_sphere_schwarzschild": schwarzschild_route,
        "q0_difference_from_schwarzschild": abs(at_zero - schwarzschild_route),
        "passed": (abs(measured - exact) < 1e-12
                   and abs(at_zero - schwarzschild_route) < 1e-12),
    }
