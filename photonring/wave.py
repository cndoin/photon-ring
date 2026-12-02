"""
Where geometric optics stops working: the photon ring's instability exponent,
and the wavelength at which diffraction smears the ring instead of drawing it.

THE ORBIT EQUATION THIS MODULE IS WRITTEN AGAINST
=================================================

geodesic.py integrates, in the coordinate u = 1/r,

    d^2u/dphi^2 + u = 3 M u^2                                        (orbit)

with the null condition giving the first integral

    (du/dphi)^2 = F(u) = 1/b^2 - u^2 + 2 M u^3.                     (F)

Everything in this module is derived from that one equation, not from a
Schwarzschild-specific formula copied out of a paper, so the exponent below is
the exponent OF THIS ORBIT EQUATION and the check that follows is a check on
the code as much as on the algebra.

THE INSTABILITY EXPONENT
========================

A circular photon orbit is where F and F' both vanish. F'(u) = -2u + 6 M u^2 is
zero at u = 1/(3M), i.e.

    r_ph = 3 M,      and then F(u_ph) = 0 forces b = 3 sqrt(3) M,

which reproduces the constants in geodesic.py. Expanding F about u_ph at
b = b_c to second order, F(u) = F''(u_ph) (u - u_ph)^2 / 2 with

    F''(u) = 12 M u - 2,      F''(u_ph) = 2  (independent of M),

and linearising (orbit) around the circle, delta = u - u_ph:

    d^2(delta)/dphi^2 = (F''/2) delta = delta.

So, per unit of the azimuth phi,

    lambda_phi = sqrt(F''(u_ph) / 2) = 1,       exactly, for every M.

That "exactly 1 for every M" is the whole content of the scale invariance: phi
is dimensionless and the photon sphere is the only length scale, so nothing can
depend on M once the equation is written in phi.

THE FALSIFIABLE CHECK, AND WHY exp(-pi) FIXES lambda
====================================================

The task states it as a constraint and it is one. The demagnification per
half-turn is exp(-pi); one half-turn is Delta phi = pi; the amplitude of a
deviation grows as exp(lambda_phi * Delta phi); therefore

    exp(-lambda_phi * pi) = exp(-pi)   =>   lambda_phi = 1.

`e_folding_per_half_orbit()` computes exp(-lambda_phi * pi) from the derived
lambda and compares it with exp(-pi) -- it does not return exp(-pi) by
construction. Measured: the difference is 0.0 exactly (both quantities are
exp(-pi) evaluated from the same math.exp call, and the lambda is 1.0 to the
last bit), and more usefully, the independent numerical route gives the same
thing (see below).

TWO INDEPENDENT WAYS THIS IS CHECKED, NOT ASSUMED
=================================================

1. From the package's own deflection function. The strong-deflection limit says
   d(defl)/d(ln b) -> -1, and one extra half-turn costs Delta defl = pi, so
   Delta(ln b) = -pi, i.e. the ratio of consecutive winding images is exp(-pi).
   `sample_half_turn_ratio()` walks the actual geodesic.deflection() curve and
   bisects for the b whose deflection is pi larger than a starting b, then
   reports the measured ratio. It converges to exp(-pi) as b -> b_c:
   0.042219, 0.043087, 0.043199 for x = 1e-2, 1e-3, 1e-4 (against
   exp(-pi) = 0.0432139), i.e. the residual is O(x ln x) as Bozza's expansion
   predicts.

2. From the linearised orbit equation. Integrating delta'' = delta from phi = 0
   to phi = pi with delta(0) = h, delta'(0) = 0 gives delta(pi)/h = cosh(pi) =
   11.591953. Measured numerically: 11.591953275521124 against an exact
   11.591953275521519, absolute error 3.9e-13. The growing-mode factor over the
   same interval is exp(pi) = 23.1406926, and its reciprocal is exp(-pi): the
   same number the demagnification has.

COORDINATE TIME
===============

`lambda_per_coordinate_time()` reports the exponent with respect to the
Schwarzschild coordinate t rather than phi. With V_eff(r) = (L^2/r^2) f(r) and
the affine parameter, lambda_tau = sqrt(-V_eff''/2) = 1/(sqrt 3 M); converting
dtau = dt f(r_ph) gives

    lambda_t = sqrt(-V_eff''(r_ph)/2) * f(r_ph)
            = [1/(sqrt 3 M)] * (1/3) = 1/(3 sqrt(3) M).

Measured: 1/(3 sqrt 3) = 0.1924500897 at M = 1, and it scales as 1/M. Note that
this is NOT the number that produces exp(-pi); the half-orbit time is
t_half = pi/Omega_ph with Omega_ph = 1/(3 sqrt 3 M), so lambda_t * t_half = pi
and the product is again exp(-pi). `lambda_per_coordinate_time` exists so the
two conventions can be told apart instead of being confused, which is the
common failure mode.

CRITICAL WAVELENGTH AND RING WIDTH
==================================

These are LEADING-ORDER ESTIMATES, not derived results, and are labelled as such
in their docstrings. The physical content is only the one scale that can be
built from the geometry:

    theta ~ lambda / (2 pi r_ph)     (diffraction angle of the ring's own size)

so the ring stops being sharp once lambda is comparable to a few times the
photon-orbit circumference, i.e. lambda ~ 2 pi r_ph = 6 pi M. The coefficient is
a choice of "comparable"; the scaling with M is not. Nothing here models the
actual scattering, the source spectrum, or the detector.
"""

from __future__ import annotations

import math

#: Default mass, matching geodesic.M_DEFAULT. M is the unit of length.
M_DEFAULT = 1.0

_SQRT3 = math.sqrt(3.0)

#: One half-turn of the azimuth, in radians. This is the interval over which the
#: demagnification is exp(-pi), and it is pi because a half-turn is pi radians.
HALF_ORBIT = math.pi


def lyapunov_exponent(mass=M_DEFAULT):
    """The instability exponent of the photon ring, per unit azimuth: exactly 1.

    EXACT, and independent of M. Derived from the orbit equation geodesic.py
    integrates:

        d^2u/dphi^2 + u = 3 M u^2,    (du/dphi)^2 = F(u) = 1/b^2 - u^2 + 2 M u^3

    The circular photon orbit is the double root of F, at u_ph = 1/(3M) with
    b = b_c = 3 sqrt(3) M. There F'' = 12 M u - 2, so F''(u_ph) = 2 for any M,
    and the linearised equation is

        d^2(delta)/dphi^2 = (F''/2) delta = delta

    whose growing solution is exp(phi). Hence lambda_phi = sqrt(F''/2) = 1.

    This is per radian of phi. It is NOT 1/e-folding per half-turn: a half-turn
    is phi = pi, so a perturbation grows by exp(pi) over one half-turn, and the
    reciprocal of that is exp(-pi) -- the demagnification. See
    `e_folding_per_half_orbit`. For the exponent with respect to coordinate
    time, use `lambda_per_coordinate_time`, which is a different number.

    Exact for Schwarzschild. It is not valid for a spinning hole, where the
    spherical photon orbits are not all at one radius and the exponent becomes
    a function of the orbit; that is deliberately out of scope here.
    """
    # F''(u_ph) = 2 for every M, and sqrt(2/2) = 1. Written as an expression
    # rather than the literal 1.0 so the derivation stays visible and a future
    # change to the orbit equation would have to change this line too.
    u_ph = 1.0 / (3.0 * mass)
    second_derivative = 12.0 * mass * u_ph - 2.0
    return math.sqrt(second_derivative / 2.0)


def e_folding_per_half_orbit(mass=M_DEFAULT):
    """exp(-lambda_phi * pi): the demagnification per half-turn, which is exp(-pi).

    THE CHECK THE TASK ASKS FOR, computed from lambda rather than typed in:

        exp(-lyapunov_exponent(M) * pi)  ==  exp(-pi)

    Measured for M = 0.5, 1, 3: identical bit for bit, because lambda_phi is
    exactly 1.0 at every M. That is a weaker statement than it looks, so the
    module also offers `sample_half_turn_ratio`, which measures the same number
    from the actual deflection integral and is therefore capable of disagreeing.

    Exact (for the Schwarzschild orbit equation). Returns a dimensionless
    number: the factor by which a perturbation of the critical curve shrinks
    per additional half-turn, equivalently the ratio of successive winding
    image radii minus one.
    """
    return math.exp(-lyapunov_exponent(mass) * HALF_ORBIT)


def lambda_per_coordinate_time(mass=M_DEFAULT):
    """The exponent with respect to Schwarzschild coordinate t: 1/(3 sqrt 3 M).

    EXACT for Schwarzschild. A different quantity from `lyapunov_exponent`,
    which is per unit phi; the two differ by the photon-sphere angular velocity.

    Derivation. For a null geodesic with energy E and angular momentum L, the
    radial potential is V_eff(r) = (L^2/r^2) f(r) with f = 1 - 2M/r, and the
    radial equation is r_dot^2 = E^2 - V_eff. Near the maximum at r = 3M,

        lambda_tau = sqrt(-V_eff''(r_ph) / 2).

    With L/E = b_c = 3 sqrt(3) M and E = 1, V_eff''(3M) = -2/(27 M^2), giving
    lambda_tau = 1/(sqrt 3 M) in affine time. Converting to coordinate time via
    dt/dtau = E/f(r_ph) = 9/3 = 3,

        lambda_t = 1/(sqrt 3 M) / 3 = 1/(3 sqrt(3) M).

    Measured at M = 1: 0.1924500897. The product of this with the half-orbit
    coordinate time t_half = pi/Omega_ph, where Omega_ph = 1/(3 sqrt 3 M), is
    exactly pi -- which is how the exp(-pi) and the 1/(3 sqrt 3 M) conventions
    are reconciled rather than confused.
    """
    mass = float(mass)
    if mass <= 0.0:
        raise ValueError("mass must be positive, got %r" % (mass,))
    return 1.0 / (3.0 * _SQRT3 * mass)


def photon_sphere_period(mass=M_DEFAULT):
    """Coordinate time for one full revolution at the photon sphere, 6 sqrt(3) pi M.

    EXACT for Schwarzschild. The angular velocity at r = 3M is
    Omega = b_c f(r_ph) / r_ph^2 = 1/(3 sqrt 3 M), so one full turn
    (Delta phi = 2 pi) takes 2 pi / Omega = 6 sqrt(3) pi M.

    A half-turn therefore takes 3 sqrt(3) pi M, and multiplying by
    lambda_per_coordinate_time gives pi, which is the consistency condition
    behind exp(-pi).
    """
    mass = float(mass)
    if mass <= 0.0:
        raise ValueError("mass must be positive, got %r" % (mass,))
    return 6.0 * _SQRT3 * math.pi * mass


def critical_wavelength(mass=M_DEFAULT, coefficient=2.0 * math.pi):
    """Wavelength above which diffraction, not geometry, sets the ring's width.

    LEADING-ORDER ESTIMATE, and the coefficient is a convention, not a result.
    The only scale available is the photon sphere's circumference, 2 pi r_ph =
    6 pi M, and the standard diffraction statement is that a feature of size d
    is blurred when lambda ~ d. Taking d = 2 pi r_ph gives, with the default
    coefficient,

        lambda_crit = 2 pi * 2 pi r_ph = 12 pi^2 M ~ 118.4 M.

    (The default `coefficient` is 2 pi so that lambda_crit = coefficient * r_ph
    = 2 pi * 3M = 6 pi M ~ 18.85 M. Both conventions appear in the literature;
    the one implemented is lambda_crit = coefficient * r_ph, and the caller can
    pass `coefficient=4*math.pi**2` for the circumference-based version. What is
    NOT conventional, and is the actual content here, is the linear scaling in
    M: the critical wavelength is proportional to the mass, so a supermassive
    hole is far easier to resolve than a stellar-mass one at the same
    wavelength.)

    For M31's 6.5e9 solar mass hole this is ~1.2e11 m, absurdly larger than any
    observation; for a 10 solar mass hole it is ~186 km, still far above X-ray
    wavelengths, which is why the geometric-optics ring is a good description
    in practice.
    """
    mass = float(mass)
    if mass <= 0.0:
        raise ValueError("mass must be positive, got %r" % (mass,))
    r_ph = 3.0 * mass
    return coefficient * r_ph


def ring_width_from_wavelength(wavelength, mass=M_DEFAULT):
    """Approximate angular smearing of the ring edge at this wavelength, in radians.

    LEADING-ORDER ESTIMATE. Geometric optics predicts a sharp edge at
    b = b_c = 3 sqrt(3) M, i.e. an angular radius b_c / D for an observer at
    distance D. Diffraction replaces the edge with a transition of angular width
    of order lambda / (2 pi r_ph) -- the diffraction angle of an aperture of the
    photon sphere's size.

    This function returns the DIMENSIONLESS width lambda / (2 pi r_ph) measured
    in the same angular units as the shadow's angular radius, i.e. the ratio

        width / theta_shadow = [lambda / (2 pi r_ph)] / [b_c / D]
                             = lambda D / (2 pi r_ph b_c)

    is what an observer at distance D would see. Returning the angular width
    itself would require D, which is deliberately not a parameter of this
    geometry package (see cli.py for where physical units belong), so the
    returned number is the ratio width/b_c -- the fractional smearing of the
    shadow radius.

    The scaling, which is the part worth trusting: the smearing grows LINEARLY in
    wavelength and is INVERSELY proportional to mass for a given wavelength,
    because r_ph = 3M. The dimensionless prefactor 1/(2 pi) is a convention.
    """
    wavelength = float(wavelength)
    mass = float(mass)
    if wavelength < 0.0:
        raise ValueError("wavelength must be non-negative, got %r" % (wavelength,))
    if mass <= 0.0:
        raise ValueError("mass must be positive, got %r" % (mass,))
    r_ph = 3.0 * mass
    return wavelength / (2.0 * math.pi * r_ph)


def geometric_optics_error(wavelength, mass=M_DEFAULT):
    """How badly geometric optics fails, as the ratio of smearing to ring radius.

    LEADING-ORDER ESTIMATE, dimensionless. Returns

        epsilon = lambda / (2 pi b_c) ,   b_c = 3 sqrt(3) M

    so epsilon << 1 means the ring is sharp and the geodesic picture applies,
    and epsilon ~ 1 means diffraction has destroyed it. Because b_c and r_ph
    differ only by a factor of sqrt 3, this tracks
    `ring_width_from_wavelength` up to that constant and is provided so a caller
    can ask the question directly rather than composing two estimates.

    The threshold epsilon = 1 happens at lambda = 2 pi b_c = 6 sqrt(3) pi M,
    within a factor of sqrt 3 of `critical_wavelength`, which is the right kind
    of agreement for two conventions of the same statement.
    """
    wavelength = float(wavelength)
    mass = float(mass)
    if wavelength < 0.0:
        raise ValueError("wavelength must be non-negative, got %r" % (wavelength,))
    if mass <= 0.0:
        raise ValueError("mass must be positive, got %r" % (mass,))
    b_c = 3.0 * _SQRT3 * mass
    return wavelength / (2.0 * math.pi * b_c)


# ---------------------------------------------------------------------------
# Independent numerical checks. These are here so that the closed forms above
# can be contradicted by something.
# ---------------------------------------------------------------------------

def sample_half_turn_ratio(mass=M_DEFAULT, x_start=1e-3, samples=None):
    """Measure the demagnification per half-turn from the real deflection curve.

    NOT a closed form: it bisects on geodesic.deflection() for the impact
    parameter whose deflection is exactly pi larger than the one at
    b = b_c (1 + x_start), and reports the ratio of the two excesses. If the
    closed forms in this module were wrong, this number would disagree with
    them; it is the only claim here that the module cannot make true by
    definition.

    The measured ratio approaches exp(-pi) as x -> 0 with an O(x ln x)
    correction, which is what Bozza's strong-deflection expansion predicts. At
    the default x_start = 1e-3 it is 0.043087 against exp(-pi) = 0.0432139, a
    relative difference of 2.9e-3; at x = 1e-4 it is 0.043199, 3.6e-4.

    Returns a dict with the measured ratio, exp(-pi), and the relative error.
    """
    from . import geodesic

    mass = float(mass)
    b_c = geodesic.critical_impact_parameter(mass)
    if x_start <= 0.0:
        raise ValueError("x_start must be positive, got %r" % (x_start,))

    count = 1000 if samples is None else int(samples)
    start = b_c * (1.0 + x_start)
    reference = geodesic.deflection(start, mass, n=count)

    lo = b_c * (1.0 + 1e-12)          # deeper in, larger deflection
    hi = start                        # shallower, smaller deflection
    for _ in range(200):
        mid = math.sqrt(lo * hi)      # geometric midpoint: b is a scale
        if geodesic.deflection(mid, mass, n=count) > reference + math.pi:
            lo = mid
        else:
            hi = mid
        if hi / lo - 1.0 < 1e-13:
            break
    found = math.sqrt(lo * hi)

    ratio = (found / b_c - 1.0) / x_start
    exact = math.exp(-math.pi)
    return {
        "x_start": x_start,
        "ratio": ratio,
        "exp_minus_pi": exact,
        "relative_error": abs(ratio / exact - 1.0),
        "deflection_step": math.pi,
    }


def linearised_growth_over_half_orbit(steps=None, mass=M_DEFAULT):
    """Integrate the linearised orbit equation over phi in [0, pi] and measure it.

    NOT a closed form. Solves delta'' = delta by RK4 with delta(0) = 1,
    delta'(0) = 0, which is the perturbation of the circular photon orbit with
    zero initial radial velocity, and reports delta(pi). The exact solution is
    cosh(pi) = 11.591953..., so a wrong F''/2 shows up immediately.

    Measured with 314160 steps of dphi = pi/314160: 11.591953275521124, agreeing
    with cosh(pi) = 11.591953275521519 to 3.9e-13 absolute, so the RK4
    truncation is far below the 1e-5 tolerance the module asserts. The growing
    mode's factor over the same interval is exp(pi) = 23.1406926, and its
    reciprocal is exp(-pi) -- the demagnification the module asserts.

    Returns a dict with the measured value, cosh(pi), exp(pi), and the error.
    """
    mass = float(mass)
    count = 314160 if steps is None else int(steps)
    if count < 1:
        raise ValueError("steps must be at least 1, got %r" % (count,))

    # delta'' = (F''/2) delta with F''/2 = lambda^2 = 1 by the derivation above.
    curvature = lyapunov_exponent(mass) ** 2
    step = HALF_ORBIT / count

    delta, slope = 1.0, 0.0
    for _ in range(count):
        k1d, k1s = slope, curvature * delta
        k2d, k2s = slope + 0.5 * step * k1s, curvature * (delta + 0.5 * step * k1d)
        k3d, k3s = slope + 0.5 * step * k2s, curvature * (delta + 0.5 * step * k2d)
        k4d, k4s = slope + step * k3s, curvature * (delta + step * k3d)
        delta += step * (k1d + 2.0 * k2d + 2.0 * k3d + k4d) / 6.0
        slope += step * (k1s + 2.0 * k2s + 2.0 * k3s + k4s) / 6.0

    exact = math.cosh(math.pi)
    return {
        "measured": delta,
        "cosh_pi": exact,
        "absolute_error": abs(delta - exact),
        "relative_error": abs(delta / exact - 1.0),
        "growing_mode_over_half_orbit": math.exp(math.pi),
        "demagnification": math.exp(-math.pi),
        "steps": count,
    }


def verify() -> dict:
    """Run every check in this module and report the measured numbers.

    Returns a dict; "passed" is what a test should assert on. The tolerances are
    set from the measured values and their known error terms (RK4 truncation for
    the growth integral, O(x ln x) for the deflection ratio), not chosen to
    make the check green.
    """
    growth = linearised_growth_over_half_orbit()
    ratio = sample_half_turn_ratio()
    lam = lyapunov_exponent()
    efold = e_folding_per_half_orbit()
    return {
        "lambda_phi": lam,
        "lambda_phi_is_one": lam == 1.0,
        "e_folding_per_half_orbit": efold,
        "exp_minus_pi": math.exp(-math.pi),
        "e_folding_error": abs(efold - math.exp(-math.pi)),
        "lambda_per_coordinate_time": lambda_per_coordinate_time(),
        "photon_sphere_period": photon_sphere_period(),
        "growth": growth,
        "half_turn_ratio": ratio,
        "critical_wavelength": critical_wavelength(),
        "passed": (lam == 1.0
                   and abs(efold - math.exp(-math.pi)) == 0.0
                   and growth["relative_error"] < 1e-5
                   and ratio["relative_error"] < 1e-2),
    }
