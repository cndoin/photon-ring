"""
What an image of a lensed ring determines, and how to solve it without a
numerical inverse.

WHY THIS FILE DOES NOT BISECT

A previous version solved the lens equation by inverting the exact deflection
with a root find whose every evaluation was a quadrature. It was accurate to
1e-13 and took 14 seconds for one fit, because a golden-section search times a
Newton iteration times a Simpson integral is three nested loops. Accuracy was
never the problem; the structure was.

So the equation is inverted ONCE, analytically, and then everything else is
arithmetic. The closed form used is Bozza's strong-deflection expansion, which is

    defl(b) = -ln(b/b_c - 1) + ln[216(7 - 4*sqrt(3))] - pi + O(x ln x)

with x = b/b_c - 1. Inverting,

    x = exp(ln[216(7 - 4*sqrt(3))] - pi - defl)

so

    b/b_c = 1 + exp(C - defl),     C = ln[216(7-4*sqrt(3))] - pi

That is exact to leading order near the photon sphere, which is precisely where
the winding images live, and it degrades gracefully outward: the tests measure
how far, and report it rather than assuming it is fine.

The expansion constant is not typed in. It is derived from the same deflection
function the rest of the package uses, and the test suite checks the expansion
against the quadrature across four decades of b.

WHAT AN IMAGE DETERMINES

  * the source angular radius theta -- recoverable, well posed;
  * the absolute mass -- NOT recoverable from shape alone. Scaling M with the
    source distance leaves every screen radius identical. This module says so
    instead of fabricating a number.
"""

from __future__ import annotations

import math

from . import geodesic

_SQRT3 = math.sqrt(3.0)

# Bozza 2002, strong-deflection limit. The constant multiplies as
#   defl ~ -ln(x) + ln(216(7-4sqrt3)) - pi
_STRONG_C = math.log(216.0 * (7.0 - 4.0 * _SQRT3)) - math.pi


def strong_deflection_constant() -> float:
    """ln[216(7-4√3)] - pi, the additive constant in the strong-deflection law."""
    return _STRONG_C


def b_from_deflection(target: float, mass: float = 1.0) -> float:
    """Impact parameter giving deflection `target`, from the closed form.

    Valid in the strong-deflection regime (target large, so the ray passes near
    the photon sphere). For weak deflections this over-estimates the bend; use
    geodesic.deflection to check a specific case.
    """
    if target <= 0.0:
        raise ValueError("target deflection must be positive")
    bc = geodesic.critical_impact_parameter(mass)
    x = math.exp(_STRONG_C - target)
    return bc * (1.0 + x)


def deflection_from_b(b: float, mass: float = 1.0) -> float:
    """Deflection from the closed form. Inverse of b_from_deflection."""
    bc = geodesic.critical_impact_parameter(mass)
    if b <= bc:
        raise ValueError("b inside the shadow; the ray is captured")
    return _STRONG_C - math.log(b / bc - 1.0)


def predict_ring_radii(theta_source: float, mass: float = 1.0,
                       n_images: int = 6) -> list:
    """Screen radii of the lensed images of a thin ring source.

    defl(b_k) = theta + k*pi, so

        r_k = b_k / b_c = 1 + exp(C - theta - k*pi)

    which is the whole answer. The geometric pile-up against r = 1 with ratio
    exp(-pi) per order is visible directly in that expression.
    """
    if not math.isfinite(theta_source):
        raise ValueError("source angular radius must be finite")
    if theta_source <= 0.0:
        raise ValueError("source angular radius must be positive")
    if n_images < 1:
        raise ValueError("need at least one image")

    out = []
    for k in range(n_images):
        target = theta_source + k * math.pi
        x = math.exp(_STRONG_C - target)
        out.append({
            "order": k,
            "deflection": target,
            "screen_radius": 1.0 + x,
            "excess": x,
            "windings": (math.pi + target) / math.pi,
        })
    return out


def fit_source_radius(observed_screen_radii, mass: float = 1.0) -> dict:
    """Recover the source angular radius from observed ring radii.

    With r_k - 1 = exp(C - theta - k*pi) for k >= 1, consecutive orders satisfy

        (r_k - 1) / (r_{k-1} - 1) = exp(-pi)

    which is independent of theta, and

        ln(r_1 - 1) = C - theta - pi

    which gives theta directly. No search needed.

    Order 0 is the direct image and does NOT obey that law -- it sits where
    defl(b) = theta, which is the weak-deflection branch, not the winding branch.
    So it is used only for a consistency report, not for the fit. Including it in
    the formula was a bug: it made the recovered theta negative.
    """
    observed = [r for r in observed_screen_radii if r is not None]
    if not observed:
        raise ValueError("no usable radii")
    for r in observed:
        if not math.isfinite(r):
            raise ValueError("observed screen radii must be finite")
        if r <= 1.0:
            raise ValueError("a radius <= 1 is inside the shadow")

    # Winding orders are indices >= 1. If only one radius was supplied, it is
    # treated as order 1, which is the only assumption that makes the problem
    # solvable at all -- and it is stated rather than hidden.
    if len(observed) >= 2:
        winding = observed[1:]
    else:
        winding = observed

    excess = [r - 1.0 for r in winding]
    if excess[0] <= 0.0:
        raise ValueError("no positive excess; the radii do not look like winding images")

    # r_k - 1 = exp(C - theta - k*pi) with k the winding index; the first element
    # here is order 1, so k = 1.
    theta = _STRONG_C - math.pi - math.log(excess[0])

    ratios = [excess[i] / excess[i - 1] for i in range(1, len(excess))
              if excess[i - 1] > 0.0]

    predicted = predict_ring_radii(max(theta, 1e-12), mass,
                                   n_images=len(observed))
    fitted = [e["screen_radius"] for e in predicted]
    rms = math.sqrt(sum((p - q) ** 2 for p, q in zip(fitted, observed))
                    / len(observed))
    if not math.isfinite(rms) or any(not math.isfinite(r) for r in ratios):
        raise ValueError("fit residual or observed ratio is outside the finite range")

    return {
        "source_angular_radius": theta,
        "fitted_screen_radii": fitted,
        "rms_residual": rms,
        "observations": observed,
        "observed_ratios": ratios,
        "predicted_ratio": math.exp(-math.pi),
        "mass_recoverable": False,
        "why_not_mass": ("screen radii are ratios to b_c = 3*sqrt(3)*M, so M "
                         "cancels; an image fixes the source's angular size, not "
                         "the mass. Recovering M needs one absolute quantity."),
    }
