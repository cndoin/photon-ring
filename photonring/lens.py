"""
Lensing quantities built on the exact deflection.

THREE THINGS, AND WHY EACH IS HERE

shadow_edge_precision   compares the closed form b_c = 3√3 M against a bisection
                        on the turning-point equation. A constant the README
                        quotes should be a constant the code checked.

image_radii             the screen radii where a thin ring source's successive
                        images land. These pile up against the shadow edge with
                        ratio exp(-π) per order, which is the photon ring's
                        observable signature.

image_order             which nested ring a given screen radius belongs to.

The exp(-π) ratio is derived, not typed in: it follows from
d(defl)/d(ln b) → −1 in the strong-deflection limit, so one extra half-turn
costs Δφ = π, i.e. Δ(ln b) = −π. The test suite compares the measured ratio
against the closed form.
"""

from __future__ import annotations

import math

from . import geodesic

# A note on the word "turn", because it has caused a real confusion here.
#
# Successive images in the ladder are separated by Delta(phi) = pi, i.e. half a
# revolution around the hole. In the strong-deflection limit d(defl)/d(ln b) -> -1,
# so Delta(ln b) = -pi and each step demagnifies by exp(-pi).
#
# So exp(-pi) is the demagnification PER IMAGE ORDER, which is per half
# revolution. An earlier version of this file called that quantity
# DEMAGNIFICATION_PER_TURN and called the per-full-revolution value
# DEMAGNIFICATION_PER_HALF_TURN, which is exactly backwards from how `wave.py`
# words the same thing ("e_folding_per_half_orbit"). Two modules using "turn" to
# mean two different rotations is a bug waiting to be written.
#
# The unambiguous names are below, and the old ones remain as aliases so nothing
# that already imports them breaks.
DEMAGNIFICATION_PER_IMAGE_ORDER = math.exp(-math.pi)        # per Delta(phi)=pi
DEMAGNIFICATION_PER_FULL_REVOLUTION = math.exp(-2.0 * math.pi)

# aliases, kept for compatibility
DEMAGNIFICATION_PER_TURN = DEMAGNIFICATION_PER_IMAGE_ORDER
DEMAGNIFICATION_PER_HALF_TURN = math.exp(-0.5 * math.pi)


def sky_radius_from_b(b: float, mass: float = geodesic.M_DEFAULT) -> float:
    """Screen radius in units of the critical angle, for impact parameter b."""
    return b / geodesic.critical_impact_parameter(mass)


def b_from_sky_radius(screen_r: float, mass: float = geodesic.M_DEFAULT) -> float:
    """Inverse of sky_radius_from_b."""
    return screen_r * geodesic.critical_impact_parameter(mass)


def winding_from_screen_radius(screen_r: float, mass: float = geodesic.M_DEFAULT,
                               n: int = 2000) -> float:
    """Half-turns of light for a source at this screen radius."""
    if screen_r <= 1.0:
        raise ValueError("screen_r <= 1 is inside the shadow")
    d = geodesic.deflection(b_from_sky_radius(screen_r, mass), mass, n=n)
    return (math.pi + d) / math.pi


def image_order(screen_r: float, mass: float = geodesic.M_DEFAULT,
                n: int = 2000) -> int:
    """Which nested image a ring at this screen radius belongs to, or -1 inside."""
    if screen_r <= 1.0:
        return -1
    return int(math.floor(winding_from_screen_radius(screen_r, mass, n=n)))


def image_radii(max_order: int = 4, mass: float = geodesic.M_DEFAULT,
                n: int = 20000) -> list:
    """Screen radii where the first few images of a ring land.

    Bisects on the half-turn count, which is an independent route to the same
    numbers predict_ring_radii gets from the closed form. Agreement between the
    two is the point; agreement of a formula with itself would not be.
    """
    if max_order < 0:
        raise ValueError("max_order must be non-negative")

    bc = geodesic.critical_impact_parameter(mass)
    out = []

    def solve(k: int) -> float:
        lo, hi = 1.0 + 1e-13, 1.0 + 60.0
        for _ in range(120):
            mid = math.sqrt(lo * hi)
            try:
                w = winding_from_screen_radius(mid, mass, n=n)
            except ValueError:
                w = float("inf")
            if w > k + 1.0:
                lo = mid
            else:
                hi = mid
            if hi / lo - 1.0 < 1e-14:
                break
        return 0.5 * (lo + hi)

    for k in range(max_order + 1):
        r = solve(k)
        out.append({
            "order": k,
            "screen_radius": r,
            "impact_parameter": r * bc,
            "windings": winding_from_screen_radius(r, mass, n=n),
        })
    return out


def shadow_edge_precision() -> dict:
    """Compare the analytic b_c with the value the equations produce."""
    analytic = geodesic.critical_impact_parameter()
    numeric = geodesic.capture_threshold()
    return {
        "analytic": analytic,
        "numeric_bisection": numeric,
        "absolute_error": abs(analytic - numeric),
        "relative_error": abs(analytic - numeric) / analytic,
    }
