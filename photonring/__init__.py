"""
photon-ring — what a black hole's shadow shape tells you about the spacetime.

The package is deliberately dependency-free: the physics is a few hundred lines
of arithmetic, and a package that promises reproducible numbers should not ask
you to install a numerical stack in order to check them.
"""

from __future__ import annotations

__version__ = "0.1.0"

from . import geodesic, inverse, lens, render     # noqa: F401
from .geodesic import (                          # noqa: F401
    M_DEFAULT,
    R_PHOTON,
    RS,
    capture_threshold,
    critical_impact_parameter,
    deflection,
    path,
    turning_u,
)
from .inverse import (                           # noqa: F401
    b_from_deflection,
    fit_source_radius,
    predict_ring_radii,
    strong_deflection_constant,
)
from .lens import (                              # noqa: F401
    DEMAGNIFICATION_PER_HALF_TURN,
    DEMAGNIFICATION_PER_TURN,
    image_order,
    image_radii,
    shadow_edge_precision,
    sky_radius_from_b,
)

__all__ = [
    "M_DEFAULT", "R_PHOTON", "RS",
    "DEMAGNIFICATION_PER_HALF_TURN", "DEMAGNIFICATION_PER_TURN",
    "b_from_deflection", "capture_threshold", "critical_impact_parameter",
    "deflection", "fit_source_radius", "image_order", "image_radii", "path",
    "predict_ring_radii", "shadow_edge_precision", "sky_radius_from_b",
    "strong_deflection_constant", "turning_u",
]
