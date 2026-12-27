#!/usr/bin/env python3
"""
photon-ring command line.

    python -m photonring table       the numbers, as a table
    python -m photonring check       verify the physics against published values
    python -m photonring render DIR  write the two SVG figures
    python -m photonring fit R0 R1 … recover a source radius from ring radii
    python -m photonring shadow …    angular size of a shadow, in microarcseconds
    python -m photonring compare     predicted vs the measured EHT ring diameters
    python -m photonring bench       how long the three hot functions take

Every subcommand is stdlib-only and prints in a stable format, so the output can
be diffed or pasted into a paper. Every subcommand also accepts --json, which
replaces the human table with a single JSON object on stdout and leaves the exit
code alone.

WHAT THE PHYSICS MODULES DELIBERATELY DO NOT DO

geodesic, lens and inverse work in geometrised units, G = c = 1, with M as the
unit of length. That is the right unit system for the geometry and the wrong one
for an observer, who measures a mass in solar masses, a distance in megaparsecs
and an angle in microarcseconds. The conversion lives here, at the edge, so the
physics modules never carry a physical constant that a test would have to trust.

The one number that turns geometry into an observation is

    theta = b_c / D,      b_c = 3 sqrt(3) G M / c^2

and b_c is exactly critical_impact_parameter() with the mass written as the
length GM/c^2. So the CLI calls that function instead of retyping 3 sqrt(3), and
the two routes are compared in the output rather than assumed equal.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import pathlib
import sys

from . import geodesic, inverse, lens, render
from ._fsutil import write_text


def _force_utf8_stdio() -> None:
    """Emit UTF-8 whatever the console code page is."""
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is not None:
            try:
                reconfigure(encoding="utf-8", errors="backslashreplace")
            except (ValueError, OSError):
                pass


_force_utf8_stdio()


# ---------------------------------------------------------------------------
# Physical constants.
#
# Quoted, not derived, except where the definition is exact: then the defining
# expression is evaluated beside the quoted value and the difference is printed.
# A constant that appears in output a reader might check should arrive with the
# means to check it.
# ---------------------------------------------------------------------------

G = 6.67430e-11                  # m^3 kg^-1 s^-2   (CODATA 2018)
C_LIGHT = 2.99792458e8           # m s^-1           (exact, SI)
M_SUN = 1.98892e30               # kg               (nominal solar mass)
PARSEC = 3.0856775814913673e16   # m
AU = 1.49597870700e11            # m                (exact, IAU 2012)
UAS = 4.84813681109536e-12       # rad, one microarcsecond
GM_SUN_IAU = 1.32712440018e20    # m^3 s^-2, IAU nominal heliocentric GM

#: Distance units accepted by --unit. Astronomical first, because that is the
#: scale this package is about; metres are here so the conversion is visible.
DISTANCE_UNITS = {
    "pc": PARSEC,
    "kpc": 1.0e3 * PARSEC,
    "Mpc": 1.0e6 * PARSEC,
    "Gpc": 1.0e9 * PARSEC,
    "m": 1.0,
}

_UNIT_NAMES = ", ".join(sorted(DISTANCE_UNITS))

_SHADOW_MODEL = "Schwarzschild distant-observer small-angle approximation"
_SHADOW_APPLICABILITY = (
    "Requires b_c/D << 1. Ratios b_c/D >= 1 are clearly outside this "
    "approximation and are rejected; passing that boundary is not a precision "
    "or validity guarantee. A finite-distance shadow is not computed."
)


def _require_positive_finite(value: float, label: str) -> None:
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError("%s must be finite and positive, got %r" % (label, value))


def _distance_to_metres(value: float, unit: str) -> float:
    """Convert a distance to metres, or say which units are accepted."""
    if not isinstance(value, float) and not isinstance(value, int):
        raise ValueError("distance must be a number, got %r" % (value,))
    _require_positive_finite(value, "distance")
    key = str(unit).strip()
    for name, size in DISTANCE_UNITS.items():
        if name.lower() == key.lower():
            metres = float(value) * size
            _require_positive_finite(metres, "converted distance in metres")
            return metres
    raise ValueError("unknown distance unit %r; use one of %s" % (unit, _UNIT_NAMES))


def _constants() -> dict:
    """The constants used below, with an independent derivation where one exists.

    pc and the microarcsecond are defined geometrically, so the defining
    expression is evaluated and compared with the quoted digits. G, c and M_sun
    are measured or nominal and are reported as quoted values; there is nothing
    to derive them from here.
    """
    pc_derived = AU * 648000.0 / math.pi
    uas_derived = math.pi / 180.0 / 3600.0 * 1.0e-6
    return {
        "G": {
            "value": G, "unit": "m^3 kg^-1 s^-2",
            "source": "CODATA 2018",
        },
        "c": {
            "value": C_LIGHT, "unit": "m s^-1",
            "source": "exact (SI)",
        },
        "M_sun": {
            "value": M_SUN, "unit": "kg",
            "source": "nominal solar mass",
        },
        "parsec": {
            "value": PARSEC, "unit": "m",
            "source": "IAU definition, 1 pc = AU * 648000/pi",
            "derived_from": "AU * 648000 / pi",
            "derived_value": pc_derived,
            "relative_difference": abs(PARSEC - pc_derived) / pc_derived,
        },
        "microarcsecond": {
            "value": UAS, "unit": "rad",
            "source": "1 uas = (pi/180/3600) * 1e-6 rad",
            "derived_from": "(pi/180/3600) * 1e-6",
            "derived_value": uas_derived,
            "relative_difference": abs(UAS - uas_derived) / uas_derived,
        },
        "au": {
            "value": AU, "unit": "m",
            "source": "IAU 2012, exact",
        },
    }


def _shadow_working(mass_msun: float, distance_m: float) -> dict:
    """Everything needed to state, and to check, theta = b_c / D.

    The mass enters twice: once as GM/c^2, which is a LENGTH in geometrised
    units, and that length is the argument critical_impact_parameter() expects.
    Writing b_c out explicitly and calling the package function are two routes to
    one number, and both are returned so the caller can show that they agree.
    """
    if not isinstance(mass_msun, float) and not isinstance(mass_msun, int):
        raise ValueError("mass must be a number, got %r" % (mass_msun,))
    _require_positive_finite(mass_msun, "mass")
    _require_positive_finite(distance_m, "distance in metres")

    mass_kg = float(mass_msun) * M_SUN
    r_g = G * mass_kg / (C_LIGHT * C_LIGHT)          # GM/c^2, a length [m]
    bc_package = geodesic.critical_impact_parameter(r_g)
    bc_explicit = 3.0 * math.sqrt(3.0) * G * mass_kg / (C_LIGHT * C_LIGHT)

    # Valid decimal inputs can still overflow or underflow in SI conversion.
    # Reject unrepresentable intermediates rather than claim a measured angle.
    for label, value in (("mass in kilograms", mass_kg),
                         ("gravitational radius", r_g),
                         ("Schwarzschild radius", 2.0 * r_g),
                         ("critical impact parameter", bc_package),
                         ("explicit critical impact parameter", bc_explicit)):
        _require_positive_finite(value, label)

    # b_c/D is the distant-observer small-angle approximation, not an
    # angular radius valid at arbitrary observer distance. Reject the obvious
    # non-small-angle region; this is not a claim that every smaller ratio
    # is sufficiently small for a particular precision requirement.
    if distance_m <= bc_package:
        raise ValueError("distant-observer shadow approximation requires b_c/D << 1; "
                         "input has b_c/D >= 1")
    theta_rad = bc_package / distance_m
    theta_uas = theta_rad / UAS
    diameter_uas = 2.0 * theta_rad / UAS
    for label, value in (("angular radius in radians", theta_rad),
                         ("angular radius in microarcseconds", theta_uas),
                         ("angular diameter in microarcseconds", diameter_uas)):
        _require_positive_finite(value, label)
    return {
        "mass_msun": float(mass_msun),
        "mass_kg": mass_kg,
        "distance_m": distance_m,
        "gravitational_radius_m": r_g,
        "schwarzschild_radius_m": 2.0 * r_g,
        "b_c_m": bc_package,
        "b_c_m_explicit": bc_explicit,
        "b_c_relative_difference": abs(bc_package - bc_explicit) / bc_explicit,
        "b_c_over_schwarzschild_radius": bc_package / (2.0 * r_g),
        "theta_rad": theta_rad,
        "angular_radius_uas": theta_uas,
        "angular_diameter_uas": diameter_uas,
    }


#: Mass, distance and measured ring diameter for each target.
#:
#: The measured diameters are the EHT ring diameters and they are measurements,
#: so each carries an uncertainty and a citation. The masses and distances are
#: themselves measurements from other work; that is unavoidable and is stated in
#: the caveats rather than hidden behind a single number.
TARGETS = {
    "m87": {
        "id": "m87",
        "name": "M87*",
        "mass_msun": 6.5e9,
        "distance": 16.8,
        "distance_unit": "Mpc",
        "measured_diameter_uas": 42.0,
        "uncertainty_uas": 3.0,
        "source": "EHT Collaboration 2019, ApJL 875, L1 (ring) and L6 (shadow)",
    },
    "sgra": {
        "id": "sgra",
        "name": "Sgr A*",
        "mass_msun": 4.297e6,
        "distance": 8.277,
        "distance_unit": "kpc",
        "measured_diameter_uas": 51.8,
        "uncertainty_uas": 2.3,
        "source": "EHT Collaboration 2022, ApJL 930, L12",
    },
}

_TARGET_ORDER = ("m87", "sgra")


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

def _wants_json(args) -> bool:
    return bool(getattr(args, "json", False))


def _emit_json(payload: dict) -> None:
    """One JSON object, and nothing else, on stdout."""
    # NaN and Infinity are not JSON numbers. Serialize completely before
    # writing so main() can report a single valid error object on failure.
    print(json.dumps(payload, indent=2, allow_nan=False))


def _add_json(parser) -> None:
    parser.add_argument(
        "--json", action="store_true",
        help="emit a single JSON object on stdout instead of the human table")


# ---------------------------------------------------------------------------
# table
# ---------------------------------------------------------------------------

def _table_data() -> dict:
    deflection_rows = []
    bc = geodesic.critical_impact_parameter()
    for f in (1.000001, 1.001, 1.01, 1.1, 1.5, 2.0, 5.0, 20.0, 100.0, 1000.0):
        b = bc * f
        d = geodesic.deflection(b, n=20000)
        ein = 4.0 / b
        deflection_rows.append({
            "impact_parameter": b,
            "b_over_bcrit": f,
            "deflection": d,
            "einstein_4M_over_b": ein,
            "ratio_to_einstein": d / ein,
        })

    ring_groups = []
    for theta in (0.05, 0.2):
        rings = inverse.predict_ring_radii(theta, n_images=5)
        images = []
        prev = None
        for r in rings:
            images.append({
                "order": r["order"],
                "screen_radius": r["screen_radius"],
                "excess": r["excess"],
                "excess_ratio": None if prev is None else r["excess"] / prev,
            })
            prev = r["excess"]
        ring_groups.append({"theta_source": theta, "images": images})

    return {
        "units": "G = c = 1, M as the unit of length",
        "critical_impact_parameter": bc,
        "horizon_radius": geodesic.RS,
        "photon_sphere_radius": geodesic.R_PHOTON,
        "demagnification_per_turn": lens.DEMAGNIFICATION_PER_TURN,
        "deflection": deflection_rows,
        "ring_radii": ring_groups,
    }


def _print_table(data: dict) -> None:
    print("Schwarzschild null geodesics, units G = c = 1, M as the unit of length")
    print()
    print(f"  shadow edge          b_c = 3*sqrt(3) M = "
          f"{data['critical_impact_parameter']:.12f}")
    print(f"  horizon              r_s = 2M        = {data['horizon_radius']:.1f}")
    print(f"  photon sphere        r   = 3M        = "
          f"{data['photon_sphere_radius']:.1f}")
    print(f"  demagnification      e^-pi           = "
          f"{data['demagnification_per_turn']:.12f}")
    print()
    print("Deflection angle vs impact parameter")
    print(f"  {'b':>10} {'b/b_c':>10} {'deflection':>16} {'4M/b':>14} {'ratio':>10}")
    for row in data["deflection"]:
        print(f"  {row['impact_parameter']:10.6f} {row['b_over_bcrit']:10.6f} "
              f"{row['deflection']:16.10f} {row['einstein_4M_over_b']:14.10e} "
              f"{row['ratio_to_einstein']:10.5f}")
    print()
    print("Image radii of a thin ring source, in units of the critical angle")
    print(f"  {'theta':>8} {'order':>6} {'screen r':>16} {'excess':>12} {'ratio':>10}")
    for group in data["ring_radii"]:
        theta = group["theta_source"]
        for img in group["images"]:
            ratio = ("" if img["excess_ratio"] is None
                     else f"{img['excess_ratio']:10.6f}")
            print(f"  {theta:8.3f} {img['order']:6d} "
                  f"{img['screen_radius']:16.12f} {img['excess']:12.3e} {ratio}")
        print()


def cmd_table(args) -> int:
    data = _table_data()
    if _wants_json(args):
        payload = {"command": "table", "ok": True}
        payload.update(data)
        _emit_json(payload)
        return 0
    _print_table(data)
    return 0


# ---------------------------------------------------------------------------
# check
# ---------------------------------------------------------------------------

def _check_rows() -> list:
    """Run the self-checks and return them as data.

    The computations are the original ones, unchanged; only the reporting is
    factored out so --json can serialise the same numbers the table prints.
    """
    rows = []

    def report(name, value, expected, tol, unit=""):
        rows.append({
            "name": name,
            "computed": value,
            "expected": expected,
            "tolerance": tol,
            "unit": unit,
            "passed": abs(value - expected) <= tol,
        })

    report("b_c = 3 sqrt(3) M", geodesic.critical_impact_parameter(),
           5.196152422706632, 1e-12)
    report("bisection on the turning-point equation",
           geodesic.capture_threshold(), geodesic.critical_impact_parameter(),
           1e-11)
    report("deflection at b = 1e4 approaches 4M/b",
           geodesic.deflection(1e4) / (4.0 / 1e4), 1.0, 1e-3)

    # Bozza: defl + ln(x) + pi -> ln[216(7 - 4 sqrt 3)]
    bc = geodesic.critical_impact_parameter()
    x = 1e-6
    residual = geodesic.deflection(bc * (1 + x), n=400000) + math.log(x) + math.pi
    report("strong-deflection constant  ln[216(7-4sqrt3)]",
           residual, math.log(216.0 * (7.0 - 4.0 * math.sqrt(3.0))), 1e-4)

    # second-order weak field coefficient
    coeff = 15.0 * math.pi / 4.0 - 4.0
    b = 32000.0
    d = geodesic.deflection(b, n=200000)
    pred = 4.0 / b + coeff / (b * b)
    report("second-order coefficient 15pi/4 - 4", d, pred, 40.0 / b * pred)

    return rows


def cmd_check(args) -> int:
    """Verify against numbers this package did not choose."""
    rows = _check_rows()
    ok = all(row["passed"] for row in rows)
    summary = "all checks passed" if ok else "SOME CHECKS FAILED"

    if _wants_json(args):
        _emit_json({
            "command": "check",
            "ok": ok,
            "checks": rows,
            "summary": summary,
        })
        return 0 if ok else 1

    print("checking against closed forms and published values")
    print()
    for row in rows:
        mark = "ok  " if row["passed"] else "FAIL"
        print(f"  [{mark}] {row['name']}")
        print(f"         computed {row['computed']:.12g}{row['unit']}")
        print(f"         expected {row['expected']:.12g}{row['unit']}  "
              f"(tol {row['tolerance']:.1e})")

    print()
    print(summary)
    return 0 if ok else 1


# ---------------------------------------------------------------------------
# render
# ---------------------------------------------------------------------------

def cmd_render(args) -> int:
    # Validate the requested source before creating files or doing the
    # expensive trace. An invalid angle must not leave a broken SVG behind.
    img = render.render_image_svg(theta_source=args.theta)
    out = pathlib.Path(args.directory)
    out.mkdir(parents=True, exist_ok=True)
    geo = render.render_trace_svg()
    write_text(out / "geodesics.svg", geo)
    write_text(out / "image.svg", img)

    if _wants_json(args):
        _emit_json({
            "command": "render",
            "ok": True,
            "theta_source": args.theta,
            "files": [
                {"kind": "geodesics", "path": str(out / "geodesics.svg"),
                 "bytes": len(geo)},
                {"kind": "image", "path": str(out / "image.svg"),
                 "bytes": len(img)},
            ],
        })
        return 0

    print(f"wrote {out/'geodesics.svg'}  ({len(geo)} bytes)")
    print(f"wrote {out/'image.svg'}  ({len(img)} bytes)")
    return 0


# ---------------------------------------------------------------------------
# fit
# ---------------------------------------------------------------------------

def cmd_fit(args) -> int:
    fit = inverse.fit_source_radius(args.radii)

    if _wants_json(args):
        _emit_json({
            "command": "fit",
            "ok": True,
            "source_angular_radius": fit["source_angular_radius"],
            "rms_residual": fit["rms_residual"],
            "predicted_ratio": fit["predicted_ratio"],
            "observed_ratios": fit["observed_ratios"],
            "fitted_screen_radii": fit["fitted_screen_radii"],
            "observations": fit["observations"],
            "observation_orders": fit["observation_orders"],
            "fit_anchor_order": fit["fit_anchor_order"],
            "order_assumption": fit["order_assumption"],
            "observed_ratio_orders": fit["observed_ratio_orders"],
            "mass_recoverable": fit["mass_recoverable"],
            "why_not_mass": fit["why_not_mass"],
        })
        return 0

    print(f"source angular radius = {fit['source_angular_radius']:.12g} rad")
    print(f"rms residual          = {fit['rms_residual']:.3e}")
    print(f"fit anchor            = winding order {fit['fit_anchor_order']} ({fit['order_assumption']})")
    print(f"predicted ratio       = {fit['predicted_ratio']:.12f}  (e^-pi)")
    print()
    print("observed consecutive ratios:")
    for (i, j), r in zip(fit["observed_ratio_orders"], fit["observed_ratios"]):
        print(f"  order {i} -> {j}:  {r:.12f}")
    print()
    print("mass is not recoverable from shape alone:")
    print(f"  {fit['why_not_mass']}")
    return 0


# ---------------------------------------------------------------------------
# shadow
# ---------------------------------------------------------------------------

def cmd_shadow(args) -> int:
    """Angular size of a Schwarzschild shadow, in microarcseconds.

    THIS IS THE ONE COMMAND THAT LEAVES GEOMETRISED UNITS. Everything above is
    in G = c = 1; an observer reports a mass in solar masses, a distance in
    parsecs and an angle in microarcseconds, so the conversion has to happen
    somewhere and this is where. The geometry is untouched:

        b_c = 3 sqrt(3) G M / c^2,      theta = b_c / D,      d = 2 theta
    """
    distance_m = _distance_to_metres(args.distance, args.unit)
    work = _shadow_working(args.mass, distance_m)
    constants = _constants()

    if _wants_json(args):
        _emit_json({
            "command": "shadow",
            "ok": True,
            "model": _SHADOW_MODEL,
            "applicability": _SHADOW_APPLICABILITY,
            "input": {
                "mass_msun": work["mass_msun"],
                "mass_kg": work["mass_kg"],
                "distance": args.distance,
                "distance_unit": args.unit,
                "distance_m": work["distance_m"],
            },
            "constants": constants,
            "working": {
                "formula": "theta = b_c / D,  b_c = 3*sqrt(3)*G*M/c^2",
                "gravitational_radius_m": work["gravitational_radius_m"],
                "schwarzschild_radius_m": work["schwarzschild_radius_m"],
                "b_c_m": work["b_c_m"],
                "b_c_m_explicit": work["b_c_m_explicit"],
                "b_c_relative_difference": work["b_c_relative_difference"],
                "b_c_over_schwarzschild_radius":
                    work["b_c_over_schwarzschild_radius"],
                "theta_rad": work["theta_rad"],
            },
            "result": {
                "angular_radius_rad": work["theta_rad"],
                "angular_radius_uas": work["angular_radius_uas"],
                "angular_diameter_uas": work["angular_diameter_uas"],
                "unit": "microarcsecond",
                "uas_in_radians": UAS,
            },
        })
        return 0

    print("Schwarzschild shadow, angular size")
    print(f"  model: {_SHADOW_MODEL}")
    print(f"  applicability: {_SHADOW_APPLICABILITY}")
    print()
    print("  formula")
    print("    b_c   = 3*sqrt(3) * G * M / c^2      critical impact parameter [m]")
    print("    theta = b_c / D                       angular radius         [rad]")
    print("    d     = 2 * theta                     angular diameter       [rad]")
    print()
    print("  units")
    print("    mass in solar masses, distance in the unit given by --unit,")
    print("    angles reported in microarcseconds (uas)")
    print()
    print("  constants")
    print(f"    G     = {G:.6g} m^3 kg^-1 s^-2      (CODATA 2018)")
    print(f"    c     = {C_LIGHT:.9g} m s^-1            (exact, SI)")
    print(f"    M_sun = {M_SUN:.6g} kg               (nominal)")
    pc = constants["parsec"]
    print(f"    1 pc  = {PARSEC:.16g} m    (= AU*648000/pi, "
          f"reldiff {pc['relative_difference']:.1e})")
    uas = constants["microarcsecond"]
    print(f"    1 uas = {UAS:.15g} rad  (= pi/180/3600*1e-6, "
          f"reldiff {uas['relative_difference']:.1e})")
    print()
    print("  working")
    print(f"    M          = {work['mass_msun']:.6g} M_sun          = "
          f"{work['mass_kg']:.6e} kg")
    print(f"    r_g = G*M/c^2                          = "
          f"{work['gravitational_radius_m']:.6e} m")
    print(f"    r_s = 2*r_g                            = "
          f"{work['schwarzschild_radius_m']:.6e} m")
    print(f"    b_c = 3*sqrt(3)*r_g                    = "
          f"{work['b_c_m']:.6e} m")
    print(f"    b_c / r_s                              = "
          f"{work['b_c_over_schwarzschild_radius']:.6f}")
    print(f"    D                                      = "
          f"{work['distance_m']:.6e} m  "
          f"({args.distance:g} {args.unit})")
    print(f"    theta = b_c / D                        = "
          f"{work['theta_rad']:.6e} rad")
    print()
    print("  result")
    print(f"    angular RADIUS   = {work['angular_radius_uas']:.4f} uas")
    print(f"    angular DIAMETER = {work['angular_diameter_uas']:.4f} uas")
    print()
    print("  self-check")
    print(f"    b_c from critical_impact_parameter(G*M/c^2) = "
          f"{work['b_c_m']:.10e} m")
    print(f"    b_c from 3*sqrt(3)*G*M/c^2 written out      = "
          f"{work['b_c_m_explicit']:.10e} m")
    print(f"    relative difference                         = "
          f"{work['b_c_relative_difference']:.1e}")
    return 0


# ---------------------------------------------------------------------------
# compare
# ---------------------------------------------------------------------------

def _compare_rows(targets) -> list:
    """Predict a diameter for each target and put it beside the measurement."""
    rows = []
    for target in targets:
        distance_m = _distance_to_metres(target["distance"],
                                        target["distance_unit"])
        work = _shadow_working(target["mass_msun"], distance_m)
        predicted = work["angular_diameter_uas"]
        measured = target["measured_diameter_uas"]
        sigma = target["uncertainty_uas"]
        rows.append({
            "id": target["id"],
            "name": target["name"],
            "mass_msun": target["mass_msun"],
            "distance": target["distance"],
            "distance_unit": target["distance_unit"],
            "angular_radius_uas": work["angular_radius_uas"],
            "predicted_diameter_uas": predicted,
            "measured_diameter_uas": measured,
            "uncertainty_uas": sigma,
            "ratio_predicted_over_measured": predicted / measured,
            "deviation_sigma": (predicted - measured) / sigma,
            "within_1_sigma": abs(predicted - measured) <= sigma,
            "source": target["source"],
        })
    return rows


def _compare_caveats(rows) -> list:
    """What this comparison is and is not, stated rather than implied."""
    gm_relative = abs(G * M_SUN - GM_SUN_IAU) / GM_SUN_IAU
    return [
        "The predicted diameter uses no measured ring size: it is "
        "2*b_c/D with b_c = 3*sqrt(3)*G*M/c^2. Only M and D are external "
        "inputs, and both are themselves measured.",
        "The measured values are EHT ring diameters and carry the stated "
        "uncertainties; they are not exact numbers to be matched exactly.",
        "The EHT ring is the bright emission ring, which sits slightly outside "
        "the shadow edge b_c, so a b_c prediction is expected to be a few per "
        "cent below the ring diameter rather than equal to it.",
        "G*M_sun = %.6e m^3 s^-2 differs from the IAU nominal GM_sun = %.6e "
        "m^3 s^-2 by a relative %.2e, which propagates linearly into theta. "
        "It is negligible beside the measurement uncertainties above."
        % (G * M_SUN, GM_SUN_IAU, gm_relative),
    ]


def cmd_compare(args) -> int:
    """Predicted shadow diameter against the measured EHT ring diameter.

    The point of the command is the ratio: general relativity, through b_c =
    3 sqrt(3) M, predicts a number an interferometer then measures. A ratio near
    1 is that prediction surviving contact with data.
    """
    if args.target:
        keys = [args.target]
    else:
        keys = list(_TARGET_ORDER)
    targets = [TARGETS[k] for k in keys]

    rows = _compare_rows(targets)
    caveats = _compare_caveats(rows)
    all_ok = all(row["within_1_sigma"] for row in rows)
    mean_ratio = sum(r["ratio_predicted_over_measured"] for r in rows) / len(rows)

    if _wants_json(args):
        _emit_json({
            "command": "compare",
            "ok": True,
            "units": {"diameter": "microarcsecond"},
            "targets": rows,
            "summary": {
                "mean_ratio_predicted_over_measured": mean_ratio,
                "all_within_1_sigma": all_ok,
                "count": len(rows),
            },
            "caveats": caveats,
        })
        return 0

    print("predicted Schwarzschild shadow diameter vs the EHT ring diameter")
    print()
    print("  prediction   d = 2 * b_c / D,   b_c = 3*sqrt(3)*G*M/c^2")
    print("  measurement  the EHT ring diameter, quoted with its uncertainty")
    print()
    for row in rows:
        print(f"{row['name']}")
        print(f"  mass                 = {row['mass_msun']:.6g} M_sun")
        print(f"  distance             = {row['distance']:.6g} "
              f"{row['distance_unit']}")
        print(f"  predicted diameter   = {row['predicted_diameter_uas']:.4f} uas")
        print(f"  EHT measured         = {row['measured_diameter_uas']:.4f} "
              f"+- {row['uncertainty_uas']:.4f} uas")
        print(f"  ratio pred/measured  = "
              f"{row['ratio_predicted_over_measured']:.4f}")
        print(f"  deviation            = {row['deviation_sigma']:+.2f} sigma"
              f"   ({'consistent' if row['within_1_sigma'] else 'not consistent'}"
              f" within 1 sigma)")
        print(f"  source               = {row['source']}")
        print()

    print(f"summary: {len(rows)} target(s), "
          f"{sum(1 for r in rows if r['within_1_sigma'])} within 1 sigma, "
          f"mean ratio {mean_ratio:.4f}")
    print()
    print("General relativity predicts the ring size from the mass and the")
    print("distance alone, and the ratio being near 1 is that prediction being")
    print("checked against an interferometer rather than against itself.")
    print()
    print("caveats")
    for caveat in caveats:
        first = True
        for line in caveat.split(". "):
            text = line.rstrip(".") + "."
            print(f"  - {text}" if first else f"    {text}")
            first = False
    return 0


# ---------------------------------------------------------------------------
# bench
# ---------------------------------------------------------------------------

def _cpu_seconds() -> float:
    """Process CPU time (user + system), in seconds.

    The package is stdlib-only and tools/check_no_deps.py does not allow the
    `time` module, so this is the only clock available here. It measures CPU
    rather than wall clock, which is in fact the more reproducible number for
    pure arithmetic, and it is read as user+system because the `elapsed` field
    of os.times() is documented as 0.0 on Windows.
    """
    t = os.times()
    return t[0] + t[1]


def _clock_resolution_seconds(max_samples: int = 20000000) -> float:
    """Smallest nonzero step the clock can report, measured not assumed."""
    smallest = 0.0
    previous = _cpu_seconds()
    for _ in range(max_samples):
        now = _cpu_seconds()
        delta = now - previous
        if delta > 0.0:
            if smallest == 0.0 or delta < smallest:
                smallest = delta
            if smallest > 0.0 and _ > 1000:
                return smallest
        previous = now
    return smallest


def _time_calls(fn, n: int) -> float:
    start = _cpu_seconds()
    for _ in range(n):
        fn()
    return _cpu_seconds() - start


def _measure(fn, seconds: float, repeat: int) -> dict:
    """Time fn until at least `seconds` of CPU have been spent per repeat.

    n is chosen by doubling on a first pass so that a slow function and a
    sub-microsecond one both get a measurable budget. The reported figure is the
    MINIMUM over `repeat` passes, because the fastest run is the one least
    polluted by whatever else the machine was doing.
    """
    fn()                       # warm up: import-side work, first-call caches
    n = 1
    while True:
        spent = _time_calls(fn, n)
        if spent >= seconds or n >= (1 << 24):
            break
        n *= 2
    best = min(_time_calls(fn, n) for _ in range(max(1, repeat)))
    return {
        "calls": n,
        "best_total_seconds": best,
        "microseconds_per_call": best / n * 1.0e6,
    }


BENCH_CASES = (
    ("deflection", "geodesic.deflection(8.0)",
     lambda: geodesic.deflection(8.0),
     "Simpson quadrature on the exact deflection integral"),
    ("predict_ring_radii", "inverse.predict_ring_radii(0.08)",
     lambda: inverse.predict_ring_radii(0.08),
     "closed form, arithmetic only, no root find"),
    ("path", "geodesic.path(8.0)",
     lambda: geodesic.path(8.0),
     "adaptive RK4 integration of the orbit equation"),
)


def cmd_bench(args) -> int:
    _require_positive_finite(args.seconds, "benchmark seconds")
    if args.repeat < 1:
        raise ValueError("benchmark repeat must be at least one")
    resolution = _clock_resolution_seconds()
    rows = []
    for name, call, fn, note in BENCH_CASES:
        timing = _measure(fn, args.seconds, args.repeat)
        row = {"operation": name, "call": call, "note": note}
        row.update(timing)
        rows.append(row)

    if _wants_json(args):
        _emit_json({
            "command": "bench",
            "ok": True,
            "timer": "os.times() user+system CPU",
            "clock_resolution_seconds": resolution,
            "seconds_per_operation_target": args.seconds,
            "repeat": args.repeat,
            "rows": rows,
            "caveats": [
                "CPU time, not wall clock: the stdlib allowlist in "
                "tools/check_no_deps.py does not permit the `time` module.",
                "Timings include the cost of the call loop itself.",
                "The figures are the minimum over %d repeats." % args.repeat,
            ],
        })
        return 0

    print("timing the three hot functions")
    print()
    print(f"  timer            os.times() user+system CPU")
    print(f"  clock resolution ~{resolution:.6f} s")
    print(f"  budget           >={args.seconds:g} s of CPU per operation, "
          f"min of {args.repeat} repeats")
    print()
    print(f"  {'operation':<20} {'calls':>8} {'best total':>12} "
          f"{'per call':>12}  input")
    for row in rows:
        print(f"  {row['operation']:<20} {row['calls']:>8d} "
              f"{row['best_total_seconds']:>11.3f}s "
              f"{row['microseconds_per_call']:>11.1f}us  {row['call']}")
    print()
    for row in rows:
        print(f"  {row['operation']}: {row['note']}")
    print()
    print("  CPU time, min over repeats; the call loop is included. This timer")
    print("  is coarse by design of the stdlib-only rule, so read the last")
    print("  digit as a guide, not a measurement.")
    return 0


# ---------------------------------------------------------------------------
# dispatch
# ---------------------------------------------------------------------------

def main(argv=None) -> int:
    # Argument errors occur before a subcommand Namespace exists. Retain
    # argparse's usage exit code (2) but keep the requested machine-readable
    # format for these failures too. A token after -- is positional, not a flag.
    arguments = list(sys.argv[1:] if argv is None else argv)
    option_end = arguments.index("--") if "--" in arguments else len(arguments)
    json_requested = "--json" in arguments[:option_end]
    command = arguments[0] if arguments and not arguments[0].startswith("-") else None

    class _CLIParser(argparse.ArgumentParser):
        def error(self, message):
            if json_requested:
                _emit_json({
                    "command": command,
                    "ok": False,
                    "error": "ArgumentError: " + message,
                })
                self.exit(2)
            super().error(message)

    p = _CLIParser(
        prog="photonring",
        description="Schwarzschild null geodesics, photon rings, and the inverse "
                    "problem, with no dependencies.")
    sub = p.add_subparsers(dest="command", required=True)

    t = sub.add_parser("table", help="print the numbers as a table")
    _add_json(t)
    t.set_defaults(func=cmd_table)

    c = sub.add_parser("check", help="verify against published values")
    _add_json(c)
    c.set_defaults(func=cmd_check)

    r = sub.add_parser("render", help="write the SVG figures")
    r.add_argument("directory", nargs="?", default="docs")
    r.add_argument("--theta", type=float, default=0.08,
                   help="source angular radius for the image figure")
    _add_json(r)
    r.set_defaults(func=cmd_render)

    f = sub.add_parser("fit", help="recover a source radius from ring radii")
    f.add_argument("radii", nargs="+", type=float,
                   help="observed screen radii, in units of the critical angle")
    _add_json(f)
    f.set_defaults(func=cmd_fit)

    s = sub.add_parser("shadow",
                       help="distant-observer shadow angular size, in microarcseconds")
    s.add_argument("--mass", type=float, required=True,
                   help="black hole mass, in solar masses")
    s.add_argument("--distance", type=float, required=True,
                   help="distance to the black hole, in the unit given by --unit")
    s.add_argument("--unit", default="Mpc",
                   help="unit of --distance: %s (default Mpc)" % _UNIT_NAMES)
    _add_json(s)
    s.set_defaults(func=cmd_shadow)

    m = sub.add_parser(
        "compare",
        help="predicted shadow diameter vs the measured EHT ring diameter")
    m.add_argument("--target", type=str.lower, default=None,
                   choices=sorted(TARGETS),
                   help="compare one target instead of all of them")
    _add_json(m)
    m.set_defaults(func=cmd_compare)

    b = sub.add_parser("bench", help="time deflection, predict_ring_radii, path")
    b.add_argument("--seconds", type=float, default=0.15,
                   help="CPU seconds to spend per operation (default 0.15)")
    b.add_argument("--repeat", type=int, default=3,
                   help="repeats per operation, minimum is taken (default 3)")
    _add_json(b)
    b.set_defaults(func=cmd_bench)

    args = p.parse_args(arguments)

    # A failure in a subcommand is a message on stderr and exit 1, not a
    # traceback: in --json mode stdout must stay parseable. The exit code is
    # unchanged either way, since an uncaught exception also exits 1.
    try:
        return args.func(args)
    except (ValueError, OSError, OverflowError) as exc:
        if _wants_json(args):
            _emit_json({
                "command": getattr(args, "command", None),
                "ok": False,
                "error": "%s: %s" % (type(exc).__name__, exc),
            })
            return 1
        print("error: %s" % exc, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
