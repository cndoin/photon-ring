#!/usr/bin/env python3
"""
photon-ring command line.

    python -m photonring.cli table       the numbers, as a table
    python -m photonring.cli check       verify the physics against published values
    python -m photonring.cli render DIR  write the two SVG figures
    python -m photonring.cli fit R0 R1 … recover a source radius from ring radii

Every subcommand is stdlib-only and prints in a stable format, so the output can
be diffed or pasted into a paper.
"""

from __future__ import annotations

import argparse
import math
import pathlib
import sys

from . import geodesic, inverse, lens, render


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


def cmd_table(args) -> int:
    print("Schwarzschild null geodesics, units G = c = 1, M as the unit of length")
    print()
    print(f"  shadow edge          b_c = 3*sqrt(3) M = "
          f"{geodesic.critical_impact_parameter():.12f}")
    print(f"  horizon              r_s = 2M        = {geodesic.RS:.1f}")
    print(f"  photon sphere        r   = 3M        = {geodesic.R_PHOTON:.1f}")
    print(f"  demagnification      e^-pi           = "
          f"{lens.DEMAGNIFICATION_PER_TURN:.12f}")
    print()
    print("Deflection angle vs impact parameter")
    print(f"  {'b':>10} {'b/b_c':>10} {'deflection':>16} {'4M/b':>14} {'ratio':>10}")
    bc = geodesic.critical_impact_parameter()
    for f in (1.000001, 1.001, 1.01, 1.1, 1.5, 2.0, 5.0, 20.0, 100.0, 1000.0):
        b = bc * f
        d = geodesic.deflection(b, n=20000)
        ein = 4.0 / b
        print(f"  {b:10.6f} {f:10.6f} {d:16.10f} {ein:14.10e} {d/ein:10.5f}")
    print()
    print("Image radii of a thin ring source, in units of the critical angle")
    print(f"  {'theta':>8} {'order':>6} {'screen r':>16} {'excess':>12} {'ratio':>10}")
    prev = None
    for theta in (0.05, 0.2):
        rings = inverse.predict_ring_radii(theta, n_images=5)
        for r in rings:
            ratio = "" if prev is None else f"{r['excess']/prev:10.6f}"
            print(f"  {theta:8.3f} {r['order']:6d} {r['screen_radius']:16.12f} "
                  f"{r['excess']:12.3e} {ratio}")
            prev = r["excess"]
        prev = None
        print()
    return 0


def cmd_check(args) -> int:
    """Verify against numbers this package did not choose."""
    ok = True

    def report(name, value, expected, tol, unit=""):
        nonlocal ok
        good = abs(value - expected) <= tol
        ok = ok and good
        mark = "ok  " if good else "FAIL"
        print(f"  [{mark}] {name}")
        print(f"         computed {value:.12g}{unit}")
        print(f"         expected {expected:.12g}{unit}  (tol {tol:.1e})")

    print("checking against closed forms and published values")
    print()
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

    print()
    print("all checks passed" if ok else "SOME CHECKS FAILED")
    return 0 if ok else 1


def cmd_render(args) -> int:
    out = pathlib.Path(args.directory)
    out.mkdir(parents=True, exist_ok=True)
    geo = render.render_trace_svg()
    img = render.render_image_svg(theta_source=args.theta)
    (out / "geodesics.svg").write_text(geo, encoding="utf-8", newline="\n")
    (out / "image.svg").write_text(img, encoding="utf-8", newline="\n")
    print(f"wrote {out/'geodesics.svg'}  ({len(geo)} bytes)")
    print(f"wrote {out/'image.svg'}  ({len(img)} bytes)")
    return 0


def cmd_fit(args) -> int:
    fit = inverse.fit_source_radius(args.radii)
    print(f"source angular radius = {fit['source_angular_radius']:.12g} rad")
    print(f"rms residual          = {fit['rms_residual']:.3e}")
    print(f"predicted ratio       = {fit['predicted_ratio']:.12f}  (e^-pi)")
    print()
    print("observed consecutive ratios:")
    for i, r in enumerate(fit["observed_ratios"]):
        print(f"  order {i} -> {i+1}:  {r:.12f}")
    print()
    print("mass is not recoverable from shape alone:")
    print(f"  {fit['why_not_mass']}")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(
        prog="photonring",
        description="Schwarzschild null geodesics, photon rings, and the inverse "
                    "problem, with no dependencies.")
    sub = p.add_subparsers(dest="command", required=True)

    sub.add_parser("table", help="print the numbers as a table").set_defaults(
        func=cmd_table)

    sub.add_parser("check", help="verify against published values").set_defaults(
        func=cmd_check)

    r = sub.add_parser("render", help="write the SVG figures")
    r.add_argument("directory", nargs="?", default="docs")
    r.add_argument("--theta", type=float, default=0.08,
                   help="source angular radius for the image figure")
    r.set_defaults(func=cmd_render)

    f = sub.add_parser("fit", help="recover a source radius from ring radii")
    f.add_argument("radii", nargs="+", type=float,
                   help="observed screen radii, in units of the critical angle")
    f.set_defaults(func=cmd_fit)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
