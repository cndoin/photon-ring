"""
Render the lensed image of a ring source.

Two renderers, one honest and one loud.

render_trace_svg   draws photon paths, integrated through the orbit equation, as
                   a parallel bundle coming from the left. This is the figure
                   that shows WHY the shadow has the size it does: you can see
                   the rays pile up against the photon sphere, and the few that
                   wind all the way around.

render_image_svg   draws what an observer sees: concentric rings at the
                   predicted screen radii, with the shadow in the middle.

Both emit plain SVG with no script and no external font, so they render
identically in a browser, in a README and in a PDF. Animation is SMIL only, and
every animated property has a static value that is already correct -- a
clip-path that starts at zero width shows nothing in any renderer that freezes
the clock, which is a mistake worth not repeating.
"""

from __future__ import annotations

import math

from . import geodesic, inverse


def render_trace_svg(width: int = 900, height: int = 560,
                     mass: float = 1.0,
                     max_turns: float = 2.2) -> str:
    """A parallel bundle of photons crossing the hole, mass at the origin.

    Rays are coloured by fate: captured ones fade at the horizon, escaping ones
    brighten as they leave. The ones that pass close to b_c wind around the
    photon sphere, and those are what produce the ring.
    """
    bc = geodesic.critical_impact_parameter(mass)

    # A line bundle in impact parameter. Extra samples packed right at b_c,
    # because that is where the behaviour changes and where the eye should land.
    mags = [0.30, 0.75, 1.15, 1.6, 2.15, 2.8, 3.6, 4.6,
            1.0003, 1.008, 1.03, 1.09, 1.20]
    b_values = [s * bc * f for f in mags for s in (1.0, -1.0)]

    r_view = 16.0
    scale = min(width / (2.15 * r_view), height / (2.05 * r_view))
    cx, cy = width / 2.0, height / 2.0

    def to_px(x, y):
        return cx + x * scale, cy - y * scale

    o = []
    a = o.append
    a(f'<svg xmlns="http://www.w3.org/2000/svg" width="100%" '
      f'viewBox="0 0 {width} {height}" role="img" '
      f'aria-label="null geodesics around a Schwarzschild black hole">')
    a('<title>Null geodesics around a Schwarzschild black hole</title>')
    a('<desc>Parallel rays enter from the left. Rays with impact parameter below '
      'the critical value 3sqrt(3)M are captured; rays just above it wind around '
      'the photon sphere at r=3M before escaping.</desc>')
    a('<defs>')
    a('<radialGradient id="bg" cx="50%" cy="50%" r="72%">'
      '<stop offset="0" stop-color="#080e1a"/>'
      '<stop offset="100%" stop-color="#010206"/></radialGradient>')
    a('<radialGradient id="glow" cx="50%" cy="50%" r="50%">'
      '<stop offset="52%" stop-color="#22d3ee" stop-opacity="0"/>'
      '<stop offset="78%" stop-color="#22d3ee" stop-opacity="0.13"/>'
      '<stop offset="92%" stop-color="#818cf8" stop-opacity="0.05"/>'
      '<stop offset="100%" stop-color="#818cf8" stop-opacity="0"/></radialGradient>')
    a('</defs>')
    a(f'<rect width="{width}" height="{height}" fill="url(#bg)"/>')
    a(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{geodesic.R_PHOTON*mass*scale*4.6:.1f}" '
      f'fill="url(#glow)"/>')

    # the rays
    for b in b_values:
        try:
            res = geodesic.path(b, mass=mass, r_max=r_view,
                                max_half_turns=max_turns, rtol=1e-8)
        except ValueError:
            continue
        pts = res["points"]
        if len(pts) < 2:
            continue

        cmds = []
        for (x, y) in pts:
            px, py = to_px(x, y)
            if not (-30 <= px <= width + 30 and -30 <= py <= height + 30):
                if cmds:
                    break
                continue
            cmds.append(("M" if not cmds else "L") + f"{px:.1f} {py:.1f}")
        if len(cmds) < 2:
            continue

        captured = res["fate"] == "captured"
        if captured:
            colour, op, w = "#6366f1", "0.55", "1.0"
        elif res["turns"] > 0.30:
            colour, op, w = "#a5f3fc", "1.0", "1.7"
        else:
            colour, op, w = "#38bdf8", "0.55", "1.0"

        a(f'<path d="{"".join(cmds)}" fill="none" stroke="{colour}" '
          f'stroke-opacity="{op}" stroke-width="{w}" stroke-linecap="round"/>')

    # the horizon, drawn last so it occludes
    rh = geodesic.RS * mass * scale
    rp = geodesic.R_PHOTON * mass * scale
    a(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rp:.1f}" fill="none" '
      f'stroke="#67e8f9" stroke-opacity="0.42" stroke-width="1.2" '
      f'stroke-dasharray="4 6"/>')
    a(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rh:.1f}" fill="#000"/>')
    a(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rh:.1f}" fill="none" '
      f'stroke="#f472b6" stroke-opacity="0.75" stroke-width="1.3"/>')

    a('<g font-family="ui-monospace,SFMono-Regular,Menlo,monospace" font-size="13">')
    a(f'<text x="20" y="28" fill="#64748b">null geodesics · Schwarzschild · M = {mass:g}</text>')
    a(f'<text x="20" y="50" fill="#f472b6" opacity="0.9">horizon  r = 2M</text>')
    a(f'<text x="20" y="70" fill="#67e8f9" opacity="0.75">photon sphere  r = 3M</text>')
    a(f'<text x="20" y="{height-34}" fill="#a5f3fc">'
      f'b &gt; b_c winds around the photon sphere before escaping</text>')
    a(f'<text x="20" y="{height-14}" fill="#6366f1">'
      f'b &lt; b_c = 3√3 M is captured</text>')
    a('</g>')
    a('</svg>')
    return "\n".join(o)


def render_image_svg(theta_source: float = 0.08, mass: float = 1.0,
                     n_images: int = 6, size: int = 700) -> str:
    """The observed image: shadow, photon ring, and the winding orders.

    The point is the pile-up. Orders are drawn at their true radii in units of
    the critical angle, so the gap between order k and k+1 shrinks by exp(-pi)
    each time. Visually that is the tight bright edge.
    """
    rings = inverse.predict_ring_radii(theta_source, mass, n_images=n_images)

    outer = max(r["screen_radius"] for r in rings)
    view = max(outer * 1.2, 1.55)
    scale = size / 2.0 / view
    cx = cy = size / 2.0

    o = []
    a = o.append
    a(f'<svg xmlns="http://www.w3.org/2000/svg" width="100%" '
      f'viewBox="0 0 {size} {size}" role="img" '
      f'aria-label="lensed image of a thin ring source">')
    a('<title>Lensed image of a thin ring source</title>')
    a('<defs>')
    a('<radialGradient id="scr" cx="50%" cy="50%" r="62%">'
      '<stop offset="0" stop-color="#02030a"/>'
      '<stop offset="100%" stop-color="#070b16"/></radialGradient>')
    a('<radialGradient id="rim" cx="50%" cy="50%" r="50%">'
      '<stop offset="96.0%" stop-color="#000" stop-opacity="1"/>'
      '<stop offset="98.6%" stop-color="#67e8f9" stop-opacity="0.60"/>'
      '<stop offset="100%" stop-color="#e0f2fe" stop-opacity="0.95"/>'
      '</radialGradient>')
    a('</defs>')
    a(f'<rect width="{size}" height="{size}" fill="url(#scr)"/>')

    r_shadow = 1.0 * scale
    a(f'<circle cx="{cx}" cy="{cy}" r="{r_shadow:.2f}" fill="#000"/>')
    a(f'<circle cx="{cx}" cy="{cy}" r="{r_shadow:.2f}" fill="url(#rim)"/>')

    for r in rings:
        rr = r["screen_radius"]
        if rr > view * 1.35:
            continue
        px = rr * scale
        fade = math.exp(-0.6 * r["order"])
        width = 2.0 * (0.5 + 0.95 * fade)
        a(f'<circle cx="{cx}" cy="{cy}" r="{px:.3f}" fill="none" '
          f'stroke="#a5f3fc" stroke-opacity="{fade:.3f}" '
          f'stroke-width="{width:.2f}"/>')
        if r["order"] <= 2:
            a(f'<circle cx="{cx}" cy="{cy}" r="{px:.3f}" fill="none" '
              f'stroke="#67e8f9" stroke-width="{width*2.4:.2f}" opacity="0">'
              f'<animate attributeName="opacity" values="0;0.28;0" '
              f'dur="{3.6 + 1.6*r["order"]:.2f}s" repeatCount="indefinite"/>'
              f'</circle>')

    a('<g font-family="ui-monospace,SFMono-Regular,Menlo,monospace" font-size="12.5">')
    a(f'<text x="16" y="26" fill="#64748b">'
      f'ring source · θ = {theta_source:g} rad · M = {mass:g}</text>')
    a(f'<text x="16" y="{size-32}" fill="#a5f3fc">'
      f'orders 0–{len(rings)-1} · spacing ratio {math.exp(-math.pi):.6f} = e^−π</text>')
    a(f'<text x="16" y="{size-13}" fill="#f472b6">'
      f'shadow edge  b_c = 3√3 M</text>')
    a('</g>')
    a('</svg>')
    return "\n".join(o)
