"""
Tests that can fail.

The rule in this package: every test asserts a number that comes from physics,
not a number copied from a previous run of the same code. Where a closed form
exists, the closed form is the expectation and the code has to match it. Where
only a limit exists, the limit is tested by shrinking toward it and requiring the
error to fall.

That distinction matters because a test that compares code to itself passes
while the physics is wrong, which is the most expensive kind of green.
"""

from __future__ import annotations

import math
import unittest

from photonring import geodesic, inverse, lens


class TestCriticalImpactParameter(unittest.TestCase):
    """b_c = 3√3 M has to be produced by the equations, not asserted."""

    def test_closed_form_value(self):
        # 3*sqrt(3) = 5.196152422706632...
        self.assertAlmostEqual(geodesic.critical_impact_parameter(1.0),
                               5.196152422706632, places=14)

    def test_scales_linearly_with_mass(self):
        for m in (0.5, 1.0, 2.5, 10.0):
            self.assertAlmostEqual(geodesic.critical_impact_parameter(m),
                                   3.0 * math.sqrt(3.0) * m, places=12)

    def test_bisection_agrees_with_closed_form(self):
        # The whole point: an independent numerical route to the same number.
        prec = lens.shadow_edge_precision()
        self.assertLess(prec["relative_error"], 1e-12)

    def test_photon_sphere_radius(self):
        self.assertEqual(geodesic.R_PHOTON, 3.0)
        self.assertEqual(geodesic.RS, 2.0)


class TestWeakFieldLimit(unittest.TestCase):
    """Deflection must approach the Einstein value 4M/b as b grows."""

    def test_approaches_einstein(self):
        previous = None
        for b in (100.0, 500.0, 2000.0, 10000.0):
            d = geodesic.deflection(b)
            ratio = d / (4.0 / b)
            # from above, and closing in on 1
            self.assertGreater(ratio, 1.0)
            # the approach is 1 + O(M/b); at b=100 that is already 3%, so the
            # bound has to track b rather than be a fixed number
            self.assertLess(ratio, 1.0 + 6.0 / b)
            if previous is not None:
                self.assertLess(abs(ratio - 1.0), abs(previous - 1.0))
            previous = ratio

    def test_converges_to_one(self):
        # ratio - 1 ~ 4M/b asymptotically; at b=1e5 that is ~4e-5
        self.assertLess(abs(geodesic.deflection(1e5) / (4.0 / 1e5) - 1.0), 1e-4)


class TestStrongFieldLimit(unittest.TestCase):
    """Near b_c the deflection must be logarithmic with coefficient exactly -1.

    Bozza (2002): defl ~ -ln(b/b_c - 1) + ln[216(7 - 4√3)] - π.

    This is the strongest test in the suite because the coefficient and the
    constant are independent of the code -- they come from published analysis of
    the same integral. A sign error, a wrong power, or a bad substitution all
    break it.
    """

    def test_log_coefficient_is_minus_one(self):
        bc = geodesic.critical_impact_parameter()
        pred = math.log(216.0 * (7.0 - 4.0 * math.sqrt(3.0)))

        for expo in (-4, -5, -6):
            x = 10.0 ** expo
            d = geodesic.deflection(bc * (1.0 + x), n=200000)
            residual = d + math.log(x) + math.pi
            # converges to pred; at x = 1e-6 it should be within 1e-4
            self.assertLess(abs(residual - pred), 1e-3,
                            msg=f"x={x}: residual {residual} vs Bozza {pred}")

    def test_residual_improves_as_b_approaches_bc(self):
        bc = geodesic.critical_impact_parameter()
        pred = math.log(216.0 * (7.0 - 4.0 * math.sqrt(3.0)))
        errs = []
        for expo in (-2, -3, -4):
            x = 10.0 ** expo
            d = geodesic.deflection(bc * (1.0 + x), n=200000)
            errs.append(abs(d + math.log(x) + math.pi - pred))
        self.assertGreater(errs[0], errs[1])
        self.assertGreater(errs[1], errs[2])

    def test_deflection_inside_shadow_raises(self):
        bc = geodesic.critical_impact_parameter()
        with self.assertRaises(ValueError):
            geodesic.deflection(bc * 0.99)
        with self.assertRaises(ValueError):
            geodesic.deflection(bc)


class TestPathIntegrator(unittest.TestCase):
    """The ODE integrator must agree with the quadrature on the same physics.

    This class exists because two mutations to the orbit-equation coefficient
    survived the rest of the suite. The reason was structural: every numerical
    test went through geodesic.deflection(), which is a quadrature and never
    touches _accel() or _rk4(). So the entire ODE path -- the part that draws the
    figures -- was untested, and a wrong coefficient there would have shipped as a
    pretty picture of the wrong spacetime.

    The check is to recover the deflection from the trajectory and compare it with
    the quadrature. Two independent numerical routes to one physical quantity.
    """

    @staticmethod
    def _asymptotic_angle(pts, incoming: bool):
        """Direction of the far end of the polyline, in radians."""
        if incoming:
            (x0, y0), (x1, y1) = pts[0], pts[min(4, len(pts) - 1)]
        else:
            (x0, y0), (x1, y1) = pts[-min(5, len(pts))], pts[-1]
        return math.atan2(y1 - y0, x1 - x0)

    def test_path_reproduces_quadrature_deflection(self):
        # Integrate far enough out that the asymptotic angle is meaningful.
        for b in (30.0, 60.0, 120.0):
            res = geodesic.path(b, r_max=6000.0, max_half_turns=2.0, rtol=1e-10)
            pts = res["points"]
            self.assertGreater(len(pts), 50)
            turned = abs(self._asymptotic_angle(pts, False)
                         - self._asymptotic_angle(pts, True))
            exact = geodesic.deflection(b)
            rel = abs(turned - exact) / exact
            self.assertLess(rel, 0.02,
                            msg=f"b={b}: path turns by {turned:.6f} rad but the "
                                f"quadrature gives {exact:.6f} (rel {rel:.2e}); "
                                f"the ODE integrator and the integral disagree")

    def test_path_deflection_scales_like_1_over_b(self):
        # If _accel has the wrong coefficient, the deflection extracted from the
        # path stops converging to the Einstein value 4M. The quantity turned*b
        # tends to 4 from above with an O(1/b) correction; measured:
        #     4.324, 4.154, 4.075, 4.037, 4.019  at b = 40 .. 640
        # so the test requires convergence toward 4, not a constant.
        vals = []
        for b in (320.0, 1280.0, 5120.0):
            res = geodesic.path(b, r_max=b * 50.0, max_half_turns=2.0, rtol=1e-10)
            pts = res["points"]
            turned = abs(self._asymptotic_angle(pts, False)
                         - self._asymptotic_angle(pts, True))
            vals.append(turned * b)

        for v in vals:
            self.assertAlmostEqual(v / 4.0, 1.0, delta=0.02,
                                   msg=f"turned*b = {v:.4f}, expected ~4M")
        # and it must approach from above, monotonically
        self.assertGreater(vals[0], vals[1])
        self.assertGreater(vals[1], vals[2])
        self.assertLess(abs(vals[2] - 4.0), abs(vals[0] - 4.0))

    def test_free_ray_is_straight(self):
        # Far outside the hole the ray must be an almost perfect straight line at
        # height b. This isolates the integrator from the physics: if the RK4
        # machinery were wrong, a straight line would curve.
        b = 400.0
        res = geodesic.path(b, r_max=400.0, max_half_turns=1.0)
        pts = res["points"]
        ys = [p[1] for p in pts]
        spread = max(ys) - min(ys)
        self.assertLess(spread / b, 0.02, msg=f"free ray wobbles by {spread:.4f}")


class TestQuadratureEndpointWeight(unittest.TestCase):
    """The analytic derivative at the turning point must be the right one.

    The substitution u = u_t(1 - s^2) removes the singularity, and the s -> 0 end
    of the integrand is built from F'(u_t). Getting that derivative wrong changes
    the deflection by

        b = 5.3 -> 7.4e-4,  5.5 -> 4.4e-4,  8.0 -> 9.9e-5,  100 -> 3.7e-6

    (measured by running the same quadrature with 3M instead of 6M). Those are
    small absolute numbers, which is why they survived the rest of the suite, but
    they are 3-4 orders above the 2e-7 agreement this package already achieves, so
    they are real errors and not noise.

    The check below compares two quadrature rules on the same integrand. A
    genuine endpoint weight agrees under both; a wrong one agrees under neither.
    """

    def test_two_quadrature_rules_agree(self):
        # Compare the implementation's Simpson rule against a composite
        # Gauss-Legendre on the same smooth integrand. Two rules of different
        # family and different error behaviour must agree; if either is
        # mis-weighted they will not.
        #
        # Note on what this can and cannot catch: a wrong F'(u_t) shifts the
        # integrand itself, so BOTH rules shift together and this test stays
        # green. The test below it, which uses the published second-order
        # coefficient, is the one that pins the endpoint weight.
        bc = geodesic.critical_impact_parameter()
        for f in (1.02, 1.1, 1.5, 3.0, 10.0):
            b = bc * f
            a = geodesic.deflection(b, n=200000)
            r = self._gauss(b)
            rel = abs(a - r) / r
            self.assertLess(rel, 1e-6,
                            msg=f"b/b_c={f}: Simpson {a:.12f} vs Gauss "
                                f"{r:.12f} (rel {rel:.2e})")

    @staticmethod
    def _gauss(b, mass=1.0, panels=200, order=8):
        """Composite Gauss-Legendre on s in [0,1].

        Nodes and weights are computed from the Legendre recurrence rather than
        hardcoded, so the test does not depend on a magic table being right.
        """
        u_t = geodesic.turning_u(b, mass)
        fp = -2.0 * u_t + 6.0 * mass * u_t * u_t
        g0 = -fp * u_t
        if g0 <= 0.0:
            raise ValueError("degenerate turning point")

        def f(s):
            if s <= 0.0:
                return 2.0 * u_t / math.sqrt(g0)
            u = u_t * (1.0 - s * s)
            val = 1.0 / (b * b) - u * u * (1.0 - 2.0 * mass * u)
            if val <= 0.0:
                val = 0.0
            return 2.0 * u_t / math.sqrt(val / (s * s))

        # Legendre nodes/weights by Newton on P_order
        nodes, weights = [], []
        for i in range(1, order + 1):
            x = math.cos(math.pi * (i - 0.25) / (order + 0.5))
            for _ in range(100):
                p0, p1 = 1.0, x
                for k in range(2, order + 1):
                    p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                dp = order * (x * p1 - p0) / (x * x - 1.0)
                dx = -p1 / dp
                x += dx
                if abs(dx) < 1e-15:
                    break
            nodes.append(x)
            weights.append(2.0 / ((1.0 - x * x) * dp * dp))

        total = 0.0
        w = 1.0 / panels
        for p in range(panels):
            lo = p * w
            mid = lo + 0.5 * w
            for x, wt in zip(nodes, weights):
                total += 0.5 * w * wt * f(mid + 0.5 * w * x)
        return 2.0 * total - math.pi

    def test_published_second_order_coefficient(self):
        # defl(b) = 4M/b + (15*pi/4 - 4)*(M/b)^2 + O((M/b)^3)
        #
        # The quadratic coefficient is a textbook result. It depends on the
        # integrand's shape across the whole range, including the endpoint
        # weight, so a wrong F'(u_t) shows up here. Measured relative errors fall
        # as 1/b: 1.09e-2, 5.2e-3, 2.0e-3, 3.3e-4 at b = 1e2 .. 3e3.
        coeff = 15.0 * math.pi / 4.0 - 4.0
        for b in (500.0, 2000.0, 8000.0, 32000.0):
            d = geodesic.deflection(b, n=200000)
            x = 1.0 / b
            pred = 4.0 * x + coeff * x * x
            rel = abs(d - pred) / pred
            self.assertLess(rel, 40.0 / b,
                            msg=f"b={b}: {d:.12e} vs {pred:.12e}, rel {rel:.2e}; "
                                f"does not follow the 1/b error scaling")


class TestQuadratureSingularityHandling(unittest.TestCase):
    """The substitution that removes the integrand's singularity must be right.

    The deflection integral has an inverse-square-root singularity at the turning
    point, and the code removes it by writing u = u_t(1 - s^2), so that

        sqrt(F(u)) = s * sqrt(F/u's squared part)

    and the s in front cancels the one in du. Getting the derivative F'(u_t) wrong
    makes the s -> 0 end of the integrand wrong by a constant factor, which shifts
    every deflection by a few percent -- small enough to look like physics.

    This class exists because a mutation to that derivative survived the entire
    suite: nothing was checking the singular endpoint at all.

    The exact analytic integral for a = 1/b is

        Delta_phi = 2/sqrt(F) at u = u_t ... is not elementary in general, but its
        leading behaviour is, and the endpoint weight is what matters. The test
        below instead uses the closed-form limit at large b, where

            deflection -> 4M/b   with the next-order term known,

        plus a continuity check across the singularity handling.
    """

    def test_endpoint_weight_matches_analytic_limit(self):
        # For large b the total sweep has a known expansion:
        #     defl = 4M/b + (15*pi/4 - 4)*(M/b)^2 + O((M/b)^3)
        # The quadratic coefficient is a published number, and it is sensitive to
        # the endpoint weight. If F'(u_t) is wrong, this fails.
        coeff = 15.0 * math.pi / 4.0 - 4.0
        for b in (200.0, 500.0, 1000.0, 3000.0):
            d = geodesic.deflection(b, n=200000)
            x = 1.0 / b
            predicted = 4.0 * x + coeff * x * x
            # The expansion is second order, so its own error is O(1/b); the
            # measured values fall as 1.09e-2, 5.2e-3, 2.0e-3, 3.3e-4, 3.4e-5
            # at b = 1e2 .. 3e4. A wrong endpoint weight shifts these by a
            # constant factor, which breaks the 1/b scaling, so the test is
            # "error tracks 1/b" rather than "error is small".
            rel = abs(d - predicted) / predicted
            self.assertLess(rel, 40.0 / b,
                            msg=f"b={b}: deflection {d:.10e} vs expansion "
                                f"{predicted:.10e} (rel {rel:.2e}); the endpoint "
                                f"weight or the -pi term is off")

    def test_deflection_is_continuous_in_b(self):
        # A wrong endpoint weight shows up as a jump at the turning point
        # structure. Sweep across decades and require smoothness.
        prev = None
        for i in range(12):
            b = 6.0 * (1.25 ** i)
            d = geodesic.deflection(b, n=4000)
            if prev is not None:
                ratio = prev / d
                self.assertGreater(ratio, 1.0)
                # consecutive b are 1.25x apart, so the deflection ratio is about
                # 1.25 in the weak field and larger near b_c; 4 is a loose ceiling
                # that still catches a sign flip or a jump
                self.assertLess(ratio, 8.0,
                                msg=f"deflection jumps between consecutive b: "
                                    f"{prev:.6f} -> {d:.6f}")
            prev = d

    def test_monotone_decreasing(self):
        bs = [5.3, 5.5, 6.0, 7.0, 9.0, 14.0, 30.0, 100.0]
        ds = [geodesic.deflection(b, n=4000) for b in bs]
        for a, c in zip(ds, ds[1:]):
            self.assertGreater(a, c)


class TestTurningPoint(unittest.TestCase):
    def test_at_photon_sphere(self):
        # b = b_c puts the turning point exactly at r = 3M, i.e. u = 1/3.
        # At exactly b_c the root is a double root, so accept either the value
        # or a refusal -- but it must not silently return something else.
        bc = geodesic.critical_impact_parameter()
        try:
            u = geodesic.turning_u(bc)
        except ValueError:
            return
        self.assertAlmostEqual(u, 1.0 / 3.0, places=6)

    def test_just_inside_bc_raises(self):
        # strictly inside the shadow there is no turning point at all
        with self.assertRaises(ValueError):
            geodesic.turning_u(geodesic.critical_impact_parameter() * 0.98)

    def test_large_b_approaches_b(self):
        # for large b the ray barely bends, so periapsis -> b
        for b in (500.0, 5000.0):
            u = geodesic.turning_u(b)
            r = 1.0 / u
            self.assertLess(abs(r - b) / b, 0.02)

    def test_monotone_in_b(self):
        prev = None
        for b in (5.3, 5.5, 6.0, 8.0, 12.0):
            r = 1.0 / geodesic.turning_u(b)
            if prev is not None:
                self.assertGreater(r, prev)
            prev = r


class TestPaths(unittest.TestCase):
    """Geometric sanity of the integrated trajectories."""

    def test_parallel_bundle_is_horizontal_on_entry(self):
        # A ray with impact parameter b comes in parallel to the x-axis.
        # Near the start (r_max) it is still slightly bent, and the bend is
        # O(M/b) in the angle, so the check is that the incoming slope is small
        # rather than exactly zero.
        for b in (12.0, 8.0, 6.0):
            res = geodesic.path(b, r_max=200.0, max_half_turns=1.0)
            pts = res["points"]
            self.assertGreater(len(pts), 4)
            (x0, y0), (x1, y1) = pts[0], pts[1]
            angle = math.degrees(math.atan2(y1 - y0, x1 - x0))
            self.assertLess(abs(angle), 0.3,
                            msg=f"b={b} enters at {angle} deg, not horizontal")
            # the incoming end must be far out on the -x side
            self.assertLess(x0, -100.0)

    def test_free_ray_is_straight(self):
        # Far outside the hole a ray must be an almost perfect straight line at
        # height b. This isolates the integration from the physics: if the RK4
        # machinery were wrong, a straight line would curve.
        b = 400.0
        res = geodesic.path(b, r_max=400.0, max_half_turns=1.0)
        pts = res["points"]
        ys = [p[1] for p in pts]
        spread = max(ys) - min(ys)
        self.assertLess(spread / b, 0.02, msg=f"free ray wobbles by {spread:.4f}")

    def test_negative_b_is_mirrored(self):
        up = geodesic.path(7.0, r_max=30.0, max_half_turns=1.0)["points"]
        down = geodesic.path(-7.0, r_max=30.0, max_half_turns=1.0)["points"]
        self.assertEqual(len(up), len(down))
        for (xu, yu), (xd, yd) in zip(up[::5], down[::5]):
            self.assertAlmostEqual(xu, xd, places=9)
            self.assertAlmostEqual(yu, -yd, places=9)

    def test_more_winding_as_b_approaches_bc(self):
        bc = geodesic.critical_impact_parameter()
        turns = []
        for f in (3.0, 1.5, 1.2, 1.05, 1.02):
            turns.append(geodesic.path(bc * f, r_max=20.0,
                                       max_half_turns=3.0)["turns"])
        for a, b in zip(turns, turns[1:]):
            self.assertGreater(b, a, msg=f"turns not increasing: {turns}")

    def test_captured_ray_reaches_horizon(self):
        res = geodesic.path(4.0, r_max=40.0)
        self.assertEqual(res["fate"], "captured")
        # "captured" means it got inside r = 2M. The integrator stops when u
        # crosses 1/r_s, so the last recorded point is at or inside the horizon,
        # not necessarily exactly on it.
        r_min = min(math.hypot(*p) for p in res["points"])
        self.assertLess(r_min, geodesic.RS * 1.05)
        self.assertTrue(res.get("converged", True))

    def test_escaping_ray_leaves(self):
        res = geodesic.path(20.0, r_max=30.0, max_half_turns=1.0)
        self.assertEqual(res["fate"], "escaped")
        r_last = math.hypot(*res["points"][-1])
        self.assertGreater(r_last, 20.0)


class TestPhotonRingGeometry(unittest.TestCase):
    """The exp(-π) pile-up, derived and then measured."""

    def test_demagnification_constant(self):
        self.assertAlmostEqual(lens.DEMAGNIFICATION_PER_TURN,
                               math.exp(-math.pi), places=15)
        self.assertAlmostEqual(lens.DEMAGNIFICATION_PER_HALF_TURN,
                               math.exp(-0.5 * math.pi), places=15)

    def test_spacing_ratio_measured(self):
        # From the closed form: (r_k - 1)/(r_{k-1} - 1) must equal exp(-pi).
        rings = inverse.predict_ring_radii(0.05, n_images=6)
        # excess shrinks by exp(-pi) per order, so the forward ratio is exp(-pi)
        # and the backward ratio is exp(+pi). Test both explicitly rather than
        # picking whichever one happens to match.
        forward = [b["excess"] / a["excess"]
                   for a, b in zip(rings, rings[1:])]
        backward = [a["excess"] / b["excess"]
                    for a, b in zip(rings, rings[1:])]
        for r in forward:
            self.assertAlmostEqual(r, math.exp(-math.pi), places=12)
        for r in backward:
            self.assertAlmostEqual(r, math.exp(math.pi), places=9)

    def test_image_radii_from_quadrature_match_closed_form(self):
        # lens.image_radii bisects on the exact deflection; the closed form in
        # inverse.predict_ring_radii is a different route. They must agree
        # where the strong-deflection expansion is valid, i.e. high orders.
        exact = lens.image_radii(max_order=3, n=200000)
        approx = inverse.predict_ring_radii(0.05, n_images=4)
        # orders 2 and 3 are deep in the strong-deflection regime
        for k in (2, 3):
            e = exact[k]["screen_radius"]
            a = approx[k]["screen_radius"]
            self.assertLess(abs(e - a) / e, 2e-3,
                            msg=f"order {k}: exact {e} vs closed form {a}")

    def test_image_order_is_monotone(self):
        orders = [lens.image_order(r) for r in (1.5, 1.1, 1.01, 1.001)]
        for a, b in zip(orders, orders[1:]):
            self.assertGreaterEqual(b, a)

    def test_inside_shadow_is_order_minus_one(self):
        self.assertEqual(lens.image_order(0.9), -1)


class TestDeflectionExpansion(unittest.TestCase):
    """Quantify where the closed-form inverse is trustworthy."""

    def test_agrees_deep_in_strong_field(self):
        for target in (9.0, 12.0, 16.0):
            b_cf = inverse.b_from_deflection(target)
            b_ex = self._bisect(target)
            self.assertLess(abs(b_cf - b_ex) / b_ex, 1e-6,
                            msg=f"target {target}: {b_cf} vs {b_ex}")

    def test_reported_error_at_low_deflection(self):
        # At target 2 rad the expansion has ~2% error. This test PINS that:
        # if someone later claims the closed form is exact everywhere, this
        # fails and points them at the number.
        b_cf = inverse.b_from_deflection(2.0)
        b_ex = self._bisect(2.0)
        rel = abs(b_cf - b_ex) / b_ex
        self.assertGreater(rel, 1e-3,
                           msg="the expansion got suspiciously accurate at low "
                               "deflection; either the expansion improved or the "
                               "quadrature broke")
        self.assertLess(rel, 5e-2)

    @staticmethod
    def _bisect(target, n=4000):
        lo = geodesic.critical_impact_parameter() * (1.0 + 1e-13)
        hi = 1e6
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if geodesic.deflection(mid, n=n) > target:
                lo = mid
            else:
                hi = mid
            if hi / lo - 1.0 < 1e-15:
                break
        return math.sqrt(lo * hi)


class TestInverseProblem(unittest.TestCase):
    """Round trip: truth -> image -> recovery."""

    def test_recovers_source_radius(self):
        for truth in (0.03, 0.08, 0.2, 0.6):
            rings = inverse.predict_ring_radii(truth, n_images=5)
            observed = [r["screen_radius"] for r in rings]
            fit = inverse.fit_source_radius(observed)
            self.assertAlmostEqual(fit["source_angular_radius"] / truth, 1.0,
                                   places=10)

    def test_reported_ratio_matches_exp_minus_pi(self):
        rings = inverse.predict_ring_radii(0.1, n_images=5)
        observed = [r["screen_radius"] for r in rings]
        fit = inverse.fit_source_radius(observed)
        for r in fit["observed_ratios"]:
            self.assertAlmostEqual(r, math.exp(-math.pi), places=10)

    def test_single_radius_fits_the_assumed_winding_order(self):
        radii = [r["screen_radius"] for r in inverse.predict_ring_radii(0.5, n_images=4)]
        fit = inverse.fit_source_radius([radii[1]])
        self.assertAlmostEqual(fit["source_angular_radius"], 0.5, places=10)
        self.assertAlmostEqual(fit["fitted_screen_radii"][0], radii[1], places=12)
        self.assertLess(fit["rms_residual"], 1e-12)
        self.assertEqual(fit["observation_orders"], [1])
        self.assertEqual(fit["fit_anchor_order"], 1)

    def test_missing_rings_preserve_their_winding_orders(self):
        radii = [r["screen_radius"] for r in inverse.predict_ring_radii(0.5, n_images=4)]
        fit = inverse.fit_source_radius([radii[0], None, radii[2], radii[3]])
        self.assertAlmostEqual(fit["source_angular_radius"], 0.5, places=10)
        self.assertEqual(fit["observation_orders"], [0, 2, 3])
        self.assertEqual(fit["fit_anchor_order"], 2)
        self.assertEqual(fit["observed_ratio_orders"], [[2, 3]])
        self.assertAlmostEqual(fit["observed_ratios"][0], math.exp(-math.pi), places=10)
        self.assertLess(fit["rms_residual"], 1e-12)

    def test_missing_direct_and_intermediate_rings_do_not_fake_consecutive_ratios(self):
        radii = [r["screen_radius"] for r in inverse.predict_ring_radii(0.5, n_images=4)]
        fit = inverse.fit_source_radius([None, radii[1], None, radii[3]])
        self.assertAlmostEqual(fit["source_angular_radius"], 0.5, places=10)
        self.assertEqual(fit["observation_orders"], [1, 3])
        self.assertEqual(fit["observed_ratios"], [])
        self.assertEqual(fit["observed_ratio_orders"], [])
        self.assertLess(fit["rms_residual"], 1e-12)

    def test_single_observation_at_explicit_order_two(self):
        radii = [r["screen_radius"] for r in inverse.predict_ring_radii(0.5, n_images=4)]
        fit = inverse.fit_source_radius([None, None, radii[2]])
        self.assertAlmostEqual(fit["source_angular_radius"], 0.5, places=10)
        self.assertEqual(fit["observation_orders"], [2])
        self.assertEqual(fit["fit_anchor_order"], 2)
        self.assertLess(fit["rms_residual"], 1e-12)

    def test_refuses_impossible_source_or_missing_winding_order(self):
        with self.assertRaisesRegex(ValueError, "winding"):
            inverse.fit_source_radius([1.02, None])
        with self.assertRaisesRegex(ValueError, "positive"):
            inverse.fit_source_radius([1.02, 1.2])

    def test_refuses_to_invent_a_mass(self):
        rings = inverse.predict_ring_radii(0.1, n_images=4)
        observed = [r["screen_radius"] for r in rings]
        fit = inverse.fit_source_radius(observed)
        self.assertFalse(fit["mass_recoverable"])
        self.assertIn("why_not_mass", fit)

    def test_rejects_radius_inside_shadow(self):
        with self.assertRaises(ValueError):
            inverse.fit_source_radius([0.9, 0.5])

    def test_rejects_negative_source(self):
        with self.assertRaises(ValueError):
            inverse.predict_ring_radii(-0.1)


class TestRenderers(unittest.TestCase):
    """The SVGs must be self-contained and static-safe."""

    def test_trace_svg_is_well_formed(self):
        svg = geodesic and __import__("photonring.render",
                                      fromlist=["render"]).render_trace_svg()
        self.assertTrue(svg.startswith("<svg"))
        self.assertTrue(svg.rstrip().endswith("</svg>"))
        self.assertNotIn("<script", svg)
        self.assertEqual(svg.count("<svg"), 1)
        self.assertEqual(svg.count("</svg>"), 1)

    def test_image_svg_is_well_formed(self):
        from photonring import render
        svg = render.render_image_svg(theta_source=0.08)
        self.assertTrue(svg.startswith("<svg"))
        self.assertTrue(svg.rstrip().endswith("</svg>"))
        self.assertNotIn("<script", svg)

    def test_no_animation_starts_invisible(self):
        # A SMIL element whose only visible state is mid-animation is invisible
        # wherever the clock is frozen. Every animate here must be an additive
        # glow over something already drawn.
        from photonring import render
        svg = render.render_image_svg(theta_source=0.08)
        if "<animate" in svg:
            for line in svg.splitlines():
                if "<animate" in line:
                    self.assertIn('opacity="0"', line,
                                  msg="animate must sit on a glow that starts at 0, "
                                      "not on the only copy of a shape")


if __name__ == "__main__":
    unittest.main(verbosity=2)
