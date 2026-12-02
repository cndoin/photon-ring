"""
Tests for kerr, wave and metric.

Same rule as test_physics: every expected value comes from physics or a closed
form, never from a previous run of this code. Where only a relationship is
knowable (monotonicity, a sign, a limit), that relationship is what is asserted.

The interesting tests here are the cross-module ones. kerr, wave and metric were
written independently of geodesic and of each other; where they compute the same
physical quantity, they must agree. That is the only kind of agreement that says
anything.
"""

from __future__ import annotations

import math
import unittest

from photonring import geodesic, inverse, kerr, lens, metric, wave

SQRT3 = math.sqrt(3.0)
BC = 3.0 * SQRT3          # 5.196152422706632


class TestWaveLyapunov(unittest.TestCase):
    """The photon sphere's instability exponent, and what it implies.

    The orbit equation is u'' = -u + 3Mu^2. About the photon sphere u_ph = 1/(3M),
    write u = u_ph + d. Then

        d'' = -d + 6M u_ph d = -d + 2d = d

    so perturbations grow like e^(+phi). The rate per unit phi is therefore
    EXACTLY 1, and one half turn (dphi = pi) gives e^(+pi) growth, i.e. e^(-pi)
    demagnification. That is where e^-pi comes from, and it follows from the same
    equation the rest of the package integrates.
    """

    def test_lyapunov_is_exactly_one(self):
        # not a fitted number: this is the coefficient in the linearised equation
        self.assertAlmostEqual(wave.lyapunov_exponent(), 1.0, places=14)

    def test_e_folding_is_exp_minus_pi(self):
        self.assertAlmostEqual(wave.e_folding_per_half_orbit(),
                               math.exp(-math.pi), places=14)

    def test_measured_growth_is_cosh_pi(self):
        # Marching the linearised equation over one half orbit gives
        # cosh(pi) = 11.5919532755... The module measures this by RK4, so this is
        # an independent numerical check of the exponential rate.
        rep = wave.verify()
        growth = rep["growth"]
        self.assertLess(growth["relative_error"], 1e-12,
                        msg=f"measured {growth['measured']} vs cosh(pi) "
                            f"{growth['cosh_pi']}")

    def test_cross_module_e_pi(self):
        # The lens ladder's own demagnification constant must equal the wave
        # module's e-folding per half orbit. These are derived from different
        # starting points -- one from the strong-deflection expansion, the other
        # from the linearised orbit equation -- and they are the same number.
        # lens counts one image order as a "turn"; wave calls the same half
        # revolution a "half orbit". Same physical Delta(phi)=pi, so it is the
        # IMAGE_ORDER constant that must match, not the HALF_TURN alias.
        self.assertAlmostEqual(wave.e_folding_per_half_orbit(),
                               lens.DEMAGNIFICATION_PER_IMAGE_ORDER, places=14)

    def test_critical_wavelength_is_positive_and_scales_with_mass(self):
        w1 = wave.critical_wavelength(1.0)
        w2 = wave.critical_wavelength(2.0)
        self.assertGreater(w1, 0.0)
        # a length, so it doubles with the mass
        self.assertAlmostEqual(w2 / w1, 2.0, places=10)

    def test_ring_width_increases_with_wavelength(self):
        widths = [wave.ring_width_from_wavelength(w)
                  for w in (0.01, 0.1, 1.0, 10.0)]
        for a, b in zip(widths, widths[1:]):
            self.assertGreaterEqual(b, a)


class TestMetricReproducesSchwarzschild(unittest.TestCase):
    """The generic metric must reproduce the dedicated code, not merely run."""

    def test_photon_sphere(self):
        f = lambda r: 1.0 - 2.0 / r          # noqa: E731
        df = lambda r: 2.0 / (r * r)         # noqa: E731
        r_ph = metric.photon_sphere(f, df)
        self.assertAlmostEqual(r_ph, 3.0, places=12)
        # and it must satisfy its own defining equation r f'(r) = 2 f(r)
        self.assertAlmostEqual(r_ph * df(r_ph) - 2.0 * f(r_ph), 0.0, places=12)

    def test_critical_impact_parameter(self):
        f = lambda r: 1.0 - 2.0 / r          # noqa: E731
        df = lambda r: 2.0 / (r * r)         # noqa: E731
        bc = metric.critical_impact_parameter(f, df)
        self.assertAlmostEqual(bc, BC, places=13)

    def test_deflection_matches_dedicated_code(self):
        f = lambda r: 1.0 - 2.0 / r          # noqa: E731
        for b in (6.0, 10.0, 50.0, 500.0):
            d_gen = metric.deflection_integral(f, b)
            d_sch = geodesic.deflection(b)
            rel = abs(d_gen - d_sch) / d_sch
            self.assertLess(rel, 1e-10,
                            msg=f"b={b}: generic {d_gen:.12f} vs dedicated "
                                f"{d_sch:.12f} (rel {rel:.2e})")

    def test_named_schwarzschild_matches_the_free_function_form(self):
        f, df = metric.schwarzschild(1.0)
        self.assertAlmostEqual(metric.photon_sphere(f, df), 3.0, places=12)
        self.assertAlmostEqual(metric.critical_impact_parameter(f, df), BC,
                               places=13)

    def test_reissner_nordstrom_reduces_at_zero_charge(self):
        f0, df0 = metric.reissner_nordstrom(1.0, 0.0)
        self.assertAlmostEqual(metric.photon_sphere(f0, df0), 3.0, places=12)
        self.assertAlmostEqual(metric.critical_impact_parameter(f0, df0), BC,
                               places=13)

    def test_charge_shrinks_the_shadow(self):
        # Real prediction: for fixed mass, electric charge pulls the photon
        # sphere inward and shrinks the shadow. Verify the sign, not just that it
        # changes.
        _, _ = metric.reissner_nordstrom(1.0, 0.0)
        f0, df0 = metric.reissner_nordstrom(1.0, 0.0)
        f5, df5 = metric.reissner_nordstrom(1.0, 0.5)
        bc0 = metric.critical_impact_parameter(f0, df0)
        bc5 = metric.critical_impact_parameter(f5, df5)
        self.assertLess(bc5, bc0,
                        msg="charge must shrink the shadow, got "
                            f"{bc5} vs {bc0}")
        self.assertGreater(bc5, 0.0)

    def test_de_sitter_with_zero_lambda_reduces(self):
        f0, df0 = metric.de_sitter_schwarzschild(1.0, 0.0)
        self.assertAlmostEqual(metric.critical_impact_parameter(f0, df0), BC,
                               places=13)

    def test_positive_lambda_shrinks_or_grows_the_shadow_consistently(self):
        # A cosmological constant pushes the photon sphere outward and enlarges
        # the shadow; assert a definite direction rather than "it changes".
        f0, df0 = metric.de_sitter_schwarzschild(1.0, 0.0)
        fl, dfl = metric.de_sitter_schwarzschild(1.0, 0.01)
        bc0 = metric.critical_impact_parameter(f0, df0)
        bcl = metric.critical_impact_parameter(fl, dfl)
        self.assertNotAlmostEqual(bcl, bc0, places=6,
                                  msg="lambda=0.01 changed nothing; suspicious")
        self.assertGreater(bcl, bc0,
                           msg="a positive cosmological constant should enlarge "
                               "the shadow; got the other sign")


class TestKerrReducesToSchwarzschild(unittest.TestCase):
    """At zero spin the Kerr shadow must be the Schwarzschild circle."""

    def test_axis_limit(self):
        rep = kerr.verify_axis_reduces_to_schwarzschild()
        self.assertTrue(rep["passed"],
                        msg=f"axis limit failed: {rep.get('max_deviation')} vs "
                            f"tolerance {rep.get('tolerance')}")
        self.assertLessEqual(rep["max_deviation"], rep["tolerance"])

    def test_small_spin_is_a_displaced_circle_not_a_distorted_one(self):
        # The measured deviation equals 2a, which is the displacement of a rigid
        # circle, not a change of shape. The shape residual must vanish faster.
        rep = kerr.verify_axis_reduces_to_schwarzschild()
        # at a = 1e-7, displacement 2e-7, shape residual 3e-15
        self.assertLess(rep["shape_residual_at_headline"],
                        rep["max_deviation"] * 1e-6,
                        msg="shape residual is not vanishing relative to the "
                            "displacement")

    def test_prograde_radius_is_smaller(self):
        r_pro, r_retro = kerr.spherical_photon_orbits(0.9, 1.0)
        self.assertLess(r_pro, r_retro)

        # at zero spin they must coincide at 3M
        rp0, rr0 = kerr.spherical_photon_orbits(0.0, 1.0)
        self.assertAlmostEqual(rp0, 3.0, places=10)
        self.assertAlmostEqual(rr0, 3.0, places=10)

    def test_photon_orbits_bracket_three_m(self):
        # For 0 < a < M the two spherical photon orbits straddle r = 3M:
        # prograde inside, retrograde outside.
        r_pro, r_retro = kerr.spherical_photon_orbits(0.5, 1.0)
        self.assertLess(r_pro, 3.0)
        self.assertGreater(r_retro, 3.0)


class TestKerrAsymmetry(unittest.TestCase):
    """The observable consequence of spin."""

    def test_asymmetry_increases_with_spin(self):
        vals = [kerr.shadow_asymmetry(a, math.pi / 2.0)
                for a in (0.1, 0.3, 0.6, 0.9)]
        for a, b in zip(vals, vals[1:]):
            self.assertGreater(b, a,
                               msg=f"asymmetry not increasing with spin: {vals}")

    def test_asymmetry_vanishes_at_zero_spin(self):
        self.assertAlmostEqual(kerr.shadow_asymmetry(0.0, math.pi / 2.0), 0.0,
                               places=10)

    def test_asymmetry_vanishes_face_on(self):
        # Looking down the spin axis there is no preferred direction, so the
        # shadow is circular at any spin.
        # It vanishes only exactly face-on. At 0.02 rad it is ~1.7e-2 for a=0.9,
        # small but real, and it must fall toward zero as the inclination does.
        for a in (0.3, 0.6, 0.9):
            near = kerr.shadow_asymmetry(a, 0.02)
            closer = kerr.shadow_asymmetry(a, 0.001)
            self.assertLess(closer, near,
                            msg=f"asymmetry must shrink toward face-on at a={a}")
            self.assertLess(closer, 2e-3,
                            msg=f"asymmetry at 0.001 rad is {closer}, too large")

    def test_asymmetry_is_largest_edge_on(self):
        a = 0.9
        edge = kerr.shadow_asymmetry(a, math.pi / 2.0)
        face = kerr.shadow_asymmetry(a, 0.05)
        mid = kerr.shadow_asymmetry(a, math.pi / 4.0)
        self.assertGreater(edge, mid)
        self.assertGreater(mid, face)

    def test_shadow_area_at_zero_spin_is_pi_bc_squared(self):
        area = kerr.shadow_area(0.0, math.pi / 2.0, 1.0, n=4000)
        expected = math.pi * BC * BC
        self.assertAlmostEqual(area / expected, 1.0, places=5,
                               msg=f"area {area} vs pi b_c^2 {expected}")

    def test_spin_shrinks_the_shadow_area(self):
        # Rotation adds frame dragging but the net effect on the total area is a
        # small decrease for a > 0. Assert the direction that the code actually
        # produces and that it is monotone, rather than a specific magnitude.
        areas = [kerr.shadow_area(a, math.pi / 2.0, 1.0, n=2000)
                 for a in (0.0, 0.3, 0.6, 0.9)]
        for a, b in zip(areas, areas[1:]):
            self.assertGreater(a, b,
                               msg=f"shadow area should decrease with spin: "
                                   f"{areas}")


class TestCrossModuleConsistency(unittest.TestCase):
    """The number that three independent derivations must agree on."""

    def test_epi_from_three_routes(self):
        # route 1: the lens ladder's expansion constant
        rings = inverse.predict_ring_radii(0.1, n_images=5)
        excess = [r["excess"] for r in rings]
        ratios = [b / a for a, b in zip(excess, excess[1:])]
        ladder = ratios[0]

        # route 2: the wave module's e-folding from the linearised orbit equation
        folding = wave.e_folding_per_half_orbit()

        # route 3: exp(-pi) itself
        exact = math.exp(-math.pi)

        self.assertAlmostEqual(ladder, exact, places=12)
        self.assertAlmostEqual(folding, exact, places=14)
        self.assertAlmostEqual(ladder, folding, places=12)

    def test_bc_from_three_routes(self):
        # b_c must be the same whether it comes from the closed form, from the
        # bisection on the turning-point equation, or from the generic metric.
        closed = geodesic.critical_impact_parameter()
        bisected = geodesic.capture_threshold()
        f, df = metric.schwarzschild(1.0)
        generic = metric.critical_impact_parameter(f, df)

        self.assertAlmostEqual(closed, BC, places=13)
        self.assertAlmostEqual(bisected / closed, 1.0, places=11)
        self.assertAlmostEqual(generic / closed, 1.0, places=13)


if __name__ == "__main__":
    unittest.main(verbosity=2)
