"""Regressions at the actual command-line entry point, not just helper calls."""

import json
import math
import pathlib
import subprocess
import sys
import tempfile
import unittest

from photonring import inverse


def _reject_non_json_number(token):
    raise ValueError("non-JSON number: " + token)


class TestNumericCLI(unittest.TestCase):
    def run_cli(self, *args):
        # The real module entry point exercises argparse, error handling and
        # serialization together. A timeout also guards the benchmark path.
        return subprocess.run(
            [sys.executable, "-m", "photonring", *args],
            capture_output=True, text=True, encoding="utf-8", timeout=10,
        )

    def error_json(self, *args):
        result = self.run_cli(*args, "--json")
        self.assertEqual(result.returncode, 1, msg=result.stderr)
        self.assertEqual(result.stderr, "")
        payload = json.loads(result.stdout, parse_constant=_reject_non_json_number)
        self.assertEqual(payload["command"], args[0])
        self.assertFalse(payload["ok"])
        self.assertIn("error", payload)

    def test_shadow_rejects_nonfinite_inputs(self):
        for option in ("mass", "distance"):
            for value in ("nan", "inf", "-inf"):
                with self.subTest(option=option, value=value):
                    args = ["--mass=6.5e9", "--distance=16.8"]
                    args[0 if option == "mass" else 1] = "--%s=%s" % (option, value)
                    self.error_json("shadow", *args)

    def test_shadow_rejects_finite_but_unrepresentable_sizes(self):
        # Each failure is a different edge: SI mass overflow, SI distance
        # overflow, angular overflow, and angular underflow.
        for mass, distance, unit in (
            ("1e308", "1", "Mpc"),
            ("1", "1e308", "Mpc"),
            ("1", "1e-320", "m"),
            ("5e-324", "1", "Mpc"),
        ):
            with self.subTest(mass=mass, distance=distance, unit=unit):
                self.error_json("shadow", "--mass=" + mass,
                                "--distance=" + distance, "--unit=" + unit)

    def test_shadow_rejects_distances_clearly_outside_far_field_domain(self):
        # For one solar mass r_s ~2954 m and b_c ~7675 m. Neither an observer
        # at 1 m (inside the horizon) nor at 5000 m satisfies b_c/D << 1.
        for distance in ("1", "5000"):
            with self.subTest(distance=distance):
                result = self.run_cli("shadow", "--mass=1", "--unit=m",
                                      "--distance=" + distance, "--json")
                self.assertEqual(result.returncode, 1, msg=result.stdout)
                data = json.loads(result.stdout, parse_constant=_reject_non_json_number)
                self.assertFalse(data["ok"])
                self.assertIn("distant", data["error"])

    def test_shadow_labels_the_far_field_approximation(self):
        result = self.run_cli("shadow", "--mass=6.5e9", "--distance=16.8", "--json")
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        data = json.loads(result.stdout, parse_constant=_reject_non_json_number)
        self.assertIn("distant-observer", data["model"])
        self.assertIn("b_c/D << 1", data["applicability"])
        self.assertAlmostEqual(data["result"]["angular_diameter_uas"], 39.6983, places=4)

    def test_json_argument_errors_keep_usage_exit_and_machine_readable_output(self):
        for args in (
            ("shadow", "--mass=abc", "--distance=16.8"),
            ("shadow", "--mass=1"),
            ("fit", "1.02", "xxx"),
            ("compare", "--target=bad"),
            ("bench", "--repeat=x"),
        ):
            with self.subTest(args=args):
                result = self.run_cli(*args, "--json")
                self.assertEqual(result.returncode, 2)
                self.assertEqual(result.stderr, "")
                data = json.loads(result.stdout, parse_constant=_reject_non_json_number)
                self.assertEqual(data["command"], args[0])
                self.assertFalse(data["ok"])
                self.assertIn("error", data)

    def test_text_usage_and_help_remain_argparse_output(self):
        result = self.run_cli("shadow", "--mass=abc", "--distance=16.8")
        self.assertEqual(result.returncode, 2)
        self.assertEqual(result.stdout, "")
        self.assertIn("invalid float value", result.stderr)
        help_result = self.run_cli("shadow", "--help", "--json")
        self.assertEqual(help_result.returncode, 0)
        self.assertIn("--mass", help_result.stdout)
        # After the explicit option terminator, --json is a positional token,
        # not a request for JSON output.
        positional = self.run_cli("fit", "--", "--json")
        self.assertEqual(positional.returncode, 2)
        self.assertEqual(positional.stdout, "")
        self.assertIn("invalid float value", positional.stderr)

    def test_fit_rejects_nonfinite_and_overflowing_observations(self):
        for value in ("nan", "inf", "1e308"):
            with self.subTest(value=value):
                self.error_json("fit", "1.02", value, "1.00004")

    def test_render_rejects_before_creating_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            for value in ("nan", "inf", "-inf", "-1", "0"):
                with self.subTest(value=value):
                    path = pathlib.Path(tmp) / "new-output"
                    self.error_json("render", str(path), "--theta=" + value)
                    self.assertFalse(path.exists())

    def test_benchmark_rejects_invalid_budget(self):
        for value in ("nan", "inf", "-inf", "0", "-0.1"):
            with self.subTest(value=value):
                self.error_json("bench", "--seconds=" + value)
        self.error_json("bench", "--repeat=0")

    def test_text_mode_reports_error_without_traceback(self):
        result = self.run_cli("shadow", "--mass=nan", "--distance=16.8")
        self.assertEqual(result.returncode, 1)
        self.assertEqual(result.stdout, "")
        self.assertIn("mass must be finite", result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_valid_shadow_stays_finite_and_matches_reference(self):
        result = self.run_cli("shadow", "--mass", "6.5e9",
                              "--distance", "16.8", "--unit", "mpc", "--json")
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        data = json.loads(result.stdout, parse_constant=_reject_non_json_number)
        self.assertTrue(data["ok"])
        self.assertAlmostEqual(data["result"]["angular_diameter_uas"],
                               39.6983, places=4)

    def test_valid_fit_stays_finite(self):
        # Independent closed-form radii with theta = 0.08.
        c = math.log(216 * (7 - 4 * math.sqrt(3))) - math.pi
        radii = [str(1 + math.exp(c - 0.08 - k * math.pi)) for k in range(3)]
        result = self.run_cli("fit", *radii, "--json")
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        data = json.loads(result.stdout, parse_constant=_reject_non_json_number)
        self.assertTrue(data["ok"])
        self.assertAlmostEqual(data["source_angular_radius"], 0.08, places=10)
        self.assertFalse(data["mass_recoverable"])

    def test_single_winding_fit_reports_consistent_rms_and_assumption(self):
        c = math.log(216 * (7 - 4 * math.sqrt(3))) - math.pi
        observed = 1 + math.exp(c - 0.5 - math.pi)
        result = self.run_cli("fit", str(observed), "--json")
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        data = json.loads(result.stdout, parse_constant=_reject_non_json_number)
        self.assertAlmostEqual(data["source_angular_radius"], 0.5, places=10)
        self.assertAlmostEqual(data["fitted_screen_radii"][0], observed, places=12)
        self.assertLess(data["rms_residual"], 1e-12)
        self.assertEqual(data["observation_orders"], [1])
        self.assertEqual(data["fit_anchor_order"], 1)
        self.assertIn("order 1", data["order_assumption"])

    def test_fit_text_labels_actual_consecutive_winding_orders(self):
        c = math.log(216 * (7 - 4 * math.sqrt(3))) - math.pi
        radii = [str(1 + math.exp(c - 0.5 - k * math.pi)) for k in range(3)]
        result = self.run_cli("fit", *radii)
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        self.assertIn("order 1 -> 2", result.stdout)
        self.assertNotIn("order 0 -> 1", result.stdout)

    def test_fit_rejects_impossible_nonpositive_source(self):
        self.error_json("fit", "1.02", "1.2")

    def test_python_inverse_also_rejects_nonfinite_inputs(self):
        for value in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(value=value):
                with self.assertRaises(ValueError):
                    inverse.predict_ring_radii(value)
                with self.assertRaises(ValueError):
                    inverse.fit_source_radius([1.02, value])
