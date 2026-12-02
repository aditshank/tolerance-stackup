"""Checks for stackup.py. Run: python3 -m unittest discover -s tests -v"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import stackup as st  # noqa: E402


def spec(*dims, limit=None):
    s = {"dimensions": list(dims)}
    if limit:
        s["limit"] = limit
    return s


def dim(nominal, tol, sign=1, name="d", distribution="normal"):
    return {"name": name, "nominal": nominal, "tol_plus": tol, "tol_minus": tol,
            "sign": sign, "distribution": distribution}


class BasicTest(unittest.TestCase):
    def test_nominal_honours_sign(self):
        self.assertAlmostEqual(st.nominal([dim(12.0, 0.05), dim(7.0, 0.02, -1)]), 5.0)

    def test_worst_case_is_arithmetic_sum(self):
        s = spec(dim(12.0, 0.05, +1, "bore"), dim(7.0, 0.02, -1, "bearing"),
                 dim(4.9, 0.03, -1, "shim"))
        lo, hi = st.worst_case(s)
        self.assertAlmostEqual(lo, 0.00, places=9)
        self.assertAlmostEqual(hi, 0.20, places=9)

    def test_rss_matches_hand_calculation(self):
        s = spec(dim(12.0, 0.05), dim(7.0, 0.02, -1), dim(4.9, 0.03, -1))
        lo, hi, sigma = st.rss(s)
        expected = math.sqrt(0.05 ** 2 + 0.02 ** 2 + 0.03 ** 2) / 3.0
        self.assertAlmostEqual(sigma, expected, places=12)
        self.assertAlmostEqual(hi - lo, 6.0 * expected, places=12)
        self.assertAlmostEqual(lo, 0.10 - 3.0 * expected, places=12)

    def test_shift_widens_the_band(self):
        s = spec(dim(10.0, 0.1), dim(5.0, 0.1, -1))
        plain = st.rss(s, shift=1.0)
        guarded = st.rss(s, shift=1.5)
        self.assertGreater(guarded[1] - guarded[0], plain[1] - plain[0])

    def test_single_dimension_rss_is_its_tolerance(self):
        lo, hi, _ = st.rss(spec(dim(10.0, 0.09)))
        self.assertAlmostEqual(lo, 9.91, places=9)
        self.assertAlmostEqual(hi, 10.09, places=9)


class ValidationTest(unittest.TestCase):
    def test_missing_field(self):
        with self.assertRaises(ValueError):
            st.validate(spec({"name": "x", "nominal": 1.0, "tol_plus": 0.1}))

    def test_negative_tolerance(self):
        with self.assertRaises(ValueError):
            st.validate(spec(dim(1.0, -0.1)))

    def test_bad_sign_and_distribution(self):
        with self.assertRaises(ValueError):
            st.validate(spec(dim(1.0, 0.1, sign=2)))
        with self.assertRaises(ValueError):
            st.validate(spec(dim(1.0, 0.1, distribution="weibull")))

    def test_empty_spec(self):
        with self.assertRaises(ValueError):
            st.validate({"dimensions": []})


class MonteCarloTest(unittest.TestCase):
    def test_mean_and_sigma_track_the_analytic_answer(self):
        s = spec(dim(12.0, 0.05), dim(7.0, 0.02, -1), dim(4.9, 0.03, -1))
        mc = st.monte_carlo(s, samples=60000, seed=1)
        _lo, _hi, sigma = st.rss(s)
        self.assertAlmostEqual(mc["mean"], 0.10, delta=0.004)
        self.assertAlmostEqual(mc["sigma"], sigma, delta=0.003)

    def test_seed_makes_runs_reproducible(self):
        s = spec(dim(1.0, 0.1), dim(0.5, 0.1, -1))
        a = st.monte_carlo(s, samples=5000, seed=99)
        b = st.monte_carlo(s, samples=5000, seed=99)
        self.assertEqual(a, b)

    def test_percentiles_are_ordered(self):
        mc = st.monte_carlo(spec(dim(1.0, 0.1), dim(0.5, 0.1, -1)), samples=20000, seed=4)
        ordered = [mc["p0_135"], mc["p2_5"], mc["p50"], mc["p97_5"], mc["p99_865"]]
        self.assertEqual(ordered, sorted(ordered))

    def test_uniform_distribution_stays_inside_its_tolerance(self):
        s = spec(dim(1.0, 0.1, distribution="uniform"), dim(0.5, 0.1, -1, distribution="uniform"))
        mc = st.monte_carlo(s, samples=20000, seed=2)
        # gap = (1.0 +/- 0.1) - (0.5 +/- 0.1) -> the sum can never leave [0.3, 0.7]
        self.assertGreaterEqual(mc["min"], 0.3 - 1e-9)
        self.assertLessEqual(mc["max"], 0.7 + 1e-9)


class YieldTest(unittest.TestCase):
    def test_worst_case_fails_while_rss_and_yield_pass(self):
        """The whole point of statistical tolerancing: nine equal contributors."""
        s = st.demo_tight_spec()
        result = st.analyze(s, samples=60000, seed=7)
        self.assertFalse(result["verdict"]["worst_case_passes"])
        self.assertTrue(result["verdict"]["rss_passes"])
        self.assertGreater(result["yield"], 0.99)

    def test_bearing_demo_passes_both(self):
        result = st.analyze(st.demo_spec(), samples=40000, seed=7)
        self.assertTrue(result["verdict"]["worst_case_passes"])
        self.assertTrue(result["verdict"]["rss_passes"])
        self.assertAlmostEqual(result["yield"], 1.0, places=3)

    def test_yield_is_none_without_limits(self):
        self.assertIsNone(st.analyze(spec(dim(1.0, 0.1)))["yield"])
        self.assertNotIn("verdict", st.analyze(spec(dim(1.0, 0.1))))

    def test_rendered_text_names_the_verdicts(self):
        text = st.render_text(st.analyze(st.demo_tight_spec(), samples=20000, seed=7))
        self.assertIn("worst case passes: NO", text)
        self.assertIn("RSS passes:        yes", text)


if __name__ == "__main__":
    unittest.main()
