"""Tests for the opt-in time-correlated photon-counting simulator."""

import unittest

import numpy as np

from tcspc import fit, simulate, validate


class SimulationTests(unittest.TestCase):
    def test_event_conservation_and_nominal_time_grid(self):
        events = np.array([[0, 30, 71], [150, 222, 1133]])
        short_fraction = np.array([[0, 0.8, 1], [0.6, 0.8, 0.75]])

        time_ns, histogram = simulate(events, short_fraction, 0.45, 3.2, "NADH", 19)

        self.assertEqual(histogram.shape, (2, 3, 313))
        self.assertTrue(np.issubdtype(histogram.dtype, np.unsignedinteger))
        np.testing.assert_array_equal(histogram.sum(axis=-1), events)
        np.testing.assert_allclose(time_ns[[0, 1, -2, -1]], [0.04, 0.12, 24.92, 24.98])

    def test_seeded_draws_repeat(self):
        arguments = (np.array([[250, 150]]), 0.8, 0.45, 3.2, "NADH")
        _, first = simulate(*arguments, 2026)
        _, repeat = simulate(*arguments, 2026)
        _, different = simulate(*arguments, 2027)

        np.testing.assert_array_equal(first, repeat)
        self.assertFalse(np.array_equal(first, different))

    def test_pre_exponential_amplitudes_generate_area_weighted_arrival_mean(self):
        time_ns, histogram = simulate(
            [[150_000]],
            0.8,
            0.4,
            3.2,
            "NADH",
            55,
            background_fraction=0,
            period_ns=50,
            irf_center_ns=0,
            irf_fwhm_ns=0.001,
        )
        measured_mean = histogram[0, 0] @ time_ns / 150_000
        intensity_weighted_mean = (0.8 * 0.4**2 + 0.2 * 3.2**2) / (0.8 * 0.4 + 0.2 * 3.2)

        self.assertAlmostEqual(measured_mean, intensity_weighted_mean, delta=0.035)

    def test_uniform_background_respects_partial_final_bin(self):
        _, histogram = simulate(
            [[50_000]],
            0.7,
            0.4,
            2.6,
            "FAD",
            9,
            background_fraction=1,
            period_ns=0.25,
            bin_width_ns=0.1,
            irf_center_ns=0.0,
            irf_fwhm_ns=0.01,
        )

        np.testing.assert_allclose(histogram[0, 0] / 50_000, [0.4, 0.4, 0.2], atol=0.01)

    def test_arrivals_crossing_period_boundary_wrap(self):
        _, histogram = simulate(
            [[40_000]],
            1.0,
            0.15,
            1.0,
            "FAD",
            13,
            background_fraction=0,
            period_ns=1.0,
            bin_width_ns=0.1,
            irf_center_ns=0.95,
            irf_fwhm_ns=0.001,
        )

        self.assertAlmostEqual(
            histogram[0, 0, 0] / 40_000, np.exp(-0.05 / 0.15) - np.exp(-0.15 / 0.15), delta=0.01
        )

    def test_rejects_invalid_counts_and_component_parameters(self):
        valid = ([[30]], 0.8, 0.45, 3.2, "NADH", 19)
        for position, invalid in [
            (0, [30]),
            (0, [[-1]]),
            (0, [[5.25]]),
            (1, 1.2),
            (2, np.nan),
            (3, 0.4),
            (4, "FLIM"),
        ]:
            with self.subTest(position=position, invalid=invalid):
                arguments = list(valid)
                arguments[position] = invalid
                with self.assertRaises(ValueError):
                    simulate(*arguments)


class FittingTests(unittest.TestCase):
    def test_recovers_three_parameters_from_high_count_pooled_decay(self):
        _, histogram = simulate(
            [[50_000, 50_000], [50_000, 50_000]],
            0.7,
            0.4,
            2.6,
            "FAD",
            632,
        )

        fitted = fit(histogram.sum(axis=(0, 1)), "FAD")

        self.assertTrue(fitted.converged)
        self.assertEqual(fitted.events, 200_000)
        self.assertAlmostEqual(fitted.short_fraction, 0.7, delta=0.02)
        self.assertAlmostEqual(fitted.tau1_ns, 0.4, delta=0.025)
        self.assertAlmostEqual(fitted.tau2_ns, 2.6, delta=0.05)

    def test_known_lifetimes_fit_only_the_short_pre_exponential_fraction(self):
        _, histogram = simulate([[8000]], 0.85, 0.45, 3.2, "NADH", 499)

        fitted = fit(histogram[0, 0], "NADH", fixed_lifetimes_ns=(0.45, 3.2))

        self.assertTrue(fitted.converged)
        self.assertEqual((fitted.tau1_ns, fitted.tau2_ns), (0.45, 3.2))
        self.assertAlmostEqual(fitted.short_fraction, 0.85, delta=0.02)
        self.assertAlmostEqual(
            fitted.tau_amp_ns,
            fitted.short_fraction * 0.45 + (1 - fitted.short_fraction) * 3.2,
        )

    def test_fit_integrates_arrivals_across_period_boundary(self):
        timing = dict(period_ns=2.5, bin_width_ns=0.12, irf_center_ns=2.48, irf_fwhm_ns=0.30)
        _, histogram = simulate([[100_000]], 0.78, 0.4, 2.6, "FAD", 14, **timing)

        fitted = fit(histogram[0, 0], "FAD", fixed_lifetimes_ns=(0.4, 2.6), **timing)

        self.assertAlmostEqual(fitted.short_fraction, 0.78, delta=0.02)

    def test_rejects_empty_and_unpooled_decays(self):
        with self.assertRaises(ValueError):
            fit(np.zeros(313), "NADH")
        with self.assertRaises(ValueError):
            fit(np.ones((1, 1, 313)), "NADH")

    def test_validation_reports_both_fits_for_each_channel(self):
        report = validate((70, 2000), replicates=2, seed=4)

        self.assertEqual(len(report["results"]), 8)
        self.assertEqual({row["channel"] for row in report["results"]}, {"NADH", "FAD"})
        self.assertEqual(
            {row["fit"] for row in report["results"]}, {"free_lifetimes", "known_lifetimes"}
        )
        self.assertTrue(all(row["replicates"] == 2 for row in report["results"]))


if __name__ == "__main__":
    unittest.main()
