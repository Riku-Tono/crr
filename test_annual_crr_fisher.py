from pathlib import Path
import unittest

import numpy as np

import annual_crr_fisher as fisher


class FisherTests(unittest.TestCase):
    def test_white_noise_annual_to_solar_is_velocity_ratio(self):
        nu_raw, s_raw = fisher.load_crr(Path("DI_CRR.dat"))
        nu, s, d = fisher.binned_templates(nu_raw, s_raw, 10.0, 4990.0, 15.0)
        result = fisher.evaluate_case(s, d, nu, -1, -1, -1, False)
        self.assertTrue(
            np.isclose(
                result["annual_over_solar"],
                fisher.BETA_EARTH / fisher.BETA_SUN,
                rtol=1e-12,
            )
        )

    def test_projection_removes_an_included_template(self):
        x = np.linspace(-1.0, 1.0, 100)
        nuisance = np.column_stack([np.ones_like(x), x, x * x])
        norm, rank = fisher.projected_norm(x * x, nuisance)
        self.assertEqual(rank, 3)
        self.assertLess(norm, 1e-12)

    def test_templates_are_finite_and_have_expected_bin_count(self):
        nu_raw, s_raw = fisher.load_crr(Path("DI_CRR.dat"))
        nu, s, d = fisher.binned_templates(nu_raw, s_raw, 1.0, 20.0, 0.1)
        self.assertEqual(nu.size, 190)
        self.assertTrue(np.all(np.isfinite(s)))
        self.assertTrue(np.all(np.isfinite(d)))


if __name__ == "__main__":
    unittest.main()
