from pathlib import Path
import unittest

import numpy as np

import solar_crr_parameter_fisher as solar


TABLE = Path("CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat")


class SolarFisherTests(unittest.TestCase):
    def test_public_table_shape_and_frequency_order(self):
        nu, reference, responses = solar.load_crrfast_responses(TABLE)
        self.assertEqual(nu.size, 4828)
        self.assertEqual(responses.shape, (4828, 5))
        self.assertTrue(np.all(np.diff(nu) > 0))
        self.assertTrue(np.all(np.isfinite(reference)))

    def test_three_bands_are_finite(self):
        result = solar.run(TABLE)
        self.assertEqual(set(result["bands"]), {"1_20_ghz", "20_100_ghz", "100_600_ghz"})
        for band in result["bands"].values():
            self.assertGreater(band["total_crr_white_solar_over_monopole"], 0.0)
            self.assertTrue(np.isfinite(band["total_crr_white_dipole_noise_advantage_needed"]))


if __name__ == "__main__":
    unittest.main()
