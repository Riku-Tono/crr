from pathlib import Path
import unittest

import numpy as np

import differential_spectroscopy_survival as ds


TABLE = Path("CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat")


class DifferentialSpectroscopyTests(unittest.TestCase):
    def test_difference_covariance_is_correlated_positive_definite(self):
        op = ds.adjacent_difference(8)
        covariance = op @ op.T
        self.assertTrue(np.all(np.linalg.eigvalsh(covariance) > 0))
        self.assertNotEqual(covariance[0, 1], 0.0)

    def test_offline_differencing_does_not_improve_information(self):
        result = ds.run(TABLE)
        q = result["offline_fsd_ceiling"]["Q_mono_error_over_fsd_error"]
        for value in q.values():
            self.assertLessEqual(value, 1.0 + 1e-8)

    def test_output_thresholds_are_well_formed(self):
        result = ds.run(TABLE)
        self.assertEqual(result["channels"], 116)
        families = result["optimistic_hardware_fsd"]["families"]
        self.assertEqual(
            set(families),
            {"smooth", "smooth_plus_ripple", "flexible_20", "flexible_40"},
        )

    def test_instrument_modes_are_orthonormal(self):
        nu = np.linspace(20.0, 595.0, 116)
        for family in ("smooth", "smooth_plus_ripple", "flexible_20", "flexible_40"):
            modes = ds.instrument_modes(nu, family)
            self.assertTrue(np.allclose(modes.T @ modes, np.eye(modes.shape[1]), atol=1e-10))


if __name__ == "__main__":
    unittest.main()
