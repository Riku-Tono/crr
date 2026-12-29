import unittest
from pathlib import Path

import numpy as np

import instrument_basis_audit as audit


TABLE = Path("CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat")


class InstrumentBasisAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = audit.run(TABLE)

    def test_preregistered_template_counts(self):
        self.assertEqual(self.result["template_count"], 47)
        self.assertEqual(
            self.result["template_counts_by_family"],
            {
                "blackbody_calibration_curvature": 21,
                "frequency_metrology": 2,
                "fts_apodization": 4,
                "single_pole_time_constant": 20,
            },
        )

    def test_exact_difference_covariance_penalty_is_retained(self):
        penalties = np.array(list(self.result["sigma_fsd_over_mono"].values()))
        self.assertTrue(np.all(penalties >= 1.0))
        self.assertTrue(np.all(penalties <= 1.1))

    def test_all_reported_ratios_are_nonnegative(self):
        for template in self.result["template_results"].values():
            for ratio in template["R_abs_mono_over_fsd"].values():
                if ratio is not None:
                    self.assertGreaterEqual(ratio, 0.0)

    def test_apodization_residual_is_finite_and_nonzero(self):
        nu = np.arange(22.5, 600.0, 5.0)
        cmb = np.ones_like(nu)
        residual = audit.apodization_residual(nu, cmb, 2)
        self.assertTrue(np.all(np.isfinite(residual)))
        self.assertGreater(np.linalg.norm(residual), 0.0)

    def test_apodization_quadrature_convergence(self):
        nu = np.arange(22.5, 600.0, 5.0)
        cmb = audit.planck_intensity(nu, 2.7255)
        medium = audit.apodization_residual(nu, cmb, 2, samples=4097)
        fine = audit.apodization_residual(nu, cmb, 2, samples=8193)
        relative = np.linalg.norm(medium - fine) / np.linalg.norm(fine)
        self.assertLess(relative, 1e-6)

    def test_old_log_slope_reference_is_reproduced(self):
        reference = self.result["old_logarithmic_slope_reference_not_in_decision"]
        self.assertAlmostEqual(reference["omega_cdm"]["R"], 14.0045448249, places=7)

    def test_primary_decision_matches_counts(self):
        summary = self.result["overall_preregistered_set"]["omega_cdm"]
        expected = (
            summary["templates_material"] > 0
            and summary["templates_R_ge_10"] == summary["templates_material"]
        )
        self.assertEqual(
            self.result["omega_cdm_full_range_maintains_tenfold"], expected
        )


if __name__ == "__main__":
    unittest.main()
