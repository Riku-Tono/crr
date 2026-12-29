from pathlib import Path
import unittest

import numpy as np

import bias_transfer_map as biasmap


TABLE = Path("CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat")


class BiasTransferMapTests(unittest.TestCase):
    def test_zero_systematic_has_zero_bias(self):
        signal = np.column_stack([np.linspace(0, 1, 20), np.linspace(0, 1, 20) ** 2])
        nuisance = np.ones((20, 1))
        errors, bias, rank = biasmap.bias_transfer(
            signal, nuisance, np.eye(20), np.zeros((20, 1))
        )
        self.assertEqual(rank, 1)
        self.assertTrue(np.all(np.isfinite(errors)))
        self.assertTrue(np.allclose(bias, 0.0))

    def test_map_has_fixed_scope_and_penalty(self):
        result = biasmap.run(TABLE)
        self.assertEqual(result["channels"], 116)
        self.assertEqual(len(result["named_systematics"]), 8)
        for penalty in result["sigma_fsd_over_mono"].values():
            self.assertLessEqual(penalty, 1.1)


if __name__ == "__main__":
    unittest.main()
