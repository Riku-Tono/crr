#!/usr/bin/env python3
"""Solar CRR dipole versus monopole: band and physical-parameter Fisher test.

Uses the public CRRfast first derivatives with respect to
omega_b, Y_p, T_0, omega_cdm, and N_eff.  The parameter columns are converted
to logarithmic responses p*dI/dp.  Results are relative information ratios for
equal white noise per effective sample, not absolute mission forecasts.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from annual_crr_fisher import (
    BETA_SUN,
    binned_templates,
    nuisance_basis,
    projected_norm,
)


PARAMETERS = ("omega_b", "Y_p", "T_0", "omega_cdm", "N_eff")
FIDUCIAL = np.array([0.02242, 0.2437, 2.7255, 0.11933, 2.99])


def load_crrfast_responses(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    table = np.loadtxt(path)
    nu = table[:, 0]
    # The public table is in SI intensity units; convert to Jy/sr.
    reference = table[:, 1] * 1e26
    log_responses = table[:, 2:7] * FIDUCIAL[None, :] * 1e26
    return nu, reference, log_responses


def project_columns(matrix: np.ndarray, nuisance: np.ndarray) -> tuple[np.ndarray, int]:
    scale = np.linalg.norm(nuisance, axis=0)
    keep = scale > np.finfo(float).eps * max(1.0, scale.max(initial=0.0))
    basis = nuisance[:, keep] / scale[keep] if np.any(keep) else nuisance[:, :0]
    if not basis.shape[1]:
        return matrix.copy(), 0
    u, singular_values, _ = np.linalg.svd(basis, full_matrices=False)
    rank = int(np.sum(singular_values > singular_values[0] * 1e-11))
    u = u[:, :rank]
    return matrix - u @ (u.T @ matrix), rank


def fisher_errors(design: np.ndarray) -> tuple[np.ndarray, int, float]:
    """Marginalized 1-sigma errors for unit white noise using an SVD inverse."""
    _, singular_values, vt = np.linalg.svd(design, full_matrices=False)
    tol = singular_values[0] * 1e-10
    rank = int(np.sum(singular_values > tol))
    if rank < design.shape[1]:
        return np.full(design.shape[1], np.inf), rank, np.inf
    covariance = (vt.T / np.square(singular_values)) @ vt
    condition = float(singular_values[0] / singular_values[-1])
    return np.sqrt(np.diag(covariance)), rank, condition


def binned_parameter_matrices(
    nu_raw: np.ndarray,
    responses_raw: np.ndarray,
    lo: float,
    hi: float,
    width: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    mono_columns = []
    dipole_columns = []
    nu_out = None
    for column in responses_raw.T:
        nu, response, doppler = binned_templates(nu_raw, column, lo, hi, width)
        nu_out = nu
        mono_columns.append(response)
        dipole_columns.append(BETA_SUN * doppler / np.sqrt(3.0))
    assert nu_out is not None
    return nu_out, np.column_stack(mono_columns), np.column_stack(dipole_columns)


def evaluate(
    nu: np.ndarray,
    mono: np.ndarray,
    dipole: np.ndarray,
    mono_degree: int,
    dipole_degree: int,
    include_cmb: bool,
) -> dict[str, object]:
    mono_p, mono_rank_n = project_columns(
        mono, nuisance_basis(nu, mono_degree, include_cmb)
    )
    dip_p, dip_rank_n = project_columns(
        dipole, nuisance_basis(nu, dipole_degree, include_cmb)
    )
    mono_err, mono_rank, mono_cond = fisher_errors(mono_p)
    dip_err, dip_rank, dip_cond = fisher_errors(dip_p)
    ratios = dip_err / mono_err
    unmarginalized = {
        name: float(np.linalg.norm(dip_p[:, i]) / np.linalg.norm(mono_p[:, i]))
        for i, name in enumerate(PARAMETERS)
    }
    return {
        "mono_nuisance_rank": mono_rank_n,
        "dipole_nuisance_rank": dip_rank_n,
        "mono_parameter_rank": mono_rank,
        "dipole_parameter_rank": dip_rank,
        "mono_design_condition": mono_cond,
        "dipole_design_condition": dip_cond,
        "dipole_over_monopole_unmarginalized_snr": unmarginalized,
        "dipole_noise_must_be_lower_by_for_equal_marginalized_error": {
            name: float(ratios[i]) for i, name in enumerate(PARAMETERS)
        },
    }


def run(table_path: Path) -> dict[str, object]:
    nu_raw, reference_raw, responses_raw = load_crrfast_responses(table_path)
    bands = {
        "1_20_ghz": (1.0, 20.0, 0.1),
        "20_100_ghz": (20.0, 100.0, 1.0),
        "100_600_ghz": (100.0, 600.0, 5.0),
    }
    cases = {
        "white_no_nuisance": (-1, -1, False),
        "equal_smooth_degree_6": (6, 6, True),
        "dipole_favored_12_vs_3": (12, 3, True),
        "dipole_strongly_favored_20_vs_1": (20, 1, True),
    }
    output: dict[str, object] = {
        "input": str(table_path),
        "input_rows": int(nu_raw.size),
        "parameters": list(PARAMETERS),
        "fiducial": dict(zip(PARAMETERS, FIDUCIAL.tolist())),
        "assumptions": [
            "same white noise per effective sample in monopole and solar-dipole channels",
            "uniform full-sky coverage, giving dipole RMS beta_sun/sqrt(3)",
            "top-hat bins with band-specific widths",
            "CRRfast first derivatives converted to logarithmic parameter responses",
            "linear smooth nuisance amplitudes with no external priors",
            "relative information test, not an absolute mission forecast",
        ],
        "bands": {},
    }
    for name, (lo, hi, width) in bands.items():
        nu, mono, dipole = binned_parameter_matrices(
            nu_raw, responses_raw, lo, hi, width
        )
        _, s_ref, d_ref = binned_templates(nu_raw, reference_raw, lo, hi, width)
        band: dict[str, object] = {
            "frequency_min_ghz": lo,
            "frequency_max_ghz": hi,
            "bin_width_ghz": width,
            "bins": int(nu.size),
            "total_crr_white_solar_over_monopole": float(
                BETA_SUN * np.linalg.norm(d_ref) / (np.sqrt(3.0) * np.linalg.norm(s_ref))
            ),
            "total_crr_white_dipole_noise_advantage_needed": float(
                np.sqrt(3.0) * np.linalg.norm(s_ref) / (BETA_SUN * np.linalg.norm(d_ref))
            ),
            "cases": {},
        }
        for case_name, settings in cases.items():
            band["cases"][case_name] = evaluate(nu, mono, dipole, *settings)
        output["bands"][name] = band
    return output


def main() -> None:
    default = Path(
        "CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat"
    )
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=default)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run(args.input)
    rendered = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
