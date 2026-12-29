#!/usr/bin/env python3
"""Bias-transfer map for null-calibrated monopole versus postprocessed FSD.

The comparison deliberately uses the same 20--600 GHz channel data.  FSD is
therefore a correlated robustness projection, not an independent experiment.
Every systematic is injected in monopole channel space and transformed with
the same adjacent-difference operator used for the signal and covariance.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from annual_crr_fisher import binned_templates, planck_dbdt
from differential_spectroscopy_survival import (
    adjacent_difference,
    foreground_basis,
    planck_intensity,
)
from solar_crr_parameter_fisher import (
    FIDUCIAL,
    PARAMETERS,
    binned_parameter_matrices,
    load_crrfast_responses,
)


def bias_transfer(
    signal: np.ndarray,
    nuisance: np.ndarray,
    covariance: np.ndarray,
    systematics: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Return marginalized errors and signed bias/error per systematic unit."""
    chol = np.linalg.cholesky(covariance)
    whitener = np.linalg.solve(chol, np.eye(covariance.shape[0]))
    ws = whitener @ signal
    wn = whitener @ nuisance
    wy = whitener @ systematics
    if wn.shape[1]:
        u, singular, _ = np.linalg.svd(wn, full_matrices=False)
        rank_n = int(np.sum(singular > singular[0] * 1e-10))
        u = u[:, :rank_n]
        ws = ws - u @ (u.T @ ws)
        wy = wy - u @ (u.T @ wy)
    else:
        rank_n = 0
    fisher = ws.T @ ws
    parameter_covariance = np.linalg.inv(fisher)
    errors = np.sqrt(np.diag(parameter_covariance))
    parameter_bias = parameter_covariance @ ws.T @ wy
    return errors, parameter_bias / errors[:, None], rank_n


def derivative_per_ghz(values: np.ndarray, nu_ghz: np.ndarray) -> np.ndarray:
    return np.gradient(values, nu_ghz, edge_order=2)


def finite_ratio(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    floor = 1e-12
    ratio = np.full_like(numerator, np.nan, dtype=float)
    useful = np.abs(numerator) >= floor
    ratio[useful & (np.abs(denominator) < floor)] = np.inf
    mask = useful & (np.abs(denominator) >= floor)
    ratio[mask] = np.abs(numerator[mask] / denominator[mask])
    return ratio


def required_amplitude(bias_sigma_per_unit: np.ndarray) -> np.ndarray:
    out = np.full_like(bias_sigma_per_unit, np.inf, dtype=float)
    mask = np.abs(bias_sigma_per_unit) >= 1e-12
    out[mask] = 0.1 / np.abs(bias_sigma_per_unit[mask])
    return out


def run(table_path: Path) -> dict[str, object]:
    nu_raw, reference_raw, response_raw = load_crrfast_responses(table_path)
    nu, mono_signal, _ = binned_parameter_matrices(
        nu_raw, response_raw, 20.0, 600.0, 5.0
    )
    _, crr, _ = binned_templates(nu_raw, reference_raw, 20.0, 600.0, 5.0)
    foreground = foreground_basis(nu)
    white = np.eye(nu.size)
    difference = adjacent_difference(nu.size)

    cmb = planck_intensity(nu, 2.7255)
    thermal = planck_intensity(nu, 4.5)
    logx = np.log(nu / np.exp(np.mean(np.log(nu))))

    named = [
        ("constant_offset", "Jy/sr", np.ones_like(nu)),
        ("calibrator_temperature", "uK", planck_dbdt(nu) * 1e-6),
        ("common_gain_cmb", "ppm", cmb * 1e-6),
        ("frequency_gain_slope_cmb", "ppm", cmb * logx * 1e-6),
        ("null_gain_crr", "ppm", crr * 1e-6),
        ("thermal_4p5K_temperature", "uK", planck_dbdt(nu, 4.5) * 1e-6),
        (
            "band_center_cmb",
            "MHz",
            derivative_per_ghz(cmb, nu) * 1e-3,
        ),
        (
            "band_center_crr",
            "MHz",
            derivative_per_ghz(crr, nu) * 1e-3,
        ),
    ]
    names = [item[0] for item in named]
    units = [item[1] for item in named]
    named_matrix = np.column_stack([item[2] for item in named])

    mono_error, mono_bias, nuisance_rank = bias_transfer(
        mono_signal, foreground, white, named_matrix
    )
    fsd_error, fsd_bias, fsd_nuisance_rank = bias_transfer(
        difference @ mono_signal,
        difference @ foreground,
        difference @ white @ difference.T,
        difference @ named_matrix,
    )
    sigma_penalty = fsd_error / mono_error
    ratio = finite_ratio(mono_bias, fsd_bias)
    req_mono = required_amplitude(mono_bias)
    req_fsd = required_amplitude(fsd_bias)

    named_results: dict[str, object] = {}
    successes: list[dict[str, object]] = []
    for alpha, (name, unit, _) in enumerate(named):
        named_results[name] = {
            "unit": unit,
            "mono_bias_sigma_per_unit": dict(zip(PARAMETERS, mono_bias[:, alpha].tolist())),
            "fsd_bias_sigma_per_unit": dict(zip(PARAMETERS, fsd_bias[:, alpha].tolist())),
            "bias_reduction_R_abs_mono_over_fsd": dict(zip(PARAMETERS, ratio[:, alpha].tolist())),
            "mono_unit_required_for_abs_bias_0p1sigma": dict(zip(PARAMETERS, req_mono[:, alpha].tolist())),
            "fsd_unit_required_for_abs_bias_0p1sigma": dict(zip(PARAMETERS, req_fsd[:, alpha].tolist())),
        }
        for i, parameter in enumerate(PARAMETERS):
            material = abs(mono_bias[i, alpha]) >= 0.01
            if sigma_penalty[i] <= 1.1 and ratio[i, alpha] >= 10.0 and material:
                successes.append(
                    {
                        "parameter": parameter,
                        "systematic": name,
                        "unit": unit,
                        "sigma_penalty": float(sigma_penalty[i]),
                        "R": float(ratio[i, alpha]),
                        "mono_bias_sigma_per_unit": float(mono_bias[i, alpha]),
                        "fsd_bias_sigma_per_unit": float(fsd_bias[i, alpha]),
                    }
                )

    # Ripple scan: amplitude is one Jy/sr; scan period and phase rather than
    # selecting a friendly example.
    periods = np.geomspace(10.0, 2000.0, 48)
    phases = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)
    ripple_templates = []
    ripple_meta = []
    for period in periods:
        for phase in phases:
            ripple_templates.append(np.sin(2.0 * np.pi * nu / period + phase))
            ripple_meta.append((float(period), float(phase)))
    ripple_matrix = np.column_stack(ripple_templates)
    _, mono_ripple, _ = bias_transfer(mono_signal, foreground, white, ripple_matrix)
    _, fsd_ripple, _ = bias_transfer(
        difference @ mono_signal,
        difference @ foreground,
        difference @ white @ difference.T,
        difference @ ripple_matrix,
    )
    ripple_ratio = finite_ratio(mono_ripple, fsd_ripple)
    ripple_results: dict[str, object] = {}
    for i, parameter in enumerate(PARAMETERS):
        finite = np.where(np.isfinite(ripple_ratio[i]), ripple_ratio[i], -np.inf)
        best = int(np.argmax(finite))
        period, phase = ripple_meta[best]
        material = abs(mono_ripple[i, best]) >= 0.01
        success = bool(
            sigma_penalty[i] <= 1.1
            and ripple_ratio[i, best] >= 10.0
            and material
        )
        ripple_results[parameter] = {
            "max_R": float(ripple_ratio[i, best]),
            "period_ghz": period,
            "phase_rad": phase,
            "mono_bias_sigma_per_jy_sr": float(mono_ripple[i, best]),
            "fsd_bias_sigma_per_jy_sr": float(fsd_ripple[i, best]),
            "mono_jy_sr_required_for_abs_bias_0p1sigma": float(
                required_amplitude(mono_ripple[i, best : best + 1])[0]
            ),
            "fsd_jy_sr_required_for_abs_bias_0p1sigma": float(
                required_amplitude(fsd_ripple[i, best : best + 1])[0]
            ),
            "material_success": success,
        }
        if success:
            successes.append(
                {
                    "parameter": parameter,
                    "systematic": "ripple_scan",
                    "unit": "Jy/sr",
                    "sigma_penalty": float(sigma_penalty[i]),
                    "R": float(ripple_ratio[i, best]),
                    "period_ghz": period,
                    "phase_rad": phase,
                    "mono_bias_sigma_per_unit": float(mono_ripple[i, best]),
                    "fsd_bias_sigma_per_unit": float(fsd_ripple[i, best]),
                }
            )

    return {
        "input": str(table_path),
        "band_ghz": [20.0, 600.0],
        "bin_width_ghz": 5.0,
        "channels": int(nu.size),
        "parameters": list(PARAMETERS),
        "nuisance_mode_count": int(foreground.shape[1]),
        "mono_nuisance_rank": nuisance_rank,
        "fsd_nuisance_rank": fsd_nuisance_rank,
        "sigma_fsd_over_mono": dict(zip(PARAMETERS, sigma_penalty.tolist())),
        "success_rule": {
            "sigma_fsd_over_mono_max": 1.1,
            "R_min": 10.0,
            "materiality_min_abs_mono_bias_sigma_per_stated_unit": 0.01,
        },
        "named_systematics": named_results,
        "ripple_scan": {
            "period_range_ghz": [float(periods.min()), float(periods.max())],
            "period_samples": int(periods.size),
            "phase_samples": int(phases.size),
            "results": ripple_results,
        },
        "successes": successes,
        "success_count": len(successes),
        "interpretation_limit": (
            "postprocessed FSD from the same channels is correlated with monopole; "
            "this tests robustness projection, not independent replication"
        ),
    }


def main() -> None:
    default = Path(
        "CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat"
    )
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=default)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run(args.input)

    def json_safe(value):
        if isinstance(value, dict):
            return {key: json_safe(item) for key, item in value.items()}
        if isinstance(value, list):
            return [json_safe(item) for item in value]
        if isinstance(value, float) and not np.isfinite(value):
            return None
        return value

    rendered = json.dumps(json_safe(result), indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
