#!/usr/bin/env python3
"""Preregistered PIXIE-like gain and bandpass basis audit.

This keeps the existing 20--600 GHz, 5 GHz forecast grid and replaces the
idealized logarithmic gain slope with error shapes tied to blackbody
calibration, detector temporal response, FTS frequency metrology, and the
published PIXIE/FIRAS apodization window.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import Legendre

from annual_crr_fisher import planck_dbdt
from bias_transfer_map import bias_transfer, finite_ratio, required_amplitude
from differential_spectroscopy_survival import (
    adjacent_difference,
    foreground_basis,
    planck_intensity,
)
from solar_crr_parameter_fisher import (
    PARAMETERS,
    binned_parameter_matrices,
    load_crrfast_responses,
)


C = 299_792_458.0
MIRROR_PHASE_VELOCITY_M_S = 0.004


def derivative_per_ghz(values: np.ndarray, nu_ghz: np.ndarray) -> np.ndarray:
    return np.gradient(values, nu_ghz, edge_order=2)


def calibration_curvature(nu: np.ndarray, temperature: float) -> np.ndarray:
    """d ln(dB/dT) / d ln(T), evaluated by a stable central difference."""
    step = temperature * 1e-5
    plus = planck_dbdt(nu, temperature + step)
    minus = planck_dbdt(nu, temperature - step)
    base = planck_dbdt(nu, temperature)
    return temperature * (plus - minus) / (2.0 * step) / base


def time_constant_curvature(nu: np.ndarray, tau_ms: float) -> np.ndarray:
    """d ln|H|/d ln(tau) for a single-pole detector/readout response."""
    temporal_hz = MIRROR_PHASE_VELOCITY_M_S / C * nu * 1e9
    omega_tau = 2.0 * np.pi * temporal_hz * tau_ms * 1e-3
    return -np.square(omega_tau) / (1.0 + np.square(omega_tau))


def apodization_residual(
    nu: np.ndarray, spectrum: np.ndarray, order: int, samples: int = 4097
) -> np.ndarray:
    """First-order spectral residual from W -> W(1 + eps P_order).

    The cosine response is evaluated on the fixed frequency grid.  Each output
    row is normalized by its unperturbed on-channel response, while the
    perturbation keeps that same calibration normalization.
    """
    x = np.linspace(-1.0, 1.0, samples)
    dx = x[1] - x[0]
    quadrature = np.ones(samples)
    quadrature[[0, -1]] = 0.5
    quadrature *= dx
    window = np.square(1.0 - np.power(x, 4))
    mode = Legendre.basis(order)(x)
    bin_width = float(np.median(np.diff(nu)))
    cosine = np.cos(np.pi * np.outer(nu / bin_width, x))
    base_diag = np.sum(np.square(cosine) * (window * quadrature), axis=1)
    perturbation = (cosine * (window * mode * quadrature)) @ cosine.T
    response = perturbation / base_diag[:, None]
    return response @ spectrum


def summarize_family(
    names: list[str], mono: np.ndarray, fsd: np.ndarray, ratio: np.ndarray
) -> dict[str, object]:
    result: dict[str, object] = {}
    for i, parameter in enumerate(PARAMETERS):
        material = np.abs(mono[i]) >= 0.01
        values = ratio[i, material]
        material_names = np.asarray(names, dtype=object)[material]
        passing = values >= 10.0
        if values.size:
            worst = int(np.nanargmin(values))
            result[parameter] = {
                "templates_total": len(names),
                "templates_material": int(values.size),
                "templates_R_ge_10": int(np.sum(passing)),
                "pass_fraction": float(np.mean(passing)),
                "R_min": float(np.min(values)),
                "R_median": float(np.median(values)),
                "R_max": float(np.max(values)),
                "worst_template": str(material_names[worst]),
                "worst_mono_bias_sigma_per_unit": float(mono[i, material][worst]),
                "worst_fsd_bias_sigma_per_unit": float(fsd[i, material][worst]),
            }
        else:
            result[parameter] = {
                "templates_total": len(names),
                "templates_material": 0,
                "templates_R_ge_10": 0,
                "pass_fraction": None,
                "R_min": None,
                "R_median": None,
                "R_max": None,
                "worst_template": None,
            }
    return result


def run(table_path: Path) -> dict[str, object]:
    nu_raw, _, response_raw = load_crrfast_responses(table_path)
    nu, signal, _ = binned_parameter_matrices(
        nu_raw, response_raw, 20.0, 600.0, 5.0
    )
    foreground = foreground_basis(nu)
    white = np.eye(nu.size)
    difference = adjacent_difference(nu.size)
    cmb = planck_intensity(nu, 2.7255)
    cmb_derivative = derivative_per_ghz(cmb, nu)

    templates: list[np.ndarray] = []
    metadata: list[dict[str, object]] = []

    for temperature in np.linspace(2.720, 2.730, 21):
        templates.append(cmb * calibration_curvature(nu, temperature) * 1e-6)
        metadata.append(
            {
                "name": f"calibrator_curvature_T_{temperature:.4f}K",
                "family": "blackbody_calibration_curvature",
                "unit": "ppm fractional calibrator-temperature error",
                "state": {"temperature_K": float(temperature)},
            }
        )

    for tau_ms in range(1, 21):
        templates.append(cmb * time_constant_curvature(nu, tau_ms) * 1e-6)
        metadata.append(
            {
                "name": f"single_pole_tau_{tau_ms:02d}ms",
                "family": "single_pole_time_constant",
                "unit": "ppm fractional time-constant error",
                "state": {"tau_ms": tau_ms},
            }
        )

    templates.append(cmb_derivative * nu * 1e-6)
    metadata.append(
        {
            "name": "global_frequency_scale",
            "family": "frequency_metrology",
            "unit": "ppm frequency-scale error",
            "state": {},
        }
    )
    templates.append(cmb_derivative * 1e-3)
    metadata.append(
        {
            "name": "global_frequency_zero_point",
            "family": "frequency_metrology",
            "unit": "MHz frequency offset",
            "state": {},
        }
    )

    for order in (2, 4, 6, 8):
        templates.append(apodization_residual(nu, cmb, order) * 1e-6)
        metadata.append(
            {
                "name": f"apodization_legendre_P{order}",
                "family": "fts_apodization",
                "unit": "ppm fractional apodization-weight error",
                "state": {"legendre_order": order},
            }
        )

    systematic_matrix = np.column_stack(templates)
    mono_error, mono_bias, mono_nuisance_rank = bias_transfer(
        signal, foreground, white, systematic_matrix
    )
    fsd_error, fsd_bias, fsd_nuisance_rank = bias_transfer(
        difference @ signal,
        difference @ foreground,
        difference @ white @ difference.T,
        difference @ systematic_matrix,
    )
    sigma_penalty = fsd_error / mono_error
    ratio = finite_ratio(mono_bias, fsd_bias)
    mono_required = required_amplitude(mono_bias)
    fsd_required = required_amplitude(fsd_bias)

    # Re-evaluate the old idealized shape in the same run as a reference only.
    logx = np.log(nu / np.exp(np.mean(np.log(nu))))
    old_slope = (cmb * logx * 1e-6)[:, None]
    _, old_mono, _ = bias_transfer(signal, foreground, white, old_slope)
    _, old_fsd, _ = bias_transfer(
        difference @ signal,
        difference @ foreground,
        difference @ white @ difference.T,
        difference @ old_slope,
    )
    old_ratio = finite_ratio(old_mono, old_fsd)

    template_results: dict[str, object] = {}
    for column, meta in enumerate(metadata):
        template_results[str(meta["name"])] = {
            **meta,
            "mono_bias_sigma_per_unit": dict(
                zip(PARAMETERS, mono_bias[:, column].tolist())
            ),
            "fsd_bias_sigma_per_unit": dict(
                zip(PARAMETERS, fsd_bias[:, column].tolist())
            ),
            "R_abs_mono_over_fsd": dict(
                zip(PARAMETERS, ratio[:, column].tolist())
            ),
            "mono_unit_for_abs_bias_0p1sigma": dict(
                zip(PARAMETERS, mono_required[:, column].tolist())
            ),
            "fsd_unit_for_abs_bias_0p1sigma": dict(
                zip(PARAMETERS, fsd_required[:, column].tolist())
            ),
        }

    names = [str(meta["name"]) for meta in metadata]
    families: dict[str, object] = {}
    for family in sorted({str(meta["family"]) for meta in metadata}):
        selected = np.asarray(
            [str(meta["family"]) == family for meta in metadata], dtype=bool
        )
        families[family] = summarize_family(
            list(np.asarray(names, dtype=object)[selected]),
            mono_bias[:, selected],
            fsd_bias[:, selected],
            ratio[:, selected],
        )

    overall = summarize_family(names, mono_bias, fsd_bias, ratio)

    # A uniform guarantee over arbitrary signed linear mixtures cannot hold
    # when the mono and FSD bias vectors are not proportional: a coefficient
    # direction orthogonal to the mono vector gives R=0 while retaining an FSD
    # bias.  Coefficients mix heterogeneous physical units, so this is only an
    # algebraic diagnostic and not part of the primary one-at-a-time decision.
    mixture_diagnostic: dict[str, object] = {}
    for i, parameter in enumerate(PARAMETERS):
        m = mono_bias[i]
        f = fsd_bias[i]
        cosine = float(np.dot(m, f) / (np.linalg.norm(m) * np.linalg.norm(f)))
        orthogonal = f - np.dot(f, m) / np.dot(m, m) * m
        mixture_diagnostic[parameter] = {
            "cosine_mono_vs_fsd_bias_vectors": cosine,
            "nonproportional": bool(abs(abs(cosine) - 1.0) > 1e-10),
            "uniform_R_ge_10_for_arbitrary_signed_mixtures": False,
            "constructed_mono_null_fsd_bias_norm": float(abs(np.dot(f, orthogonal))),
            "warning": "coefficients mix heterogeneous stated units; algebraic diagnostic only",
        }
    omega = overall["omega_cdm"]
    maintained = bool(
        sigma_penalty[PARAMETERS.index("omega_cdm")] <= 1.1
        and omega["templates_material"] > 0
        and omega["templates_R_ge_10"] == omega["templates_material"]
    )

    return {
        "preregistration": "INSTRUMENT_BASIS_PREREGISTRATION.md",
        "input": str(table_path),
        "instrument_model": "PIXIE-like nulling FTS basis on retained forecast grid",
        "band_ghz": [20.0, 600.0],
        "bin_width_ghz": 5.0,
        "channels": int(nu.size),
        "parameters": list(PARAMETERS),
        "template_count": len(metadata),
        "template_counts_by_family": {
            family: sum(str(meta["family"]) == family for meta in metadata)
            for family in sorted({str(meta["family"]) for meta in metadata})
        },
        "mono_nuisance_rank": mono_nuisance_rank,
        "fsd_nuisance_rank": fsd_nuisance_rank,
        "sigma_fsd_over_mono": dict(zip(PARAMETERS, sigma_penalty.tolist())),
        "success_rule": {
            "sigma_fsd_over_mono_max": 1.1,
            "R_min_each_material_template": 10.0,
            "materiality_min_abs_mono_bias_sigma_per_unit": 0.01,
        },
        "families": families,
        "overall_preregistered_set": overall,
        "omega_cdm_full_range_maintains_tenfold": maintained,
        "old_logarithmic_slope_reference_not_in_decision": {
            parameter: {
                "mono_bias_sigma_per_ppm": float(old_mono[i, 0]),
                "fsd_bias_sigma_per_ppm": float(old_fsd[i, 0]),
                "R": float(old_ratio[i, 0]),
            }
            for i, parameter in enumerate(PARAMETERS)
        },
        "arbitrary_signed_mixture_diagnostic": mixture_diagnostic,
        "template_results": template_results,
        "interpretation_limits": [
            "same-data postprocessed FSD, not an independent instrument",
            "5 GHz forecast grid retained; not nominal PIXIE channelization",
            "linearized one-error-at-a-time basis audit, not time-ordered simulation",
            "amplitudes do not affect R in the linear regime; stated units set materiality",
        ],
    }


def json_safe(value):
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, list):
        return [json_safe(item) for item in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def main() -> None:
    default = Path(
        "CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat"
    )
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=default)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run(args.input)
    rendered = json.dumps(json_safe(result), indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
