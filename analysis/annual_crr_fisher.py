#!/usr/bin/env python3
"""Minimal, auditable Fisher test for an annual CRR Doppler template.

This is not a mission forecast.  It compares three symmetry channels with the
same white noise per effective sample and the same frequency bins:

  monopole: S(nu)
  solar kinematic dipole: beta_sun / sqrt(3) * D(nu)
  annual orbital dipole: beta_earth / sqrt(3) * D(nu)

where D = 3 S - dS/dln(nu).  The 1/sqrt(3) is the full-sky RMS of
vhat dot nhat.  Smooth nuisance spectra are marginalized independently in
each channel.  This directly tests how large a foreground/systematics
advantage the annual channel would need to overcome its smaller velocity.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from . import COSMOSPEC_TABLE


C_KMS = 299_792.458
BETA_SUN = 369.82 / C_KMS
BETA_EARTH = 29.78 / C_KMS
T_CMB = 2.7255


def load_crr(path: Path) -> tuple[np.ndarray, np.ndarray]:
    data = np.loadtxt(path)
    nu_ghz, intensity = data[:, 0], data[:, 1]
    if np.any(np.diff(nu_ghz) <= 0):
        raise ValueError("CRR frequencies must be strictly increasing")
    return nu_ghz, intensity


def planck_dbdt(nu_ghz: np.ndarray, temperature: float = T_CMB) -> np.ndarray:
    """Blackbody temperature derivative, dB_nu/dT, in Jy/sr/K."""
    h = 6.626_070_15e-34
    k = 1.380_649e-23
    c = 299_792_458.0
    nu = nu_ghz * 1e9
    x = h * nu / (k * temperature)
    # Stable form of exp(x)/(exp(x)-1)^2 = exp(-x)/(1-exp(-x))^2.
    emx = np.exp(-np.minimum(x, 745.0))
    factor = emx / np.square(-np.expm1(-x))
    return 2.0 * h * h * nu**4 / (c * c * k * temperature**2) * factor * 1e26


def binned_templates(
    nu_raw: np.ndarray,
    signal_raw: np.ndarray,
    nu_min: float,
    nu_max: float,
    delta_nu: float,
    samples_per_bin: int = 24,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Band-average S and its Lorentz-boost template D in top-hat bins."""
    edges = np.arange(nu_min, nu_max + 0.5 * delta_nu, delta_nu)
    edges = edges[edges <= nu_max + 1e-10]
    if edges[-1] < nu_max - 1e-10:
        edges = np.append(edges, nu_max)
    log_spline = CubicSpline(np.log(nu_raw), signal_raw)

    centers = 0.5 * (edges[:-1] + edges[1:])
    s_bin = np.empty_like(centers)
    d_bin = np.empty_like(centers)
    unit = np.linspace(0.0, 1.0, samples_per_bin)
    for i, (left, right) in enumerate(zip(edges[:-1], edges[1:])):
        nu = left + (right - left) * unit
        log_nu = np.log(nu)
        s = log_spline(log_nu)
        d = 3.0 * s - log_spline(log_nu, 1)
        s_bin[i] = np.trapezoid(s, nu) / (right - left)
        d_bin[i] = np.trapezoid(d, nu) / (right - left)
    return centers, s_bin, d_bin


def nuisance_basis(nu: np.ndarray, degree: int, include_cmb: bool = True) -> np.ndarray:
    """Generic smooth additive spectra plus the blackbody orbital spectrum."""
    if degree < 0 and not include_cmb:
        return np.empty((nu.size, 0))
    x = 2.0 * (np.log(nu) - np.log(nu).min()) / np.ptp(np.log(nu)) - 1.0
    columns: list[np.ndarray] = []
    if degree >= 0:
        # Chebyshev columns span a deliberately generic smooth foreground space.
        columns.extend(np.polynomial.chebyshev.chebvander(x, degree).T)
    if include_cmb:
        columns.append(planck_dbdt(nu))
    return np.column_stack(columns) if columns else np.empty((nu.size, 0))


def projected_norm(template: np.ndarray, nuisance: np.ndarray) -> tuple[float, int]:
    """White-noise norm after exact linear marginalization over nuisance columns."""
    scale = np.linalg.norm(nuisance, axis=0)
    keep = scale > np.finfo(float).eps * max(1.0, scale.max(initial=0.0))
    matrix = nuisance[:, keep] / scale[keep] if np.any(keep) else nuisance[:, :0]
    if matrix.shape[1]:
        u, singular_values, _ = np.linalg.svd(matrix, full_matrices=False)
        rank = int(np.sum(singular_values > singular_values[0] * 1e-11))
        u = u[:, :rank]
        residual = template - u @ (u.T @ template)
    else:
        rank = 0
        residual = template
    return float(np.linalg.norm(residual)), rank


def evaluate_case(
    s: np.ndarray,
    d: np.ndarray,
    nu: np.ndarray,
    mono_degree: int,
    solar_degree: int,
    annual_degree: int,
    include_cmb: bool,
) -> dict[str, float | int]:
    n_mono = nuisance_basis(nu, mono_degree, include_cmb)
    n_solar = nuisance_basis(nu, solar_degree, include_cmb)
    n_annual = nuisance_basis(nu, annual_degree, include_cmb)
    norm_s, rank_m = projected_norm(s, n_mono)
    norm_ds, rank_s = projected_norm(d, n_solar)
    norm_da, rank_a = projected_norm(d, n_annual)
    sky_rms = np.sqrt(3.0)
    snr_mono = norm_s
    snr_solar = BETA_SUN * norm_ds / sky_rms
    snr_annual = BETA_EARTH * norm_da / sky_rms
    return {
        "mono_nuisance_rank": rank_m,
        "solar_nuisance_rank": rank_s,
        "annual_nuisance_rank": rank_a,
        "annual_over_mono": snr_annual / snr_mono,
        "solar_over_mono": snr_solar / snr_mono,
        "annual_over_solar": snr_annual / snr_solar,
        "mono_snr_needed_for_annual_1sigma": snr_mono / snr_annual,
        "annual_snr_if_same_band_mono_snr_48": 48.0 * snr_annual / snr_mono,
    }


def solar_overfit_crossover(
    d: np.ndarray, nu: np.ndarray, annual_degree: int = 3, max_solar_degree: int = 100
) -> dict[str, float | int | None]:
    """Find when an increasingly flexible solar nuisance makes annual look better.

    This is a diagnostic, not a physical foreground model.  It quantifies how
    aggressively the fixed-dipole spectrum must be projected out before the
    12.4-times smaller annual velocity wins.
    """
    annual_norm, _ = projected_norm(d, nuisance_basis(nu, annual_degree, True))
    for degree in range(annual_degree, min(max_solar_degree, nu.size - 2) + 1):
        solar_norm, rank = projected_norm(d, nuisance_basis(nu, degree, True))
        ratio = BETA_EARTH * annual_norm / (BETA_SUN * solar_norm)
        if ratio >= 1.0:
            return {
                "annual_degree": annual_degree,
                "first_solar_degree_where_annual_beats_solar": degree,
                "solar_nuisance_rank": rank,
                "annual_over_solar_at_crossover": float(ratio),
            }
    return {
        "annual_degree": annual_degree,
        "first_solar_degree_where_annual_beats_solar": None,
        "solar_nuisance_rank": None,
        "annual_over_solar_at_crossover": None,
    }


def run(input_path: Path) -> dict[str, object]:
    start = time.perf_counter()
    nu_raw, s_raw = load_crr(input_path)
    bands = {
        "fts_15ghz_10_4990": (10.0, 4990.0, 15.0),
        "lowfreq_0p1ghz_1_20": (1.0, 20.0, 0.1),
    }
    cases = {
        "white_no_nuisance": (-1, -1, -1, False),
        "equal_smooth_degree_6": (6, 6, 6, True),
        # This case intentionally gives annual modulation a major advantage.
        "annual_favored_12_vs_3": (12, 12, 3, True),
        "annual_strongly_favored_20_vs_1": (20, 20, 1, True),
    }
    output: dict[str, object] = {
        "input": str(input_path),
        "input_rows": int(nu_raw.size),
        "beta_sun": BETA_SUN,
        "beta_earth": BETA_EARTH,
        "velocity_ratio_earth_over_sun": BETA_EARTH / BETA_SUN,
        "assumptions": [
            "same white noise per effective sample in each symmetry channel",
            "uniform full-sky and full-year coverage",
            "top-hat frequency bins",
            "linear nuisance amplitudes with no external priors",
            "this is a relative-template test, not a mission forecast",
        ],
        "bands": {},
    }
    for band_name, (lo, hi, width) in bands.items():
        nu, s, d = binned_templates(nu_raw, s_raw, lo, hi, width)
        band_result: dict[str, object] = {
            "frequency_min_ghz": lo,
            "frequency_max_ghz": hi,
            "bin_width_ghz": width,
            "bins": int(nu.size),
            "raw_d_over_s_norm": float(np.linalg.norm(d) / np.linalg.norm(s)),
            "cases": {},
            "solar_overfit_crossover": solar_overfit_crossover(d, nu),
        }
        for case_name, params in cases.items():
            band_result["cases"][case_name] = evaluate_case(s, d, nu, *params)
        output["bands"][band_name] = band_result
    output["runtime_seconds"] = time.perf_counter() - start
    return output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=COSMOSPEC_TABLE)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run(args.input)
    rendered = json.dumps(result, indent=2, ensure_ascii=False)
    if args.output:
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
