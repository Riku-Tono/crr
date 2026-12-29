#!/usr/bin/env python3
"""Best-case survival test for frequency-space differential (FSD) CRR spectroscopy.

This separates three ideas that are often conflated:
  1. calibrator-null monopole spectroscopy,
  2. the beta-suppressed kinematic sky dipole, and
  3. adjacent-frequency differencing (FSD).

FSD is first applied as a linear transformation of the same channel data with
the full induced covariance.  This is an information-theory ceiling: offline
differencing cannot add Fisher information.  We then give FSD an intentionally
optimistic hardware advantage by removing selected monopole-only low-rank
calibrator/thermal residuals and solve for the residual amplitude required for
FSD parameter errors to beat monopole errors by factors 1, 5, and 13.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from annual_crr_fisher import planck_dbdt
from solar_crr_parameter_fisher import (
    FIDUCIAL,
    PARAMETERS,
    binned_parameter_matrices,
    load_crrfast_responses,
)


H = 6.626_070_15e-34
K = 1.380_649e-23
C = 299_792_458.0


def planck_intensity(nu_ghz: np.ndarray, temperature: float) -> np.ndarray:
    nu = nu_ghz * 1e9
    x = H * nu / (K * temperature)
    return 2.0 * H * nu**3 / C**2 / np.expm1(x) * 1e26


def normalized(columns: list[np.ndarray]) -> np.ndarray:
    matrix = np.column_stack(columns)
    norms = np.linalg.norm(matrix, axis=0)
    return matrix[:, norms > 0] / norms[norms > 0]


def orthonormal(columns: list[np.ndarray]) -> np.ndarray:
    matrix = normalized(columns)
    u, singular, _ = np.linalg.svd(matrix, full_matrices=False)
    rank = int(np.sum(singular > singular[0] * 1e-10))
    return u[:, :rank]


def foreground_basis(nu: np.ndarray) -> np.ndarray:
    """Representative smooth sky spectra and first shape variations."""
    x = nu / 100.0
    synch = (nu / 30.0) ** -0.8
    freefree = (nu / 30.0) ** -0.15
    ame = np.exp(-0.5 * (np.log(nu / 30.0) / 0.45) ** 2)
    dust = x**1.55 * planck_intensity(nu, 19.6)
    cib = x**0.86 * planck_intensity(nu, 18.8)
    zodiacal = x * planck_intensity(nu, 270.0)
    logx = np.log(x)
    return normalized(
        [
            synch,
            synch * np.log(nu / 30.0),
            freefree,
            ame,
            dust,
            dust * logx,
            cib,
            cib * logx,
            zodiacal,
            planck_dbdt(nu),
        ]
    )


def instrument_modes(nu: np.ndarray, family: str) -> np.ndarray:
    """Coherent monopole-only residual shapes, each with unit Euclidean norm."""
    logx = np.log(nu / np.exp(np.mean(np.log(nu))))
    cmb = planck_intensity(nu, 2.7255)
    cold = planck_intensity(nu, 4.5)
    columns = [
        planck_dbdt(nu),       # calibrator temperature residual
        cmb,                   # grey calibrator emissivity residual
        cmb * logx,            # gain/bandpass slope
        cold,                  # cold optical emission
        cold * logx,
    ]
    if family == "smooth_plus_ripple":
        phase = 2.0 * np.pi * (np.log(nu) - np.log(nu).min()) / np.ptp(np.log(nu))
        envelope = cmb / np.max(cmb)
        for harmonic in range(1, 7):
            columns.append(envelope * np.sin(harmonic * phase))
            columns.append(envelope * np.cos(harmonic * phase))
    elif family in ("flexible_20", "flexible_40"):
        degree = int(family.split("_")[1])
        coordinate = 2.0 * (np.log(nu) - np.log(nu).min()) / np.ptp(np.log(nu)) - 1.0
        columns.extend(np.polynomial.chebyshev.chebvander(coordinate, degree).T)
    elif family != "smooth":
        raise ValueError(f"unknown instrument mode family: {family}")
    return orthonormal(columns)


def adjacent_difference(count: int) -> np.ndarray:
    operator = np.zeros((count - 1, count))
    rows = np.arange(count - 1)
    operator[rows, rows] = -1.0
    operator[rows, rows + 1] = 1.0
    return operator


def marginalized_errors(
    signal: np.ndarray, nuisance: np.ndarray, covariance: np.ndarray
) -> tuple[np.ndarray, int, float]:
    chol = np.linalg.cholesky(covariance)
    whitener = np.linalg.solve(chol, np.eye(covariance.shape[0]))
    return marginalized_errors_whitened(signal, nuisance, whitener)


def marginalized_errors_whitened(
    signal: np.ndarray, nuisance: np.ndarray, whitener: np.ndarray
) -> tuple[np.ndarray, int, float]:
    ws = whitener @ signal
    wn = whitener @ nuisance
    if wn.shape[1]:
        u, singular, _ = np.linalg.svd(wn, full_matrices=False)
        rank_n = int(np.sum(singular > singular[0] * 1e-10))
        u = u[:, :rank_n]
        ws = ws - u @ (u.T @ ws)
    else:
        rank_n = 0
    _, singular, vt = np.linalg.svd(ws, full_matrices=False)
    rank_s = int(np.sum(singular > singular[0] * 1e-10))
    if rank_s < signal.shape[1]:
        return np.full(signal.shape[1], np.inf), rank_s, np.inf
    covariance_parameters = (vt.T / np.square(singular)) @ vt
    condition = float(singular[0] / singular[-1])
    return np.sqrt(np.diag(covariance_parameters)), rank_s, condition


def first_threshold(grid: np.ndarray, values: np.ndarray, target: float) -> float | None:
    hit = np.flatnonzero(values >= target)
    return float(grid[hit[0]]) if hit.size else None


def run(table_path: Path) -> dict[str, object]:
    nu_raw, _, response_raw = load_crrfast_responses(table_path)
    nu, mono_signal, _ = binned_parameter_matrices(
        nu_raw, response_raw, 20.0, 600.0, 5.0
    )
    foreground = foreground_basis(nu)
    diff = adjacent_difference(nu.size)
    white = np.eye(nu.size)

    mono_base_error, mono_rank, mono_cond = marginalized_errors(
        mono_signal, foreground, white
    )
    fsd_signal = diff @ mono_signal
    fsd_foreground = diff @ foreground
    fsd_covariance = diff @ white @ diff.T
    fsd_error, fsd_rank, fsd_cond = marginalized_errors(
        fsd_signal, fsd_foreground, fsd_covariance
    )
    q_offline = mono_base_error / fsd_error

    systematic_grid = np.concatenate(([0.0], np.logspace(-3, 6, 181)))
    families: dict[str, object] = {}
    identity = np.eye(nu.size)
    for family in ("smooth", "smooth_plus_ripple", "flexible_20", "flexible_40"):
        modes = instrument_modes(nu, family)
        projector = modes @ modes.T
        q_grid = np.empty((systematic_grid.size, len(PARAMETERS)))
        for row, amplitude in enumerate(systematic_grid):
            # Exact inverse square root of I + amplitude^2 P for P^2=P.
            coefficient = 1.0 / np.sqrt(1.0 + amplitude**2) - 1.0
            whitener = identity + coefficient * projector
            mono_error, _, _ = marginalized_errors_whitened(
                mono_signal, foreground, whitener
            )
            # Optimistic hardware FSD: the monopole-only modes cancel perfectly.
            q_grid[row] = mono_error / fsd_error
        families[family] = {
            "instrument_mode_count": int(modes.shape[1]),
            "threshold_systematic_eigenamplitude_relative_to_white": {
                parameter: {
                    "Q_ge_1": first_threshold(systematic_grid, q_grid[:, i], 1.0),
                    "Q_ge_5": first_threshold(systematic_grid, q_grid[:, i], 5.0),
                    "Q_ge_13": first_threshold(systematic_grid, q_grid[:, i], 13.0),
                    "Q_at_systematic_0p03": float(
                        q_grid[np.argmin(np.abs(systematic_grid - 0.03)), i]
                    ),
                    "Q_saturation_at_1e6": float(q_grid[-1, i]),
                }
                for i, parameter in enumerate(PARAMETERS)
            },
        }


    diagonal_q = np.empty((systematic_grid.size, len(PARAMETERS)))
    for row, amplitude in enumerate(systematic_grid):
        whitener = identity / np.sqrt(1.0 + amplitude**2)
        mono_error, _, _ = marginalized_errors_whitened(
            mono_signal, foreground, whitener
        )
        diagonal_q[row] = mono_error / fsd_error

    return {
        "input": str(table_path),
        "band_ghz": [20.0, 600.0],
        "bin_width_ghz": 5.0,
        "channels": int(nu.size),
        "parameters": list(PARAMETERS),
        "fiducial": dict(zip(PARAMETERS, FIDUCIAL.tolist())),
        "foreground_mode_count": int(foreground.shape[1]),
        "offline_fsd_ceiling": {
            "definition": "same channel data, exact adjacent difference, full induced covariance",
            "mono_parameter_rank": mono_rank,
            "fsd_parameter_rank": fsd_rank,
            "mono_design_condition": mono_cond,
            "fsd_design_condition": fsd_cond,
            "Q_mono_error_over_fsd_error": dict(zip(PARAMETERS, q_offline.tolist())),
        },
        "optimistic_hardware_fsd": {
            "definition": "monopole-only coherent modes cancel perfectly in FSD; no FSD-specific penalty",
            "systematic_amplitude_definition": (
                "sqrt of covariance eigenmode variance in units of per-channel white sigma; "
                "not a fractional gain or absolute calibration error"
            ),
            "families": families,
            "monopole_only_uncorrelated_floor": {
                "definition": "extra diagonal monopole variance; absent from optimistically perfect FSD",
                "threshold_floor_sigma_relative_to_white": {
                    parameter: {
                        "Q_ge_1": first_threshold(systematic_grid, diagonal_q[:, i], 1.0),
                        "Q_ge_5": first_threshold(systematic_grid, diagonal_q[:, i], 5.0),
                        "Q_ge_13": first_threshold(systematic_grid, diagonal_q[:, i], 13.0),
                    }
                    for i, parameter in enumerate(PARAMETERS)
                },
            },
        },
        "limitations": [
            "not a PIXIE end-to-end simulation",
            "no photon-loading or detector-allocation penalty for hardware FSD",
            "no FSD-specific relative-gain, bandpass, beam, or offset residual",
            "coherent systematic shapes are illustrative and normalized to unit norm",
            "thresholds are design requirements, not measured instrument performance",
        ],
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
    rendered = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
