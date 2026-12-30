# Differential spectroscopy survival audit

## Verdict

Frequency-space differencing (FSD) remains a valid measurement architecture,
but it does not create CRR information by itself.  With the same channel data
and the exact difference covariance, its five-parameter Fisher information is
slightly lower than calibrator-null monopole spectroscopy.  It becomes better
only if the hardware difference cancels a monopole-only systematic floor that
is already comparable to or larger than the photon/instrument white noise.

For a PIXIE-like nulling FTS whose published simulations place residual
systematics at only a few percent of white noise or below, the required
advantage is not present.  FSD can survive as an alternative architecture or
cross-check, but not presently as a demonstrated 5--13 times sensitivity
booster.

## Architectures kept separate

1. **Calibrator-null monopole:** sky is interfered against an external
   full-aperture blackbody reference.  This is the relevant PIXIE-like
   "absolute" measurement and is already a differential null measurement.
2. **Kinematic sky dipole:** opposite sky directions are compared at the same
   frequency.  The CRR response is suppressed by `beta_sun` and was treated in
   the previous audit.
3. **Frequency-space differential (FSD):** adjacent frequency channels are
   differenced.  This is not the kinematic dipole and has no beta suppression.

## Fixed calculation

- [CRRfast logarithmic responses](../data/CRRfast/table_Taylor_coeff_1.dat) for `omega_b`, `Y_p`, `T_0`, `omega_cdm`, and
  `N_eff`.
- 20--600 GHz in 5 GHz bins: 116 channels and 115 adjacent differences.
- Ten representative foreground/shape modes: synchrotron and index variation,
  free-free, AME, dust and index variation, CIB and index variation, zodiacal
  emission, and CMB temperature.
- Equal channel white noise before differencing.
- Full induced adjacent-difference covariance, including its off-diagonal
  correlations.
- No external parameter priors.

## Information-theory ceiling

For FSD performed on the same channel data, with covariance

`C_FSD = D C D^T`,

the error ratio `Q = sigma_mono / sigma_FSD` is:

| Parameter | Q |
|---|---:|
| omega_b | 0.986 |
| Y_p | 0.945 |
| T_0 | 0.989 |
| omega_cdm | 0.986 |
| N_eff | 0.993 |

All values are below one, as required by data processing: applying a finite
difference cannot add information.  Treating the differenced channels as
independent would give an artificially favourable answer.

## Intentionally optimistic hardware FSD

The next test grants FSD perfect cancellation of all listed monopole-only
instrument modes, no extra photon-loading or detector-allocation cost, and no
FSD-specific gain, bandpass, beam, or offset error.  The monopole receives
coherent residual modes with standard deviation `s` in units of the per-channel
white-noise standard deviation. The scan includes zero and 181 logarithmically
spaced values from `10^-3` through `10^6`. Each threshold is the first
sampled amplitude that meets the target. Endpoint values refer to `s = 10^6`.

### Smooth calibrator and thermal modes

Five orthogonalized modes were used: calibrator temperature, grey emissivity,
gain/bandpass slope, cold optical emission, and its slope.

- At the grid point nearest `s = 0.03`, Q remains 0.945--0.993.
- At the endpoint, Q ranges over 1.06--1.42.
- No sampled point reaches 5 or 13.

### Smooth modes plus twelve spectral-ripple modes

- FSD can begin to beat monopole at `s` of roughly 0.2--0.9 for individual
  parameters.
- At the endpoint, Q ranges over 1.97--4.58.
- No sampled point reaches 5.

### Flexible degree-40 model

Only after allowing 39 independent coherent instrument modes does Q reach 5:

| Parameter | s required for Q >= 5 | s required for Q >= 13 |
|---|---:|---:|
| omega_b | 7.08 | 39.8 |
| Y_p | 12.6 | no crossing, endpoint 11.0 |
| T_0 | 11.2 | 63.1 |
| omega_cdm | 11.2 | no crossing, endpoint 9.59 |
| N_eff | 39.8 | no crossing, endpoint 5.32 |

This describes a badly failed monopole spectrometer whose many coherent
residual eigenmodes are several to tens of times larger than its white noise.
It is not the published PIXIE error regime.

### Uncorrelated monopole-only floor

If the monopole alone is assigned extra channel-uncorrelated noise and FSD is
again assumed perfect, Q reaches 5 when that extra floor is about 5--5.6 times
the white-noise standard deviation, and Q reaches 13 at about 14 times white.
This reproduces the earlier 5--13 requirement but also exposes what it means:
the reference architecture must already be systematics-dominated by a large
broadband floor.

## Stop and survival conditions

The claim that differencing alone provides a 5--13 times CRR parameter
advantage is rejected.

FSD remains conditionally useful if either:

- a real calibrator-null instrument exhibits many CRR-overlapping coherent
  residual modes at amplitudes well above white noise; or
- FSD is pursued for reduced hardware complexity, independent validation, or
  robustness rather than greater raw Fisher information.

A claim of sensitivity superiority now requires a concrete optical/detector
design whose measured or end-to-end simulated residual covariance lands in
the survival region above while also including FSD-specific relative gain,
bandpass, beam, and offset errors.

## Reproduction

[Calculation](../analysis/differential_spectroscopy_survival.py) · [Reference results](../results/differential_survival_results.json) · [Tests](../tests/test_differential_spectroscopy_survival.py)

Follow the [reproduction guide](../REPRODUCIBILITY.md) to set up the environment.
Run both commands from the repository root.

```sh
python -m analysis.differential_spectroscopy_survival
python -m unittest -v
```
