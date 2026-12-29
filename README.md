# Cosmological recombination radiation

[![DOI for all versions 10.5281/zenodo.25771193](https://zenodo.org/badge/doi/10.5281/zenodo.25771193.svg)](https://doi.org/10.5281/zenodo.25771193)

[GitHub ZIP](https://github.com/Riku-Tono/crr/releases/download/v1.0.1/crr-v1.0.1.zip) · [Zenodo ZIP](https://zenodo.org/records/25771293/files/Riku-Tono/crr-v1.0.1.zip?download=1) · [Reproduction guide](REPRODUCIBILITY.md) · [Citation](CITATION.cff)

**Can Earth's orbital motion make cosmological recombination radiation (CRR) easier to measure?**
In the model tested here, the annual Doppler signal reaches only **8.05%** of
the solar dipole's signal-to-noise ratio when both channels receive the same
treatment. A separate test asks whether differencing neighboring frequency
channels can reduce systematic bias. A large improvement for one idealized gain
error disappeared in the preregistered instrument test.

This repository contains six rounds of linear Fisher analysis based on public
CosmoSpec and CRRfast spectra. The results compare measurement strategies under
specified assumptions. Sky observations and end-to-end instrument simulations
are outside the scope of this study.

## Reproduce the results

Extract either the GitHub release ZIP or the Zenodo archive. In a clean Python
environment, open the directory containing `verify_package.py` and run

```sh
python -m pip install -r requirements.txt
python -B -X utf8 verify_package.py
```

The verifier checks the file hashes, runs **18 tests** and compares **five**
fresh calculations with the saved JSON records. A successful run ends with
`PACKAGE VERIFICATION: PASS`. See [setup and comparison rules](REPRODUCIBILITY.md)
for the reference Windows environment and separate commands for each analysis.

## Main findings

1. **Annual modulation.** Matching the solar dipole would require 12.42 times
   lower effective amplitude noise or about 154 times as much independent
   exposure at fixed white noise. The known annual phase may still help test
   consistency in a time-dependent analysis.
2. **Solar dipole.** Matching the monopole requires a 297–486-fold improvement
   in effective noise for total-signal detection. With equal degree-6 foreground
   models, the five parameter estimates require factors of 48–104. Giving the
   monopole many more nuisance parameters reduces the requirement to 4.8–13.4
   in the two bands between 20 and 600 GHz. Whether an instrument provides
   that difference remains open.
3. **Frequency-space differencing (FSD).** Forming adjacent differences from the
   same measurements increases marginalized standard errors by 0.68–5.77%.
   The resulting estimates are correlated with the originals.
4. **Systematic bias.** A logarithmic gain slope gives a 14-fold reduction in
   standardized `omega_cdm` bias. Among 47 preregistered PIXIE-like templates, 43 met the
   materiality criterion. **None of those 43** reached a tenfold reduction.
   In the worst case the absolute standardized bias increased by a factor of 1.77.

---

## 1. The original question

### 1.1 Kinematic template

For an isotropic sky spectrum `S(nu)` observed from a frame moving with velocity
`beta = v/c`, the first-order Doppler-induced anisotropy has the spectral shape

```
D(nu) = 3 S(nu) - nu dS(nu)/dnu  =  3 S(nu) - dS(nu)/dln(nu)
```

The two forms are identical; the code uses the logarithmic-derivative form
(`annual_crr_fisher.py`, `binned_templates`). Because CRR is a line forest rather than
a smooth continuum, `D` is not a small perturbation of `S` in shape: in the tested
bands `||D||/||S||` is 5.12 (10–4990 GHz, 15 GHz bins) and 2.92 (1–20 GHz, 0.1 GHz
bins). The dipole template is spectrally *rich*, which is why the idea looked
promising before the amplitudes were put in.

### 1.2 The two velocities

| Channel | Velocity | `beta` | Sky-averaged amplitude factor |
|---|---:|---:|---|
| Solar-system kinematic dipole | 369.82 km/s | `1.233587e-3` | `beta_sun / sqrt(3)` |
| Earth orbital (annual) modulation | 29.78 km/s | `9.933539e-5` | `beta_earth / sqrt(3)` |

`1/sqrt(3)` is the full-sky RMS of `vhat · nhat` under uniform coverage. The ratio
`beta_earth/beta_sun ≈ 0.08052566` is the single number that governs Section 3.

The attraction of the annual term was never its amplitude. It was that the modulation
is *periodic and phase-known*, so in principle it could ride above slowly varying
systematics. The question tested here is whether that hoped-for systematics advantage
is plausibly large enough to overcome a factor of 12.42 in amplitude.

---

## 2. Chronology of the investigation

Each row records one comparison and the question it raised for the next round.

| # | Question | What was frozen | Result | Verdict | Next question |
|---|---|---|---|---|---|
| 1 | Can annual CRR modulation be a detection channel? | CosmoSpec `DI_CRR.dat`, equal white noise, `D = 3S - dS/dln nu`, smooth Chebyshev + `dB/dT` nuisance | annual/solar S/N `≈ 0.0805`, under any symmetric nuisance treatment | **Rejected** as a sensitivity booster | annual term as a *consistency* parameter under a time-domain systematics model |
| 2 | Then is the (much larger) solar CRR dipole better than the monopole? | CRRfast `table_Taylor_coeff_1.dat`, 5 log responses, 3 bands, degree-6 nuisance both sides | 297–486× noise advantage needed for total signal; 47.8–104.1× for the 5 parameters | **Rejected** at equal treatment | asymmetric nuisance: what if absolute spectroscopy loses more smooth modes? |
| 3 | Does the asymmetric case create a real window? | monopole degree 20 vs dipole degree 1 | 4.80–13.37× required in 20–600 GHz — no longer hundreds | **Conditionally alive**, mathematically | must be produced by a real covariance, not stipulated |
| 4 | Is "differential" architecture itself the advantage? | 20–600 GHz, 5 GHz bins, 116 channels, 10 foreground modes, exact `C_FSD = D C D^T` | `Q = sigma_mono/sigma_FSD = 0.945–0.993`, all `< 1` | **Rejected** as an information gain | FSD as a *bias*-robustness tool rather than a variance tool |
| 5 | Does FSD reduce systematic bias tenfold at ≤10% standard-error cost? | same grid; 8 named systematic templates | one non-tuned hit: `omega_cdm` × frequency-dependent CMB log gain slope, `R = 14.00`, penalty 1.45% | **One qualified survivor** | is the 14 generic, or specific to that idealized shape? |
| 6 | Does it survive a concrete PIXIE-like FTS error basis? | `INSTRUMENT_BASIS_PREREGISTRATION.md` frozen before any result; 47 shapes | old 14.0045 reproduced in the same run; 0/43 material templates reached `R >= 10`; min `R = 0.5659` | **Rejected** | none stated for the tenfold claim |

---

## 3. Audit of the annual CRR channel

**Source:** `DEATH_CERTIFICATE.md`, `results.json`, `annual_crr_fisher.py`.

### 3.1 Setup

- Input: public 6840-row CosmoSpec standard-ΛCDM CRR spectrum `DI_CRR.dat`.
- Three symmetry channels compared at identical white noise per effective sample:
  `S(nu)`, `beta_sun D(nu)/sqrt(3)`, `beta_earth D(nu)/sqrt(3)`.
- Nuisance: Chebyshev polynomials in `log nu` of stated degree, plus the blackbody
  temperature derivative `dB_nu/dT`, all amplitudes freely marginalized by exact linear
  projection (SVD, rank-truncated at `1e-11`).
- Bands: 10–4990 GHz in 15 GHz bins (332 bins); 1–20 GHz in 0.1 GHz bins (190 bins).

### 3.2 Results

| Band, nuisance | annual/mono | annual/solar | mono S/N for annual `1 sigma` | annual S/N if same-band mono S/N `= 48` |
|---|---:|---:|---:|---:|
| 10–4990, none | 2.939e-4 | 0.080526 | 3402.3 | 0.0141 |
| 10–4990, equal degree 6 | 5.716e-4 | 0.080526 | 1749.4 | 0.0274 |
| 10–4990, annual favoured 12 vs 3 | 8.034e-4 | 0.091409 | 1244.7 | 0.0386 |
| 10–4990, annual favoured 20 vs 1 | 1.278e-3 | 0.119377 | 782.2 | 0.0614 |
| 1–20, none | 1.675e-4 | 0.080526 | 5969.4 | 0.0080 |
| 1–20, equal degree 6 | 9.925e-4 | 0.080526 | 1007.5 | 0.0476 |
| 1–20, annual favoured 12 vs 3 | 1.457e-3 | 0.114984 | 686.2 | 0.0699 |
| 1–20, annual favoured 20 vs 1 | 3.140e-3 | 0.177859 | 318.5 | 0.1507 |

The last column is a **dimensionless same-band scaling**, not a mission number. It may
only be compared to a published S/N if that publication uses the same band, binning,
coverage and covariance.

### 3.3 The exact invariance

Under symmetric nuisance treatment the ratio is *exactly* the velocity ratio:

```
(annual S/N) / (solar S/N) = beta_earth / beta_sun ≈ 0.0805256611
```

verified to `1e-12` in `results.json` for both bands and both symmetric cases. This is
structural: identical templates projected against identical nuisance spaces leave only
the amplitude prefactor. Consequently the annual channel needs

- **12.42×** smaller effective amplitude noise, or
- **≈154×** more independent white-noise exposure,

merely to *tie* the solar CRR dipole — which has itself already been rejected against
the monopole in Section 4.

### 3.4 The overfit diagnostic

A deliberately asymmetric scan asked how much smooth freedom the solar channel must
lose before annual degree-3 wins. Answer: solar degree **68** (wide band) or **59**
(low band). At those degrees the nuisance basis has rank 57 and begins absorbing CRR
line structure itself. This is a measurement of the required asymmetry, **not** a
foreground prescription.

### 3.5 Verdict

The annual term offers no general sensitivity gain in this model. It remains useful in principle
as a **time-dependent auxiliary consistency parameter** — a phase-locked null test —
for an experiment that can demonstrate the order-of-magnitude covariance advantage in
its own time-ordered systematics model. No such model is supplied here.

---

## 4. Solar dipole versus monopole

**Source:** `SOLAR_DIPOLE_SURVIVAL.md`, `solar_parameter_results.json`.

### 4.1 Setup

Public CRRfast fiducial table `table_Taylor_coeff_1.dat` (4828 frequencies). Five
parameters fitted jointly as logarithmic responses `p dI/dp`:
`omega_b`, `Y_p`, `T_0`, `omega_cdm`, `N_eff`
(fiducial `0.02242`, `0.2437`, `2.7255 K`, `0.11933`, `2.99`). No external priors; all
five mutually marginalized. Bands: 1–20 GHz @ 0.1, 20–100 GHz @ 1, 100–600 GHz @ 5 GHz.

**Why no per-species amplitudes.** The public CRRfast release supplies the total
reference spectrum and Taylor responses to those five parameters only. It does **not**
ship independent H, He I and He II amplitude templates. Constructing such templates
from frequency windows would ignore line overlap and interspecies photon feedback, so
`A_H`, `A_HeI`, `A_HeII` were never fitted anywhere in this work.

### 4.2 Total CRR amplitude

| Band | solar-dipole / monopole S/N | dipole noise advantage needed to tie |
|---|---:|---:|
| 1–20 GHz | 0.0020572 | 486.1 |
| 20–100 GHz | 0.0024742 | 404.2 |
| 100–600 GHz | 0.0033638 | 297.3 |

So the popular "factor ~1000" framing is not exactly right, but the correct number is
still several hundred.

### 4.3 Five parameters, equal degree-6 nuisance in both channels

Factor by which the dipole channel's effective amplitude noise must be *lower* to match
the monopole's marginalized error:

| Band | `omega_b` | `Y_p` | `T_0` | `omega_cdm` | `N_eff` |
|---|---:|---:|---:|---:|---:|
| 1–20 GHz | 52.44 | 51.03 | 60.71 | 47.81 | 51.58 |
| 20–100 GHz | 94.36 | 56.19 | 104.13 | 99.94 | 71.21 |
| 100–600 GHz | 70.51 | 52.92 | 80.16 | 68.82 | 62.20 |

No parameter-specific win exists under symmetric treatment.

### 4.4 The only survival window (deliberately dipole-favoured)

Monopole nuisance degree 20 (rank 21–22) versus dipole degree 1 (rank 3):

| Band | `omega_b` | `Y_p` | `T_0` | `omega_cdm` | `N_eff` |
|---|---:|---:|---:|---:|---:|
| 1–20 GHz | 24.16 | 27.81 | 20.67 | 27.59 | 25.34 |
| 20–100 GHz | **4.80** | 7.96 | 6.36 | 8.76 | **13.37** |
| 100–600 GHz | 5.33 | 7.48 | 4.90 | 6.55 | 9.35 |

Over 20–600 GHz the requirement falls to **4.80–13.37**. (`SOLAR_DIPOLE_SURVIVAL.md`
rounds this to "5–13"; the JSON floor is 4.7968 for `omega_b` at 20–100 GHz.)

The smaller ratios depend on assigning many more smooth spectral modes to the
monopole. A real instrument would have to demonstrate this covariance asymmetry.

---

## 5. "Absolute" spectroscopy versus frequency-space differencing

**Source:** `DIFFERENTIAL_SPECTROSCOPY_AUDIT.md`, `differential_survival_results.json`, `bias_transfer_results.json`.

### 5.1 The false dichotomy

A PIXIE-like Fourier transform spectrometer does not perform an absolute measurement in
the naive sense. It interferes the sky against an external full-aperture blackbody
reference and measures the **calibrator null**. It is *already* a differential
instrument. Three architectures must therefore be kept distinct:

1. **Calibrator-null monopole** — sky vs external blackbody. The relevant "absolute"
   measurement. Full CRR response, no `beta` suppression.
2. **Kinematic sky dipole** — opposite sky directions at the same frequency. Suppressed
   by `beta_sun`. Section 4.
3. **Frequency-space differential (FSD)** — adjacent frequency channels differenced.
   Not the kinematic dipole; no `beta` suppression.

Only (3) is at issue here. Framing the comparison as "absolute vs differential" is a
category error; the real comparison is between *different null structures*.

### 5.2 The information ceiling

If FSD is formed by post-processing the same channels, `y = D x` with `D` the
adjacent-difference operator, then the correct covariance is

```
C_FSD = D C D^T          (tridiagonal for independent white channel noise)
```

Treating differenced channels as independent is the error that manufactures a fake
advantage. With the exact covariance, the error ratio `Q = sigma_mono/sigma_FSD` on the
20–600 GHz / 5 GHz grid (116 channels, 115 differences, 10 foreground modes) is:

| Parameter | `Q` | statistical penalty `sigma_FSD/sigma_mono` |
|---|---:|---:|
| `omega_b` | 0.986 | 1.01417 (+1.42%) |
| `Y_p` | 0.945 | 1.05770 (+5.77%) |
| `T_0` | 0.989 | 1.01081 (+1.08%) |
| `omega_cdm` | 0.986 | 1.01454 (+1.45%) |
| `N_eff` | 0.993 | 1.00682 (+0.68%) |

Data processing requires `Q <= 1`. Here all five values are strictly below one. **Post-processing cannot
create information**, and same-data FSD is therefore not an independent replication
channel. The five-parameter statistical cost is **0.68%–5.77%**.

### 5.3 When could hardware FSD win?

The hardware comparison assumes perfect cancellation of a monopole-only
residual with no extra noise or hardware cost. The amplitude `s` is measured
in units of the per-channel white-noise standard deviation. Each threshold
is the first sampled point that meets the target on a grid of zero and 181
logarithmically spaced amplitudes from `10^-3` to `10^6`.

| Monopole residual model | Range of `Q` at `s = 10^6` | First sampled `s` with `Q >= 5` |
|---|---:|---:|
| Five smooth calibrator and thermal modes | 1.06–1.42 | No crossing |
| Smooth modes plus 12 ripple modes | 1.97–4.58 | No crossing |
| Flexible degree-20 model, 24 independent modes | 1.78–4.62 | No crossing |
| Flexible degree-40 model, 39 independent modes | 5.32–16.00 | 7.08–39.81 |

With an uncorrelated monopole-only floor, the first sampled crossings are
5.01–5.62 times the white noise for `Q >= 5` and 14.13 times for `Q >= 13`.

These hardware-FSD thresholds are numerically similar to the 4.8–13.37 solar-dipole
survival window in Section 4.4, but they are **not the same calculation**. Section 4.4
compares marginalized solar-dipole and monopole parameter errors under deliberately
asymmetric nuisance models. This section asks how large a monopole-only hardware floor
must be before an optimistically perfect FSD channel wins. Both expose demanding
covariance asymmetries, but one must not be used as a derivation of the other.

The finite-grid endpoint values and mode counts above were re-checked against
`differential_survival_results.json` in the complete directory. Published PIXIE-like
simulations place residual systematics at a few percent of white noise or below, so the
large-floor regime assumed by the optimistic hardware scan is not demonstrated.

FSD therefore survives as an alternative architecture, a cross-check, or a hardware-
simplicity choice — **not** as a demonstrated 5–13× sensitivity booster.

---

## 6. Bias transfer for individual systematic errors

**Source:** `BIAS_TRANSFER_MAP.md`, `bias_transfer_results.json`.

Could FSD reduce systematic bias by a factor of ten while keeping the increase
in statistical error below 10%? The analysis propagates each template through
both estimators and expresses the signed parameter shift per unit error in
units of each estimator’s own marginalized standard error. The reduction
factor compares the magnitudes of these standardized biases.

```
R = abs((delta_p_mono / sigma_mono) / (delta_p_FSD / sigma_FSD))
```

The preregistered instrument test requires `sigma_FSD/sigma_mono <= 1.1`, absolute monopole bias
`>= 0.01 sigma` per stated unit, and `R >= 10`.

### 6.1 Logarithmic gain slope

| Quantity | Value |
|---|---|
| Systematic | frequency-dependent CMB logarithmic gain slope |
| Parameter | `omega_cdm` |
| Monopole bias | `+0.54833 sigma` per ppm |
| FSD bias | `-0.039154 sigma` per ppm |
| `R` | **14.0045** |
| Statistical penalty | `1.01454` (1.45%) |
| Slope giving `0.1 sigma` bias | `0.182 ppm` (mono) vs `2.554 ppm` (FSD) |

So the requested conjunction — at most ~5.8% sensitivity loss *and* at least one
tenfold bias improvement — did exist in this model.

### 6.2 What did not survive

Largest `R` for the other named templates: 1.25 (common CMB gain, `N_eff`), 1.10
(4.5 K thermal residual), 1.46 (CMB band-centre shift, `omega_cdm`), ≈1.02 (CRR-
proportional gain or band-centre errors). A frequency-independent offset is annihilated
algebraically by differencing, but its monopole projection fell below the pre-declared
materiality threshold at 1 Jy/sr, so it was not counted.

### 6.3 Post-selection in the ripple scan

A period/phase scan found very large cancellations (`R` up to 3141 for `omega_b`, 550
for `Y_p`). **These are not counted.** Each maximum was selected after scanning 48
periods × 24 phases = 1152 combinations *separately for every parameter*. A hardware
claim would require fixing the admissible ripple family and its prior *before* looking
at parameter bias, then reporting worst-case or prior-averaged transfer. The `T_0`,
`omega_cdm` and `N_eff` ripple entries are additionally flagged
`material_success: false` in the JSON.

### 6.4 Status at that point

A robustness projection against **one particular idealized spectral error shape**, on
FSD data built from the same monopole channels. Not an independent replication channel,
not a measured error budget. The stated next falsification step was explicit: replace
the idealized log slope with a preregistered gain/bandpass basis from a concrete
spectrometer, and see whether the tenfold reduction persists *without tuning the error
shape to `omega_cdm`*.

---

## 7. The preregistered instrument-basis audit (final)

**Source:** `INSTRUMENT_BASIS_PREREGISTRATION.md` (frozen **before** any result),
`INSTRUMENT_BASIS_AUDIT.md`, `instrument_basis_results.json`.

### 7.1 What was frozen in advance

The preregistration fixed, before evaluation: 20–600 GHz in 5 GHz bins (116 channels);
the same five CRRfast responses; the same ten foreground nuisance modes (synchrotron +
index, free-free, AME, dust + index, CIB + index, zodiacal, CMB temperature); equal
pre-difference channel white noise; exact `D C D^T` covariance; and the same success
rule. It also fixed the decision procedure — *every* material template must reach
`R >= 10`; a single material failure rejects maintenance over the range — and stated
that no shape would be selected, removed or reweighted after seeing its ratio. The old
logarithmic slope was declared a reference case, outside the pass/fail set.

### 7.2 The 47-shape basis

| Family | Physical anchor | Fixed range | Shapes |
|---|---|---|---:|
| Differential-blackbody calibration curvature | fractional `T`-derivative of `dB_nu/dT` | 2.720–2.730 K, 21 states (the ±5 mK calibration excursion) | 21 |
| Single-pole detector/readout response | `d ln(abs(H)) / d ln(tau)` with `abs(H) = [1+(2 pi f tau)^2]^(-1/2)`, mirror phase velocity 4 mm/s | `tau = 1…20 ms` (7 ms nominal) | 20 |
| Frequency metrology | global multiplicative scale (`delta nu = ppm × nu`) and additive zero point (`1 MHz`) | — | 2 |
| FTS apodization | `W(x) = (1-x^4)^2`, `x = z/Z`, perturbed by even Legendre modes | `P2, P4, P6, P8`; 4097 phase-delay samples | 4 |
| | | **Total** | **47** |

Odd Legendre modes are excluded because at first order they enter the
imaginary/antisymmetric Fourier channel and are separately jackknifed.

### 7.3 Outcome for `omega_cdm`

The old idealized slope **was reproduced inside the same run** at `R = 14.0045`. Against the preregistered basis:

| Statistic | Value |
|---|---|
| Material templates (absolute mono bias `>= 0.01 sigma`) | **43 / 47** |
| Templates with `R >= 10` | **0 / 43** (0 / 47) |
| minimum `R` | **0.56585** |
| median `R` | **1.13148** |
| maximum `R` | **1.70874** |
| worst template | `apodization_legendre_P2` |
| `sigma_FSD/sigma_mono` | 1.01454 (unchanged) |

Per family:

| Family | material | `R` range | `R >= 10` |
|---|---:|---:|---:|
| Blackbody-calibration curvature | 21 | 1.1314 – 1.1318 | 0 |
| Single-pole response | 16 | 1.0606 – 1.0969 | 0 |
| Frequency metrology | 2 | 0.9178 – 1.4582 | 0 |
| FTS apodization | 4 | 0.5659 – 1.7087 | 0 |

### 7.4 The decisive case

Lowest even apodization perturbation, `W -> W(1 + epsilon P2)`:

| Analysis | signed `omega_cdm` bias per ppm apodization-weight error |
|---|---:|
| Monopole | `-0.42293 sigma` |
| FSD | `-0.74742 sigma` |

`R = 0.56585`: **FSD makes the absolute standardized bias 1.77× larger.** The best apodization mode
`P8` reaches only 1.70874. The global frequency-scale error is also slightly worse under
FSD (`R = 0.91784`); the frequency zero point improves by only 1.458×.

### 7.5 Mixtures cannot rescue it

For every parameter the monopole and FSD bias vectors are non-proportional (cosines
0.851–0.999), so arbitrary signed mixtures include cancellation directions with `R`
below any positive bound. `uniform_R_ge_10_for_arbitrary_signed_mixtures` is `false`
for all five parameters. A full-range guarantee is mathematically unavailable, not
merely unattained. (This diagnostic mixes heterogeneous stated units and is algebraic
only.)

### 7.6 Final verdict

The logarithmic gain slope produces a near-cancellation specific to its
spectral shape. None of the 43 material templates supports a tenfold bias
reduction. The `omega_cdm` standard error increases by 1.45%.

---

## 8. What may and may not be claimed

### Claimable (as calculation, within the stated model)

- Under symmetric nuisance treatment, the annual/solar CRR Doppler S/N ratio is exactly
  `beta_earth/beta_sun ≈ 0.0805257`, verified to `1e-12`.
- Total-CRR solar-dipole detection in this setup requires 297–486× lower effective
  dipole noise; the five-parameter requirement under equal degree-6 nuisance is
  47.8–104.1×.
- Under a deliberately asymmetric nuisance assignment (monopole degree 20, dipole
  degree 1), the 20–600 GHz requirement falls to 4.80–13.37×.
- Same-data FSD with exact `D C D^T` covariance costs 0.68–5.77% in marginalized
  parameter error and cannot exceed monopole information.
- The idealized frequency-dependent CMB log gain slope gives `R = 14.0045` for
  `omega_cdm`, reproduced in two separate executions/code paths using the same input
  model. This is an internal reproduction, not an independent experiment.
- Against the preregistered 47-shape PIXIE-like basis, 0/43 material templates reach
  `R >= 10`; `R` spans 0.5659–1.7087 with median 1.1315.

### Not claimable

- **No CRR detection.** The CRR spectra are model inputs. No sky data were analysed.
- **No instrument was designed**, and no mission sensitivity was forecast. The
  equal-white-noise Fisher normalization is not a noise budget: the `ppm` and `MHz`
  values at a given `sigma` threshold must not be read as requirements. The primary
  result is the dimensionless same-model ratio `R`.
- **No new cosmology.** No parameter constraint here supersedes any published one.
- **Same-data FSD is not independent replication.** It is correlated with the monopole
  by construction.
- **The old 14× must not be quoted as the conclusion.** Its generality was rejected by
  the later preregistered audit; it is a reference case only.
- **No per-species `A_H`, `A_HeI`, `A_HeII` templates exist here** — only the five
  released CRRfast responses.
- **The 5 GHz grid is not PIXIE.** It was retained for controlled comparability and is
  not the nominal ≈14.4 GHz synthesized channel width.
- **The ripple maxima are not survivors.** They are post-selected over 1152
  period/phase combinations per parameter.
- Everything is **linearized, one-error-at-a-time**, with no time-ordered data, no
  scanning strategy, no `1/f`, no sidelobe or zodiacal residual amplitudes, and no
  FSD-specific relative gain, bandpass, beam or offset error.

### What would revive each rejected branch

| Rejected claim | Revival condition |
|---|---|
| Annual channel as a booster | a time-ordered systematics model giving the annual channel ≥12.42× smaller post-marginalization effective amplitude noise, without fitting away CRR structure |
| Kinematic dipole superiority | a realistic covariance delivering the 4.8–13× post-marginalization advantage in 20–600 GHz |
| FSD variance advantage | a calibrator-null instrument with many CRR-overlapping coherent residual modes well above white noise |
| FSD tenfold bias rejection | a concrete optical/detector design whose *own* preregistered error basis keeps `R >= 10` throughout, including FSD-specific errors |

---

## 9. Reproduction, file map, and primary sources

### 9.1 File map

| File | Round | Contents |
|---|---|---|
| [`annual_crr_fisher.py`](annual_crr_fisher.py) | 1 | Fisher/projection code for the three symmetry channels |
| [`results.json`](results.json) | 1 | annual/solar/monopole ratios, both bands, four nuisance cases, overfit crossover |
| [`DEATH_CERTIFICATE.md`](DEATH_CERTIFICATE.md) | 1 | conditional rejection of the annual channel |
| [`solar_crr_parameter_fisher.py`](solar_crr_parameter_fisher.py) | 2–3 | five-parameter solar-dipole versus monopole Fisher calculation |
| [`solar_parameter_results.json`](solar_parameter_results.json) | 2–3 | three bands × four cases × five parameters |
| [`SOLAR_DIPOLE_SURVIVAL.md`](SOLAR_DIPOLE_SURVIVAL.md) | 2–3 | dipole-vs-monopole verdict and survival window |
| [`differential_spectroscopy_survival.py`](differential_spectroscopy_survival.py) | 4 | exact same-data FSD ceiling and optimistic hardware-FSD scans |
| [`differential_survival_results.json`](differential_survival_results.json) | 4 | mode counts, endpoint values, and threshold scans |
| [`DIFFERENTIAL_SPECTROSCOPY_AUDIT.md`](DIFFERENTIAL_SPECTROSCOPY_AUDIT.md) | 4 | architecture taxonomy, `Q` ceiling, hardware-FSD scans |
| [`bias_transfer_map.py`](bias_transfer_map.py) | 5 | named-systematic bias transfer and ripple scan |
| [`bias_transfer_results.json`](bias_transfer_results.json) | 5 | 8 named systematics, ripple scan, `sigma_FSD/sigma_mono` |
| [`BIAS_TRANSFER_MAP.md`](BIAS_TRANSFER_MAP.md) | 5 | the qualified `R = 14.00` survivor |
| [`INSTRUMENT_BASIS_PREREGISTRATION.md`](INSTRUMENT_BASIS_PREREGISTRATION.md) | 6 | frozen question, basis, and decision rule |
| [`instrument_basis_audit.py`](instrument_basis_audit.py) | 6 | preregistered PIXIE-like error-basis calculation |
| [`instrument_basis_results.json`](instrument_basis_results.json) | 6 | all 47 template-level results, family and overall summaries |
| [`INSTRUMENT_BASIS_AUDIT.md`](INSTRUMENT_BASIS_AUDIT.md) | 6 | final rejection |
| `test_*.py` | all | 18 tests covering the five calculation stages |
| [`DI_CRR.dat`](DI_CRR.dat) | input | public CosmoSpec standard-spectrum input for round 1 |
| [`CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat`](CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat) | input | public five-response CRRfast Taylor table for rounds 2–6 |

The package includes the required Taylor table and the
[upstream CRRfast notes](CRRfast_reference/CRRfast-main/README.md).
All five scripts read the packaged tables directly.

### 9.2 Reproduction and checksums

Run `python -B -X utf8 verify_package.py` from the extracted directory after
[installing dependencies](REPRODUCIBILITY.md). The verifier compares the files
with [the SHA-256 manifest](MANIFEST_SHA256.txt) and uses temporary outputs
to preserve the reference records. The guide also lists individual commands
for saving a separate set of results.

### 9.3 Numerical discrepancies between reports and records

Where a Markdown report and a JSON record disagree, **the JSON is authoritative**.

1. `SOLAR_DIPOLE_SURVIVAL.md` states the survival window as "about 5–13". The JSON
   floor is **4.7968** (`omega_b`, 20–100 GHz) and the ceiling **13.3734** (`N_eff`,
   20–100 GHz). "5–13" is a rounded restatement.
2. `DEATH_CERTIFICATE.md`'s table omits the `annual_favored_12_vs_3` case, which is
   present in `results.json`; it is restored in §3.2 above.
3. The idealized-slope `R` differs beyond 12 significant digits between
   `bias_transfer_results.json` (14.004544824908427) and
   `instrument_basis_results.json` (14.00454482490506) — floating-point path
   differences, not a change of result. Both are quoted as 14.0045.
4. `BIAS_TRANSFER_MAP.md` reports the statistical penalty as "below 5.8%"; the
   maximum rounds to 5.7701% (`Y_p`).

### 9.4 Primary sources

Please cite the sources of the two input tables alongside this software.

- The `DI_CRR.dat` header credits the CosmoSpec calculation by
  [Chluba & Ali-Haïmoud (2016)](https://arxiv.org/abs/1510.03877)
  and [Chluba (2016)](https://arxiv.org/abs/1603.02496).
- The CRRfast Taylor table is described by
  [Lucca et al. (2023)](https://arxiv.org/abs/2306.08085).
  Its [upstream README](CRRfast_reference/CRRfast-main/README.md)
  requests citation of both the CRRfast and CosmoSpec papers.
- PIXIE device facts used to build the preregistered basis (±5 mK blackbody calibration
  excursion, 4 mm/s mirror phase velocity, ~7 ms detector time constant,
  `W(x) = (1-x^4)^2` apodization): the PIXIE calibration paper,
  <https://arxiv.org/abs/2002.00976>, and the PIXIE systematic-error study,
  <https://arxiv.org/abs/2304.00091>.

---

## 10. Release verification

**Cite v1.0.1** as Riku Tono (2026), *Cosmological recombination radiation: testing annual modulation, the solar dipole and frequency differencing*.
Zenodo. [10.5281/zenodo.25771293](https://doi.org/10.5281/zenodo.25771293).

The [DOI badge for all versions](https://doi.org/10.5281/zenodo.25771193) opens the latest
Zenodo record. The [GitHub release](https://github.com/Riku-Tono/crr/releases/tag/v1.0.1) links to both downloads.

The GitHub and Zenodo ZIPs contain the same 33 files. Their packaging
differs, so compare the extracted files using `MANIFEST_SHA256.txt`.

With CPython 3.14.5, NumPy 2.5.0 and SciPy 1.18.0 on Windows x64, all 18
tests passed. The five regenerated JSON records matched the reference
values exactly after excluding the elapsed time in `results.json`.
The tests cover input dimensions, nuisance projection, differenced covariance,
the idealized gain slope, the preregistered template count and the convergence
of the apodization calculation at 4,097 and 8,193 samples.

The verification checks the fixed calculations against their published
records. Assessing the noise and covariance of a real instrument requires
additional measurements or simulations.
