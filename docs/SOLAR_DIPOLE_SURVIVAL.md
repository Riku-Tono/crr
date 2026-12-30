# Solar CRR dipole versus monopole: survival audit

## Short result

The solar CRR dipole does not beat the CRR monopole under equal white noise or
equal smooth-foreground marginalization.  The required effective amplitude
noise advantage is hundreds for total-signal detection and roughly 48--104 for
the five physical CRRfast parameters under equal degree-6 nuisance treatment.

A conditional survival window appears only when the monopole channel is given
much more flexible nuisance freedom than the dipole channel.  With degree 20
for the monopole and degree 1 for the dipole, selected parameters at
20--600 GHz require a factor of about 5--13 rather than tens to hundreds.  This
is a mathematical existence result, not evidence that a real differential
instrument supplies that covariance advantage.

## Why H, He I, and He II amplitudes were not fitted

The public CRRfast release supplies the total reference spectrum and Taylor
responses to `omega_b`, `Y_p`, `T_0`, `omega_cdm`, and `N_eff`.  It does not
provide three independent H, He I, and He II amplitude templates.  Inventing
those templates from frequency windows would ignore overlap and interspecies
photon feedback.  The audit therefore uses the five released physical
responses.

## Fixed setup

- Public CRRfast fiducial table [`table_Taylor_coeff_1.dat`](../data/CRRfast/table_Taylor_coeff_1.dat), 4828 frequencies.
- Parameters jointly fitted as logarithmic responses `p dI/dp`.
- Solar-dipole response `beta_sun [3g - dg/dln(nu)] / sqrt(3)`.
- Equal white noise per effective sample before the stated nuisance projection.
- Full-sky RMS geometry and top-hat frequency bins.
- Three bands: 1--20 GHz at 0.1 GHz, 20--100 GHz at 1 GHz, and 100--600 GHz at
  5 GHz.
- No external priors; all five physical parameters are mutually marginalized.

## Total CRR amplitude

| Band | Solar-dipole / monopole S/N | Dipole amplitude noise advantage needed to tie |
|---|---:|---:|
| 1--20 GHz | 0.00206 | 486 |
| 20--100 GHz | 0.00247 | 404 |
| 100--600 GHz | 0.00336 | 297 |

Thus the generic total-signal claim does not require exactly a factor of 1000,
but it does require an implausibly large factor of several hundred in this
fixed comparison.

## Five-parameter Fisher comparison

Numbers below are the factor by which the dipole channel's effective amplitude
noise must be lower to match the monopole's marginalized parameter error.

### Equal smooth nuisance treatment: degree 6 in both channels

| Band | omega_b | Y_p | T_0 | omega_cdm | N_eff |
|---|---:|---:|---:|---:|---:|
| 1--20 GHz | 52.4 | 51.0 | 60.7 | 47.8 | 51.6 |
| 20--100 GHz | 94.4 | 56.2 | 104.1 | 99.9 | 71.2 |
| 100--600 GHz | 70.5 | 52.9 | 80.2 | 68.8 | 62.2 |

There is no parameter-specific win under symmetric treatment.

### Deliberately dipole-favoured: monopole degree 20, dipole degree 1

| Band | omega_b | Y_p | T_0 | omega_cdm | N_eff |
|---|---:|---:|---:|---:|---:|
| 1--20 GHz | 24.2 | 27.8 | 20.7 | 27.6 | 25.3 |
| 20--100 GHz | 4.80 | 7.96 | 6.36 | 8.76 | 13.4 |
| 100--600 GHz | 5.33 | 7.48 | 4.90 | 6.55 | 9.35 |

This is the only survival window found.  It says that if absolute spectroscopy
loses many more smooth spectral modes than differential dipole spectroscopy,
the kinematic channel can become less hopeless for parameter extraction than
its raw beta suppression suggests.  It still does not win at equal noise.

## Stop condition and resurrection condition

The total-signal superiority claim is rejected.

Parameter-specific kinematic spectroscopy remains conditionally alive only if
a time-ordered instrument and foreground model demonstrates, without fitting
away CRR features, an effective post-marginalization dipole noise advantage of
approximately 5--13 in the 20--600 GHz range.  If a realistic covariance model
does not reach that threshold, the broader kinematic-CRR advantage is rejected.

## Reproduction

[Calculation](../analysis/solar_crr_parameter_fisher.py) · [Reference results](../results/solar_parameter_results.json) · [Tests](../tests/test_solar_crr_parameter_fisher.py)

Follow the [reproduction guide](../REPRODUCIBILITY.md) to set up the environment.
Run both commands from the repository root.

```sh
python -m analysis.solar_crr_parameter_fisher
python -m unittest -v
```
