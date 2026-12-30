# FSD bias-transfer map: one qualified survivor

The [subsequent instrument audit](INSTRUMENT_BASIS_AUDIT.md) tested the gain-slope result against a fixed set of 47 templates.

## Verdict

Under the fixed 20--600 GHz, 5 GHz-bin Fisher model, postprocessed adjacent-channel differencing keeps the calculated statistical penalty below 5.8% and produces **one non-tuned named systematic/parameter pair with more than tenfold bias reduction**:

- systematic: frequency-dependent CMB gain slope;
- parameter: `omega_cdm`;
- statistical error penalty: `sigma_FSD / sigma_mono = 1.0145` (1.45%);
- signed bias per 1 ppm slope: `+0.548 sigma` (monopole) versus `-0.0392 sigma` (FSD);
- standardized bias-reduction factor: `R = 14.00`;
- slope giving a 0.1-sigma bias: `0.182 ppm` (monopole) versus `2.55 ppm` (FSD).

Thus the requested conjunction exists in this model: **at most 5.8% sensitivity loss plus at least one tenfold systematic-bias improvement**.

## What did not survive

The other named templates did not reach `R = 10`. Their largest reductions were 1.25 for common CMB gain, 1.10 for a 4.5 K thermal-temperature residual, 1.46 for a CMB band-center shift, and about 1.02 for CRR-proportional gain or band-center errors. A frequency-independent offset is annihilated algebraically, but its monopole projection was below the predeclared materiality threshold at the stated 1 Jy/sr unit, so it was not counted as a success.

## Ripple scan

The period/phase scan also found large cancellation points for `omega_b` and `Y_p`. These are existence proofs, not yet design wins: each maximum was selected after scanning 48 periods and 24 phases separately for every parameter. A hardware claim would require fixing the admissible ripple family and its prior before examining the parameter bias, then reporting worst-case or prior-averaged transfer rather than a post-selected maximum.

## Scope and limits

This is a linearized Fisher calculation using the public [CRRfast Taylor table](../data/CRRfast/table_Taylor_coeff_1.dat), ten foreground nuisance modes, and exact covariance propagation through adjacent-channel differencing. The FSD data are constructed from the same monopole channels, so the result demonstrates a robustness projection against a particular spectral error shape; it is not an independent replication channel and it is not a measured instrument error budget.

The next falsification step is narrow: replace the idealized logarithmic gain-slope template with a preregistered gain/bandpass error basis from one concrete spectrometer design. The survivor remains alive only if the tenfold reduction persists over that basis without tuning the error shape to `omega_cdm`.

## Reproduction

[Calculation](../analysis/bias_transfer_map.py) · [Reference results](../results/bias_transfer_results.json) · [Tests](../tests/test_bias_transfer_map.py)

Follow the [reproduction guide](../REPRODUCIBILITY.md) to set up the environment.
Run both commands from the repository root.

```sh
python -m analysis.bias_transfer_map
python -m unittest -v
```

The run covers 116 channels, eight named systematic templates, and 1,152 ripple period/phase combinations. All 11 tests available at this stage passed. The final suite contains 18 tests.
