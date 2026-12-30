# Annual CRR Doppler test under equal white noise

## Verdict

Under equal white-noise exposure, the annual CRR Doppler channel is not a
competitive detector and is too weak to be a useful null test at a
same-band monopole S/N of order 50.  Marginalizing independent smooth spectra
in each symmetry channel does not change that conclusion in the tested model.

This is a conditional result, not a mission forecast.  Reversing this conclusion requires
an explicit instrument model in which the annual channel has much smaller
effective noise after foreground and systematic marginalization.

## Fixed calculation

- Input: the public 6840-row CosmoSpec standard-LCDM CRR spectrum in
  [`DI_CRR.dat`](../data/DI_CRR.dat).
- Doppler spectrum: `D(nu) = 3 S(nu) - dS/dln(nu)`.
- Velocities: `beta_sun = 1.23359e-3`, `beta_earth = 9.93354e-5`.
- Geometry: uniform full-sky/full-year coverage, giving RMS angular factor
  `1/sqrt(3)`.
- Noise: equal white noise per effective sample in each channel.
- Foregrounds: additive smooth Chebyshev spectra and the blackbody temperature
  derivative, with all amplitudes freely marginalized.
- Bands: 10--4990 GHz in 15 GHz bins, and 1--20 GHz in 0.1 GHz bins.

## Results

| Band and nuisance case | annual/monopole S/N | annual/solar-dipole S/N | Same-band monopole S/N needed for annual 1 sigma | Annual S/N if same-band monopole S/N = 48 |
|---|---:|---:|---:|---:|
| 10--4990 GHz, none | 2.94e-4 | 0.0805 | 3402 | 0.014 |
| 10--4990 GHz, equal degree 6 | 5.72e-4 | 0.0805 | 1749 | 0.027 |
| 10--4990 GHz, annual strongly favored 20 vs 1 | 1.28e-3 | 0.119 | 782 | 0.061 |
| 1--20 GHz, none | 1.68e-4 | 0.0805 | 5969 | 0.008 |
| 1--20 GHz, equal degree 6 | 9.93e-4 | 0.0805 | 1008 | 0.048 |
| 1--20 GHz, annual strongly favored 20 vs 1 | 3.14e-3 | 0.178 | 318 | 0.151 |

The `S/N = 48` column is a dimensionless same-band scaling test.  It must not
be identified with a published mission S/N unless that mission has the same
band, binning, coverage, and covariance.

With equal nuisance treatment the annual/solar ratio is exactly the velocity
ratio, 0.08053.  Thus the annual channel needs 12.42 times smaller effective
amplitude noise, or about 154 times more independent white-noise exposure, just
to tie the fixed solar CRR dipole.

Even deliberately favoring the annual channel leaves it below the solar
channel.  In a diagnostic overfit scan, annual degree 3 first beats the solar
channel only after allowing degree 68 smooth freedom in the wide band or
degree 59 in the low-frequency band.  These high-degree fits begin to absorb
the CRR line structure itself and are evidence of the required asymmetry, not
a physical foreground prescription.

## What is measured and what is not

Measured here:

- exact binned template norms for the stated public CRR spectrum;
- exact linear marginalization for the stated nuisance bases;
- the systematics advantage required to overcome the orbital velocity ratio.

Not established here:

- absolute detectability for PIXIE, Voyage 2050, or any other instrument;
- a realistic time-ordered scanning covariance;
- zodiacal, thermal, gain, sidelobe, bandpass, or 1/f residual amplitudes;
- novelty of a joint solar-plus-annual likelihood.

The defensible conclusion is therefore narrow: the annual term fails as a
generic sensitivity booster.  It remains a formally valid consistency
parameter only for an experiment whose time-domain systematics model can
demonstrate the required order-of-magnitude covariance advantage.

## Reproduction

[Calculation](../analysis/annual_crr_fisher.py) · [Reference results](../results/results.json) · [Tests](../tests/test_annual_crr_fisher.py)

Follow the [reproduction guide](../REPRODUCIBILITY.md) to set up the environment.
Run both commands from the repository root.

```sh
python -m analysis.annual_crr_fisher
python -m unittest -v
```
