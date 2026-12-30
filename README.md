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

## Explore the six rounds

The [full analysis](docs/ANALYSIS.md) traces each question from its assumptions
to the numerical results. The [file map](docs/ANALYSIS.md#91-file-map) describes
the contents of each record.

| Round | Report | Calculation | Reference results |
|---|---|---|---|
| 1 | [Annual modulation](docs/DEATH_CERTIFICATE.md) | [Python](analysis/annual_crr_fisher.py) | [JSON](results/results.json) |
| 2–3 | [Solar dipole versus monopole](docs/SOLAR_DIPOLE_SURVIVAL.md) | [Python](analysis/solar_crr_parameter_fisher.py) | [JSON](results/solar_parameter_results.json) |
| 4 | [Frequency differencing](docs/DIFFERENTIAL_SPECTROSCOPY_AUDIT.md) | [Python](analysis/differential_spectroscopy_survival.py) | [JSON](results/differential_survival_results.json) |
| 5 | [Systematic bias](docs/BIAS_TRANSFER_MAP.md) | [Python](analysis/bias_transfer_map.py) | [JSON](results/bias_transfer_results.json) |
| 6 | [Instrument audit](docs/INSTRUMENT_BASIS_AUDIT.md) and [preregistration](docs/INSTRUMENT_BASIS_PREREGISTRATION.md) | [Python](analysis/instrument_basis_audit.py) | [JSON](results/instrument_basis_results.json) |

The [input tables](data/) come from CosmoSpec and CRRfast. Please cite the
[original sources](docs/ANALYSIS.md#94-primary-sources) alongside this software.

## Reproduce the results

From the root of this repository or an extracted v1.0.1 archive, run these
commands in a clean Python environment.

```sh
python -m pip install -r requirements.txt
python -B -X utf8 verify_package.py
```

The [verifier](verify_package.py) checks the file hashes, runs [18 tests](tests/)
and compares **five** fresh calculations with the saved JSON records. A successful run ends with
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

## Citation and release verification

**Cite v1.0.1** as Riku Tono (2026), *Cosmological recombination radiation: testing annual modulation, the solar dipole and frequency differencing*.
Zenodo. [10.5281/zenodo.25771293](https://doi.org/10.5281/zenodo.25771293).

The [DOI badge for all versions](https://doi.org/10.5281/zenodo.25771193) opens the latest
Zenodo record. The [GitHub release](https://github.com/Riku-Tono/crr/releases/tag/v1.0.1) links to both downloads.

The two v1.0.1 ZIPs contain the same 33 files. Compare them using the
`MANIFEST_SHA256.txt` inside each archive. The `main` branch groups files by
purpose and has its [own manifest](MANIFEST_SHA256.txt). The input tables and
reference JSON records match v1.0.1 byte for byte.

With CPython 3.14.5, NumPy 2.5.0 and SciPy 1.18.0 on Windows x64, all 18
tests passed. The five regenerated JSON records matched the reference
values exactly after excluding the elapsed time in `results.json`.
The tests cover input dimensions, nuisance projection, differenced covariance,
the idealized gain slope, the preregistered template count and the convergence
of the apodization calculation at 4,097 and 8,193 samples.

The verification checks the fixed calculations against their published
records. Assessing the noise and covariance of a real instrument requires
additional measurements or simulations.
