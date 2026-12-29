# Reproduce the five CRR calculations

Extract the GitHub release ZIP or the Zenodo archive once. Open a terminal in
the directory that contains `verify_package.py` and `requirements.txt`. The two
spectral tables are included. Only dependency installation needs internet access.

## Reference environment

The five reference records were reproduced on **Windows x64** using CPython
**3.14.5**, NumPy **2.5.0** and SciPy **1.18.0**. Use a clean environment.
These commands assume that `python` starts the intended Python interpreter.

### Windows PowerShell

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B -X utf8 verify_package.py
```

### Linux and macOS

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B -X utf8 verify_package.py
```

The Unix commands are provided for convenience. The exact numerical comparison
was tested on the Windows environment above.

## What a pass means

`verify_package.py` checks the files listed in `MANIFEST_SHA256.txt`, runs all
18 tests and executes each calculation in a new Python process. It writes
generated files to a temporary directory and compares the parsed JSON with the
published records. It normalizes directory separators in `input` and removes
only the elapsed time (`runtime_seconds` in `results.json`). **All numerical
results must match exactly.** The original records stay in place.

A successful run reports 18 passing tests followed by these lines.

```text
MATCH: results.json
MATCH: solar_parameter_results.json
MATCH: differential_survival_results.json
MATCH: bias_transfer_results.json
MATCH: instrument_basis_results.json
PACKAGE VERIFICATION: PASS
```

A SHA-256 mismatch means a file differs from the release. Start from a fresh
extraction. The manifest lists all other release files, including dotfiles,
and uses relative paths. It does not include itself. Numerical differences
can arise from another CPU, math library or Python environment even if the
tests pass. If you see `MISMATCH`, compare the outputs using the commands below
and report the platform and dependency versions along with the differing fields.

## Run individual analyses

Use the Python interpreter from the environment above in place of `python`.
The `rerun` directory keeps new outputs separate from the reference records.

```sh
python -m unittest -v
python -c "from pathlib import Path; Path('rerun').mkdir(exist_ok=True)"
python annual_crr_fisher.py --output rerun/results.json
python solar_crr_parameter_fisher.py --output rerun/solar_parameter_results.json
python differential_spectroscopy_survival.py --output rerun/differential_survival_results.json
python bias_transfer_map.py --output rerun/bias_transfer_results.json
python instrument_basis_audit.py --output rerun/instrument_basis_results.json
```

## Inputs and interpretation

- `DI_CRR.dat` gives the CosmoSpec reference spectrum for the annual test.
- `CRRfast_reference/CRRfast-main/CRRfast/table_Taylor_coeff_1.dat` supplies
  the reference spectrum and five parameter responses used in the other four
  calculations. See the [upstream notes](CRRfast_reference/CRRfast-main/README.md)
  for the requested citations.

See the [analysis and references](README.md) for the assumptions behind each
test. Reproducing these calculations checks the implementation and saved
results. Establishing an observational detection or instrument performance
would require independent evidence.
