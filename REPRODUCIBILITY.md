# Reproduce the five CRR calculations

Open a terminal in the directory containing [`verify_package.py`](verify_package.py)
and [`requirements.txt`](requirements.txt). Both spectral tables are included.
Only dependency installation needs internet access.

The verification command works in a checkout of `main` and in either v1.0.1
archive. For individual calculations, follow the guide bundled with your copy.
The release ZIPs use the [original file layout](https://github.com/Riku-Tono/crr/tree/v1.0.1).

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

The verifier checks the [SHA-256 manifest](MANIFEST_SHA256.txt), runs all
[18 tests](tests/) and executes each calculation in a new Python process.
It writes the outputs to a temporary directory and compares the parsed JSON
with the [published records](results/).

The records retain their original v1.0.1 paths. For comparison, the verifier
normalizes directory separators and translates the archived `input` and
`preregistration` paths to their locations under `data/` and `docs/`.
It ignores only the elapsed time (`runtime_seconds` in `results.json`).
**All numerical results must match exactly.**

A successful run reports 18 passing tests followed by these lines.

```text
MATCH: results.json
MATCH: solar_parameter_results.json
MATCH: differential_survival_results.json
MATCH: bias_transfer_results.json
MATCH: instrument_basis_results.json
PACKAGE VERIFICATION: PASS
```

A SHA-256 mismatch means a file differs from the copy listed in the manifest.
Use a fresh checkout or extraction with its own manifest. The manifest lists
all other tracked files, including dotfiles, by relative path. Numerical differences
can arise from another CPU, math library or Python environment even if the
tests pass. If you see `MISMATCH`, compare the outputs using the commands below
and report the platform and dependency versions along with the differing fields.

## Run individual analyses

Run these commands from the repository root using the Python interpreter
from the environment above in place of `python`.
The `rerun` directory keeps new outputs separate from the reference records.

```sh
python -m unittest -v
python -c "from pathlib import Path; Path('rerun').mkdir(exist_ok=True)"
python -m analysis.annual_crr_fisher --output rerun/results.json
python -m analysis.solar_crr_parameter_fisher --output rerun/solar_parameter_results.json
python -m analysis.differential_spectroscopy_survival --output rerun/differential_survival_results.json
python -m analysis.bias_transfer_map --output rerun/bias_transfer_results.json
python -m analysis.instrument_basis_audit --output rerun/instrument_basis_results.json
```

## Inputs and interpretation

- [`data/DI_CRR.dat`](data/DI_CRR.dat) gives the CosmoSpec reference spectrum for the annual test.
- [`data/CRRfast/table_Taylor_coeff_1.dat`](data/CRRfast/table_Taylor_coeff_1.dat) supplies
  the reference spectrum and five parameter responses used in the other four
  calculations. See the [upstream notes](data/CRRfast/README.md)
  for the requested citations.

See the [analysis and references](docs/ANALYSIS.md) for the assumptions behind each
test. Reproducing these calculations checks the implementation and saved
results. Establishing an observational detection or instrument performance
would require independent evidence.
