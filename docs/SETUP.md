# Setup

## What the laptop has (checked 14-15 Nov 2026)

- Windows 11, PowerShell 5.1, Git Bash, git, winget 1.29, Node.js 24 (not used by the project).
- Intel Core 7 150U: 10 cores (2 performance cores with hyper-threading, 8 efficient cores), 12 threads; 16 GB RAM.
- Python 3.13.15 (python.org). The project's `.venv` holds (all installed with the user's OK):
  - 14 Nov, `[dev]`: numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2, pytest 9.2.0, ruff 0.17.5.
  - 15 Nov, build tools: scikit-build-core 1.1.2, pybind11 3.1.0, cmake 4.4.5, ninja 1.13.2 (+ pathspec).
  - 15 Nov, geodata: rasterio 1.5.2 (bundles GDAL 3.12.2), netCDF4 1.7.5.1.post1 (+ affine, attrs, certifi,
    click, cftime).
  - 15 Nov, GloFAS client: cdsapi 0.7.7 (+ ecmwf-datastores-client, multiurl, requests, urllib3, idna,
    charset-normalizer, tqdm, pytz, typing-extensions).
- **C++ compiler:** Visual Studio 2022 Build Tools 17.14 (MSVC 14.44, Windows SDK 10.0.26100.0), installed 14 Nov.
- Free space (15 Nov, after the data downloads): C: about 47 GB, D: about 143 GB.

## Step 1: the Python environment (done; rerun only to rebuild `.venv`)

    powershell -ExecutionPolicy Bypass -File scripts\setup.ps1

then the extras used by the real case:

    .\.venv\Scripts\python -m pip install -e ".[dev,geo]" cdsapi

## Step 2: the C++ core (done 15 Nov)

The project builds with **scikit-build-core** (CMake) and **pybind11**. After any change in `cpp/`, rebuild:

    .\.venv\Scripts\python -m pip install -e . --no-build-isolation

(`--no-build-isolation` reuses the build tools already in `.venv`, so it needs no download and takes ~30 s.)
Check it: `.\.venv\Scripts\ambaliya info` prints the OpenMP version and thread count.

The C++ unit tests run without Python (Git Bash; CMake picks the Visual Studio generator by itself):

    export PATH="$PWD/.venv/Scripts:$PATH"
    cmake -S . -B build/cpp-tests -DAMBALIYA_BUILD_TESTS=ON
    cmake --build build/cpp-tests --config Release
    ctest --test-dir build/cpp-tests -C Release --output-on-failure

Notes:
- MSVC's `/openmp` is OpenMP 2.0: no `reduction(max:)`, so the time step uses per-thread maxima (see `cpp/swe2d.cpp`).
- `/fp:precise` (MSVC) and `-ffp-contract=off` (GCC) keep floating-point operations identical to numpy's, which is
  what lets the tests demand bitwise equality between C++ and Python.
- CI on Linux builds with GCC: two compilers, one answer.

## Step 3: data (done 15 Nov; details and licences in docs/DATA.md)

    .\.venv\Scripts\python scripts\fetch_static_data.py    # DEMs, land cover, surface water (~1.5 GB)
    .\.venv\Scripts\python scripts\fetch_discharge.py      # GEOGloWS daily discharge (~1.3 MB)
    .\.venv\Scripts\python scripts\fetch_sentinel1.py      # Sentinel-1 windows (~340 MB transferred)

Each is safe to rerun: finished files are skipped.

## Accounts the user creates

- **EWDS (GloFAS):** create the free account at ewds.climate.copernicus.eu, accept the CEMS-FLOODS licence on the
  `cems-glofas-historical` page, and write `%USERPROFILE%\.cdsapirc` yourself (url and your personal token; see
  `src/ambaliya/data/glofas.py`). Then run `scripts\fetch_glofas.py`.
- Later, optionally: Kaggle or Colab for a free GPU in January.

## Running the Lokoja case

    .\.venv\Scripts\python scripts\lokoja_run.py --dx 360                 # one season, ~6 min
    .\.venv\Scripts\python scripts\lokoja_run.py --dx 90 --name final_90m # overnight; rerun to resume

A run that stops (sleep, crash) resumes from its last checkpoint when the same command is run again.
