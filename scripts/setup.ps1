# Creates the project's virtual environment, installs ambaliya with its dev tools, and runs the tests.
# Run from the repository root:
#   powershell -ExecutionPolicy Bypass -File scripts\setup.ps1
# It downloads packages from PyPI (about 80 MB for the dev set), so get the user's OK first.
$ErrorActionPreference = "Stop"
Set-Location (Split-Path -Parent $PSScriptRoot)

if (-not (Test-Path ".venv")) {
    python -m venv .venv
}
& .\.venv\Scripts\python.exe -m pip install --upgrade pip
& .\.venv\Scripts\python.exe -m pip install -e ".[dev]"
& .\.venv\Scripts\python.exe -m pytest
