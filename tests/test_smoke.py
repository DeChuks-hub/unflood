from pathlib import Path

import ambaliya
from ambaliya import paths


def test_package_has_a_version():
    assert ambaliya.__version__


def test_data_dir_defaults_to_d_drive(monkeypatch):
    monkeypatch.delenv("AMBALIYA_DATA", raising=False)
    assert paths.data_dir() == Path(r"D:\ambaliya-data")


def test_data_dir_can_be_overridden(monkeypatch, tmp_path):
    monkeypatch.setenv("AMBALIYA_DATA", str(tmp_path))
    assert paths.data_dir() == tmp_path
    assert paths.runs_dir() == tmp_path / "runs"
