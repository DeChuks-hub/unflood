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


def test_cache_files_are_written_whole_or_not_at_all(tmp_path, monkeypatch):
    """Runs started in parallel on an empty data folder build the same caches at once."""
    import numpy as np

    from ambaliya import lokoja

    target = tmp_path / "cache.npz"
    lokoja._save_atomic(target, lambda p: np.savez_compressed(p, a=np.arange(3)))
    with np.load(target) as f:
        assert np.array_equal(f["a"], np.arange(3))
    assert list(tmp_path.iterdir()) == [target]  # no temporary file left behind

    def in_use(src, dst):  # Windows refuses to replace a file another run has open
        raise PermissionError

    monkeypatch.setattr(lokoja.os, "replace", in_use)
    lokoja._save_atomic(target, lambda p: np.savez_compressed(p, a=np.zeros(3)))
    with np.load(target) as f:
        assert np.array_equal(f["a"], np.arange(3))  # the first copy is kept
    assert list(tmp_path.iterdir()) == [target]
