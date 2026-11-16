"""pytest options.

``--kernels=mine`` runs every test with the learner's kernels from exercises/my_kernels.py
plugged into the solvers instead of the reference ones in src/ambaliya/kernels.py.
"""

from __future__ import annotations

import importlib.util
import os
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
KERNELS = ("hydrostatic_reconstruction", "hll_flux", "cfl_time_step")


def pytest_addoption(parser):
    parser.addoption(
        "--kernels",
        default="reference",
        choices=["reference", "mine"],
        help="run the solvers with the reference kernels or exercises/my_kernels.py",
    )


def load_my_kernels():
    # AMBALIYA_MY_KERNELS points at another file (used to test this harness itself).
    path = Path(os.environ.get("AMBALIYA_MY_KERNELS", ROOT / "exercises" / "my_kernels.py"))
    spec = importlib.util.spec_from_file_location("my_kernels", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(autouse=True, scope="session")
def _swap_kernels(request):
    if request.config.getoption("--kernels") != "mine":
        yield
        return
    import ambaliya.kernels
    import ambaliya.solver1d
    import ambaliya.solver2d

    mine = load_my_kernels()
    saved = []
    for module in (ambaliya.kernels, ambaliya.solver1d, ambaliya.solver2d):
        for name in KERNELS:
            if hasattr(module, name):
                saved.append((module, name, getattr(module, name)))
                setattr(module, name, getattr(mine, name))
    yield
    for module, name, fn in saved:
        setattr(module, name, fn)


def pytest_collection_modifyitems(config, items):
    if config.getoption("--kernels") != "mine":
        return
    skip = pytest.mark.skip(reason="bitwise C++ comparison assumes the reference kernels")
    for item in items:
        if "test_core.py" in str(item.fspath):
            item.add_marker(skip)
