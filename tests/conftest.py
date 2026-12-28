"""Shared pytest configuration for the H-wave test suite.

Markers. The ``gpu`` marker is set here on every test of a module that asks for
a CUDA device through ``tests/gpu_requirement.py``, so that ``pytest -m gpu``
selects those modules as a group (see there for the run on a GPU host).

``pytest.ini`` registers the project's markers; the ``slow`` marker's longer
description is added here.
"""

import pytest

from tests.gpu_requirement import MARKER, uses_gpu


@pytest.hookimpl(tryfirst=True)            # before -m deselects
def pytest_collection_modifyitems(items):
    marked = {}
    for item in items:
        path = str(item.path)
        if path not in marked:
            marked[path] = uses_gpu(path)
        if marked[path]:
            item.add_marker(MARKER)


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "slow: long-running test, skipped by default. Select with "
        "`pytest -m slow`. Currently used by "
        "tests/test_tsweep_e2e.py and tests/test_eliashberg_dynamic.py. "
        "tests/test_bond_onari_milestone.py::TestBondOnariMilestone::"
        "test_grid_convergence_16_to_32 (which regenerates the uncommitted "
        "L=32 FLEX green fixtures) is a separate, unittest-only case: it does "
        "NOT carry this marker (that module is unittest-discoverable, so "
        "pytest markers do not gate it under `python -m unittest`) and is "
        "opted into solely via HWAVE_RUN_SLOW_FIXTURES=1, e.g.:\n"
        "    HWAVE_RUN_SLOW_FIXTURES=1 python -m unittest "
        "tests.test_bond_onari_milestone.TestBondOnariMilestone."
        "test_grid_convergence_16_to_32")
