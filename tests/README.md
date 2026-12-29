# Tests of H-wave

This is the current guide to running the tests. Results of earlier runs are
kept apart, in [TEST_SUMMARY.md](../TEST_SUMMARY.md).

The suite covers every solver (UHFr, UHFk, RPA, FLEX and the Eliashberg
solver `hwave_sc`), the temperature sweep, the readers and writers, and
`hwave.results`. The solver tests compare with stored reference data, with
closed forms or with exact diagonalization.

## Setup

Run everything from the top directory of the repository; many tests use
relative paths. Python 3.10 or later is needed.

```bash
python3 -m pip install -e ".[ir,export,plot]" pytest pytest-cov
```

`pytest-cov` is needed only for a coverage report. The extras are optional.
Without `ir` the tests of the IR basis skip, without
`export` or `plot` those of the NetCDF export or of the plots. In a second
checkout or a git worktree, put `PYTHONPATH=src` in front of the commands, or
the tests import the installed copy instead of the files next to them. A
subprocess started by a test in another directory needs an absolute path:
`PYTHONPATH=$PWD/src`.

## Normal tests

```bash
pytest tests/                                             # whole suite
pytest tests/test_uhf.py -v                               # one file
pytest tests/test_uhf.py::TestUHFk::test_CoulombIntra -v  # one test
pytest tests/ -rs                                         # with the reason of every skip
```

This is what CI runs on Python 3.10, 3.11 and 3.12, and once more with
NumPy 1.26. It takes roughly ten minutes on a laptop. Tests written with
`unittest` also run with
`python -m unittest discover -s tests -t . -p "test_uhf*.py"`; some modules
use pytest features, so the whole suite is run with pytest.

`python run_tests.py --unit` runs only the 58 short tests of `tests/unit`. They
check basic functions, not the numerical results of the solvers. With `--pytest`,
`--integration` leaves out `tests/unit`; without it, `unittest` runs all of `tests/`.

## Tests that are skipped by default

A skipped test has checked nothing. Report skips separately from passes,
with the reason that `-rs` prints.

| Kind | How to run it | Reason of the skip | In CI |
|---|---|---|---|
| Long tests, mostly exact diagonalization | `HWAVE_FULL_TESTS=1` | the variable is not set | job `test-full-shard` |
| Comparison with an earlier revision | a checkout and a variable, see below | no checkout named | mostly, see below |
| GPU | a CUDA device and CuPy | no device | never |
| Slow fixtures (minutes to hours) | `HWAVE_RUN_SLOW_FIXTURES=1` | the variable is not set | never |
| Optional packages | install the extras | the package is missing | yes |

A few tests also skip because of the file system (for example one that does
not distinguish upper and lower case) or because a tool such as `uv` is
missing or offline.

### Long tests

```bash
HWAVE_FULL_TESTS=1 pytest tests/
```

The tests concerned are listed in `tests/heavy_tests.py`; CI runs exactly
these, divided over the three `test-full-shard` jobs by `tests/heavy_shards.py`;
the job `test-full` only reports whether all of them passed. A new test that
takes about 5 s or more by itself is registered in the first file, and its
module in the second.

### Comparison with an earlier revision

These tests run the same input with this tree and with a fixed earlier
revision. Each needs a clean checkout of that revision. The revision is a
constant in the test module, so read it from there:

```bash
rev=$(python -c 'from tests.test_so_onsite_reference import SO_REFERENCE_COMMIT as c; print(c)')
git worktree add --detach /path/to/reference "$rev"
HWAVE_SO_REFERENCE_CHECKOUT=/path/to/reference HWAVE_REQUIRE_SO_REFERENCE=1 \
    pytest tests/test_so_onsite_reference.py -v
```

| Constant | Checkout variable | Makes a missing checkout a failure | In CI |
|---|---|---|---|
| `test_flex_second_order_compat.DEVELOP_COMMIT` | `HWAVE_DEVELOP_CHECKOUT` | `HWAVE_REQUIRE_DEVELOP_COMPARISON` | yes |
| `test_eliashberg_bond_entry.BOND_REFERENCE_COMMIT` | `HWAVE_DEVELOP_CHECKOUT_BOND` | `HWAVE_REQUIRE_DEVELOP_COMPARISON_BOND` | yes |
| `test_so_onsite_reference.SO_REFERENCE_COMMIT` | `HWAVE_SO_REFERENCE_CHECKOUT` | `HWAVE_REQUIRE_SO_REFERENCE` | yes |
| `test_so_onsite_reference.SO_STATIC_BOND_COMMIT` | `HWAVE_SO_STATIC_BOND_CHECKOUT` | `HWAVE_REQUIRE_SO_STATIC_BOND` | yes |
| `test_so_bond_flex_reference.SO_BOND_REFERENCE_COMMIT` | `HWAVE_SO_BOND_REFERENCE_CHECKOUT` | `HWAVE_REQUIRE_SO_BOND_REFERENCE` | no |

Run them before a change to the FLEX or the Eliashberg output. If CI cannot
fetch a revision it prints a warning and the comparison skips, so look for
that warning in the log of a release candidate.

### GPU tests

```bash
HWAVE_REQUIRE_GPU=1 pytest -m gpu
```

`-m gpu` selects the modules that contain a test on a real CUDA device. With
the variable, a missing or unusable device is a failure instead of a skip. CI
has no GPU: run this on a GPU host before merging a change to a solver with a
GPU path, and record the host, the CuPy version and the result.

### Slow fixtures

`tests/test_bond_onari_milestone.py` and `tests/test_flex_bond_onari_trend.py`
regenerate large Green functions with `HWAVE_RUN_SLOW_FIXTURES=1`: minutes for
the first, hours for the second. The text at
the head of each file explains what is compared.

## Adding a test

- One regression test per defect; check that it fails without the fix.
- Compare numbers with a tolerance, and state where the reference value comes
  from.
- Write files only in a temporary directory. The working tree must be clean
  after a run.
