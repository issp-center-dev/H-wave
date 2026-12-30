# Records of test runs

Results of earlier runs. They describe the revision named in the entry, not
the current one. How to run the tests is in [tests/README.md](tests/README.md).

## Review before 2.0.0 (30 December 2026)

Revision `0fb205870c99b02fabf839741e854ca5e6d996f8`, Python 3.12.16, NumPy
2.6.0, SciPy 1.18.1, sparse-ir 2.1.9, pylibsparseir 0.16.1. Source:
[issue #477](https://github.com/issp-center-dev/H-wave/issues/477).

| Result | Tests |
|---|---|
| Passed, whole suite | 8332 |
| Passed, comparisons run separately | 16 |
| Failed | 0 |
| Skipped | 224 |

Of the skipped tests, 208 were not run in that review: 103 need a GPU, 100
are the long tests of the `test-full` job, 3 need network access for `uv`, 1
needs a large fixture and 1 another file system. The other 16 are the
comparisons in the second line.

## Unit tests of `tests/unit` (October 2025)

The first set of unit tests had 58 tests, all of which passed. Earlier versions
of this page gave this as the total of the test suite; it is only this
directory. The tests check basic functions with small arrays, temporary files
and mocks. They do not measure how much of the solvers is covered.

| File | Tests | Subject |
|---|---|---|
| `test_basic.py` | 13 | imports, array operations, temporary files |
| `test_dos.py` | 12 | density of states |
| `test_qlms.py` | 15 | the entry of `hwave`, parameters |
| `test_qlmsio.py` | 8 | input readers |
| `test_solver.py` | 10 | the solver base class |

[TEST_DETAILS.md](TEST_DETAILS.md) lists them one by one.
