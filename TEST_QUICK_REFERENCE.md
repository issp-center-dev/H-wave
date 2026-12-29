# Test commands

The guide is [tests/README.md](tests/README.md); it also explains the tests
that are skipped by default. Run the commands from the top directory.

| Purpose | Command |
|---|---|
| Whole suite | `pytest tests/` |
| Whole suite with the long tests | `HWAVE_FULL_TESTS=1 pytest tests/` |
| Reason of every skip | `pytest tests/ -rs` |
| One file | `pytest tests/test_uhf.py -v` |
| One test | `pytest tests/test_uhf.py::TestUHFk::test_CoulombIntra -v` |
| Tests on a GPU | `HWAVE_REQUIRE_GPU=1 pytest -m gpu` |
| The 58 short tests of `tests/unit` | `python run_tests.py --unit` |
| Coverage | `pytest tests/ --cov=src/hwave --cov-report=term-missing` |
