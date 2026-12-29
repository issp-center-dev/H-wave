# Unit tests in `tests/unit`

This is the list of the 58 tests in `tests/unit` only, a small part of the
suite. The guide to all tests is [tests/README.md](tests/README.md).

## List of the tests

| Test File | Test Class | Test Method | Description | Category |
|---|---|---|---|---|
| **test_basic.py** | TestBasicImports | test_numpy_import | NumPy library import and basic operations | Import |
| | | test_scipy_import | SciPy library import and eigenvalue calculations | Import |
| | | test_requests_import | Requests library import and CaseInsensitiveDict | Import |
| | | test_tomli_import | TOML library import and parsing functionality | Import |
| | TestBasicNumericalOperations | test_matrix_operations | Matrix operations (multiplication, addition) | Numerical |
| | | test_complex_operations | Complex number operations and Hermitian properties | Numerical |
| | | test_eigenvalue_calculations | Eigenvalue calculations and normalization | Numerical |
| | | test_dos_calculation | DOS calculations (Gaussian broadening) | Numerical |
| | TestBasicFileOperations | test_toml_file_creation | TOML file creation and reading | File Processing |
| | | test_def_file_creation | DEF file creation and reading | File Processing |
| | TestBasicErrorHandling | test_invalid_array_operations | Handling of invalid array operations | Error Handling |
| | | test_invalid_eigenvalue_calculation | Handling of invalid eigenvalue calculations | Error Handling |
| | | test_invalid_dos_parameters | Handling of invalid DOS parameters | Error Handling |
| **test_dos.py** | TestDOSModule | test_dos_calculation_basic | Basic DOS calculations | DOS Basic |
| | | test_dos_normalization | DOS normalization verification | DOS Basic |
| | | test_energy_range | Energy range processing | DOS Basic |
| | | test_sigma_parameter | Sigma parameter effects | DOS Basic |
| | TestDOSNumericalStability | test_extreme_eigenvalues | Handling of extreme eigenvalues | Numerical Stability |
| | | test_identical_eigenvalues | Handling of degenerate eigenvalues | Numerical Stability |
| | | test_very_small_sigma | Handling of very small sigma values | Numerical Stability |
| | TestDOSIntegration | test_eigenvalue_input_format | Eigenvalue input format compatibility | Integration |
| | | test_output_format | DOS output format verification | Integration |
| | TestDOSErrorHandling | test_empty_eigenvalues | Handling of empty eigenvalue lists | Error Handling |
| | | test_negative_sigma | Handling of negative sigma values | Error Handling |
| | | test_invalid_energy_range | Handling of invalid energy ranges | Error Handling |
| **test_qlms.py** | TestQLMSMain | test_main_with_valid_input | Main function execution | Main Function |
| | | test_run_with_valid_dict | Execution with valid dictionary | Main Function |
| | | test_run_with_invalid_solver | Invalid solver type handling | Main Function |
| | | test_run_with_missing_parameters | Missing parameter handling | Main Function |
| | TestQLMSParameterValidation | test_valid_solver_types | Valid solver type verification | Parameter Validation |
| | | test_parameter_types | Parameter type verification | Parameter Validation |
| | | test_parameter_ranges | Parameter range verification | Parameter Validation |
| | TestQLMSNumericalOperations | test_matrix_operations | Matrix operation verification | Numerical |
| | | test_complex_operations | Complex number operation verification | Numerical |
| | | test_eigenvalue_calculations | Eigenvalue calculation verification | Numerical |
| | TestQLMSFileHandling | test_toml_file_reading | TOML file reading | File Processing |
| | | test_def_file_reading | DEF file reading | File Processing |
| | TestQLMSErrorHandling | test_invalid_input_types | Invalid input type handling | Error Handling |
| | | test_missing_required_keys | Missing required key handling | Error Handling |
| | | test_invalid_parameter_values | Invalid parameter value handling | Error Handling |
| **test_qlmsio.py** | TestQLMSInput | test_valid_namelist | Valid namelist verification | I/O Processing |
| | | test_initialization_with_empty_file_list | Empty file list initialization | I/O Processing |
| | | test_initialization_with_nonexistent_files | Non-existent file handling | I/O Processing |
| | | test_initialization_with_mock_files | Mock file initialization | I/O Processing |
| | | test_get_param_method | Parameter retrieval method | I/O Processing |
| | TestQLMSkInput | test_initialization_with_mock_files | Mock file initialization | I/O Processing |
| | TestUtilityFunctions | test_numpy_import | NumPy import verification | Utility |
| | | test_requests_import | Requests import verification | Utility |
| **test_solver.py** | TestSolverBase | test_initialization | Basic initialization | Solver Basic |
| | | test_initialization_with_defaults | Default parameter initialization | Solver Basic |
| | | test_parameter_validation | Parameter validation | Solver Basic |
| | | test_hamiltonian_parameters | Hamiltonian parameter processing | Solver Basic |
| | TestSolverErrorHandling | test_invalid_parameters | Invalid parameter handling | Error Handling |
| | | test_missing_required_parameters | Missing required parameter handling | Error Handling |
| | | test_invalid_array_shapes | Invalid array shape handling | Error Handling |
| | TestSolverUtilities | test_numpy_operations | NumPy operation verification | Utility |
| | | test_complex_operations | Complex number operation verification | Utility |
| | | test_eigenvalue_calculations | Eigenvalue calculation verification | Utility |
