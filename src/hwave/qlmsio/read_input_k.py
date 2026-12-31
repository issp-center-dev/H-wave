"""Input file reader for k-space calculations.

This module provides functionality to read and parse input files for k-space 
calculations in QLMS. It handles geometry, transfer integrals, and various 
interaction terms.

Classes
-------
QLMSkInput
    Reads and parses input files for k-space calculations.
"""

import logging
import numpy as np
import sys
import os
import re
from requests.structures import CaseInsensitiveDict
from . import wan90
from . import keys

logger = logging.getLogger("qlms").getChild("read_input")

#: Two rows of an ``initial_uhf`` file that give the same Green-function
#: element must agree to this absolute tolerance on the complex value
#: (``abs(v1 - v2) <= 1e-10``); equal rows are accepted, others refused.
#: Used for repeated ``(i, s, j, t)`` rows here and for distinct rows that
#: map to the same element in ``UHFk._initial_green_uhf``.
DUPLICATE_ROW_TOL = 1.0e-10


class QLMSkInput():
    """Input file reader for k-space calculations.
    
    Parameters
    ----------
    info_inputfile : dict
        Dictionary containing input file information with keys:
        - path_to_input : str
            Path to input file directory
        - interaction : dict
            Dictionary specifying interaction files
        - initial : str, optional
            Filename for initial Green's function in k-space (NPZ format)
        - initial_uhf : str, optional
            Filename for initial Green's function in real space
        - geometry_uhf : str, optional
            Filename for geometry in real space
        - onebodyg_uhf : str, optional
            Filename for one-body Green's function indices
    solver_type : str, optional
        Type of solver to use (default: "UHFk")
        
    Attributes
    ----------
    valid_namelist : list
        List of valid input file section names
    ham_param : CaseInsensitiveDict
        Dictionary storing Hamiltonian parameters
    green : CaseInsensitiveDict
        Dictionary storing Green's function data
        
    Methods
    -------
    get_param(key)
        Get parameters by key
    _read_data(file_name, value_type)
        Read data from file into dictionary
    _read_green(file_name) 
        Read Green's function indices from file
    """

    valid_namelist = [s.lower() for s in keys.KSPACE_KEYS]

    def __init__(self, info_inputfile, solver_type="UHFk"):
        logger.debug(">>> QLMSkInput init")

        # [file.input]
        #   path_to_input
        #   initial
        # [file.input.interaction]
        #   path_to_input
        #   Geometry
        #   Transfer
        #   (and other interaction terms)

        self.ham_param = CaseInsensitiveDict()
        # provenance of every interaction table, keyed by the LOWER-CASED
        # file key: the path it was read from and the orbital count its
        # header (line 2) declares (None when that line is not a positive
        # integer). read_w90 drops the header, so a solver
        # that must check a table against the declared dimension (the
        # spin-orbital Extern check, issue #88) reads it from here.
        self.ham_param.source_files = {}
        self.ham_param.source_dimensions = {}
        # ... and the body format: the (format, version) marker of a
        # spin-resolved 9-column Transfer file (issue #323), None for the
        # 7-column form. Solvers that do not consume the spin-resolved
        # table refuse it from this record (spin_orbital.
        # reject_spin_resolved_transfer).
        self.ham_param.source_formats = {}
        self.green = CaseInsensitiveDict()

        # file.input.interaction -- normalized ONCE so every lookup
        # (path_to_input here, validation and dispatch below) shares the
        # same case-insensitive semantics, and the tables are stored under
        # the CANONICAL key: solvers iterate ham_param and compare keys
        # with the canonical spelling (a lower-case 'geometry' crashed
        # UHFk._check_cellsize). Two keys differing only in case raise
        # ValueError.
        files = CaseInsensitiveDict(keys.canonicalize_interaction_keys(
            info_inputfile.get("interaction", {})))
        interaction_file_dir = files.get("path_to_input", "")

        # check if keyword is valid
        err = 0
        for k, v in files.items():
            if k.lower() not in self.valid_namelist:
                logger.error("Unknown keyword {}".format(k))
                err += 1
        if err > 0:
            logger.fatal("Invalid input.")
            exit(1)

        for k, v in files.items():
            # dispatch on the NORMALIZED key: validation above is
            # case-insensitive, so 'geometry' was accepted here and then
            # fell through to the interaction branch, where read_w90
            # failed on the geometry format
            if k.lower() == "path_to_input":
                pass
            elif k.lower() == "geometry":
                f = os.path.join(interaction_file_dir, v)
                logger.info("QLMSkInput: read Gemoetry from {}".format(f))
                self.ham_param[k] = wan90.read_geom(f)
            else:
                f = os.path.join(interaction_file_dir, v)
                logger.info("QLMSkInput: read interaction {} from {}".format(k, f))
                # only the Transfer entry may carry the spin-resolved
                # 9-column format; read_w90 refuses it everywhere else
                is_transfer = (k.lower() == "transfer")
                tbl = wan90.read_w90(f, allow_spin_columns=is_transfer)
                self.ham_param.source_files[k.lower()] = f
                self.ham_param.source_formats[k.lower()] = (
                    wan90.read_w90_header_marker(f) if is_transfer else None)
                # lenient: a malformed header never fails the read here
                # (read_w90 ignores line 2, and non-spin-orbital input must
                # behave as before); the spin-orbital Extern check re-reads
                # it and reports the explicit error
                try:
                    dim = wan90.read_w90_header_dim(f)
                except ValueError:
                    dim = None
                self.ham_param.source_dimensions[k.lower()] = dim
                # issue #93: fail fast on a declaration table that is not
                # Hermitian-closed (X_ab(R) = conj(X_ba(-R))) -- every
                # solver used to do something different with such input.
                # Transfer keeps its own Hermiticity handling; the
                # two-body types (and the Coulomb aggregate, which is
                # U/V-like) are validated here, once, for every consumer
                # of this reader.
                _VALIDATED = ("coulomb", "coulombintra", "coulombinter",
                              "hund", "exchange", "ising", "pairlift",
                              "pairhop")
                # issue #369: a non-finite coefficient of the one-body
                # files is refused here, for every consumer of this reader
                # (UHFk, RPA, FLEX). Hermiticity of Extern is checked by the
                # consumer, after its index/header checks (#303, #307).
                if k.lower() in ("transfer", "extern"):
                    from hwave.solver.declarations import (
                        validate_finite_one_body)
                    validate_finite_one_body(k, tbl, source=f)
                if k.lower() in _VALIDATED:
                    from hwave.solver.declarations import (
                        validate_hermitian_closure,
                        validate_no_onsite_same_orbital_inter)
                    validate_hermitian_closure(k, tbl, source=f)
                    validate_no_onsite_same_orbital_inter(k, tbl, source=f)
                self.ham_param[k] = tbl

        # file.input
        input_file_dir = info_inputfile.get("path_to_input", "")

        #- initial green function in wave number space: npz format
        if "initial" in info_inputfile:
            file_name = os.path.join(input_file_dir, info_inputfile["initial"])
            logger.info("QLMSkInput: read initial from {}".format(file_name))
            try:
                _data = np.load(file_name)
            except OSError:
                logger.error("read_input_k: file {} not found".format(file_name))
                _data = None
                exit(1)
            self.green["initial"] = _data
            self.green.initial_file = file_name  # for diagnostics in UHFk

        #- initial green function in coordinate space
        if "initial_uhf" in info_inputfile:
            if "initial" in info_inputfile:
                logger.error("initial and initial_uhf can not be specified simultaneously.")
                exit(1)
            else:
                file_name = os.path.join(input_file_dir, info_inputfile["initial_uhf"])
                logger.info("QLMSkInput: read initial_uhf from {}".format(file_name))
                self.green["initial_uhf"] = self._read_data(file_name, "complex")

        #- how to set initial green function when file is not given
        if "initial_mode" in info_inputfile:
            self.green["initial_mode"] = info_inputfile["initial_mode"]

        #- geometry.dat is required to handle data in coordinate space
        if "geometry_uhf" in info_inputfile:
            file_name = os.path.join(input_file_dir, info_inputfile["geometry_uhf"])
            logger.info("QLMSkInput: read geometry_uhf from {}".format(file_name))
            self.green["geometry_uhf"] = wan90.read_geometry(file_name)

        #- index list for output green function in coordinate space
        if "onebodyg_uhf" in info_inputfile:
            file_name = os.path.join(input_file_dir, info_inputfile["onebodyg_uhf"])
            logger.info("QLMSkInput: read greenone_uhf from {}".format(file_name))
            self.green["onebodyg_uhf"] = self._read_green(file_name)

    def _read_data(self, file_name, value_type="real"):
        """Read data from file into dictionary.
        
        Parameters
        ----------
        file_name : str
            Name of file to read
        value_type : str, optional
            Type of values to read ("real" or "complex")
            
        Returns
        -------
        dict
            Dictionary containing data read from file
            
        Raises
        ------
        FileNotFoundError
            If input file is not found
        """
        info = {}
        try:
            # onebodyg output is headerless; retain the legacy five-line header
            # only when its opening separator is present.
            with open(file_name) as stream:
                skiprows = 5 if stream.readline().lstrip().startswith("=") else 0
            data = np.loadtxt(file_name, skiprows=skiprows, ndmin=2)
        except FileNotFoundError:
            logger.error("read_input_k: file not found: {}".format(file_name))
            exit(1)
        if value_type == "real":
            for _data in data:
                list = tuple([int(i) for i in _data[:-1]])
                value = float(_data[-1])
                info[list] = value
        elif value_type == "complex":
            # every repeat is compared with the FIRST value of its row, so
            # small differences cannot drift past the tolerance; the last
            # value is kept, as before
            first = {}
            for _data in data:
                list = tuple([int(i) for i in _data[:-2]])
                value = float(_data[-2]) + 1j * float(_data[-1])
                if list not in first:
                    first[list] = value
                elif abs(first[list] - value) > DUPLICATE_ROW_TOL:
                    logger.error(
                        "read_input_k: {}: row {} appears twice with different "
                        "values {} and {} (tolerance {:g})".format(
                            file_name, " ".join(str(i) for i in list),
                            first[list], value, DUPLICATE_ROW_TOL))
                    exit(1)
                info[list] = value
        return info

    def _read_green(self, file_name):
        """Read Green's function indices from file.
        
        Parameters
        ----------
        file_name : str
            Name of file to read
            
        Returns
        -------
        ndarray
            Array of Green's function indices
            
        Raises
        ------
        FileNotFoundError
            If input file is not found
        """
        try:
            _data = np.loadtxt(file_name, dtype=np.int32, skiprows = 5, ndmin=2)
        except FileNotFoundError:
            logger.error("read_input_k: file not found: {}".format(file_name))
            exit(1)
        return _data

    def get_param(self, key):
        """Get parameters by key.
        
        Parameters
        ----------
        key : str
            Key to retrieve parameters for:
            - "mod"/"parameter": Returns None
            - "ham"/"hamiltonian": Returns Hamiltonian parameters
            - "output"/"green": Returns Green's function data
            
        Returns
        -------
        CaseInsensitiveDict or None
            Requested parameters or None if key is invalid
        """
        if key == "mod" or key == "parameter":
            return None
        elif key == "ham" or key == "hamiltonian":
            return self.ham_param
        elif key == "output" or key == "green":
            return self.green
        else:
            logger.error("Get_param: key must be mod or ham or output.")
            return None

if __name__ == '__main__':
    qml_input = QLMSkInput({ "Geometry": "geometry.dat" })
