"""Build H-wave input files from the description of a model (preview).

:func:`lattice` makes a :class:`Model` on a named lattice with Hubbard and
Kanamori interactions, :func:`from_tables` one from hopping and interaction
tables. :func:`write_input` writes it as an ordinary input directory, a TOML
file plus definition files, for UHFk or RPA::

    from hwave.model import lattice, write_input

    model = lattice("square", size=(8, 8), n=1.0, t=1.0, U=4.0)
    write_input(model, "afm", "UHFk", magnetic_cell=(2, 2),
                overrides={"mode.param": {"2Sz": 0}})

No solver is run. :func:`supported_modes` says which modes can run a model
and why others cannot; the modes UHFr and FLEX, the ``[eliashberg]`` table,
a Zeeman field and spin-orbital hopping are not available yet. Errors are
:class:`ModelError`, a :class:`ValueError`.
"""
from hwave.model._lattices import lattice
from hwave.model._model import Model, from_tables
from hwave.model._support import preset, supported_modes
from hwave.model._tables import both_directions
from hwave.model._write import WrittenInput, write_input
from hwave.model.errors import (
    ModelError, OutputExistsError, ReadBackError, TableError, UnsupportedModeError, WrapError)

__all__ = [
    "Model", "WrittenInput", "lattice", "from_tables", "both_directions",
    "supported_modes", "write_input", "preset", "ModelError", "TableError", "WrapError",
    "UnsupportedModeError", "OutputExistsError", "ReadBackError",
]
