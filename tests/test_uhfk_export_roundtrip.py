"""The files of ``export_hamiltonian`` are valid input of the same model
(#492: spin-resolved Transfer, #496: sublattice)."""
import itertools
import logging

import numpy as np
import pytest

import hwave.qlms
from hwave.qlmsio import wan90

# one-dimensional two-orbital model; both directions are listed
HOPPING = {
    ((0, 0, 0), (0, 1)): 0.3,
    ((1, 0, 0), (0, 0)): -1.0 + 0.2j,
    ((1, 0, 0), (1, 1)): -0.6,
    ((1, 0, 0), (0, 1)): 0.25j,
}
INTER = {
    ((0, 0, 0), (0, 1)): 0.8,
    ((1, 0, 0), (0, 0)): 0.7,
    ((1, 0, 0), (0, 1)): 0.4,
}


def _closed(table):
    out = dict(table)
    for (r, (a, b)), v in table.items():
        out[(tuple(-x for x in r), (b, a))] = np.conj(v)
    return out


def _rows(table):
    return ["{} {} {} {} {} {:.12f} {:.12f}".format(
        *r, a + 1, b + 1, np.real(v), np.imag(v)) for (r, (a, b)), v in table.items()]


def _write(path, rows, title="model"):
    path.write_text("\n".join([title, "2", "1", "1"] + rows) + "\n")


def _model(path, spin=False):
    """Write the input files into ``path`` and return their names."""
    path.mkdir()
    (path / "geom.dat").write_text("1 0 0\n0 1 0\n0 0 1\n2\n0 0 0\n0.5 0 0\n")
    transfer = _closed(HOPPING)
    if spin:
        # spin-dependent hopping, a Zeeman field and a spin-flip term
        rows = []
        for s in (0, 1):
            for (r, (a, b)), v in transfer.items():
                v = v * (1.0 - 0.3 * s)
                rows.append("{} {} {} {} {} {} {} {:.12f} {:.12f}".format(
                    *r, a + 1, b + 1, s, s, np.real(v), np.imag(v)))
            rows += ["0 0 0 {0} {0} {1} {1} {2} 0".format(a, s, 0.5 - s) for a in (1, 2)]
            rows.append("0 0 0 1 1 {} {} 0.0 {}".format(s, 1 - s, 0.2 - 0.4 * s))
        _write(path / "transfer.dat", rows, "model w90spin/1")
    else:
        _write(path / "transfer.dat", _rows(transfer))
    _write(path / "intra.dat", _rows({((0, 0, 0), (a, a)): 2.0 for a in (0, 1)}))
    _write(path / "inter.dat", _rows(_closed(INTER)))
    return {"Geometry": "geom.dat", "Transfer": "transfer.dat",
            "CoulombIntra": "intra.dat", "CoulombInter": "inter.dat"}


def _run(path, files, length, sub, **param):
    out = path / "output"
    hwave.qlms.run(input_dict={
        "log": {"print_level": 0},
        "mode": {"mode": "UHFk", "param": dict(
            {"T": 0.5, "Ncond": NCOND, "IterationMax": 2000, "EPS": 10, "Mix": 0.5,
             "CellShape": [length, 1, 1], "SubShape": [sub, 1, 1]}, **param)},
        "file": {
            "input": {"path_to_input": "", "interaction": dict(
                files, path_to_input=str(path))},
            "output": {"path_to_output": str(out), "energy": "energy.dat",
                       "export_hamiltonian": "zvo_"}}})
    energy = {}
    for line in (out / "energy.dat").read_text().splitlines():
        if "=" in line:
            key, value = line.split("=")
            energy[key.strip()] = float(value)
    return energy, out


NCOND = 7
EXPORTED = {k: "zvo_{}.dat".format(k)
            for k in ("Geometry", "Transfer", "CoulombIntra", "CoulombInter")}


@pytest.mark.parametrize("spin", [False, True], ids=["plain", "w90spin"])
@pytest.mark.parametrize("length, sub", [(4, 1), (4, 2), (6, 2), (8, 2), (4, 4)])
def test_exported_files_give_the_same_energy(tmp_path, length, sub, spin):
    files = _model(tmp_path / "model", spin)
    first, exported = _run(tmp_path / "model", files, length, sub)
    # two cells: both R = 1 and R = -1 are listed, which is wider than the cell
    param = {"trustme_interaction_range": True} if length // sub == 2 else {}
    again, _ = _run(exported, EXPORTED, length // sub, 1, **param)
    assert again.keys() == first.keys()
    for key in first:
        assert again[key] == pytest.approx(first[key], abs=1e-7), key
    if spin:
        assert abs(first["Sz"]) > 0.1


@pytest.mark.parametrize("length, sub", [(4, 2), (6, 2), (8, 2)])
def test_exported_interaction_is_the_folded_one(tmp_path, length, sub):
    """Reduced to the cell, the written rows add up to the folded table, and
    each row has its partner of the opposite direction."""
    files = _model(tmp_path / "model")
    _, exported = _run(tmp_path / "model", files, length, sub)
    written = wan90.read_w90(str(exported / "zvo_CoulombInter.dat"))
    n = length // sub

    def dense(rows):
        out = np.zeros((n, 2 * sub, 2 * sub), dtype=complex)
        for (r, (a, b)), v in rows:
            out[r[0] % n, a, b] += v
        return out

    folded = []
    for ((r, (a, b)), v), x in itertools.product(_closed(INTER).items(), range(sub)):
        cell, site = divmod(x + r[0], sub)
        folded.append((((cell, 0, 0), (a + 2 * x, b + 2 * site)), v))
    np.testing.assert_allclose(dense(written.items()), dense(folded), atol=1e-12)
    for (r, (a, b)), v in written.items():
        assert written[(tuple(-x for x in r), (b, a))] == np.conj(v)


@pytest.mark.parametrize("length, warned", [(4, True), (6, False), (8, False)])
def test_range_key_is_announced(tmp_path, caplog, length, warned):
    files = _model(tmp_path / "model")
    with caplog.at_level(logging.WARNING, logger="qlms"):
        _run(tmp_path / "model", files, length, 2)
    assert ("trustme_interaction_range" in caplog.text) == warned


def test_no_row_of_a_two_body_term_is_dropped(tmp_path):
    """An entry can fall below the printing threshold when it is shared
    between the two sides of the cell."""
    files = _model(tmp_path / "model")
    small = _closed({((1, 0, 0), (0, 0)): 1.5e-12, ((0, 0, 0), (0, 1)): 0.8})
    _write(tmp_path / "model" / "inter.dat", _rows(small))
    _, exported = _run(tmp_path / "model", files, 4, 2)
    rows = {tuple(line.split()[:5]) for line in
            (exported / "zvo_CoulombInter.dat").read_text().splitlines()}
    assert {("1", "0", "0", "3", "1"), ("-1", "0", "0", "1", "3")} <= rows


def _reload(tmp_path, tables, length, sub):
    """Energies of the model with the two-body ``tables`` and of its exported
    files."""
    path = tmp_path / "model"
    files = _model(path)
    for name, table in tables.items():
        _write(path / (name + ".dat"), _rows(_closed(table)))
        files[name] = name + ".dat"
    first, exported = _run(path, files, length, sub, trustme_interaction_range=True)
    again, _ = _run(exported, {k: "zvo_{}.dat".format(k) for k in files},
                    length // sub, 1, trustme_interaction_range=True)
    return first, again


@pytest.mark.parametrize("length, sub", [(4, 2), (6, 2), (8, 2), (3, 3)])
@pytest.mark.parametrize("tables", [
    {"PairHop": {((1, 0, 0), (0, 1)): 0.2 + 0.1j}},
    {"Hund": {((0, 0, 0), (0, 1)): 0.3, ((1, 0, 0), (0, 0)): 0.1},
     "Exchange": {((1, 0, 0), (0, 1)): 0.15}},
], ids=["complex", "on-site"])
def test_other_interactions(tmp_path, tables, length, sub):
    first, again = _reload(tmp_path, tables, length, sub)
    for key in first:
        assert again[key] == pytest.approx(first[key], abs=1e-7), key


@pytest.mark.parametrize("length, sub, distance", [(2, 2, 2), (4, 4, 4), (4, 2, 4)])
def test_bond_that_closes_on_itself(tmp_path, length, sub, distance):
    """A bond around the whole cell connects an orbital with itself, which the
    reader of CoulombInter refuses at R = 0."""
    table = {((distance, 0, 0), (0, 0)): 0.7, ((0, 0, 0), (0, 1)): 0.4}
    first, again = _reload(tmp_path, {"CoulombInter": table}, length, sub)
    assert abs(first["Energy_CoulombInter"]) > 0.1
    for key in first:
        assert again[key] == pytest.approx(first[key], abs=1e-7), key
