##################################################
#
# This file is part of MOLGW
#
# Tests of the molgw python module: run with "pytest utils/molgw/tests"
#
##################################################

import pathlib

import pytest

import molgw

H2_XYZ = "2\nh2\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n"


def _has_executable():
    try:
        return pathlib.Path(molgw.find_executable()).is_file()
    except molgw.MolgwError:
        return False


needs_molgw = pytest.mark.skipif(not _has_executable(), reason="molgw executable not found")


@pytest.fixture(scope="module")
def h2_folder(tmp_path_factory):
    """Folder containing the molgw.yaml of an H2 HF calculation"""
    if not _has_executable():
        pytest.skip("molgw executable not found")
    folder = tmp_path_factory.mktemp("h2")
    molgw.run(pyinput={"scf": "hf", "basis": "cc-pVDZ", "xyz": "H 0 0 0; H 0 0 0.74",
                       "print_pdos": "yes", "comment": "h2 hf"},
              tmp=folder / "run", outputfile=folder / "molgw.out", yamlfile=folder / "h2_hf.yaml")
    return folder


@pytest.fixture
def h2(h2_folder):
    return molgw.Molgw_output(h2_folder / "h2_hf.yaml")


########################################################################
def test_constants():
    assert molgw.get_element_symbol(26) == "Fe"
    assert molgw.z_element["Fe"] == 26
    assert molgw.time_fs_to_au(molgw.time_au_to_fs(3.0)) == pytest.approx(3.0)


def test_molecule_from_string_and_copy():
    mol = molgw.Molecule(H2_XYZ)
    assert len(mol) == 2
    assert mol.list[1] == ["H", 0.0, 0.0, 0.74]
    copied = molgw.Molecule(mol)
    copied.list[1][3] = 1.0
    assert mol.list[1][3] == 0.74


def test_molecule_file_roundtrip(tmp_path):
    mol = molgw.Molecule(H2_XYZ)
    mol.to_file(tmp_path / "h2.xyz", comment="h2")
    assert molgw.Molecule(tmp_path / "h2.xyz").list == mol.list


def test_count_frozen_orbitals():
    assert molgw.count_frozen_orbitals("3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n", {"O": 1, "H": 0}) == 1


def test_chemical_formula():
    calc = {"physical system": {"atom list": [["Fe", 0, 0, 0], ["O", 0, 0, 1], ["H", 0, 0, 2], ["H", 0, 0, 3]]}}
    assert molgw.get_chemical_formula(calc) == "OH2Fe"


########################################################################
@pytest.mark.parametrize("xyz", ["H 0 0 0; H 0 0 0.74;", "H 0 0 0,H 0 0 0.74", "\nH 0 0 0\n\n H 0 0 0.74\n"])
def test_print_input_file_xyz(tmp_path, xyz):
    pyinput = {"scf": "hf", "xyz": xyz}
    molgw.print_input_file(pyinput, tmp_path / "molgw.in")
    assert pyinput["xyz"] == xyz
    text = (tmp_path / "molgw.in").read_text()
    assert "natom" in text and text.endswith("/\nH 0 0 0\nH 0 0 0.74\n")


def test_input_file_roundtrip(tmp_path):
    pyinput = {"scf": "hf", "basis": "cc-pVDZ", "alpha_hybrid": 0.25, "ncoreg": 1,
               "print_yaml": True, "comment": "a = b ! c", "xyz": "H 0 0 0; H 0 0 0.74"}
    molgw.print_input_file(pyinput, tmp_path / "molgw.in")
    read = molgw.read_input_file(tmp_path / "molgw.in")
    assert read == {"scf": "hf", "basis": "cc-pVDZ", "alpha_hybrid": 0.25, "ncoreg": 1,
                    "print_yaml": "yes", "comment": "a = b ! c", "natom": 2,
                    "rawxyz": "H 0 0 0\nH 0 0 0.74\n"}
    assert molgw.Molgw_input(tmp_path / "molgw.in")["natom"] == 2


def test_input_with_molecule(tmp_path):
    params = {"scf": "hf", "basis": "cc-pVDZ"}
    mol = molgw.Molecule(H2_XYZ)
    inp = molgw.Molgw_input(params, molecule=mol)
    assert "xyz" not in params
    inp.to_file(tmp_path / "molgw.in")
    read = molgw.read_input_file(tmp_path / "molgw.in")
    assert read["natom"] == 2
    assert molgw.Molecule("2\n\n" + read["rawxyz"]).list == mol.list

    inp.set_molecule(molgw.Molecule("1\n\nHe 0.0 0.0 0.0\n"))
    assert inp["xyz"].split() == ["He", "0.0000000000", "0.0000000000", "0.0000000000"]

    with pytest.raises(ValueError):
        molgw.Molgw_input({"scf": "hf", "xyz": "H 0 0 0"}, molecule=mol)
    with pytest.raises(ValueError):
        molgw.Molgw_input({"scf": "hf", "length_unit": "bohr"}, molecule=mol)


def test_input_check(capsys):
    if not molgw.get_input_keywords():
        pytest.skip("input_variables.yaml not found")
    assert molgw.Molgw_input({"scf": "hf", "basis": "cc-pVDZ", "xyz": "H 0 0 0"}).check()
    assert not molgw.Molgw_input({"scff": "hf", "basis": "cc-pVDZ", "xyz": "H 0 0 0"}).check()
    assert "did you mean:" in capsys.readouterr().out


########################################################################
def test_output(h2):
    assert h2.check()
    assert h2.chemical_formula() == "H2"
    assert h2.homo_energy("gks") == pytest.approx(h2.energy("gks", "HOMO"))
    assert h2.lumo_energy("gks") == pytest.approx(h2.energy("gks", "LUMO"))
    assert h2.homo_energy("gks") < h2.lumo_energy("gks")
    assert h2.homo_nature() == "H"
    assert h2.lumo_nature() == "H"
    with pytest.warns(UserWarning):
        assert h2.homo_energy("g0w0") is None


def test_output_errors(tmp_path):
    with pytest.raises(FileNotFoundError):
        molgw.Molgw_output(tmp_path / "missing.yaml")
    with pytest.raises(NotADirectoryError):
        molgw.Molgw_output_collection(tmp_path / "missing")


def test_output_collection(h2_folder):
    collection = molgw.Molgw_output_collection(h2_folder)
    assert len(collection) == 1
    assert len(collection.filter({"scf": "HF"})) == 1
    assert len(collection.filter({"scf": "lda"})) == 0


########################################################################
def test_submodules_import():
    import molgw.gw100, molgw.core65, molgw.acc24, molgw.ml23, molgw.spectrum, molgw.statistics
    assert molgw.gw100.get_frozencore(molgw.gw100.get_cas["H2O"]) == 1
    assert all(molgw.acc24.get_frozencore(k) >= 0 for k in molgw.acc24.names)


def test_frozencore_parameters():
    import molgw.gw100, molgw.core65, molgw.acc24, molgw.ml23
    gw100 = molgw.gw100
    assert gw100.frozencore_parameters("7439-90-9") == {"ncoreg": 14, "ncorew": 14}  # Kr
    assert gw100.frozencore_parameters(gw100.molecules[gw100.get_cas["H2O"]]) == {"ncoreg": 1, "ncorew": 1}
    assert gw100.frozencore_parameters(gw100.structures["7726-95-6"])["ncoreg"] == 28  # Br2
    assert molgw.acc24.frozencore_parameters("dichlone") == {"ncoreg": 22, "ncorew": 22}
    for bench in (molgw.core65, molgw.ml23):
        name = next(iter(bench.structures))
        assert bench.frozencore_parameters(name) == {"ncoreg": 0, "ncorew": 0}
    mae, mse, mxe, ndata = molgw.statistics.mae_mse_max({"a": 1.0, "b": 2.0}, {"a": 1.5, "b": 2.0})
    assert (mae, mse, mxe, ndata) == pytest.approx((0.25, 0.25, 0.5, 2))


@needs_molgw
def test_run(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    pyinput = {"scf": "hf", "basis": "cc-pVDZ", "xyz": "H 0 0 0; H 0 0 0.74"}
    from_dict = molgw.Molgw_input(pyinput).run()
    assert from_dict.check()

    molgw.print_input_file(pyinput, "h2.in")
    from_file = molgw.Molgw_output(molgw.run(inputfile="h2.in"))
    assert from_file.homo_energy("gks") == pytest.approx(from_dict.homo_energy("gks"))
    assert not list(tmp_path.glob("tmp_*"))

    with pytest.raises(molgw.MolgwError):
        molgw.run(pyinput={"scf": "hf", "basis": "nonexistent_basis", "xyz": "H 0 0 0"})
