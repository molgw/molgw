##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# This python submodule provides useful functions to prepare/analyze acc24 runs
# Data are stored in acc24.yaml
#
##################################################

import pathlib

from .. import Molecule, count_frozen_orbitals
from .._yaml import load_yaml_file

_data = load_yaml_file(pathlib.Path(__file__).with_name("acc24.yaml"))

default_input_parameters = _data["default_input_parameters"]
frozencore = _data["frozencore"]
structures = _data["structures"]
otrsh_gamma_gw = _data["otrsh_gamma_gw"]
otrsh_homo = _data["otrsh_homo"]
g0w0_otrsh_homo = _data["g0w0_otrsh_homo"]
g0w0_otrsh_lumo = _data["g0w0_otrsh_lumo"]
ccsdt_homo = _data["ccsdt_homo"]
ccsdt_lumo = _data["ccsdt_lumo"]

names = list(structures.keys())

# acc24.molecules: dictionary of molgw.Molecule objects
molecules = {k: Molecule(v) for k, v in structures.items()}


def get_frozencore(cas):
    return count_frozen_orbitals(structures[cas], frozencore)


def frozencore_parameters(molecule):
    """ncoreg and ncorew from the frozen-core table (GW100 convention)
    molecule is a name of acc24 or anything molgw.Molecule accepts
    """
    if isinstance(molecule, str) and molecule in structures:
        molecule = structures[molecule]
    ncore = count_frozen_orbitals(molecule, frozencore)
    return {"ncoreg": ncore, "ncorew": ncore}
