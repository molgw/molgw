##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# This python submodule provides useful functions to prepare/analyze core65 runs
# Data are stored in core65.yaml
#
##################################################

import pathlib

from .. import Molecule, count_frozen_orbitals
from .._yaml import load_yaml_file

core65_path = str(pathlib.Path(__file__).resolve().parent)
_data = load_yaml_file(pathlib.Path(core65_path) / "core65.yaml")

chemical_formulas = _data["chemical_formulas"]
names = _data["names"]
default_input_parameters = _data["default_input_parameters"]
reference_data = _data["reference_data"]
relativistic_correction = _data["relativistic_correction"]
frozencore = _data["frozencore"]
structures = _data["structures"]

cas = list(chemical_formulas.keys())
get_cas = {v: k for k, v in chemical_formulas.items() if "_old" not in k}

# core65.molecules: dictionary of molgw.Molecule objects
molecules = {k: Molecule(v) for k, v in structures.items()}


def get_frozencore(cas):
    return count_frozen_orbitals(structures[cas], frozencore)


def frozencore_parameters(molecule):
    """ncoreg and ncorew: no frozen core states for core65"""
    return {"ncoreg": 0, "ncorew": 0}
