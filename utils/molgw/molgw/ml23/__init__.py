##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# This python submodule provides useful functions to prepare/analyze ml23 runs
# Data are stored in ml23.yaml
#
##################################################

import pathlib

from .. import Molecule, count_frozen_orbitals
from .._yaml import load_yaml_file

_data = load_yaml_file(pathlib.Path(__file__).with_name("ml23.yaml"))

default_input_parameters = _data["default_input_parameters"]
frozencore = _data["frozencore"]
structures = _data["structures"]
otrsh_gamma_gw = _data["otrsh_gamma_gw"]
otrsh_gamma_gw_dm = _data["otrsh_gamma_gw_dm"]

# Results from Marie-Loos https://doi.org/10.1021/acs.jctc.4c00216
g0w0_avt_homo = _data["g0w0_avt_homo"]
eomccsd_avt_homo = _data["eomccsd_avt_homo"]
eomccsdt_avt_homo = _data["eomccsdt_avt_homo"]
eomccsdtq_avt_homo = _data["eomccsdtq_avt_homo"]
selectedci_avt_homo = _data["selectedci_avt_homo"]
g0w0_avq_homo = _data["g0w0_avq_homo"]
eomccsd_avq_homo = _data["eomccsd_avq_homo"]
eomccsdt_avq_homo = _data["eomccsdt_avq_homo"]
selectedci_avq_homo = _data["selectedci_avq_homo"]
g0w0_atq_homo_minus_one = _data["g0w0_atq_homo_minus_one"]
eomccsd_avt_homo_minus_one = _data["eomccsd_avt_homo_minus_one"]
selectedci_atq_homo_minus_one = _data["selectedci_atq_homo_minus_one"]
g0w0_avq_homo_minus_one = _data["g0w0_avq_homo_minus_one"]
eomccsd_avq_homo_minus_one = _data["eomccsd_avq_homo_minus_one"]
selectedci_avq_homo_minus_one = _data["selectedci_avq_homo_minus_one"]

names = list(structures.keys())

# ml23.molecules: dictionary of molgw.Molecule objects
molecules = {k: Molecule(v) for k, v in structures.items()}


def get_frozencore(cas):
    return count_frozen_orbitals(structures[cas], frozencore)


def frozencore_parameters(molecule):
    """ncoreg and ncorew: no frozen core states for ml23"""
    return {"ncoreg": 0, "ncorew": 0}
