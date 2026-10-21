##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# This python submodule provides useful functions to prepare/analyze gw100 runs
# Data are stored in gw100.yaml
#
##################################################

import json
import pathlib

from .. import __version__, Molecule, count_frozen_orbitals
from .._yaml import load_yaml_file

_data = load_yaml_file(pathlib.Path(__file__).with_name("gw100.yaml"))

chemical_formulas = _data["chemical_formulas"]
names = _data["names"]
default_input_parameters = _data["default_input_parameters"]
frozencore = _data["frozencore"]
structures = _data["structures"]
ccsdt_homo = _data["ccsdt_homo"]
g0w0_hf_homo = _data["g0w0_hf_homo"]
g0w0_pbeh075_homo = _data["g0w0_pbeh075_homo"]
otrsh_gamma_gw = _data["otrsh_gamma_gw"]
otrsh_gamma_ip = _data["otrsh_gamma_ip"]

cas = list(chemical_formulas.keys())
get_cas = {v: k for k, v in chemical_formulas.items() if "_old" not in k}

# gw100.molecules: dictionary of molgw.Molecule objects
molecules = {k: Molecule(v) for k, v in structures.items()}


def get_frozencore(cas):
    return count_frozen_orbitals(structures[cas], frozencore)


def frozencore_parameters(molecule):
    """ncoreg and ncorew from the Krause-Harding-Klopper frozen-core table
    molecule is a CAS number of GW100 or anything molgw.Molecule accepts
    """
    if isinstance(molecule, str) and molecule in structures:
        molecule = structures[molecule]
    ncore = count_frozen_orbitals(molecule, frozencore)
    return {"ncoreg": ncore, "ncorew": ncore}


########################################################################
def create_official_json(filename="", data={}, **kwargs):
    """
        dump a json file named filename in the official format of the GW100 website
    """
    dict_gw100 = dict()
    dict_gw100["code"] = "MOLGW"
    dict_gw100["code_version"] = __version__
    dict_gw100["basis"] = "gaussian"
    dict_gw100["qpe"] = "solved"
    dict_gw100["DOI"] = "unpublished"
    dict_gw100["orbital"] = "HOMO"

    dict_gw100.update(kwargs)
    if not data:
        raise ValueError("empty data")
    dict_gw100["data"] = data

    if filename != "":
        with open(filename, 'w') as json_file:
            json.dump(dict_gw100, json_file, indent=2, separators=(',', ': '))
    return dict_gw100
