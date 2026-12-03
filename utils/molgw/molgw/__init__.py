##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# This python module provides useful functions to automate MOLGW
#
##################################################

"""
molgw module contains classes and modules to automate running and reading of MOLGW.
"""

__author__ = "Fabien Bruneval"
__version__ = "3.5"

from .errors import MolgwError
from .constants import bohr_ang, Ha_eV, c_speedlight, periodic_table, z_element, get_element_symbol
from .units import (time_au_to_fs, time_fs_to_au, vel_kev_to_au, velrel_kev_to_au, vel_au_to_kev,
                    scs_srim_to_au, scs_au_to_srim, se_au_to_kevpernm, se_kevpernm_to_au, scs_bethe_au)
from .config import molgw_rootfolder, find_executable
from .structure import get_chemical_formula, print_xyz_file, read_xyz_file, Molecule, count_frozen_orbitals
from .inputfile import get_input_keywords, print_input_file, read_input_file, Molgw_input
from .output import (get_homo_energy, get_lumo_energy, get_energy, get_homo_nature, get_lumo_nature,
                     parse_yaml_files, Molgw_output, Molgw_output_collection)
from .runner import run
from .cube import GaussianCube, gaussian_cube


def __getattr__(name):
    # lazy attributes kept for backward compatibility
    if name == "exe":
        try:
            return find_executable()
        except MolgwError:
            return molgw_rootfolder + "/molgw"
    if name == "input_keywords":
        return get_input_keywords()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
