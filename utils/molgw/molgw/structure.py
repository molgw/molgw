##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# Molecular structures: xyz files and Molecule class
#
##################################################

import copy
import os
import pathlib

from .constants import bohr_ang


########################################################################
def get_chemical_formula(calc):
    # Try to have a somewhat conventional ordering
    element_list = ["He", "Ne", "Ar", "Kr", "Xe"]
    element_list += ["Li", "Na", "K", "Rb"]
    element_list += ["Be", "Mg", "Ca", "Sr", "Ba"]
    element_list += ["B", "C", "N", "P", "S", "Si", "As", "Se", "Cu", "Zn", "Al", "Ag", "Ge", "Ti", "Ga"]
    element_list += ["O", "F", "Cl", "Br", "I", "H"]

    present = {atom[0] for atom in calc["physical system"]["atom list"]}
    element_list += sorted(present - set(element_list))
    numbers = [0 for x in element_list]

    for atom in calc["physical system"]["atom list"]:
        i = element_list.index(atom[0])
        numbers[i] += 1
    formula = ""
    for e, n in zip(element_list, numbers):
        if n > 1:
            formula += e + str(n)
        elif n > 0:
            formula += e
    return formula


########################################################################
def print_xyz_file(calc, filename):
    """Write the structure of a calculation (bohr) into an xyz file (angstrom)"""
    atom_list = calc["physical system"]["atom list"]
    with open(filename, "w") as f:
        f.write("{}\n\n".format(len(atom_list)))
        for atom in atom_list:
            f.write("{:2}   {:14.8f} {:14.8f} {:14.8f}\n".format(
                    atom[0], float(atom[1]) * bohr_ang, float(atom[2]) * bohr_ang, float(atom[3]) * bohr_ang))


########################################################################
def read_xyz_file(filename):
    with open(filename, "r") as f:
        natom = int(f.readline().strip())
        f.readline()
        structure = []
        for i in range(natom):
            fields = f.readline().split()[0:4]
            structure.append([fields[0], float(fields[1]), float(fields[2]), float(fields[3])])
        return structure


########################################################################
class Molecule:
    """Molecule class is mostly a list of atoms in angstrom
    with a few method to read, print, transform
    """

    def __init__(self, strucin):
        if isinstance(strucin, pathlib.Path):
            self.list = read_xyz_file(strucin)
        elif isinstance(strucin, str):
            if os.path.exists(strucin):
                self.list = read_xyz_file(strucin)
            else:
                self.from_string(strucin)
        elif isinstance(strucin, Molecule):
            self.list = copy.deepcopy(strucin.list)
        else:
            raise TypeError("Molecule should be initialized with an xyz file, an xyz string, or a Molecule")

    def from_file(self, strucin):
        if not os.path.exists(strucin):
            raise FileNotFoundError(f"File {strucin} does not exist")
        self.list = read_xyz_file(strucin)

    def from_string(self, strucin):
        tmplist = strucin.split("\n")[2:]
        tmplist = [item.split() for item in tmplist if item.strip() != ""]
        self.list = [[f[0], float(f[1]), float(f[2]), float(f[3])] for f in tmplist]

    def __repr__(self):
        return "MOLGW Molecule"

    def __str__(self):
        return self.to_string()

    def __len__(self):
        return len(self.list)

    def elements(self):
        return [atom[0] for atom in self.list]

    def to_file(self, filename, comment=""):
        with open(filename, "w") as f:
            f.write("{}\n".format(len(self.list)))
            f.write(comment.strip() + "\n")
            f.write(self.to_string())

    def to_string(self, precision=6):
        s = ""
        for atom in self.list:
            s += "{:<2} {:.{p}f} {:.{p}f} {:.{p}f}\n".format(atom[0], float(atom[1]), float(atom[2]), float(atom[3]),
                                                       p=precision)
        return s


########################################################################
def count_frozen_orbitals(molecule, frozencore):
    """Sum the number of frozen orbitals per element given in the frozencore dictionary"""
    return sum(frozencore[element] for element in Molecule(molecule).elements())
