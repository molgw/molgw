##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# MOLGW outputs: reading molgw.yaml files and extracting data
#
##################################################

import os
import pathlib
import warnings

from .errors import MolgwError
from .structure import get_chemical_formula
from ._yaml import dump, Dumper, load_yaml_file


########################################################################
def _energies_key(approx, calc):
    """Return the key of the energies for approx or None when missing"""
    key = approx + " energies"
    if key not in calc:
        warnings.warn(f"{key} not found in calculation: {calc['input parameters'].get('comment')}")
        return None
    return key


########################################################################
def _all_spin_energies(key, calc):
    energies = [float(ei) for ei in calc[key]["spin channel 1"].values()]
    if calc["input parameters"]["nspin"] == 1:
        energies += [float(ei) for ei in calc[key]["spin channel 1"].values()]
    else:
        energies += [float(ei) for ei in calc[key]["spin channel 2"].values()]
    energies.sort()
    return energies


########################################################################
def get_homo_energy(approx, calc):
    key = _energies_key(approx, calc)
    if key is None:
        return None
    energies = _all_spin_energies(key, calc)
    index = int(calc["physical system"]["electrons"]) - 2 * (min(calc[key]["spin channel 1"].keys()) - 1)
    return energies[index - 1]


########################################################################
def get_lumo_energy(approx, calc):
    key = _energies_key(approx, calc)
    if key is None:
        return None
    energies = _all_spin_energies(key, calc)
    index = int(calc["physical system"]["electrons"]) - 2 * (min(calc[key]["spin channel 1"].keys()) - 1)
    if index >= len(energies):
        raise MolgwError(f"not enough states to get LUMO in {approx} energies")
    return energies[index]


########################################################################
def get_energy(approx, state, calc):
    """
    Return the MO energy
    state can be an index or a string "HOMO" "HOMO-1", "LUMO", "LUMO+1"
    """
    key = _energies_key(approx, calc)
    if key is None:
        return None

    if calc["input parameters"]["nspin"] > 1:
        raise NotImplementedError("Spin unrestricted calculations not implemented")

    if isinstance(state, int):
        return calc[key]["spin channel 1"].get(state)
    if not isinstance(state, str):
        raise TypeError("State must be either an int or a str")

    homo_key = int(calc["physical system"]["electrons"]) // 2
    energies_occ = sorted(float(ei) for i, ei in calc[key]["spin channel 1"].items() if i <= homo_key)
    energies_virt = sorted(float(ei) for i, ei in calc[key]["spin channel 1"].items() if i > homo_key)
    ehomo = max(energies_occ)
    elumo = min(energies_virt)

    if state.upper() == "HOMO":
        return ehomo
    elif state.upper() == "LUMO":
        return elumo
    elif state.upper() == "HOMO-1":
        return next((e for e in reversed(energies_occ) if abs(e - ehomo) > 0.001), None)
    elif state.upper() == "LUMO+1":
        return next((e for e in energies_virt if abs(e - elumo) > 0.001), None)
    raise ValueError(f"state name unknown: {state}")


########################################################################
def _state_nature(calc, istate):
    key = "mulliken projections"
    if key not in calc:
        warnings.warn(f"{key} not found in calculation: {calc['input parameters'].get('comment')}")
        return None
    if calc["input parameters"]["nspin"] == 2:
        raise NotImplementedError("Spin unrestricted calculations not implemented")
    proj = calc[key]["spin channel 1"][istate]
    proj_total = {element: v["total"] for element, v in proj.items()}
    return max(proj_total, key=proj_total.get)


def get_homo_nature(calc):
    return _state_nature(calc, int(calc["physical system"]["electrons"]) // 2)


def get_lumo_nature(calc):
    return _state_nature(calc, int(calc["physical system"]["electrons"]) // 2 + 1)


########################################################################
# returns a list of dictionaries: one dictionary per yaml file in the directory
def parse_yaml_files(directory):
    # List all the yaml files in the directory
    yaml_files = []
    for root, dirs, files in os.walk(directory):
        for filename in files:
            if ".yaml" in filename:
                yaml_files.append(os.path.join(root, filename))
    print(f"{len(yaml_files)} molgw.yaml files identified in directory {directory}")

    # Read all the yaml files -> dictionary
    calc = []
    for yaml_file in yaml_files:
        try:
            calc.append(load_yaml_file(yaml_file))
        except Exception:
            warnings.warn(yaml_file + " is corrupted")
    return calc


########################################################################
class Molgw_output:
    """MOLGW output"""

    def __init__(self, origin):
        if isinstance(origin, dict):
            self.d = origin
        elif isinstance(origin, (str, pathlib.Path)):
            if not os.path.isfile(origin):
                raise FileNotFoundError(f"{origin} file does not exist")
            self.d = load_yaml_file(origin)
            if not isinstance(self.d, dict):
                raise MolgwError(f"{origin} is no proper yaml file")
        else:
            raise TypeError("Molgw_output should be initialized with a dictionary or a yaml file path")

    def __str__(self):
        return str(self.d)

    def __getitem__(self, key):
        return self.d[key]

    def __contains__(self, key):
        return key in self.d

    def keys(self):
        return list(self.d.keys())

    def energy(self, approx, state):
        return get_energy(approx, state, self.d)

    def homo_energy(self, approx):
        return get_homo_energy(approx, self.d)

    def lumo_energy(self, approx):
        return get_lumo_energy(approx, self.d)

    def homo_nature(self):
        """get the nature of the HOMO based on Mulliken projection"""
        return get_homo_nature(self.d)

    def lumo_nature(self):
        """get the nature of the LUMO based on Mulliken projection"""
        return get_lumo_nature(self.d)

    def to_dict(self):
        return self.d

    def to_file(self, dest):
        with open(dest, "w") as stream:
            dump(self.d, stream, Dumper=Dumper)

    def chemical_formula(self):
        return get_chemical_formula(self.d)

    def check(self):
        """check if a calculation dictionary is valid
        - "scf loop/converged" (or the older "scf is converged") is True
        - "run" exists ("run" key is written in YAML file at the very end of a MOLGW calculation)"""
        if "scf loop" in self.d:
            converged = self.d["scf loop"].get("converged", False)
        else:
            converged = self.d.get("scf is converged", False)
        return "run" in self.d and bool(converged)


########################################################################
class Molgw_output_collection:
    """MOLGW collection of outputs"""

    def __init__(self, origin=""):
        self.files = []
        self.data = []
        if not origin:
            return
        origins = origin if isinstance(origin, list) else [origin]
        files = set()
        for orig in origins:
            orig = pathlib.Path(orig)
            if not orig.is_dir():
                raise NotADirectoryError(str(orig) + " is not a valid folder")
            files.update(str(p) for p in orig.glob("**/*.yaml"))
        self.files = sorted(files)
        self.data = [Molgw_output(file) for file in self.files]

    def __len__(self):
        return len(self.files)

    def __str__(self):
        s = f"MOLGW results from {len(self.files)} files"
        for i, (file, mlgo) in enumerate(zip(self.files, self.data)):
            comment = mlgo["input parameters"].get("comment", "no comment")
            if file is None:
                s += f"\n - {i:04d} file unknown, {comment}"
            else:
                s += f"\n - {i:04d} {file:<30}: {comment}"
        return s

    def __iter__(self):
        return iter(self.data)

    def __getitem__(self, index):
        return self.data[index]

    def append(self, mlgo, file=""):
        self.data.append(mlgo)
        self.files.append(file if file else None)

    def pop(self, i):
        self.files.pop(i)
        self.data.pop(i)

    # Returns a copy of self containing all those calculations
    # that match the input parameters mentioned in "filters" dictionary
    def filter(self, filters, verbose=False):
        mlgo_filtered = Molgw_output_collection()
        if verbose:
            print("Selection rules:")
            for key, value in filters.items():
                print(f"  {key} == {value}?")
        for f, mlgo in zip(self.files, self.data):
            corresponds = True
            for key, value in filters.items():
                mlgo_value = mlgo["input parameters"][key]
                if isinstance(value, str) and isinstance(mlgo_value, str):
                    corresponds = corresponds and value.lower() == mlgo_value.lower()
                elif isinstance(value, float):
                    corresponds = corresponds and abs(value - mlgo_value) < 1.0e-5
                else:
                    corresponds = corresponds and value == mlgo_value
            if corresponds:
                mlgo_filtered.append(mlgo, file=f)
        if verbose:
            print(f"Found {len(mlgo_filtered)} corresponding calculations")
        return mlgo_filtered
