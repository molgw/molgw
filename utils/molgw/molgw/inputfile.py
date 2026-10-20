##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# MOLGW input files: writing, reading, checking
#
##################################################

import difflib
import functools
import re
import warnings

from .config import find_input_variables_yaml
from .structure import Molecule
from ._yaml import load_yaml_file


########################################################################
@functools.lru_cache(maxsize=None)
def get_input_keywords():
    """Dictionary of the valid input variables read from src/input_variables.yaml"""
    path = find_input_variables_yaml()
    if path is None:
        warnings.warn("input_variables.yaml not found: set MOLGW_ROOT to the MOLGW source folder")
        return {}
    try:
        return load_yaml_file(path)
    except Exception:
        warnings.warn(f"{path} is corrupted")
        return {}


########################################################################
def print_input_file(pyinput, filename="molgw.in"):
    xyz = ""
    with open(filename, "w") as f:
        f.write("&molgw\n")
        for key, value in pyinput.items():
            if key == "xyz":
                # atoms separated by ";", "," or newlines
                lines = value.replace(";", "\n").replace(",", "\n").split("\n")
                lines = [line.strip() for line in lines if line.strip()]
                xyz = "\n".join(lines) + "\n"
                f.write("  {:30} = {}\n".format("natom", len(lines)))
            elif key == "rawxyz":
                continue
            elif key == "vel_projectile":
                f.write("  {:30} = {}\n".format(key, value))
            elif isinstance(value, bool):
                f.write("  {:30} = '{}'\n".format(key, "yes" if value else "no"))
            elif isinstance(value, (int, float)):
                f.write("  {:30} = {}\n".format(key, value))
            else:
                f.write("  {:30} = '{}'\n".format(key, value))
        f.write("/\n")
        f.write(xyz)
        if "rawxyz" in pyinput:
            f.write(pyinput["rawxyz"])


########################################################################
_assignment = re.compile(r"([A-Za-z_]\w*)\s*=")
_quoted = re.compile(r"'[^']*'|\"[^\"]*\"")


def _strip_comment(line):
    # remove what follows a "!" outside of quotes
    end = len(line)
    pos = 0
    while pos < end:
        if line[pos] in "'\"":
            closing = line.find(line[pos], pos + 1)
            pos = end if closing < 0 else closing + 1
        elif line[pos] == "!":
            return line[:pos]
        else:
            pos += 1
    return line


def _convert_value(text):
    text = text.strip().rstrip(",").strip()
    if _quoted.fullmatch(text):
        return text[1:-1]
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(text.lower().replace("d", "e"))
    except ValueError:
        return text


def read_input_file(filename):
    """Parse a MOLGW input file into a dictionary.
    The structure written after the namelist is stored as "rawxyz"
    """
    pyinput = {}
    state = "before"  # before, namelist, after
    rawxyz = ""
    with open(filename, "r") as f:
        for line in f:
            if state == "after":
                rawxyz += line
                continue
            if state == "before":
                if not line.strip().lower().startswith("&molgw"):
                    continue
                state = "namelist"
                line = line.strip()[len("&molgw"):]
            line = _strip_comment(line)
            if line.strip() == "/":
                state = "after"
                continue
            # find assignments outside of quoted strings
            masked = _quoted.sub(lambda m: "'" * len(m.group()), line)
            matches = list(_assignment.finditer(masked))
            for i, match in enumerate(matches):
                end = matches[i + 1].start() if i + 1 < len(matches) else len(line)
                pyinput[match.group(1).lower()] = _convert_value(line[match.end():end])
    if rawxyz.strip():
        pyinput["rawxyz"] = rawxyz
    return pyinput


_structure_keywords = ("xyz", "rawxyz", "natom", "xyz_file")


########################################################################
class Molgw_input:
    """MOLGW input class"""

    def __init__(self, origin, molecule=None):
        """Input can be a python dictionary or a text file.
        An optional molgw.Molecule (or anything Molecule accepts) sets the geometry.
        """
        if isinstance(origin, dict):
            # do not add the geometry to the caller's dictionary
            self.d = origin if molecule is None else dict(origin)
        elif isinstance(origin, str) or hasattr(origin, "__fspath__"):
            self.d = read_input_file(origin)
        else:
            raise TypeError("Molgw_input should be initialized with a dictionary or a file path")
        if molecule is not None:
            present = [key for key in _structure_keywords if key in self.d]
            if present:
                raise ValueError(f"Geometry given twice: molecule and {', '.join(present)}")
            self.set_molecule(molecule)

    def set_molecule(self, molecule):
        """Set the geometry from a molgw.Molecule (angstrom), replacing the previous one"""
        if str(self.d.get("length_unit", "angstrom")).lower() != "angstrom":
            raise ValueError("Molecule coordinates are in angstrom: length_unit must be 'angstrom'")
        if self.d.get("nghost", 0):
            raise ValueError("Ghost atoms cannot be set with a Molecule")
        for key in _structure_keywords:
            self.d.pop(key, None)
        self.d["xyz"] = Molecule(molecule).to_string(precision=10)

    def __str__(self):
        return str(self.d)

    def __getitem__(self, key):
        if key not in self.d:
            raise KeyError(f"Input variable '{key}' not found in the input")
        return self.d[key]

    def __setitem__(self, key, value):
        self.d[key] = value

    def __contains__(self, key):
        return key in self.d

    def to_dict(self):
        return self.d

    def to_file(self, filename):
        return print_input_file(self.d, filename)

    ####################################################################
    def check(self):
        """Check the sanity of an input file"""
        input_keywords = get_input_keywords()
        sanity = True
        valid_keywords = list(input_keywords.keys()) + ["xyz", "rawxyz"]

        # Check keywords exist
        pyinput_lower = [k.lower() for k in self.d]
        for k in pyinput_lower:
            if k not in valid_keywords:
                print("Wrong input variable:    " + k)
                similar = difflib.get_close_matches(k, valid_keywords, n=5, cutoff=0.6)
                if similar:
                    print(" -> did you mean:    " + " ".join(similar))
                else:
                    print(" -> no similar keyword found")
                sanity = False

        # Check all mandatory keywords are there
        mandatory = [k for k, v in input_keywords.items() if v["mandatory"] == "yes"]
        for k in mandatory:
            if k not in pyinput_lower:
                print("Mandatory keyword not present:   " + k)
                sanity = False
        # Check that some sort of structure is there
        structure_kw = ["natom", "xyz_file", "xyz", "rawxyz"]
        if not any(kw in pyinput_lower for kw in structure_kw):
            print("No structural data given")
            sanity = False

        return sanity

    def run(self, **kwargs):
        from .runner import run
        from .output import Molgw_output
        return Molgw_output(run(pyinput=self.d, **kwargs))
