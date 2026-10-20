##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# Locate the MOLGW installation: executable and input_variables.yaml
#
##################################################

import os
import pathlib
import shutil

from .errors import MolgwError

# Root of the source tree when the package is used from there (editable install)
molgw_rootfolder = str(pathlib.Path(__file__).resolve().parent.parent.parent.parent)


def _root_candidates():
    if "MOLGW_ROOT" in os.environ:
        yield pathlib.Path(os.environ["MOLGW_ROOT"])
    yield pathlib.Path(molgw_rootfolder)


def find_executable(executable_path=""):
    """Return the molgw executable path.
    Priority: argument, $MOLGW_EXE, $MOLGW_ROOT/molgw, source tree, molgw in $PATH
    """
    if executable_path:
        return str(executable_path)
    if "MOLGW_EXE" in os.environ:
        return os.environ["MOLGW_EXE"]
    for root in _root_candidates():
        if (root / "molgw").is_file():
            return str(root / "molgw")
    in_path = shutil.which("molgw")
    if in_path:
        return in_path
    raise MolgwError("molgw executable not found: set MOLGW_EXE or pass executable_path")


def find_input_variables_yaml():
    """Return the path to src/input_variables.yaml or None"""
    for root in _root_candidates():
        path = root / "src" / "input_variables.yaml"
        if path.is_file():
            return path
    return None
