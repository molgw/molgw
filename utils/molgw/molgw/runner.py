##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# Run MOLGW from python
#
##################################################

import hashlib
import json
import os
import pathlib
import shutil
import subprocess
import warnings

from .config import find_executable
from .errors import MolgwError
from .inputfile import print_input_file
from ._yaml import load_yaml_file


########################################################################
# Two possibilities to feed "run"
# by priority order
# 1. provide a python dict `pyinput` that contains the input parameters
# 2. provide a text file with `inputfile`
#
def run(inputfile="molgw.in", outputfile="", yamlfile="", pyinput={}, mpirun="",
        executable_path="", openmp=1, tmp="", keep_tmp=False, **kwargs):
    """Run MOLGW in a temporary folder and return the content of molgw.yaml as a dictionary.
    Raises MolgwError if MOLGW fails (the temporary folder is then kept).
    """
    if kwargs:
        warnings.warn(f"run(): unknown arguments ignored: {', '.join(kwargs)}")

    if pyinput:
        text = json.dumps(pyinput, sort_keys=True)
        key = hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]
    else:
        path = pathlib.Path(inputfile)
        if not path.is_file():
            raise FileNotFoundError(f"Input file {inputfile} does not exist and no dictionary was given")
        key = hashlib.sha256(path.read_bytes()).hexdigest()[:16]

    tmp_path = pathlib.Path(tmp) if tmp else pathlib.Path("tmp_" + key)
    tmp_path.mkdir(exist_ok=True)

    exe_local = find_executable(executable_path)
    if pyinput:
        print_input_file(pyinput, tmp_path / inputfile)
    else:
        shutil.copy(inputfile, tmp_path / pathlib.Path(inputfile).name)
        inputfile = pathlib.Path(inputfile).name

    env = dict(os.environ, OMP_NUM_THREADS=str(openmp), MKL_NUM_THREADS=str(openmp))
    cmd = (mpirun.split() if mpirun else []) + [exe_local, str(inputfile)]
    process = subprocess.run(cmd, cwd=tmp_path, env=env, capture_output=True, text=True)

    if outputfile:
        pathlib.Path(outputfile).write_text(process.stdout)
    else:
        (tmp_path / "molgw.out").write_text(process.stdout)

    if process.returncode != 0:
        raise MolgwError(f"MOLGW failed with code {process.returncode} in {tmp_path}:\n{process.stderr}")
    # gfortran always reports signalling floating-point exceptions: skip that note
    stderr = "\n".join(line for line in process.stderr.splitlines()
                       if line.strip() and not line.startswith("Note: The following floating-point exceptions"))
    if stderr:
        print(stderr)

    if yamlfile:
        shutil.copy(tmp_path / "molgw.yaml", yamlfile)
    try:
        results = load_yaml_file(tmp_path / "molgw.yaml")
    except Exception:
        warnings.warn(f"molgw.yaml file is missing or corrupted in {tmp_path}")
        results = {}
    if not keep_tmp:
        shutil.rmtree(tmp_path)
    return results
