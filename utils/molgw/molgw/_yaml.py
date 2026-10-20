##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# YAML loader/dumper (C version when available)
#
##################################################

try:
    from yaml import load, dump
except ImportError as e:
    raise ImportError('import yaml failed. Please install this module, for instance with "pip install PyYAML".') from e
try:
    from yaml import CLoader as Loader, CDumper as Dumper
except ImportError:
    from yaml import Loader, Dumper


def load_yaml_file(filename):
    with open(filename, "r") as stream:
        return load(stream, Loader=Loader)
