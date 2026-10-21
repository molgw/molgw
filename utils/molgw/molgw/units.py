##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# Unit conversions for stopping power
#
##################################################

import math

from .constants import bohr_ang, Ha_eV, c_speedlight


# time conversion
# atomic units to femtosecond
def time_au_to_fs(t_au):
    return 2.4188843265857e-2 * t_au


# femtosecond to atomic units
def time_fs_to_au(t_fs):
    return t_fs / 2.4188843265857e-2


# velocity conversion
def vel_kev_to_au(e_kev, mass=1.0):
    return (1000.0 * e_kev * 2.0 / Ha_eV / (1836.1253 * mass)) ** 0.5


def velrel_kev_to_au(e_kev, mass=1.0):
    mc2 = 1836.1253 * mass * c_speedlight**2
    e_au = 1000.0 * e_kev / Ha_eV
    return c_speedlight * (1.0 - (mc2 / (e_au + mc2)) ** 2) ** 0.5


def vel_au_to_kev(v_au, mass=1.0):
    return 0.5 * mass * 1836.1253 * v_au**2 * Ha_eV / 1000.0


# stopping cross section (S/rho) conversion
# Srim is in 1e-15 eV cm**2 /atom
def scs_srim_to_au(scs_srim):
    return scs_srim / Ha_eV * (bohr_ang * 1.0e-8) / (1.0e15 * (bohr_ang * 1.0e-8) ** 3)


def scs_au_to_srim(scs_au):
    return scs_au * Ha_eV / (bohr_ang * 1.0e-8) * (1.0e15 * (bohr_ang * 1.0e-8) ** 3)


def se_au_to_kevpernm(se_au):
    return se_au * (Ha_eV * 1.0e-3) / (bohr_ang * 0.10)


def se_kevpernm_to_au(se_kevpernm):
    return se_kevpernm / (Ha_eV * 1.0e-3) * (bohr_ang * 0.10)


# Classic Bethe-Formula in atomic units
def scs_bethe_au(v_au, nelec, ionization, charge=1.0):
    return 4.0 * math.pi * nelec * charge**2 / v_au**2 * math.log(2.0 * v_au**2 / ionization)
