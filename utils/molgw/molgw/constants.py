##################################################
#
# This file is part of MOLGW
# Author: Fabien Bruneval
#
# Physical constants and periodic table
#
##################################################

bohr_ang = 0.52917721092
Ha_eV = 27.21138505
c_speedlight = 137.035999074  # speed of light in atomic units (fine-structure constant inverse)

periodic_table = [ 'H',                                                                                                  'He',
                   'Li', 'Be',                                                              'B',  'C',  'N',  'O',  'F', 'Ne',
                   'Na', 'Mg',                                                             'Al', 'Si',  'P',  'S', 'Cl', 'Ar',
                    'K', 'Ca', 'Sc', 'Ti',  'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', 'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr',
                   'Rb', 'Sr',  'Y', 'Zr', 'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', 'In', 'Sn', 'Sb', 'Te',  'I', 'Xe',
                   'Cs', 'Ba',
                   'La', 'Ce', 'Pr', 'Nd', 'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho', 'Er', 'Tm', 'Yb',
                   'Lu', 'Hf', 'Ta',  'W', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', 'Tl', 'Pb', 'Bi', 'Po', 'At', 'Rn',
                   'Fr', 'Ra',
                   'Ac', 'Th', 'Pa',  'U', 'Np', 'Pu', 'Am', 'Cm', 'Bk', 'Cf', 'Es', 'Fm', 'Md', 'No',
                   'Lr', 'Rf', 'Db', 'Sg', 'Bh', 'Hs', 'Mt'
                ]
z_element = {element: index + 1 for index, element in enumerate(periodic_table)}


def get_element_symbol(z):
    return periodic_table[int(z) - 1]
