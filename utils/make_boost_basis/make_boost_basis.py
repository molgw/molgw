#!/usr/bin/env python3
"""
Generate a boost-polarized basis set from a MOLGW basis file (e.g. cc-pVnZ-PP -> boostnZ).

In RT-TDDFT with a moving basis, the Gaussian functions of a projectile follow the nucleus
but carry no electron translation factor exp(i v.r).
The electrons that travel with the projectile, exp(i v.r) chi(r - v t), are then poorly represented.
Expanding the translation factor along the direction of motion z,
    exp(i v z) chi = chi + i v z chi - v**2/2 z**2 chi + ...,
the basis has to describe the functions z**k chi of the occupied orbitals chi.
For a Cartesian Gaussian, z**k x**a y**b z**c exp(-alpha r**2) = x**a y**b z**(c+k) exp(-alpha r**2):
z**k only raises the angular momentum from l to l+k and keeps the exponent.

The script therefore adds, for the selected orders k and source angular momenta l,
a copy of every shell of angular momentum l with angular momentum l+k, the same exponents,
and the contraction coefficients c * alpha**(-k/2)
(MOLGW coefficients refer to normalized primitives, whose norm scales as alpha**((2l+3)/4)).

To avoid near linear dependencies, an added shell made of a single primitive is dropped
when its exponent lies within a factor RHO of an existing single primitive with the same angular momentum
(original or already added). Contracted shells are always kept.

See boost_basis_sets.tex in the same folder for the derivation and the tests.
"""
import argparse
import math
import os
import sys


DEFAULT_ORDERS = ['1:0,1,2', '2:2']   # z * (s, p, d) -> p, d, f   and   z**2 * d -> g
DEFAULT_PRUNE  = 1.25
DEFAULT_LMAX   = 8                    # MOLGW_LMAX in the default MOLGW compilation
AM_NAMES       = 'spdfghiklm'


def am_name(l):
    return AM_NAMES[l] if l < len(AM_NAMES) else str(l)


def read_basis(filename):
    """Read a MOLGW basis file: number of shells, then for each shell 'nprim l' and nprim lines 'exponent coefficient'."""
    with open(filename) as f:
        tok = f.read().split()
    nshell = int(tok[0])
    i = 1
    shells = []
    for _ in range(nshell):
        nprim, l = int(tok[i]), int(tok[i+1])
        i += 2
        prim = [(float(tok[i+2*k]), float(tok[i+2*k+1])) for k in range(nprim)]
        i += 2 * nprim
        shells.append((l, prim))
    return shells


def write_basis(filename, shells):
    with open(filename, 'w') as f:
        f.write('%d\n' % len(shells))
        for l, prim in shells:
            f.write('%d  %d\n' % (len(prim), l))
            for a, c in prim:
                f.write('    %.8e    %.8e\n' % (a, c))


def parse_order(text):
    """'K:L1,L2,...' -> (K, [L1, L2, ...])"""
    try:
        k, ls = text.split(':')
        k = int(k)
        ls = [int(l) for l in ls.split(',') if l.strip() != '']
    except ValueError:
        raise argparse.ArgumentTypeError("invalid order '%s': expected K:L1,L2,... (e.g. 1:0,1,2)" % text)
    if k < 1 or any(l < 0 for l in ls):
        raise argparse.ArgumentTypeError("invalid order '%s': K must be >= 1 and L >= 0" % text)
    return k, ls


def boost(shells, orders, prune, lmax):
    """Return the boosted shell list, the list of added shells and the list of dropped/skipped shells."""
    candidates = []
    for k, ls in orders:
        candidates += [(l + k, [(a, c / a**(0.5 * k)) for a, c in prim], k, l) for l, prim in shells if l in ls]

    result = list(shells)
    added, dropped = [], []
    for lnew, prim, k, lsrc in candidates:
        label = '%s->%s (z**%d)' % (am_name(lsrc), am_name(lnew), k)
        if lnew > lmax:
            dropped.append((lnew, prim, label, 'l > lmax'))
            continue
        if prune > 1.0 and len(prim) == 1 and any(
                ll == lnew and len(q) == 1 and max(prim[0][0] / q[0][0], q[0][0] / prim[0][0]) < prune
                for ll, q in result):
            dropped.append((lnew, prim, label, 'pruned'))
            continue
        result.append((lnew, prim))
        added.append((lnew, prim, label))
    return result, added, dropped


def describe(prim):
    if len(prim) == 1:
        return 'exponent %.4g' % prim[0][0]
    return '%d primitives, exponents %.4g ... %.4g' % (len(prim), prim[0][0], prim[-1][0])


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""examples (from the MOLGW root folder):
  # Kr_boostDZ, Kr_boostTZ, Kr_boostQZ: default parameters
  utils/make_boost_basis/make_boost_basis.py basis/Kr_cc-pVQZ-PP basis/Kr_boostQZ

  # Kr_boost5Z: the default pruning leaves near linear dependencies, use a larger factor
  utils/make_boost_basis/make_boost_basis.py basis/Kr_cc-pV5Z-PP basis/Kr_boost5Z --prune 1.4

  # add the third order on the d shells (d->h) on top of the defaults
  utils/make_boost_basis/make_boost_basis.py basis/Kr_cc-pVQZ-PP Kr_boostQZ_dh --order 1:0,1,2 --order 2:2 --order 3:2

  # first order only, without pruning
  utils/make_boost_basis/make_boost_basis.py basis/Kr_cc-pVQZ-PP Kr_boostQZ_l1 --order 1:0,1,2 --prune 1

checks to perform on the new basis (isolated projectile, tddft_wfn_t0='STATIONARY'):
  - the output should read 'Retaining N among N': no overcompleteness filtering
    (otherwise increase --prune)
  - the boost diagnostic 'Ratio (1 for a complete basis)' printed after the stationary loop
""")
    parser.add_argument('input', help='MOLGW basis file to start from (e.g. basis/Kr_cc-pVQZ-PP)')
    parser.add_argument('output', help='boost-polarized basis file to write (e.g. basis/Kr_boostQZ)')
    parser.add_argument('--order', dest='orders', metavar='K:L[,L...]', action='append', type=parse_order,
                        help='multiply the shells of angular momentum L by z**K, which adds shells of angular momentum L+K. '
                             'Can be repeated. Default: --order %s' % ' --order '.join(DEFAULT_ORDERS))
    parser.add_argument('--prune', metavar='RHO', type=float, default=DEFAULT_PRUNE,
                        help='drop an added single-primitive shell whose exponent is within a factor RHO of an existing '
                             'single primitive of the same angular momentum. RHO <= 1 disables the pruning (default: %(default)s)')
    parser.add_argument('--lmax', metavar='LMAX', type=int, default=DEFAULT_LMAX,
                        help='maximum angular momentum of an added shell; higher ones are skipped. '
                             'It should not exceed MOLGW_LMAX of the MOLGW compilation (default: %(default)s)')
    parser.add_argument('--force', action='store_true', help='overwrite the output file if it exists')
    parser.add_argument('-v', '--verbose', action='store_true', help='list the added and the dropped shells')
    args = parser.parse_args()

    orders = args.orders if args.orders is not None else [parse_order(o) for o in DEFAULT_ORDERS]

    if os.path.exists(args.output) and not args.force:
        sys.exit('%s already exists: use --force to overwrite it' % args.output)

    shells = read_basis(args.input)
    new, added, dropped = boost(shells, orders, args.prune, args.lmax)
    write_basis(args.output, new)

    print('%s: %d shells -> %s: %d shells (%d added, %d dropped)'
          % (args.input, len(shells), args.output, len(new), len(added), len(dropped)))
    print('  orders: %s   prune: %g   lmax: %d'
          % (' '.join('%d:%s' % (k, ','.join(str(l) for l in ls)) for k, ls in orders), args.prune, args.lmax))
    if args.verbose:
        for lnew, prim, label in added:
            print('  added   %-14s %s' % (label, describe(prim)))
    for lnew, prim, label, reason in dropped:
        if args.verbose or reason == 'l > lmax':
            print('  dropped %-14s %s  (%s)' % (label, describe(prim), reason))
        else:
            print('  dropped %-14s %s' % (label, describe(prim)))


if __name__ == '__main__':
    main()
