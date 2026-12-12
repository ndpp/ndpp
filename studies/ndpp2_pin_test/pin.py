"""CASL problem 1B pin cell (thesis Appendix A) with MGXS tallies for four
scattering methods: analog ('simple'), NDPP track-length, NDPP collision and
consistent. Writes the model XML and pickled mgxs Libraries into ./ce.

Usage: python pin.py NDPP_LIBRARY [--batches N] [--inactive N] [--particles N]
"""
import argparse
import os
import pickle

import h5py
import numpy as np
import openmc
import openmc.mgxs

p = argparse.ArgumentParser()
p.add_argument('ndpp_library')
p.add_argument('--particles', type=int, default=10_000)
p.add_argument('--inactive', type=int, default=1900)
p.add_argument('--batches', type=int, default=100_000,
               help='active batches')
p.add_argument('--dir', default='ce')
p.add_argument('--temperature', type=float, default=600.0)
p.add_argument('--methods', nargs='*',
               default=['analog', 'ndpp_tl', 'ndpp_coll', 'consistent'],
               help='scattering methods to tally (none: only the common '
                    'MGXS tallies)')
p.add_argument('--no-tallies', action='store_true')
p.add_argument('--test', action='store_true',
               help='keep only H1, O16 and U235 (pipeline test data)')
args = p.parse_args() if __name__ == '__main__' else p.parse_args([''])

T = args.temperature

fuel = openmc.Material(name='fuel', temperature=T)
for nuc, n in [('U234', 6.11864e-6), ('U235', 7.18132e-4),
               ('U236', 3.29861e-6), ('U238', 2.21546e-2),
               ('O16', 4.57642e-2)]:
    fuel.add_nuclide(nuc, n)
fuel.set_density('sum')

# CASL VERA problem 1B gap helium
gap = openmc.Material(name='gap', temperature=T)
gap.add_nuclide('He4', 2.68714e-5)
gap.set_density('sum')

clad = openmc.Material(name='clad', temperature=T)
for nuc, n in [
        ('Zr90', 2.18865e-2), ('Zr91', 4.77292e-3), ('Zr92', 7.29551e-3),
        ('Zr94', 7.39335e-3), ('Zr96', 1.19110e-3),
        ('Sn112', 4.68066e-6), ('Sn114', 3.18478e-6), ('Sn115', 1.64064e-6),
        ('Sn116', 7.01616e-5), ('Sn117', 3.70592e-5), ('Sn118', 1.16872e-4),
        ('Sn119', 4.14504e-5), ('Sn120', 1.57212e-4), ('Sn122', 2.23417e-5),
        ('Sn124', 2.79392e-5),
        ('Fe54', 8.68307e-6), ('Fe56', 1.36306e-4), ('Fe57', 3.14789e-6),
        ('Fe58', 4.18926e-7),
        ('Cr50', 3.30121e-6), ('Cr52', 6.36606e-5), ('Cr53', 7.21860e-6),
        ('Cr54', 1.79686e-6),
        ('Hf174', 3.54138e-9), ('Hf176', 1.16423e-7), ('Hf177', 4.11686e-7),
        ('Hf178', 6.03806e-7), ('Hf179', 3.01460e-7), ('Hf180', 7.76449e-7)]:
    clad.add_nuclide(nuc, n)
clad.set_density('sum')

mod = openmc.Material(name='moderator', temperature=T)
for nuc, n in [('H1', 4.41459e-2), ('O16', 2.20729e-2),
               ('B10', 9.52537e-6), ('B11', 3.83408e-5)]:
    mod.add_nuclide(nuc, n)
mod.set_density('sum')
mod.add_s_alpha_beta('c_H_in_H2O')

materials = openmc.Materials([fuel, gap, clad, mod])

if args.test:
    for m in materials:
        for nuc in m.get_nuclides():
            if nuc not in ('H1', 'O16', 'U235'):
                m.remove_nuclide(nuc)
        if not m.nuclides:
            m.add_nuclide('O16', 1e-5)


def geometry():
    r_fuel = openmc.ZCylinder(r=0.4096)
    r_clad_in = openmc.ZCylinder(r=0.418)
    r_clad_out = openmc.ZCylinder(r=0.475)
    box = openmc.model.RectangularPrism(1.26, 1.26, boundary_type='reflective')
    cells = [openmc.Cell(name='fuel', fill=fuel, region=-r_fuel),
             openmc.Cell(name='gap', fill=gap, region=+r_fuel & -r_clad_in),
             openmc.Cell(name='clad', fill=clad,
                         region=+r_clad_in & -r_clad_out),
             openmc.Cell(name='moderator', fill=mod, region=+r_clad_out & -box)]
    return openmc.Geometry(cells)


if __name__ == '__main__':
    os.makedirs(args.dir, exist_ok=True)
    model = openmc.Model(geometry=geometry(), materials=materials)
    s = model.settings
    s.particles = args.particles
    s.inactive = args.inactive
    s.batches = args.inactive + args.batches
    s.temperature = {'default': T, 'method': 'nearest', 'tolerance': 1.0}
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box((-0.4, -0.4, -1), (0.4, 0.4, 1)),
        constraints={'fissionable': True})
    # Statepoints at about 10 per decade of active batches
    decades = np.log10(args.batches)
    active = np.unique(np.round(np.logspace(
        min(1.0, decades), decades, max(int(10 * decades) - 9, 1))))
    s.statepoint = {'batches': [int(args.inactive + b) for b in active]}

    # Group structure: the NDPP library's
    with h5py.File(args.ndpp_library, 'r') as f:
        edges = f['group structure'][()]
        order = int(f.attrs['order'])
    assert order >= 2, order
    groups = openmc.mgxs.EnergyGroups(edges)

    common = ['total', 'absorption', 'nu-fission', 'fission', 'chi']
    methods = {
        'analog': (['scatter matrix', 'nu-scatter matrix'], None),
        'ndpp_tl': (['ndpp scatter matrix', 'ndpp nu-scatter matrix'],
                    'tracklength'),
        'ndpp_coll': (['ndpp scatter matrix', 'ndpp nu-scatter matrix'],
                      'collision'),
        'consistent': (['consistent scatter matrix',
                        'consistent nu-scatter matrix'], None),
    }
    model.tallies = openmc.Tallies()
    libs = {}
    methods = {k: v for k, v in methods.items() if k in args.methods}
    if not methods and not args.no_tallies:
        methods = {'common': ([], None)}
    if args.no_tallies:
        methods = {}
    for name, (types, estimator) in methods.items():
        lib = openmc.mgxs.Library(model.geometry, name=name)
        lib.energy_groups = groups
        lib.mgxs_types = common + types
        lib.domain_type = 'material'
        lib.domains = [fuel, gap, clad, mod]
        lib.correction = None
        lib.legendre_order = 2
        lib.by_nuclide = False
        lib.ndpp_library = args.ndpp_library
        lib.build_library()
        if estimator is not None:
            for mat in lib.domains:
                for t in types:
                    lib.get_mgxs(mat, t).estimator = estimator
        lib.add_to_tallies(model.tallies, merge=True)
        libs[name] = lib

    model.export_to_model_xml(os.path.join(args.dir, 'model.xml'))
    with open(os.path.join(args.dir, 'libraries.pkl'), 'wb') as f:
        pickle.dump(libs, f)
    print(f'{len(model.tallies)} tallies; statepoints at active batches',
          [int(b) for b in active])
