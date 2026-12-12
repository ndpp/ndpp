"""Diagnostic 1: first-flight scattering of H1 with c_H_in_H2O (600 K).

Builds one fixed-source model per E0 in d1/E<E0>/. Analog tallies use
CollisionFilter([1]) (OpenMC increments n_collision before scoring the
collision), tracklength tallies use CollisionFilter([0]) (pre-collision
flight). Usage: python d1_model.py E0 [particles_per_batch batches]
"""
import sys
from pathlib import Path
import h5py
import numpy as np
import openmc

LIB = Path(__file__).resolve().parent.parent / 'ndpp_lib.h5'
E0 = float(sys.argv[1])
npb = int(sys.argv[2]) if len(sys.argv) > 2 else 1_000_000
nb = int(sys.argv[3]) if len(sys.argv) > 3 else 10

with h5py.File(LIB, 'r') as f:
    edges = f['group structure'][()]

d = Path(__file__).resolve().parent / 'd1' / f'E{E0:g}'
d.mkdir(parents=True, exist_ok=True)

m = openmc.Material(name='H1 + c_H_in_H2O')
m.add_nuclide('H1', 1.0)
m.set_density('atom/b-cm', 0.0669)
m.add_s_alpha_beta('c_H_in_H2O')
m.temperature = 600.0

box = openmc.model.RectangularParallelepiped(-50, 50, -50, 50, -50, 50,
                                             boundary_type='reflective')
cell = openmc.Cell(fill=m, region=-box)
geom = openmc.Geometry([cell])

s = openmc.Settings()
s.run_mode = 'fixed source'
s.particles = npb
s.batches = nb
s.source = openmc.IndependentSource(
    space=openmc.stats.Point((0., 0., 0.)),
    angle=openmc.stats.Isotropic(),
    energy=openmc.stats.Discrete([E0], [1.0]))
s.temperature = {'method': 'nearest', 'tolerance': 1.0, 'default': 600.0}
s.seed = 7

eout = openmc.EnergyoutFilter(edges)
leg = openmc.LegendreFilter(5)
c1 = openmc.CollisionFilter([1])
c0 = openmc.CollisionFilter([0])

ta = openmc.Tally(name='analog')
ta.filters = [c1, eout, leg]
ta.scores = ['scatter']
ta.estimator = 'analog'

tn = openmc.Tally(name='ndpp')
tn.filters = [c0, eout, leg]
tn.scores = ['ndpp-scatter']
tn.estimator = 'tracklength'

tt = openmc.Tally(name='norm')
tt.filters = [c0]
tt.scores = ['scatter', 'total', 'flux']
tt.estimator = 'tracklength'

tc = openmc.Tally(name='analog_count')
tc.filters = [c1]
tc.scores = ['scatter', 'events']
tc.estimator = 'analog'

tallies = openmc.Tallies([ta, tn, tt, tc], ndpp_library=LIB)
model = openmc.Model(geometry=geom, materials=openmc.Materials([m]),
                     settings=s, tallies=tallies)
model.export_to_model_xml(d / 'model.xml')
print(d)
