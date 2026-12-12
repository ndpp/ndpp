"""Diagnostic 2: first-collision scattering of U238 or U235 alone at 600 K.
Usage: python d2_model.py NUCLIDE E0 [particles_per_batch batches]"""
import sys
from pathlib import Path
import openmc
from common import EDGES, LIB

nuc = sys.argv[1]
spec = sys.argv[2]
GRP = {'g3': (2.354e6, 4.304e6), 'g4': (1.356e6, 2.354e6)}
E0 = None if spec in GRP else float(spec)
npb = int(sys.argv[3]) if len(sys.argv) > 3 else 1_000_000
nb = int(sys.argv[4]) if len(sys.argv) > 4 else 10
d = Path(__file__).resolve().parent / 'd2' / (f'{nuc}_E{E0:g}' if E0 else f'{nuc}_{spec}')
d.mkdir(parents=True, exist_ok=True)

m = openmc.Material()
m.add_nuclide(nuc, 1.0)
m.set_density('atom/b-cm', 0.0223)
m.temperature = 600.0
box = openmc.model.RectangularParallelepiped(-50, 50, -50, 50, -50, 50,
                                             boundary_type='reflective')
geom = openmc.Geometry([openmc.Cell(fill=m, region=-box)])
s = openmc.Settings()
s.run_mode = 'fixed source'
s.particles = npb
s.batches = nb
s.source = openmc.IndependentSource(
    space=openmc.stats.Point((0., 0., 0.)), angle=openmc.stats.Isotropic(),
    energy=openmc.stats.Discrete([E0], [1.0]) if E0 else openmc.stats.Uniform(*GRP[spec]))
s.temperature = {'method': 'nearest', 'tolerance': 1.0, 'default': 600.0}
# Analog scatter uses wgt_last, so killing after the first collision below
# 10 keV does not bias first-collision tallies; it only shortens histories.
s.cutoff = {'energy_neutron': 1.0e4}
s.seed = 13
s.create_fission_neutrons = False  # pure U235 is supercritical

eout = openmc.EnergyoutFilter(EDGES)
leg = openmc.LegendreFilter(5)
c1 = openmc.CollisionFilter([1]); c0 = openmc.CollisionFilter([0])
ta = openmc.Tally(name='analog'); ta.filters = [c1, eout, leg]
ta.scores = ['scatter']; ta.estimator = 'analog'
tn = openmc.Tally(name='ndpp'); tn.filters = [c0, eout, leg]
tn.scores = ['ndpp-scatter']; tn.estimator = 'tracklength'
tt = openmc.Tally(name='norm'); tt.filters = [c0]
tt.scores = ['scatter', 'elastic', 'flux']; tt.estimator = 'tracklength'
tallies = openmc.Tallies([ta, tn, tt], ndpp_library=LIB)
openmc.Model(geometry=geom, materials=openmc.Materials([m]), settings=s,
             tallies=tallies).export_to_model_xml(d / 'model.xml')
print(d)
