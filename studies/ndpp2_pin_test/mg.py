"""Run OpenMC MG mode on each MG library at P0 and P2.

Every run uses the same seed and number of histories, so the statistical noise
is strongly correlated between libraries. Results go to mg_results.json.
Usage: python mg.py [--particles N] [--batches N] [--inactive N]
"""
import argparse
import glob
import json
import os
import re
import shutil
import tempfile

import openmc

import pin

p = argparse.ArgumentParser()
p.add_argument('--particles', type=int, default=100_000)
p.add_argument('--inactive', type=int, default=100)
p.add_argument('--batches', type=int, default=500, help='active batches')
p.add_argument('--threads', type=int, default=None)
args = p.parse_args()

results = {}
if os.path.exists('mg_results.json'):
    results = json.load(open('mg_results.json'))

for path in sorted(glob.glob('mg/*.h5')):
    method, active = re.match(r'mg/(\w+?)_(\d+)\.h5', path).groups()
    for order in (0, 2):
        key = f'{method}/{active}/P{order}'
        if key in results:
            continue
        mats = []
        for m in pin.materials:
            mg = openmc.Material(name=m.name)
            mg.set_density('macro', 1.0)
            mg.add_macroscopic(m.name)
            mats.append(mg)
        by_name = {m.name: m for m in mats}
        geom = pin.geometry()
        for cell in geom.get_all_cells().values():
            cell.fill = by_name[cell.fill.name]
        model = openmc.Model(geometry=geom,
                             materials=openmc.Materials(mats))
        model.materials.cross_sections = os.path.abspath(path)
        s = model.settings
        s.energy_mode = 'multi-group'
        s.max_order = order
        s.particles = args.particles
        s.inactive = args.inactive
        s.batches = args.inactive + args.batches
        s.seed = 1
        s.source = openmc.IndependentSource(
            space=openmc.stats.Box((-0.4, -0.4, -1), (0.4, 0.4, 1)),
            constraints={'fissionable': True})
        s.output = {'summary': False, 'tallies': False}
        with tempfile.TemporaryDirectory() as d:
            sp = model.run(cwd=d, threads=args.threads, output=False)
            with openmc.StatePoint(sp) as f:
                results[key] = [f.keff.n, f.keff.s]
        print(key, results[key], flush=True)
        json.dump(results, open('mg_results.json', 'w'), indent=1)
