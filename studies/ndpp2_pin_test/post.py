"""Turn each statepoint into MG libraries and scattering-matrix data.

For every statepoint in ce/ and every method, writes
  mg/<method>_<active batches>.h5     MGXS library for OpenMC MG mode
  data/<active batches>.npz           nu-scatter matrices (mean, std) and keff
Usage: python post.py [--jobs N]
"""
import argparse
import glob
import os
import pickle
import re
from multiprocessing import Pool

import numpy as np
import openmc

p = argparse.ArgumentParser()
p.add_argument('--jobs', type=int, default=8)
p.add_argument('--dir', default='ce')
args = p.parse_args()

SCATTER_TYPE = {'analog': 'nu-scatter matrix',
                'ndpp_tl': 'ndpp nu-scatter matrix',
                'ndpp_coll': 'ndpp nu-scatter matrix',
                'consistent': 'consistent nu-scatter matrix'}


def process(path):
    with open(os.path.join(args.dir, 'libraries.pkl'), 'rb') as f:
        libs = pickle.load(f)
    data = {}
    with openmc.StatePoint(path) as sp:
        active = sp.current_batch - sp.n_inactive
        out = f'data/{active}.npz'
        if os.path.exists(out):
            return active
        data['keff'] = np.array([sp.keff.n, sp.keff.s])
        data['runtime'] = np.array(sp.runtime['active batches'])
        for name, lib in libs.items():
            lib.load_from_statepoint(sp)
            names = [m.name for m in lib.domains]
            mg = lib.create_mg_library(xs_type='macro', xsdata_names=names)
            mg.export_to_hdf5(f'mg/{name}_{active}.h5')
            for mat in lib.domains:
                mgxs = lib.get_mgxs(mat, SCATTER_TYPE[name])
                for value in ('mean', 'std_dev'):
                    data[f'{name}/{mat.name}/{value}'] = mgxs.get_xs(
                        xs_type='macro', value=value)
    np.savez(out, **data)
    return active


if __name__ == '__main__':
    os.makedirs('mg', exist_ok=True)
    os.makedirs('data', exist_ok=True)
    paths = sorted(glob.glob(os.path.join(args.dir, 'statepoint.*.h5')),
                   key=lambda s: int(re.findall(r'(\d+)\.h5$', s)[0]))
    with Pool(args.jobs) as pool:
        for active in pool.imap_unordered(process, paths):
            print('done', active, flush=True)
