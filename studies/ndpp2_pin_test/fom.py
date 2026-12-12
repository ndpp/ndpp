"""Figures of merit as defined in the thesis (Eq. 6.1, FOM = 1 / (R^2 T)).

Cross-section FOM (thesis Figs. 6.86-6.97): for each outgoing group of the
nu-scatter row of incoming group g, R is the relative standard deviation of
that element at the last statepoint and T the CPU time (wall time x threads,
in hours) the method would need on its own for the same histories. T comes
from the per-method timing runs, since the production run tallies all four
methods at once.

Eigenvalue FOM (thesis Fig. 6.98): deviation of each method's MG P2 k-eff
from its own final value against CPU time, and the time after which it stays
within 10 pcm.

Usage: python fom.py NDPP_LIBRARY RATES_JSON [--threads 24]
RATES_JSON maps each method (analog, ndpp_tl, ndpp_coll, consistent) to its
active rate in particles/s when tallied alone with --threads threads.
"""
import argparse
import glob
import json
import os

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

p = argparse.ArgumentParser()
p.add_argument('ndpp_library')
p.add_argument('rates')
p.add_argument('--threads', type=int, default=24)
p.add_argument('--particles', type=int, default=10_000)
p.add_argument('--groups', type=int, nargs='+', default=[4, 14, 44])
args = p.parse_args()

STYLE = {'analog': ('Analog', 'tab:red'),
         'ndpp_tl': ('NDPP track-length', 'tab:blue'),
         'ndpp_coll': ('NDPP collision', 'tab:green'),
         'consistent': ('Consistent', 'tab:purple')}
LABEL = {'fuel': 'Fuel', 'moderator': 'Moderator', 'gap': 'Gap'}

rates = json.load(open(args.rates))
with h5py.File(args.ndpp_library, 'r') as f:
    edges = f['group structure'][()]
# MGXS order groups from high to low energy
edges_desc = edges[::-1]

batches = sorted(int(os.path.basename(f)[:-4]) for f in glob.glob('data/*.npz'))
final = np.load(f'data/{batches[-1]}.npz')
os.makedirs('figures', exist_ok=True)


def cpu_hours(method, active_batches):
    """CPU hours for the method alone to run the given active batches"""
    wall = active_batches * args.particles / rates[method]
    return wall * args.threads / 3600.0


summary = {'cpu_hours_final': {m: cpu_hours(m, batches[-1]) for m in rates},
           'xs_fom_median_ratio_to_analog': {},
           'keff_hours_to_10pcm': {}}

for mat in ('fuel', 'moderator'):
    for g in args.groups:
        for l in (0, 2):
            fig, ax = plt.subplots(figsize=(6.4, 4.4))
            fom = {}
            for m in STYLE:
                if m not in rates:
                    continue
                x = final[f'{m}/{mat}/mean'][g - 1, :, l]
                s = final[f'{m}/{mat}/std_dev'][g - 1, :, l]
                with np.errstate(divide='ignore', invalid='ignore'):
                    r = np.abs(s / x)
                    fom[m] = np.where((x != 0) & (s > 0),
                                      1.0 / (r**2 * cpu_hours(m, batches[-1])),
                                      np.nan)
                label, color = STYLE[m]
                # edges_desc[k], edges_desc[k+1] bound outgoing group k+1
                y = np.append(fom[m], fom[m][-1])
                ax.step(edges_desc * 1e-6, y, where='post', color=color,
                        label=label)
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.set_xlim(1e-9, 20)
            ax.set_xlabel('Outgoing Energy [MeV]')
            ax.set_ylabel('Figure of merit [1/CPU-hour]')
            ax.set_title(f'P{l} Figure-of-Merit Comparison in '
                         f'{LABEL[mat]} for Group {g}')
            ax.grid(True, which='both', alpha=0.3)
            ax.legend(fontsize=8)
            fig.tight_layout()
            fig.savefig(f'figures/fom_{mat}_g{g}_P{l}.png', dpi=150)
            plt.close(fig)
            for m in fom:
                both = np.isfinite(fom[m]) & np.isfinite(fom['analog'])
                if both.any():
                    summary['xs_fom_median_ratio_to_analog'][
                        f'{mat}/g{g}/P{l}/{m}'] = float(np.median(
                            fom[m][both] / fom['analog'][both]))

# Eigenvalue FOM
if os.path.exists('mg_results.json'):
    res = json.load(open('mg_results.json'))
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for m in STYLE:
        if m not in rates:
            continue
        pts = sorted((b, res[f'{m}/{b}/P2'][0]) for b in batches
                     if f'{m}/{b}/P2' in res)
        if not pts:
            continue
        b, k = np.array(pts).T
        dev = 1e5 * (k - k[-1]) / k[-1]
        t = cpu_hours(m, b)
        outside = np.flatnonzero(np.abs(dev) > 10.0)
        t10 = float(t[outside[-1] + 1]) if len(outside) else float(t[0])
        summary['keff_hours_to_10pcm'][m] = t10
        label, color = STYLE[m]
        ax.plot(t, dev, color=color, label=f'{label} ({t10:.2g} CPU-h)')
    for y in (-10, 10):
        ax.axhline(y, color='k', lw=0.8)
    ax.set_xscale('log')
    ax.set_xlabel('Active Batch Calculation Time [CPU-Hours]')
    ax.set_ylabel('Deviation from own final value [pcm]')
    ax.set_title('OpenMC CE and MG Eigenvalue Errors for P2')
    ax.grid(True, which='both', alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig('figures/keff_fom_P2.png', dpi=150)
    plt.close(fig)

json.dump(summary, open('fom_summary.json', 'w'), indent=1)
print(json.dumps(summary['keff_hours_to_10pcm'], indent=1))
