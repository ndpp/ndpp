"""Figures like thesis Figs. 6.52-6.79, from data/*.npz and mg_results.json.

Scattering figures: for incoming group g, material and moment l, the solid
line is the deviation of the outgoing nu-scatter row from the reference (the
analog row at the last statepoint), ||x - x_ref|| / ||x_ref||, and the dotted
line is the reported 95% relative uncertainty, 1.96 ||sigma|| / ||x||, both in
percent, with root-sum-squares taken over all outgoing groups.
Usage: python plot.py [--groups 4 14 44]
"""
import argparse
import glob
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

p = argparse.ArgumentParser()
p.add_argument('--groups', type=int, nargs='+', default=[4, 14, 44])
p.add_argument('--particles', type=int, default=10_000)
args = p.parse_args()

STYLE = {'analog': ('Analog', 'tab:red'),
         'ndpp_tl': ('NDPP track-length', 'tab:blue'),
         'ndpp_coll': ('NDPP collision', 'tab:green'),
         'consistent': ('Consistent', 'tab:purple')}
LABEL = {'fuel': 'Fuel', 'moderator': 'Moderator', 'gap': 'Gap'}

batches = sorted(int(os.path.basename(f)[:-4]) for f in glob.glob('data/*.npz'))
data = [np.load(f'data/{b}.npz') for b in batches]
batches = np.array(batches)
os.makedirs('figures', exist_ok=True)


def rss(x):
    return np.sqrt(np.sum(np.square(x)))


def scatter_figure(mat, g, l, methods, fname):
    ref = data[-1][f'analog/{mat}/mean'][g - 1, :, l]
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for m in methods:
        label, color = STYLE[m]
        dev, err = [], []
        for d in data:
            x = d[f'{m}/{mat}/mean'][g - 1, :, l]
            s = d[f'{m}/{mat}/std_dev'][g - 1, :, l]
            dev.append(100 * rss(x - ref) / rss(ref) if rss(ref) else np.nan)
            err.append(100 * 1.96 * rss(s) / rss(x) if rss(x) else np.nan)
        ax.loglog(batches, dev, '-', color=color, label=f'{label} deviation')
        ax.loglog(batches, err, ':', color=color, label=f'{label} 95% error')
    ax.set_xlabel(f'Active batches ({args.particles:,} particles each)')
    ax.set_ylabel('Percent')
    ax.set_title(f'{LABEL[mat]} P{l} Group {g} Scattering Comparison')
    ax.grid(True, which='both', alpha=0.3)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(f'figures/{fname}.png', dpi=150)
    plt.close(fig)


main = ['analog', 'ndpp_tl', 'consistent']
for mat in ('fuel', 'moderator'):
    for g in args.groups:
        for l in range(3):
            scatter_figure(mat, g, l, main, f'scatter_{mat}_g{g}_P{l}')
# Collision vs track-length (thesis 6.70-6.74)
all4 = ['analog', 'ndpp_tl', 'ndpp_coll', 'consistent']
for g in args.groups[1:]:
    scatter_figure('fuel', g, 1, all4, f'estimators_fuel_g{g}_P1')
for l in range(3):
    scatter_figure('gap', args.groups[0], l, all4,
                   f'estimators_gap_g{args.groups[0]}_P{l}')

# Eigenvalue convergence (thesis 6.75-6.79)
if os.path.exists('mg_results.json'):
    res = json.load(open('mg_results.json'))
    k_ce = np.array([d['keff'] for d in data])
    k_ref = k_ce[-1, 0]
    for order in (0, 2):
        for pcm in (False, True):
            fig, ax = plt.subplots(figsize=(6.4, 4.4))
            for m in all4:
                pts = [(b, *res[f'{m}/{b}/P{order}']) for b in batches
                       if f'{m}/{b}/P{order}' in res]
                if not pts:
                    continue
                b, k, s = np.array(pts).T
                y = 1e5 * (k - k_ref) / k_ref if pcm else k
                e = 1e5 * s / k_ref if pcm else s
                label, color = STYLE[m]
                ax.errorbar(b, y, yerr=e, color=color, marker='.',
                            capsize=2, label=f'MG, {label} scattering')
            if pcm:
                ax.axhline(0.0, color='k', lw=0.8)
                ax.set_ylabel('MG k-eff minus CE reference [pcm]')
            else:
                ax.errorbar(batches, k_ce[:, 0], yerr=k_ce[:, 1], color='k',
                            label='OpenMC CE (running)')
                ax.set_ylabel('k-eff')
            ax.set_xscale('log')
            ax.set_xlabel(f'Active batches ({args.particles:,} particles each)')
            ax.set_title(f'Pin Cell OpenMC MG P{order} Eigenvalue Convergence'
                         + (' [pcm]' if pcm else ''))
            ax.grid(True, which='both', alpha=0.3)
            ax.legend(fontsize=7)
            fig.tight_layout()
            fig.savefig(f'figures/keff_P{order}{"_pcm" if pcm else ""}.png',
                        dpi=150)
            plt.close(fig)
print('figures written to figures/')
