"""Figures for diagnostics 1 and 2 (PNG, light surface)."""
import numpy as np, h5py, openmc, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *
import sab_sampler as S
C1, C2, C3 = '#257de0', '#f47230', '#00b894'
TXT, TXT2 = '#191919', '#666666'
plt.rcParams.update({'axes.edgecolor': TXT2, 'axes.labelcolor': TXT, 'xtick.color': TXT2,
                     'ytick.color': TXT2, 'axes.grid': True, 'grid.color': '#e6e6e6',
                     'axes.spines.top': False, 'axes.spines.right': False, 'font.size': 9})
with h5py.File(LIB, 'r') as f:
    sabm = Matrix(f['c_H_in_H2O/600K'], 'elastic_energy', 'elastic')

# Fig 1: diag 1, ratio to analog of P0 rows, per E0
fig, axs = plt.subplots(2, 3, figsize=(12, 6.5), sharey=False)
for ax, E0 in zip(axs.flat, [0.01, 0.0253, 0.1, 0.5, 1.0, 3.0]):
    with openmc.StatePoint(sorted((DIAG / 'd1' / f'E{E0:g}').glob('statepoint.*.h5'))[-1]) as st:
        t = st.get_tally(name='analog')
        A = t.mean.reshape(NG, NA)[:, 0]; s = t.std_dev.reshape(NG, NA)[:, 0]
    s = s / A.sum(); A = A / A.sum()
    H = sabm(E0)[0][:, 0]; H = H / H.sum()
    Eo, mu, l, El = S.sample(E0, 4_000_000, shift=True, seed=3)
    B = np.histogram(Eo, EDGES)[0] / Eo.size
    m = A > 2e-3
    x = np.sqrt(EDGES[:-1] * np.maximum(EDGES[1:], 1e-3))[m]
    x[EDGES[:-1][m] == 0] = 0.005
    ax.fill_between(x, 1 - 2 * s[m] / A[m], 1 + 2 * s[m] / A[m], color='#d9d9d9', lw=0, label='analog ±2σ')
    ax.plot(x, H[m] / A[m], 'o-', color=C2, lw=2, ms=4, label='NDPP h5 (= NDPP tally)')
    ax.plot(x, B[m] / A[m], 's--', color=C1, lw=2, ms=4, label='OpenMC S(a,b) sampled in Python')
    ax.axvline(E0, color=TXT2, lw=1, ls=':')
    ax.set_xscale('log'); ax.set_title(f'E0 = {E0:g} eV  (nearest table {El:.4g} eV)', color=TXT)
    ax.set_xlabel('outgoing energy [eV] (MPACT-51 group centres)'); ax.set_ylabel('P0 row / analog')
axs[0, 0].legend(frameon=False, fontsize=8)
fig.suptitle('Diagnostic 1: H in H2O 600 K first collision. NDPP misses OpenMC\'s E_out translation from the nearest table to E_in', color=TXT)
fig.tight_layout(); fig.savefig(DIAG / 'diag1_h2o_rows.png', dpi=150)

# Fig 2: U238 scan, measured vs predicted deviation
z = np.load(DIAG / 'd2_km_scan.npz')
fig, axs = plt.subplots(1, 4, figsize=(13, 3.6), sharex=True)
for k, g in enumerate((5, 6, 7, 8)):
    ax = axs[k]; j = g - 4
    for e in z['Ein'][(z['Ein'] > 1.3e6) & (z['Ein'] < 4.3e6)]:
        ax.axvline(e / 1e6, color='#e6e6e6', lw=1)
    ax.errorbar(z['E'] / 1e6, z['meas'][:, j] * 1e3, yerr=2 * z['sd'][:, j] * 1e3, fmt='o', color=C1, ms=4,
                label='measured: NDPP h5 − analog (±2σ)')
    ax.plot(z['E'] / 1e6, z['pred'][:, j] * 1e3, 's-', color=C2, lw=2, ms=4,
            label='predicted from raw-density unit-base mixing (MT91)')
    ax.axhline(0, color=TXT2, lw=1)
    ax.set_title(f'outgoing group {g}', color=TXT); ax.set_xlabel('E0 [MeV] (grey: MT91 tabulated Ein)')
axs[0].set_ylabel('Δ normalized P0 row element ×1e3'); axs[1].legend(frameon=False, fontsize=7, loc='upper right')
fig.suptitle('Diagnostic 2: U238 600 K first collision. NDPP error vanishes at MT91 tabulated Ein and matches the unit-base mixing prediction', color=TXT)
fig.tight_layout(); fig.savefig(DIAG / 'diag2_u238_scan.png', dpi=150)
