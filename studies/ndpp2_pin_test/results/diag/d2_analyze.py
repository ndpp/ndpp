"""Diagnostic 2b: first-collision rows, analog vs NDPP tally (old lib) vs
h5 old vs h5 new, for U238 and U235 alone at 600 K."""
import json
import h5py
import numpy as np
import openmc
from common import DIAG, LIB, EDGES, NG, NA, Matrix, mpact

NEW = DIAG / 'fuel_new.h5'
N_ATOM = 0.0223
out = open(DIAG / 'd2_fc_tables.txt', 'w')
def p(s=''):
    print(s); out.write(s + '\n')

summary = {}
libs = {}
for tag, path in (('old', LIB), ('new', NEW)):
    with h5py.File(path, 'r') as f:
        for nuc in ('U238', 'U235'):
            libs[tag, nuc] = (Matrix(f[f'{nuc}/600K'], 'elastic_energy', 'elastic'),
                              Matrix(f[nuc], 'inelastic_energy', 'inelastic'))

for nuc in ('U238', 'U235'):
    for E0 in (1.5e6, 2.0e6, 5.0e6):
        d = DIAG / 'd2' / f'{nuc}_E{E0:g}'
        sp = sorted(d.glob('statepoint.*.h5'))[-1]
        with openmc.StatePoint(sp) as st:
            a = st.get_tally(name='analog'); n = st.get_tally(name='ndpp'); t = st.get_tally(name='norm')
            A = a.mean.reshape(NG, NA); sA = a.std_dev.reshape(NG, NA)
            Nn = n.mean.reshape(NG, NA)
            scat, el, flux = t.mean.ravel()
        sig_el = el / flux / N_ATOM; sig_s = scat / flux / N_ATOM
        S = A[:, 0].sum(); A = A / S; sA = sA / S
        Nn = Nn / Nn[:, 0].sum()
        H = {}
        for tag in ('old', 'new'):
            me, mi = libs[tag, nuc]
            R = sig_el * me(E0)[0] + mi(E0, threshold=True)[0]
            H[tag] = (R / R[:, 0].sum(), R[:, 0].sum())
        p('=' * 110)
        p(f'{nuc} E0 = {E0/1e6:g} MeV  (1e7 histories)  sigma_el(600K) = {sig_el:.5f} b, sigma_s = {sig_s:.5f} b, '
          f'sigma_inel(scatter part) = {sig_s-sig_el:.5f} b; h5 row sums: old {H["old"][1]:.5f} b, new {H["new"][1]:.5f} b')
        rec = {}
        for L in (0, 1):
            p(f'  P{L} normalized rows, outgoing MPACT groups 1-8; z = (x-analog)/sigma_analog')
            p(f'  {"grp":>4} {"Eout range [MeV]":>18} {"analog":>10} {"+/-":>8} {"ndpp-tally":>10} {"h5 old":>10} {"h5 new":>10} '
              f'{"old/an-1 %":>10} {"z old":>7} {"new/an-1 %":>10} {"z new":>7}')
            for g in range(1, 9):
                b = NG - g
                ro = (H['old'][0][b, L] / A[b, L] - 1) * 100 if A[b, L] else np.nan
                rn = (H['new'][0][b, L] / A[b, L] - 1) * 100 if A[b, L] else np.nan
                zo = (H['old'][0][b, L] - A[b, L]) / sA[b, L] if sA[b, L] else np.nan
                zn = (H['new'][0][b, L] - A[b, L]) / sA[b, L] if sA[b, L] else np.nan
                p(f'  {g:>4} {EDGES[b]/1e6:>8.4g}-{EDGES[b+1]/1e6:<8.4g} {A[b,L]:>10.6f} {sA[b,L]:>8.1e} {Nn[b,L]:>10.6f} '
                  f'{H["old"][0][b,L]:>10.6f} {H["new"][0][b,L]:>10.6f} {ro:>10.3f} {zo:>7.1f} {rn:>10.3f} {zn:>7.1f}')
                rec[f'P{L}g{g}'] = dict(analog=float(A[b, L]), sd=float(sA[b, L]), old=float(H['old'][0][b, L]),
                                        new=float(H['new'][0][b, L]), z_old=float(zo), z_new=float(zn))
            m = sA[:, L] > 0
            for tag in ('old', 'new'):
                c2 = float((((H[tag][0][:, L] - A[:, L]) / np.where(m, sA[:, L], 1)) ** 2)[m].sum())
                p(f'  chi2 P{L} all groups, h5 {tag} vs analog: {c2:.1f} (dof {int(m.sum())})')
                rec[f'chi2_P{L}_{tag}'] = c2
            p('')
        summary[f'{nuc}_{E0:g}'] = rec
json.dump(summary, open(DIAG / 'd2_fc_summary.json', 'w'), indent=1)
out.close()
