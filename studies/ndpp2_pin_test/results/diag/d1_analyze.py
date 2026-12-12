"""Diagnostic 1 analysis: analog vs NDPP tally vs h5-direct vs brute-force."""
import json, sys
from pathlib import Path
import h5py
import numpy as np
import openmc
from common import DIAG, LIB, EDGES, NG, NA, Matrix, mpact, bin_moments
import sab_sampler as S

E0S = [float(x) for x in sys.argv[1:]] or [0.01, 0.0253, 0.1, 0.5, 1.0, 3.0]
import os
NBF = int(os.environ.get("NBF", 10_000_000))
out = open(DIAG / 'd1_tables.txt', 'w')
summary = {}


def p(*a):
    s = ' '.join(str(x) for x in a)
    print(s); out.write(s + '\n')


with h5py.File(LIB, 'r') as f:
    sabm = Matrix(f['c_H_in_H2O/600K'], 'elastic_energy', 'elastic')
    kT = f['c_H_in_H2O/kTs/600K'][()]
t, dist, xs = S.table()
tab_E = np.asarray(dist.energy)
p(f'c_H_in_H2O in NDPP lib: kT = {kT:.6e} eV = {kT/8.617333262e-5:.1f} K; '
  f'{len(sabm.E)} incoming points; S(a,b) energy_max = {t.energy_max} eV; '
  f'elastic part in ENDF/B-VII.1 table: {t.elastic}')
p(f'S(a,b) 600K inelastic: {type(dist).__name__}, {len(tab_E)} tabulated incoming energies')
p('')

for E0 in E0S:
    d = DIAG / 'd1' / f'E{E0:g}'
    sp = sorted(d.glob('statepoint.*.h5'))[-1]
    log = (d / 'run.log').read_text()
    with openmc.StatePoint(sp) as st:
        ta = st.get_tally(name='analog'); tn = st.get_tally(name='ndpp')
        tt = st.get_tally(name='norm'); tc = st.get_tally(name='analog_count')
        nparticles = st.n_particles * st.n_batches
        a = ta.mean.reshape(NG, NA); sa = ta.std_dev.reshape(NG, NA)
        n = tn.mean.reshape(NG, NA); sn = tn.std_dev.reshape(NG, NA)
        tl = tt.mean.ravel(); stl = tt.std_dev.ravel()
        ac = tc.mean.ravel()
    Sa = a[:, 0].sum(); Sn = n[:, 0].sum()
    A, sA = a / Sa, sa / Sa
    Nn, sN = n / Sn, sn / Sn
    H, iH, fH = sabm(E0)
    hsum = H[:, 0].sum()
    Hn = H / hsum
    # NDPP grid points around E0
    k = np.searchsorted(sabm.E, E0)
    ndpp_pts = sabm.E[max(k - 3, 0):k + 3]
    i, f, l = S.nearest_index(tab_E, E0)
    Esh, mush, _, El = S.sample(E0, NBF, shift=True, seed=11)
    Bs, sBs = bin_moments(Esh, mush)
    Ens, muns, _, _ = S.sample(E0, NBF, shift=False, seed=12)
    Bn, sBn = bin_moments(Ens, muns)
    # NDPP h5 row at the table energy itself (what NDPP integrated)
    Hl, _, _ = sabm(tab_E[l])
    Hl = Hl / Hl[:, 0].sum()

    p('=' * 100)
    p(f'E0 = {E0} eV   ({nparticles:.3g} histories; statepoint {sp.name})')
    p(f'  S(a,b) tabulated Ein bracketing E0: {tab_E[i]:.6g}, {tab_E[i+1]:.6g} (f = {f:.4f}); '
      f'OpenMC nearest table E_l = {El:.6g} eV -> E_out shift {E0-El:+.4g} eV')
    p(f'  NDPP elastic_energy points near E0: ' + ', '.join(f'{x:.8g}' for x in ndpp_pts)
      + f'  (interval i={iH}, f={fH:.4f})')
    p(f'  tracklength scatter/flux = {tl[0]/tl[2]:.5f} b^-1cm^-1-ish; NDPP P0 sum / tracklength scatter = '
      f'{Sn/tl[0]:.6f} ({stl[0]/tl[0]:.1e} rel)')
    p(f'  analog first-collision scatters per history = {ac[0]:.5f}; analog P0 sum/analog scatter = {Sa/ac[0]:.6f}')
    p(f'  h5 row P0 sum at E0 = {hsum:.6f} (data stored normalized)')
    rows = np.where((A[:, 0] > 1e-5) | (Hn[:, 0] > 1e-5) | (Bs[:, 0] > 1e-5))[0][::-1]
    for L in (0, 1):
        p(f'\n  P{L} normalized rows (divide by P0 row sum). sigma = 1 std dev; z = (x - analog)/sqrt(s_x^2+s_a^2)')
        p(f'  {"grp":>4} {"Eout lo-hi [eV]":>17} {"analog":>10} {"+/-":>8} {"ndpp-tally":>10} {"h5-direct":>10} '
          f'{"BF-OpenMC":>10} {"+/-":>8} {"BF-noshift":>10} {"h5@E_l":>10} {"h5/an-1%":>8} {"z(h5)":>7} {"z(BF)":>6}')
        for b in rows:
            rel = (Hn[b, L] / A[b, L] - 1) * 100 if A[b, L] != 0 else np.nan
            zh = (Hn[b, L] - A[b, L]) / sA[b, L] if sA[b, L] > 0 else np.nan
            zb = (Bs[b, L] - A[b, L]) / np.hypot(sA[b, L], sBs[b, L])
            p(f'  {mpact(b):>4} {EDGES[b]:>8.4g}-{EDGES[b+1]:<8.4g} {A[b,L]:>10.5f} {sA[b,L]:>8.1e} {Nn[b,L]:>10.5f} '
              f'{Hn[b,L]:>10.5f} {Bs[b,L]:>10.5f} {sBs[b,L]:>8.1e} {Bn[b,L]:>10.5f} {Hl[b,L]:>10.5f} {rel:>8.2f} {zh:>7.1f} {zb:>6.1f}')
    def chi(x, sx=0):
        m = sA[:, :2] > 0
        return float((((x[:, :2] - A[:, :2]) ** 2 / (sA[:, :2] ** 2 + sx ** 2))[m]).sum()), int(m.sum())
    c_h, nd = chi(Hn); c_b, _ = chi(Bs, sBs[:, :2]); c_bn, _ = chi(Bn, sBn[:, :2])
    c_hb = float((((Hn[:, :2] - Bn[:, :2]) ** 2 / np.maximum(sBn[:, :2], 1e-12) ** 2)[sBn[:, :2] > 0]).sum())
    p(f'\n  chi2 over P0+P1 nonzero bins (dof {nd}): h5 vs analog {c_h:.0f}; BF-OpenMC vs analog {c_b:.1f}; '
      f'BF-noshift vs analog {c_bn:.0f}; h5 vs BF-noshift {c_hb:.0f}')
    p(f'  max |h5-analog| P0 = {np.abs(Hn[:,0]-A[:,0]).max():.5f}, max |BFshift-analog| P0 = {np.abs(Bs[:,0]-A[:,0]).max():.5f}, '
      f'max |h5-BFnoshift| P0 = {np.abs(Hn[:,0]-Bn[:,0]).max():.5f}')
    summary[E0] = dict(chi2_h5_analog=c_h, chi2_bf_analog=c_b, chi2_bfnoshift_analog=c_bn,
                       chi2_h5_bfnoshift=c_hb, dof=nd, E_l=float(El), shift=float(E0 - El))
    p('')
json.dump(summary, open(DIAG / 'd1_summary.json', 'w'), indent=1)
out.close()
