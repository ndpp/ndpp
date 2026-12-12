"""Diagnostic 2: diff regenerated fuel nuclides (fuel_new.h5) against the
old library (ndpp_lib.h5). Both matrices are evaluated (as OpenMC does:
linear interpolation, zero below the first point for inelastic) on the union
of the two incoming grids plus the midpoints of its intervals."""
import json
import h5py
import numpy as np
from common import DIAG, LIB, EDGES, NG, NA, Matrix, mpact

NEW = DIAG / 'fuel_new.h5'
out = open(DIAG / 'd2_diff_tables.txt', 'w')
def p(s=''):
    print(s); out.write(s + '\n')


def dense(m):
    D = np.zeros((len(m.E), NG, m.n_angle))
    for j, (a, b, r) in enumerate(m.rows):
        if r is not None:
            D[j, a:b + 1] = r
    return D


def evaluate(m, D, T, threshold):
    E = m.E; n = len(E)
    i = np.clip(np.searchsorted(E, T, side='right') - 1, 0, n - 2)
    f = np.clip((T - E[i]) / (E[i + 1] - E[i]), 0.0, 1.0)
    f = np.where(T >= E[-1], 1.0, f)
    V = (1 - f)[:, None, None] * D[i] + f[:, None, None] * D[i + 1]
    if threshold:
        V[T < E[0]] = 0.0
    return V


summary = {}
datasets = [('600K', 'elastic_energy', 'elastic', NA, False),
            ('', 'inelastic_energy', 'inelastic', NA, True),
            ('', 'inelastic_energy', 'nu_inelastic', NA, True),
            ('600K', 'chi_energy', 'total_chi', 1, False),
            ('600K', 'chi_energy', 'prompt_chi', 1, False)]
with h5py.File(LIB, 'r') as fo, h5py.File(NEW, 'r') as fn:
    for nuc in ['U235', 'U238', 'O16']:
        for T, en, name, na, thr in datasets:
            path = f'{nuc}/{T}' if T else nuc
            if name not in fo[path] or name not in fn[path]:
                continue
            mo = Matrix(fo[path], en, name, na); mn = Matrix(fn[path], en, name, na)
            G = np.unique(np.concatenate([mo.E, mn.E]))
            pts = np.unique(np.concatenate([G, 0.5 * (G[1:] + G[:-1])]))
            Do, Dn = dense(mo), dense(mn)
            res = []
            p(f'\n{nuc} {path}/{name}: old {len(mo.E)} pts [{mo.E[0]:.4g}, {mo.E[-1]:.4g}] eV, '
              f'new {len(mn.E)} pts [{mn.E[0]:.4g}, {mn.E[-1]:.4g}] eV; '
              f'grids identical: {len(mo.E)==len(mn.E) and np.allclose(mo.E, mn.E, rtol=0, atol=0)}')
            p(f'  {"Ein grp":>7} {"Ein range [eV]":>21} {"max|dSum|/Sum":>13} {"max|dP0|/Sum":>12} {"(Eout g, Ein eV)":>22} '
              f'{"max|dP1|/Sum":>12} {"(Eout g)":>8} {"maxrel P0 elem>1e-3":>19} {"(g)":>4}')
            for ig in range(NG - 1, -1, -1):
                lo, hi = EDGES[ig], EDGES[ig + 1]
                sel = pts[(pts >= lo) & (pts < hi)]
                if sel.size == 0:
                    continue
                for c0 in range(0, sel.size, 20000):
                    pass
                Vo = evaluate(mo, Do, sel, thr); Vn = evaluate(mn, Dn, sel, thr)
                So = Vo[:, :, 0].sum(1); Sn_ = Vn[:, :, 0].sum(1)
                ok = So > 1e-12 * max(So.max(), 1e-300)
                if not ok.any():
                    continue
                Vo, Vn, So, Sn_, sel2 = Vo[ok], Vn[ok], So[ok], Sn_[ok], sel[ok]
                dS = np.abs(Sn_ - So) / So
                d0 = np.abs(Vn[:, :, 0] - Vo[:, :, 0]) / So[:, None]
                k0 = np.unravel_index(d0.argmax(), d0.shape)
                if na > 1:
                    d1 = np.abs(Vn[:, :, 1] - Vo[:, :, 1]) / So[:, None]
                    k1 = np.unravel_index(d1.argmax(), d1.shape); m1 = d1.max(); g1 = mpact(k1[1])
                else:
                    m1, g1 = np.nan, 0
                big = Vo[:, :, 0] > 1e-3 * So[:, None]
                rel = np.where(big, np.abs(Vn[:, :, 0] - Vo[:, :, 0]) / np.where(big, np.abs(Vo[:, :, 0]), 1), 0)
                kr = np.unravel_index(rel.argmax(), rel.shape)
                row = dict(g=mpact(ig), dsum=float(dS.max()), dP0=float(d0.max()), gP0=int(mpact(k0[1])),
                           EinP0=float(sel2[k0[0]]), dP1=float(m1), gP1=int(g1), relP0=float(rel.max()),
                           grel=int(mpact(kr[1])))
                res.append(row)
                p(f'  {mpact(ig):>7} {lo:>10.4g}-{hi:<10.4g} {dS.max():>13.2e} {d0.max():>12.2e} '
                  f'{"(%d, %.4g)" % (row["gP0"], row["EinP0"]):>22} {m1:>12.2e} {g1:>8} {rel.max():>19.2e} {row["grel"]:>4}')
            summary[f'{nuc}/{name}'] = res
json.dump(summary, open(DIAG / 'd2_diff_summary.json', 'w'), indent=1)
out.close()
