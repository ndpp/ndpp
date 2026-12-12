"""Does NDPP interpolate U238 MT91 (Kalbach-Mann, histogram tables) between
tabulated incoming energies the way OpenMC samples it?  OpenMC picks table
l in {i, i+1} with probability f and scales E_out onto the interpolated
domain [E_1, E_K] (unit-base). The alternative, 'lin', interpolates the
group integrals of the two tables on their own domains. Predicted shift of
the normalized first-collision row from using 'lin' instead of unit-base:
  delta = sigma_91/sigma_s * (G_lin - G_ub)   (CM energies, lab shift ignored)
compared with the measured (h5 - analog) of the U238 scan.
Hypothesis tested in 'pred': NDPP (core/unitbase.hpp interpolate_tabular_unit_base)
mixes the RAW densities p_i, p_i+1 on the unit base and renormalizes, so the
tables get weights (1-f)/W_i and f/W_i+1 (W = table width) instead of 1-f, f.
  delta_pred = sigma_91/sigma_s * (G_raw - G_ub)
('lin', interpolating group integrals of unscaled tables, was also checked: corr ~ -0.6, wrong sign)"""
import numpy as np, h5py, openmc, openmc.data
from common import *

u = openmc.data.IncidentNeutron.from_hdf5('/home/agnelson/xs/endfb71/neutron/U238.h5')
r = u.reactions[91]; km = r.products[0].distribution[0]
Ein = np.asarray(km.energy); xs91 = r.xs['600K']


def gcdf(t, E, scale=1.0):
    """Group probabilities of histogram table t with outgoing energies scaled by `scale`."""
    x = np.asarray(t.x) * scale; p = np.asarray(t.p) / scale; c = np.asarray(t.c)
    def C(e):
        k = np.clip(np.searchsorted(x, e, side='right') - 1, 0, len(x) - 1)
        val = c[k] + p[k] * (e - x[k])
        return np.where(e <= x[0], 0.0, np.where(e >= x[-1], c[-1], val))
    cc = C(E)
    return np.diff(cc) / c[-1]


with h5py.File(LIB, 'r') as f:
    me, mi = Matrix(f['U238/600K'], 'elastic_energy', 'elastic'), Matrix(f['U238'], 'inelastic_energy', 'inelastic')
out = open(DIAG / 'd2_km_tables.txt', 'w')
def p(s=''):
    print(s); out.write(s + '\n')
p(__doc__)
p(f'MT91 tabulated Ein 1-5 MeV: {", ".join(f"{e/1e6:g}" for e in Ein[(Ein>1e6)&(Ein<5.1e6)])}')
REC = []
p(f'{"E0 MeV":>7} {"f":>5} {"s91/ss":>7} | ' + ' '.join(f'{"g"+str(g)+" pred/meas":>17}' for g in range(4, 10)) + ' | corr')
for d in sorted((DIAG / 'd2').glob('U238_E*'), key=lambda x: float(x.name[6:])):
    E0 = float(d.name[6:])
    with openmc.StatePoint(sorted(d.glob('statepoint.*.h5'))[-1]) as st:
        a = st.get_tally(name='analog'); t = st.get_tally(name='norm')
        A = a.mean.reshape(NG, NA)[:, 0]; s = a.std_dev.reshape(NG, NA)[:, 0]; sc, el, fl = t.mean.ravel()
    sig_s = sc / fl / 0.0223
    R = (el / fl / 0.0223 * me(E0)[0] + mi(E0, threshold=True)[0])[:, 0]
    S = A.sum(); A = A / S; s = s / S; R = R / R.sum()
    i = np.searchsorted(Ein, E0, side='right') - 1
    f = (E0 - Ein[i]) / (Ein[i + 1] - Ein[i])
    ti, tj = km.energy_out[i], km.energy_out[i + 1]
    EK = ti.x[-1] + f * (tj.x[-1] - ti.x[-1])
    G_lin = (1 - f) * gcdf(ti, EDGES) + f * gcdf(tj, EDGES)
    G_ub = (1 - f) * gcdf(ti, EDGES, EK / ti.x[-1]) + f * gcdf(tj, EDGES, EK / tj.x[-1])
    Wi, Wj = ti.x[-1] - ti.x[0], tj.x[-1] - tj.x[0]
    wi, wj = (1 - f) / Wi, f / Wj
    G_raw = (wi * gcdf(ti, EDGES, EK / ti.x[-1]) + wj * gcdf(tj, EDGES, EK / tj.x[-1])) / (wi + wj)
    w = xs91(E0) / sig_s
    pred = w * (G_raw - G_ub)
    pred_lin = w * (G_lin - G_ub)
    meas = R - A
    sel = [NG - g for g in range(4, 12)]
    corr = np.corrcoef(pred[sel], meas[sel])[0, 1] if f > 1e-6 else np.nan
    REC.append((E0, pred[[NG-g for g in range(4,10)]], meas[[NG-g for g in range(4,10)]], s[[NG-g for g in range(4,10)]]))
    cells = [f'{pred[NG-g]*1e3:>+7.2f}/{meas[NG-g]*1e3:>+7.2f}' for g in range(4, 10)]
    p(f'{E0/1e6:>7.4f} {f:>5.2f} {w:>7.4f} | ' + ' '.join(f'{c:>17}' for c in cells) + f' | {corr:>5.2f}  f_eff={wj/(wi+wj):.3f}')
p('(values x1e3, absolute shifts of normalized P0 row elements; corr = Pearson over groups 4-11)')
out.close()
np.savez(DIAG / 'd2_km_scan.npz', E=[r[0] for r in REC], pred=[r[1] for r in REC], meas=[r[2] for r in REC], sd=[r[3] for r in REC], Ein=Ein)
