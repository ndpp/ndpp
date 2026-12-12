"""U238 first-collision scan over groups 3-4: analog vs h5 (old lib) per E0."""
import numpy as np, h5py, openmc
from common import *
out = open(DIAG / 'd2scan_tables.txt', 'w')
def p(s=''):
    print(s); out.write(s + '\n')
with h5py.File(LIB, 'r') as f:
    me, mi = Matrix(f['U238/600K'], 'elastic_energy', 'elastic'), Matrix(f['U238'], 'inelastic_energy', 'inelastic')
p('U238 600 K, 2e6 histories per E0. Entries: (h5 - analog)/analog in % for P0 of outgoing groups 4-9, z in ()')
p(f'{"E0 [MeV]":>9} {"sig_el/sig_s":>12} ' + ' '.join(f'{"g"+str(g):>15}' for g in range(4, 10)) + f' {"chi2/dof P0":>12}')
for d in sorted((DIAG / 'd2').glob('U238_E*'), key=lambda x: float(x.name[6:])):
    E0 = float(d.name[6:])
    with openmc.StatePoint(sorted(d.glob('statepoint.*.h5'))[-1]) as st:
        a = st.get_tally(name='analog'); t = st.get_tally(name='norm')
        A = a.mean.reshape(NG, NA); s = a.std_dev.reshape(NG, NA); sc, el, fl = t.mean.ravel()
    R = el / fl / 0.0223 * me(E0)[0] + mi(E0, threshold=True)[0]
    S = A[:, 0].sum(); A = A / S; s = s / S; R = R / R[:, 0].sum()
    cells = []
    for g in range(4, 10):
        b = NG - g
        if A[b, 0] > 0:
            cells.append(f'{(R[b,0]/A[b,0]-1)*100:>7.2f}({(R[b,0]-A[b,0])/s[b,0]:>5.1f})')
        else:
            cells.append(f'{"-":>15}')
    m = s[:, 0] > 0
    c2 = (((R[:, 0] - A[:, 0]) / np.where(m, s[:, 0], 1)) ** 2)[m].sum()
    p(f'{E0/1e6:>9.4f} {el/sc:>12.4f} ' + ' '.join(cells) + f' {c2:>7.1f}/{m.sum()}')
out.close()
