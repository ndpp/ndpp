"""Diagnostic 2c: group-averaged first collision (source uniform in E over
MPACT group 3 or 4): analog vs NDPP tracklength (old lib), U238/U235/O16."""
import numpy as np
import openmc
from common import DIAG, EDGES, NG, NA, mpact
out = open(DIAG / 'd2g_tables.txt', 'w')
def p(s=''):
    print(s); out.write(s + '\n')
p('Source uniform in E over the MPACT group; analog = first-collision scatter (CollisionFilter 1),')
p('ndpp = first-flight tracklength ndpp-scatter (old lib). Rows normalized by own P0 sum.')
p('z = (ndpp-analog)/sqrt(sa^2+sn^2). Row deviation = ||n-a||/||a|| over groups 1-8, as in the pin summary.')
for nuc in ('U238', 'U235', 'O16'):
    for g in ('g3', 'g4'):
        with openmc.StatePoint(sorted((DIAG / 'd2' / f'{nuc}_{g}').glob('statepoint.*.h5'))[-1]) as st:
            a = st.get_tally(name='analog'); n = st.get_tally(name='ndpp')
            A = a.mean.reshape(NG, NA); sA = a.std_dev.reshape(NG, NA)
            N = n.mean.reshape(NG, NA); sN = n.std_dev.reshape(NG, NA)
        Sa, Sn = A[:, 0].sum(), N[:, 0].sum()
        A, sA, N, sN = A / Sa, sA / Sa, N / Sn, sN / Sn
        p('=' * 100)
        p(f'{nuc} source over {g}')
        for L in (0, 1):
            sel = [NG - k for k in range(1, 9)]
            dev = np.linalg.norm(N[sel, L] - A[sel, L]) / np.linalg.norm(A[sel, L]) * 100
            p(f'  P{L}: row deviation {dev:.3f} %')
            p(f'  {"grp":>4} {"analog":>10} {"+/-":>8} {"ndpp":>10} {"+/-":>8} {"rel %":>8} {"z":>6}')
            for k in range(1, 12):
                b = NG - k
                if A[b, L] == 0 and N[b, L] == 0:
                    continue
                s = np.hypot(sA[b, L], sN[b, L])
                p(f'  {k:>4} {A[b,L]:>10.6f} {sA[b,L]:>8.1e} {N[b,L]:>10.6f} {sN[b,L]:>8.1e} '
                  f'{(N[b,L]/A[b,L]-1)*100 if A[b,L] else np.nan:>8.3f} {(N[b,L]-A[b,L])/s if s else np.nan:>6.1f}')
            m = (sA[:, L] > 0)
            c2 = float((((N[:, L] - A[:, L]) ** 2) / (sA[:, L] ** 2 + sN[:, L] ** 2))[m].sum())
            p(f'  chi2 P{L} all groups: {c2:.1f} (dof {int(m.sum())})')
out.close()
