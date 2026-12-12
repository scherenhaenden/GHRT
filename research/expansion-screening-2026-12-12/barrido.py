"""One cosmological solution per M, linked to the local problem at z=0."""
import calculo as g
import numpy as np

rows = []
for mass in [1e-4, 1.3e-4, 1.4e-4, 1.5e-4, 2e-4, 3e-4, 5e-4, 1e-3, 3e-3, 1e-2]:
    params = g.SymmetronParams(M=mass)
    if mass == 1e-4 or mass == 3e-4:
        fn = 'fondo_B.csv' if mass == 1e-4 else 'fondo.csv'
        a = np.loadtxt(g.out / fn, delimiter=',', skiprows=1).T[1:]
        u = a[0, 0]
    else:
        u, a = g.cosmology(params.ol, 2e-6, '', params=params)
    p = g.sphere(1e-6, u, params=params)[0]
    r = g.sphere(1e-10, u, params=params)[0]
    rows.append([mass, u, a[2, 0], a[3, 0], max(abs(a[4])), params.delta_u_over_rho_de, p[2], p[7], r[7], p[7] / p[8]])
    print('joint', rows[-1], flush=True)
g.save('conjunto', 'M_Mpl u_bg HJ0 qJ0 max_abs_dH_401 deltaU_rhoDE K Fchi_FN_deep Fchi_FN_shallow Fchi_Fpoint_deep', rows)
