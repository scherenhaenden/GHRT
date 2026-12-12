"""Second parameter point and the fixed-beta scaling diagnostic."""
import calculo as g
import math
g.M=1e-4
g.v=g.beta*g.M**2
g.b=(g.beta*g.M)**2
g.mu2=3*g.om/g.astar**3/g.M**2
print('M/Mpl',g.M,'mu/Href',g.mu2**.5,'deltaU/rhoDE',g.mu2*g.v**2/12/g.ol,flush=True)
ub,_=g.cosmology(g.ol,2e-6,'fondo_B')
rows=[]
for phi in [1e-10,1e-9,1e-8,1e-7,1e-6,1e-5]:
    row,profile=g.sphere(phi,ub,mass=g.M)
    rows.append(row)
    g.save('perfil_B_'+format(phi,'.0e'),'r_R chi_over_v du_dlnr Fchi_over_FN',zip(*profile))
    print(row,flush=True)
rows.append(g.sphere(1e-6,ub,1e-9,2.,mass=g.M)[0])
g.save('esferas_B','M_over_Mpl Phi 6Phi_over_M2 mbR u_center u_R u_2R Fchi_FN_2R unscreened_point_2R ratio_to_point residual',rows)
g.cosmology(0.,2e-6,'sin_constante_B')
