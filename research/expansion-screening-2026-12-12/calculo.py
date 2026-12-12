"""GHRT: late-time homogeneous evolution and embedded spherical overdensities.
Run with Python 3, numpy, scipy, matplotlib. Outputs next to this file.
"""
import numpy as np, math as m, csv, pathlib, sys, scipy
from scipy.integrate import solve_ivp,solve_bvp
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from pathlib import Path
out=Path(__file__).resolve().parent
om=.315
ol=.685
href=67.4
c=299792.458
astar=.25
M=.0003 # reduced Mpl units
beta=1.
v=beta*M**2
b=(beta*M)**2
mu2=3*om/astar**3/M**2 # units H_ref^2
R=.001 # Mpc
def save(name,head,rows):
    with open(out/(name+'.csv'),'w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(head.split())
        writer.writerows(rows)

def cosmology(L,tol,name,pert=0.):
    # N=log a_E. Track the residual relative to sqrt(1-d) for numerical accuracy.
    def terms(n,y):
        d=astar**3*m.exp(-3*n)
        g=m.sqrt(1-d)
        gp=1.5*d/g
        gpp=-3*gp-gp**2/g
        u,w=g+y[0],gp+y[1]
        A=m.exp(.5*b*u*u)
        matter=3*om*m.exp(-3*n)*A
        pot=3*L+.25*mu2*v*v*(1-u*u)**2
        e2=(matter+pot)/(3-.5*(v*w)**2)
        h=-.5*(matter/e2+(v*w)**2)
        force=u*(y[0]*(2*g+y[0])+d*m.expm1(.5*b*u*u))
        acc=-(3+h)*w-mu2/e2*force
        return u,w,acc,e2,h,A,gpp
    def rhs(n,y):
        u,w,acc,e2,h,A,gpp=terms(n,y)
        return y[1],acc-gpp
    ni=m.log(.32)
    y0=brentq(lambda p:rhs(ni,(p,0.))[1],-1e-4,1e-4,xtol=1e-20)
    sol=solve_ivp(rhs,(ni,0.),[y0+pert,0.],first_step=1e-5,max_step=0.00015,method='DOP853',rtol=tol,atol=[tol*1e-9,tol*1e-5],dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    ns=np.linspace(ni,0,50001)
    y=sol.sol(ns)
    u,w,acc,e2,h,A,_=np.array([terms(n,yi) for n,yi in zip(ns,y.T)]).T
    C=1+b*u*w
    z=A[-1]/(A*np.exp(ns))-1
    hj=np.sqrt(e2)*C/A
    q=-1-(h-b*u*w+b*(w*w+u*acc)/C)/C
    rel=hj/np.sqrt(om*(1+z)**3+ol)-1
    mask=z<=2
    print(name,'steps',len(sol.t),'u_i,w_i',u[0],w[0],'u0',u[-1],'H0',hj[-1]*href,'q0',q[-1],'maxdev',max(abs(rel[mask])),'qmin',min(q[mask]),'minC',min(C),flush=True)
    zgrid=np.linspace(0,2,401)
    arr=[PchipInterpolator(z[::-1],col[::-1])(zgrid) for col in (u,w,hj*href,q,rel,C)]
    if name:
        save(name,'zJ chi_over_v du_dN HJ_kmsMpc qJ HJ_over_HLCDM_minus_1 C',zip(zgrid,*arr))
    return u[-1],np.array(arr)

def sphere(Phi,ub,tol=1e-8,fac=1.,mass=M):
    # t=ln(r/R), dimensionless radius. Unknowns (u,du/dt).
    B=(beta*mass)**2
    k2=(R*href/c)**2*(3*om/astar**3/mass**2)
    d=astar**3
    K=6*Phi/mass**2
    def f(u):return u*(u*u-1+d*np.exp(.5*B*u*u))
    mR=m.sqrt(k2*(3*ub**2-1+d*m.exp(.5*B*ub**2)*(1+B*ub**2)))
    lo=m.log(1.e-6/fac)
    hi=m.log(1+18*fac/mR)
    # Map interior and exterior to the same mesh so the density jump is exact.
    def ode(s,y):
        u,p,g,q=y
        return np.array([-lo*p,-lo*(-p+np.exp(2*lo*(1-s))*(k2*(f(u)-f(ub))+K*u*np.exp(.5*B*u*u))),
                         hi*q,hi*(-q+np.exp(2*hi*s)*k2*(f(g)-f(ub)))])
    def bc(a,z):return [a[1],z[3]+(1+mR*m.exp(hi))*(z[2]-ub),z[0]-a[2],z[1]-a[3]]
    s=np.linspace(0,1,451)
    Y=np.zeros((4,len(s)))
    Y[0]=Y[2]=ub
    sol=solve_bvp(ode,bc,s,Y,tol=tol,max_nodes=50000)
    if not sol.success:raise RuntimeError(sol.message)
    x=np.geomspace(.001,100,601)
    ui,pi=sol.sol(np.clip(1-np.log(x)/lo,0,1))[:2]
    ue,pe=sol.sol(np.clip(np.log(x)/hi,0,1))[2:]
    u,p=np.where(x<1,ui,ue),np.where(x<1,pi,pe)
    force=B*u*p*np.where(x<1,1/x**2,x)/Phi
    g,q=sol.sol(m.log(2)/hi)[2:]
    ratio=B*g*q*2/Phi
    ref=2*(beta*ub)**2*(1+2*mR)*m.exp(-2*mR)
    return [mass,Phi,K,mR,sol.y[0,0],sol.y[0,-1],g,ratio,ref,ratio/ref,max(sol.rms_residuals)],(x,u,p,force)

if __name__=='__main__':
    print('Python',sys.version,'scipy',scipy.__version__,'numpy',np.__version__,flush=True)
    print('mu/Href',m.sqrt(mu2),'deltaU/rhoDE',mu2*v*v/12/ol,flush=True)
    ub,A=cosmology(ol,2e-6,'fondo')
    uc,D=cosmology(ol,2e-7,'fondo_fino')
    print('max differences on recorded grid',np.max(abs(A-D),axis=1),flush=True)
    un,N=cosmology(0.,2e-6,'sin_constante')
    up,T=cosmology(ol,2e-6,'semilla',1e-4)
    rows=[]
    for mass in (M,.001,.003,.01):
        umax=ub if mass==M else brentq(lambda u:u*u-1+astar**3*m.exp(.5*(beta*mass*u)**2),0,1)
        for phi in [1e-10,1e-9,1e-8,1e-7,1e-6,1e-5]:
            row,profile=sphere(phi,umax,mass=mass)
            rows.append(row)
            if mass==M:
                save('perfil_'+format(phi,'.0e'),'r_R chi_over_v du_dlnr Fchi_over_FN',zip(*profile))
                print(row,flush=True)
    fine=sphere(1e-6,uc,1.e-9,2.)[0]
    print('refined sphere',fine,flush=True)
    head='M_over_Mpl Phi 6Phi_over_M2 mbR u_center u_R u_2R Fchi_FN_2R unscreened_point_2R ratio_to_point residual'
    save('esferas',head,rows)
    save('esfera_fina',head,[fine])
