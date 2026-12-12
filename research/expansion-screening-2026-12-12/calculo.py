"""GHRT: late-time homogeneous evolution and embedded spherical overdensities.
Run with Python 3, numpy, scipy, matplotlib. Outputs next to this file.
"""
from dataclasses import dataclass
import math as m, csv, sys
from pathlib import Path

try:
    import numpy as np
    import scipy
    from scipy.integrate import solve_ivp, solve_bvp
    from scipy.optimize import brentq
    from scipy.interpolate import PchipInterpolator
    _HAS_SOLVER_DEPS = True
    _SOLVER_IMPORT_ERROR = None
except ImportError as exc:
    np = None  # type: ignore[assignment]
    scipy = None  # type: ignore[assignment]
    solve_ivp = solve_bvp = brentq = PchipInterpolator = None  # type: ignore[assignment]
    _HAS_SOLVER_DEPS = False
    _SOLVER_IMPORT_ERROR = exc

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


@dataclass(frozen=True)
class SymmetronParams:
    """Immutable parameter bundle shared between background and local solvers."""
    om: float = 0.315
    ol: float = 0.685
    href: float = 67.4
    c: float = 299792.458
    astar: float = 0.25
    M: float = 0.0003
    beta: float = 1.0
    R: float = 0.001

    @property
    def v(self) -> float:
        return self.beta * self.M**2

    @property
    def b(self) -> float:
        return (self.beta * self.M)**2

    @property
    def mu2(self) -> float:
        return 3 * self.om / self.astar**3 / self.M**2

    @property
    def delta_u_over_rho_de(self) -> float:
        return self.mu2 * self.v**2 / 12 / self.ol

    def k_param(self, Phi: float) -> float:
        return 6 * Phi / self.M**2


def _require_solver_deps() -> None:
    if not _HAS_SOLVER_DEPS:
        raise ImportError(
            "numpy and scipy are required to run cosmology() and sphere()"
        ) from _SOLVER_IMPORT_ERROR


def _resolve_params(params: SymmetronParams | None, mass: float | None = None) -> SymmetronParams:
    if params is not None:
        return params
    return SymmetronParams(
        om=om,
        ol=ol,
        href=href,
        c=c,
        astar=astar,
        M=mass if mass is not None else M,
        beta=beta,
        R=R,
    )


def save(name,head,rows):
    with open(out/(name+'.csv'),'w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(head.split())
        writer.writerows(rows)

def cosmology(L,tol,name,pert=0.,params=None):
    _require_solver_deps()
    p=_resolve_params(params)
    # N=log a_E. Track the residual relative to sqrt(1-d) for numerical accuracy.
    def terms(n,y):
        d=p.astar**3*m.exp(-3*n)
        g=m.sqrt(1-d)
        gp=1.5*d/g
        gpp=-3*gp-gp**2/g
        u,w=g+y[0],gp+y[1]
        A=m.exp(.5*p.b*u*u)
        matter=3*p.om*m.exp(-3*n)*A
        pot=3*L+.25*p.mu2*p.v*p.v*(1-u*u)**2
        e2=(matter+pot)/(3-.5*(p.v*w)**2)
        h=-.5*(matter/e2+(p.v*w)**2)
        force=u*(y[0]*(2*g+y[0])+d*m.expm1(.5*p.b*u*u))
        acc=-(3+h)*w-p.mu2/e2*force
        return u,w,acc,e2,h,A,gpp
    def rhs(n,y):
        u,w,acc,e2,h,A,gpp=terms(n,y)
        return y[1],acc-gpp
    ni=m.log(.32)
    y0=brentq(lambda p0:rhs(ni,(p0,0.))[1],-1e-4,1e-4,xtol=1e-20)
    sol=solve_ivp(rhs,(ni,0.),[y0+pert,0.],first_step=1e-5,max_step=0.00015,method='DOP853',rtol=tol,atol=[tol*1e-9,tol*1e-5],dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    ns=np.linspace(ni,0,50001)
    y=sol.sol(ns)
    u,w,acc,e2,h,A,_=np.array([terms(n,yi) for n,yi in zip(ns,y.T)]).T
    C=1+p.b*u*w
    z=A[-1]/(A*np.exp(ns))-1
    hj=np.sqrt(e2)*C/A
    q=-1-(h-p.b*u*w+p.b*(w*w+u*acc)/C)/C
    rel=hj/np.sqrt(p.om*(1+z)**3+p.ol)-1
    mask=z<=2
    print(name,'steps',len(sol.t),'u_i,w_i',u[0],w[0],'u0',u[-1],'H0',hj[-1]*p.href,'q0',q[-1],'maxdev',max(abs(rel[mask])),'qmin',min(q[mask]),'minC',min(C),flush=True)
    zgrid=np.linspace(0,2,401)
    arr=[PchipInterpolator(z[::-1],col[::-1])(zgrid) for col in (u,w,hj*p.href,q,rel,C)]
    if name:
        save(name,'zJ chi_over_v du_dN HJ_kmsMpc qJ HJ_over_HLCDM_minus_1 C',zip(zgrid,*arr))
    return u[-1],np.array(arr)

def sphere(Phi,ub,tol=1e-8,fac=1.,mass=None,params=None):
    _require_solver_deps()
    prm=_resolve_params(params,mass=mass)
    # t=ln(r/R), dimensionless radius. Unknowns (u,du/dt).
    B=prm.b
    k2=(prm.R*prm.href/prm.c)**2*prm.mu2
    d=prm.astar**3
    K=prm.k_param(Phi)
    def f(u):return u*(u*u-1+d*np.exp(.5*B*u*u))
    mR=m.sqrt(k2*(3*ub**2-1+d*m.exp(.5*B*ub**2)*(1+B*ub**2)))
    lo=m.log(1.e-6/fac)
    hi=m.log(1+18*fac/mR)
    if m.log(2.0)>hi or m.log(100.0)>hi:
        raise ValueError(
            f"Exterior domain hi={hi:.6g} is smaller than required log(2)={m.log(2.0):.6g} "
            f"or log(100)={m.log(100.0):.6g}; increase fac (currently {fac})."
        )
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
    ref=2*(prm.beta*ub)**2*(1+2*mR)*m.exp(-2*mR)
    return [prm.M,Phi,K,mR,sol.y[0,0],sol.y[0,-1],g,ratio,ref,ratio/ref,max(sol.rms_residuals)],(x,u,p,force)

if __name__=='__main__':
    _require_solver_deps()
    p0=SymmetronParams(om=om,ol=ol,href=href,c=c,astar=astar,M=M,beta=beta,R=R)
    print('Python',sys.version,'scipy',scipy.__version__,'numpy',np.__version__,flush=True)
    print('mu/Href',m.sqrt(p0.mu2),'deltaU/rhoDE',p0.delta_u_over_rho_de,flush=True)
    ub,A=cosmology(p0.ol,2e-6,'fondo',params=p0)
    uc,D=cosmology(p0.ol,2e-7,'fondo_fino',params=p0)
    print('max differences on recorded grid',np.max(abs(A-D),axis=1),flush=True)
    un,N=cosmology(0.,2e-6,'sin_constante',params=p0)
    up,T=cosmology(p0.ol,2e-6,'semilla',1e-4,params=p0)
    rows=[]
    for mass in (M,.001,.003,.01):
        pm=SymmetronParams(om=om,ol=ol,href=href,c=c,astar=astar,M=mass,beta=beta,R=R)
        umax=ub if mass==M else brentq(lambda u:u*u-1+pm.astar**3*m.exp(.5*(pm.beta*mass*u)**2),0,1)
        for phi in [1e-10,1e-9,1e-8,1e-7,1e-6,1e-5]:
            row,profile=sphere(phi,umax,params=pm)
            rows.append(row)
            if mass==M:
                save('perfil_'+format(phi,'.0e'),'r_R chi_over_v du_dlnr Fchi_over_FN',zip(*profile))
                print(row,flush=True)
    fine=sphere(1e-6,uc,1.e-9,2.,params=p0)[0]
    print('refined sphere',fine,flush=True)
    head='M_over_Mpl Phi 6Phi_over_M2 mbR u_center u_R u_2R Fchi_FN_2R unscreened_point_2R ratio_to_point residual'
    save('esferas',head,rows)
    save('esfera_fina',head,[fine])
