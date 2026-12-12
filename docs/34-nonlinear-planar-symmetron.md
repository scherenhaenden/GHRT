# 34 — Nonlinear symmetron profile between planar walls

**[DERIVATION] [BENCHMARK]** The instability threshold in [05](05-screening.md) does not determine the field beyond the threshold. This note solves a specified static quartic model with semi-infinite walls. The [stdlib solver](../models/screening/planar_cavity.py) evaluates its positive, nodeless branch and compares it with a linearized-wall approximation. Exact symmetron profiles between mirrors are known in the literature. See [Brax and Pitschmann](https://arxiv.org/abs/1712.09852) and [Elder et al.](https://doi.org/10.1103/PhysRevD.101.064065). No new physical interaction or experimental constraint is asserted here.

## 1. Potential, units and boundary conditions

Use the quartic effective potential of [05](05-screening.md) at a prescribed, piecewise constant conserved density. Let the gap have density $\rho_{\rm in}<\rho_c=\mu^2M^2$, and the walls have density $\rho_{\rm w}>\rho_c$. Set

$$
\mu_{\rm in}^2=\mu^2-\rho_{\rm in}/M^2,\quad
m_{\rm w}^2=\rho_{\rm w}/M^2-\mu^2,\quad
\xi=\mu_{\rm in}x,\quad L=\mu_{\rm in}D,\quad
\gamma=m_{\rm w}/\mu_{\rm in},\quad
u=\sqrt\lambda\,\chi/\mu_{\rm in}.
$$

Here $\lambda>0$, $\mu_{\rm in}>0$, $\gamma>0$ and $D>0$. The walls occupy $|\xi|>L/2$. Relative to $u=0$, the dimensionless energy per area is

$$
\mathcal E[u]=\int_{-\infty}^{\infty}
\left[\frac12(u')^2+\frac{q(\xi)}2u^2+\frac14u^4\right]d\xi,\qquad
q=\begin{cases}-1&|\xi|<L/2,\\ \gamma^2&|\xi|>L/2.\end{cases}
$$

Primes denote $d/d\xi$. In natural units, multiply $\mathcal E$ by $\mu_{\rm in}^3/\lambda$ for energy per area, and a dimensionless pressure by $\mu_{\rm in}^4/\lambda$. The Euler equations are

$$
u''=-u+u^3\quad\text{in the gap},\qquad
u''=\gamma^2u+u^3\quad\text{in either wall}.
$$

Require $u,u'$ continuous at the density step and $u\to0$ in both walls. The profile is static and even, with $u(0)=u_0\ge0$ and $u'(0)=0$. This effective potential is exact for the specified quartic model. For an exponential matter coupling, higher powers of $\chi/M$ change it unless their contributions are independently negligible.

## 2. First integrals and existence of the positive branch

For $a=u_0^2$ and $u_s=u(L/2)$, the first integrals are

$$
(u')^2=(a-u^2)\left[1-\frac{a+u^2}{2}\right]\quad\text{in the gap},\qquad
(u')^2=\gamma^2u^2+\frac12u^4\quad\text{in the walls}.
$$

The second integration constant is zero because the field and its derivative vanish at infinity. Matching the two derivatives gives the simple relation

$$
u_s^2=\frac{a(1-a/2)}{1+\gamma^2}.
$$

With $u=u_0\cos t$ on the half-gap and
$\beta(a)=\arccos\sqrt{(1-a/2)/(1+\gamma^2)}$, the width is

$$
L(a)=2\int_0^{\beta(a)}
\frac{dt}{\sqrt{1-a+(a/2)\sin^2t}}.
$$

For fixed $\gamma>0$, both the upper limit and the integrand increase with $a$ on $0<a<1$. Moreover $L(0)=2\arctan\gamma$ and $L(a)\to\infty$ as $a\to1^-$. Thus there is a unique positive solution in the even nodeless family for each $L>L_c=2\arctan\gamma$. Its negative is also a solution. The symmetric field $u=0$ exists at every width, and additional sign-changing branches are outside this calculation. The limiting width reproduces the linear matching result in [05](05-screening.md).

For $d=|\xi|-L/2\ge0$, the exact wall profile is

$$
u_{\rm wall}(d)=\frac{\sqrt2\,\gamma}
{\sinh\!\left[\gamma d+\operatorname{arsinh}(\sqrt2\,\gamma/u_s)\right]}.
$$

The code evaluates an algebraically equivalent expression that avoids overflow. At exactly $\gamma=0$ the exterior loses its positive mass gap, so this implementation excludes that endpoint. A finite-thickness wall and a different outer environment require a separate boundary-value problem.

## 3. Bifurcation and stability

Expand $L(a)$ near $a=0$. Writing $\alpha=\arctan\gamma$ gives

$$
L=L_c+S(\gamma)a+O(a^2),\qquad
S(\gamma)=\frac1{2\gamma}+\frac{3\alpha}{4}
+\frac{\gamma}{4(1+\gamma^2)} > 0.
$$

Consequently $u_0^2=(L-L_c)/S+O((L-L_c)^2)$ just above the threshold. For $\gamma=1$, $L_c=\pi/2$ and $S=5/8+3\pi/16$. At $L=L_c+10^{-6}$ the solver gives $u_0=0.0009075736$. The $\gamma\to\infty$ limit gives $S\to3\pi/8$, the pinned-wall result.

The quadratic fluctuation operator is $H=-\partial_\xi^2+q+3u^2$. Below $L_c$, the symmetric solution has a nonnegative quadratic form. Above $L_c$, its lowest mode is negative. At equality the zero mode is marginal at quadratic order and the positive quartic term raises the energy.

For a positive stationary profile, $Hu=2u^3$. For a compactly supported perturbation $\eta$, integration by parts gives

$$
\int \eta H\eta\,d\xi=
\int u^2\left[\left(\frac{\eta}{u}\right)'\right]^2d\xi
+2\int u^2\eta^2\,d\xi>0
$$

unless $\eta=0$. Continuity at the interfaces cancels the boundary terms. Transverse planar Fourier modes add nonnegative $k_\parallel^2$. This proves linear scalar stability of the nodeless branch in the specified fixed-density model. It does not settle gravitational constraints, radiative stability or stability of other branches.

As an independent numerical check at $\gamma=1$, $L=2$, discretize $H$ on $[-8,8]$ with zero field perturbations at the ends. Halving the grid step from 0.02 to 0.01 changes the lowest eigenvalue from $-0.207761$ to $-0.207787$ around $u=0$, and from $0.397218$ to $0.397191$ around the positive profile. These are finite-box checks, not continuum error bounds.

## 4. Energy and the reference for pressure

Multiplying the field equation by $u$, integrating over both walls and the gap, and using the boundary conditions yields

$$
\mathcal E_{\rm rel}=-\frac14\int_{-\infty}^\infty u^4\,d\xi\le0.
$$

This energy is relative to the symmetric field with the same density configuration. For a stationary branch, differentiating with respect to the gap width gives

$$
-\frac{d\mathcal E_{\rm rel}}{dL}=\frac a2-\frac{a^2}{4},
\qquad
\mathcal E_{\rm rel}=-\frac{(L-L_c)^2}{4S}+O((L-L_c)^3).
$$

The first quantity is printed as `minus_dE_dL`. To compare with a homogeneous broken-phase bulk of the **same gap density**, add $L/4$ to the relative energy. The resulting signed pressure difference is

$$
p_{\rm bulk}=-\frac{d}{dL}\left(\mathcal E_{\rm rel}+\frac L4\right)
=-\frac{(1-a)^2}{4}.
$$

It is $-1/4$ on the symmetric branch and approaches zero as $L\to\infty$. This agrees with the dependence on central amplitude in [Elder et al., Eq. (33)](https://link.aps.org/accepted/10.1103/PhysRevD.101.064065#page=7). Interpreting it as a force on finite plates requires the same specified exterior bulk on their outer faces and sufficiently thick walls. Material stresses, finite geometry, the apparatus and additional backgrounds must also be modeled.

## 5. Numerical examples and wall linearization

The [implementation](../models/screening/planar_cavity.py) solves the width equation by bisection and adaptive Simpson quadrature, then reconstructs the profile. For $\gamma=1$ the following numbers use the full quartic wall.

| $L$ | Phase | $u_0$ | $u_s$ | $\mathcal E_{\rm rel}$ | $p_{\rm bulk}$ |
|---:|---|---:|---:|---:|---:|
| 1 | symmetric | 0 | 0 | 0 | −0.2500000 |
| 2 | broken | 0.5410554 | 0.3534773 | −0.0300655 | −0.1250538 |
| 3 | broken | 0.8185937 | 0.4720072 | −0.2164376 | −0.0272092 |
| 5 | broken | 0.9602221 | 0.4984777 | −0.6987868 | −0.0015200 |

The optional approximation replaces the wall equation with $u''=\gamma^2u$, while keeping the nonlinear gap. Its matching relation is

$$
u_{s,\rm lin}^2=
\frac{2a-a^2}{1+\gamma^2+
\sqrt{(1+\gamma^2)^2-2a+a^2}}.
$$

Both models have the same linear threshold. They need not have similar nonlinear profiles. For $\gamma=0.01$ and $L=0.12$, the full wall gives $u_0=0.0833201$ and $p_{\rm bulk}=-0.246541$. The linear wall gives $u_0=0.912980$ and $p_{\rm bulk}=-0.006928$. In the latter solution $u_s^2/\gamma^2\approx8330$, so its omitted cubic term is much larger than its retained linear wall term. This is a check of the approximation, not an experimental prediction.

An independent SciPy two-domain boundary-value solve of the original second-order equations agrees in central field and interface field within $10^{-8}$ for $(\gamma,L)=(1,2),(0.01,0.12),(10,4)$. Other tests integrate the gap by RK4, check wall matching, energy, the near-threshold slope and the energy derivative. Extremely wide gaps can require a central amplitude indistinguishable from one in double precision. The solver raises an error rather than assigning a resolved width. It also exposes `energy_resolved` when an extremely small energy underflows.

## Reproduction

```bash
python3 -B -m models.screening.planar_cavity
python3 -B -m models.screening.planar_cavity --gamma 0.01 --length 0.12
python3 -B -m models.screening.planar_cavity --gamma 0.01 --length 0.12 --linear-wall
python3 -B -m unittest discover -s tests -p test_planar_cavity.py -v
```

The independent boundary-value and eigenvalue checks need the [scientific environment](../README.md#5-quickstart--reproduction).

```bash
python3 -B -m unittest discover -s tests -p test_scientific_bounces.py -v
```
