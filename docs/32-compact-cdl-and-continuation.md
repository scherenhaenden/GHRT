# 32 — Compact two-field saddles and the open interior

**[DERIVATION] [BENCHMARK]** The [compact solver](../models/compact_cdl.py) finds regular nonconstant stationary solutions at positive parent energy. It solves the canonical clock–switch model of [26](26-two-field-cdl-and-lorentzian-interior.md), without matter, portal, temperature or disformal terms. The physical negative modes of these saddles remain unknown.

## 1. Potential, scale and boundary data

Use $x=\varphi/F$, $u=\chi/F$, $r=E_F^2\xi/F$, and $b=E_F^2 b_{\rm physical}/F$. Write $V=E_F^4 W$, $\epsilon_g=F^2/(3M_{\rm Pl}^2)$ and

$$
W=w_0+\frac{a_{\rm high}-\kappa u^2}{2}x^2-\frac{x^4}{4}+\frac{x^6}{6}
+\frac{m_u^2}{2}(u-u_F)^2+\frac{\lambda_u}{4}(u-u_F)^4 .
$$

Hold $u_F=0.5$, $m_u^2=0.2$, $\lambda_u=0.05$, $\kappa=0.02$, $a_{\rm high}=0.055$ and $\epsilon_g=0.1$ fixed while varying $w_0$. This deliberately makes the curvature resolvable. It implies $F/M_{\rm Pl}=\sqrt{0.3}$, far from the meV benchmark. The physical exponent would be $B=(F/E_F)^4\mathcal B$. No choice of $E_F$ or transition rate is inferred here.

At $w_0=0.1$, solving **both** gradient equations and diagonalizing the full Hessian gives

| Point | $(x,u)$ | $W$ | Eigenvalues of $W_{,AB}$ |
|---|---|---:|---|
| Parent | $(0,0.5)$ | 0.10000000 | 0.05, 0.2 |
| Barrier | $(0.22962358,0.50265032)$ | 0.10064687 | −0.09440610, 0.19901917 |
| Lower minimum | $(0.97388080,0.55235157)$ | 0.04077108 | 0.18113767, 1.70159955 |

For $\Phi=(x,u)$ and primes in $r$, solve

$$
\Phi''=\nabla W-3(b'/b)\Phi',\quad b''=-\epsilon_g b(|\Phi'|^2+W),\quad
\mathcal C=(b')^2-1-\epsilon_g b^2(|\Phi'|^2/2-W)=0 .
$$

Map $r=Ls$ with $0\le s\le1$. Collocate the six first-order equations in $s$, retaining derivatives in $r$ as state variables and treating $L$ as the seventh unknown. Impose $b(0)=b(L)=0$, $b'(0)=1$ and $\Phi'(0)=\Phi'(L)=0$. At each regular pole, in inward distance $z$, $b=z-\epsilon_g W_p z^3/6+\cdots$, $\Phi=\Phi_p+\nabla W_p z^2/8+\cdots$. Thus the scalar acceleration at either pole is $\nabla W_p/4$. The check $b'(L)=-1$ is independent of the imposed boundary data. The fields at the second pole remain free, as in the compact problem of [Hackworth and Weinberg, section III](https://arxiv.org/pdf/hep-th/0410142#page=9).

The initial mesh uses $L_0=\pi/\sqrt{\epsilon_g w_0}$, $b=\sin(\pi s)/\sqrt{\epsilon_g w_0}$, $u=u_F$ and $x=0.75/[1+(r/4.5)^3]$. Accept a positive decreasing switch profile straddling the barrier coordinate, with $W(0)<w_0$ and positive interior $b$. This selects one family. Other seeds may reach a constant or oscillating branch. A failed solve would not establish nonexistence.

## 2. Two action formulas and an independent variation

Divide the action by $(F/E_F)^4$. On a smooth closed manifold the trace of the Einstein equation eliminates the curvature and kinetic terms, while integration by parts gives a second form from [17](17-gravitational-two-field-bounce.md). With $K=|\Phi'|^2/2$,

$$
\frac{\mathcal S}{2\pi^2}=\int_0^L [b^3(K+W)-b(1+(b')^2)/\epsilon_g]\,dr
=-\int_0^L b^3 W\,dr,\qquad
\frac{\mathcal S_F}{2\pi^2}=-\frac{4}{3\epsilon_g^2 w_0}.
$$

Subtract the parent sphere using its own length. Both integrations use uniform Simpson quadrature of the interpolated solutions, independent of the adaptive mesh. A further check follows by varying $w_0$ in the **unreduced** action. Variations of the solved fields vanish by stationarity and endpoint momenta vanish at $b=0$. Consequently

$$
\frac{d\mathcal B}{dw_0}=2\pi^2\left[\int_0^L b^3 dr-\frac{4}{3\epsilon_g^2 w_0^2}\right].
$$

The [test](../tests/test_scientific_bounces.py) compares that volume difference to two new solves at $w_0=0.1\pm10^{-5}$. Differentiating only the explicit $W$ in the trace-reduced expression would give the wrong sign.

## 3. Branch and refinement checks

| $w_0$ | $L$ | $x(0)$ | $u(0)$ | $x(L)$ | $\mathcal B$ | $\mathcal B_{\rm HM}$ | $\max\lvert\mathcal C\rvert$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 31.30608695 | 0.871262 | 0.516547 | 0.006365 | 69.163262 | 169.156062 | 4.41e−12 |
| 0.15 | 25.56945048 | 0.794148 | 0.513344 | 0.024388 | 52.630828 | 75.341884 | 4.11e−12 |
| 0.20 | 22.16096152 | 0.634233 | 0.509422 | 0.062039 | 39.331992 | 42.425353 | 3.33e−12 |

At $w_0=0.10$ the second clock value is $0.50000521$. Switching off $\kappa$ at fixed $a_{\rm eff,F}=0.05$ gives constant $u=0.5$ and $\mathcal B=69.245075$. In all three coupled examples the homogeneous Hawking–Moss saddle has six negative scalar harmonics counting multiplicity. For each negative Hessian eigenvalue $m_i^2$ count the $n$ nonnegative integers satisfying $\ell(\ell+3)<-m_i^2/(\epsilon_g W_{\rm top})$. Their multiplicity sums to $n(n+1)^2(n+2)/12$. Equality is a zero mode. These counts apply to the constant solution only.

| Initial nodes | Tolerance | Final nodes | Reduced $\mathcal B$ | Trace $\mathcal B$ | Max scalar system defect |
|---:|---:|---:|---:|---:|---:|
| 151 | 1e−6 | 262 | 69.16325714 | 69.16327536 | 7.66e−8 |
| 301 | 1e−8 | 1082 | 69.16326216 | 69.16326223 | 1.08e−9 |
| 601 | 1e−10 | 4854 | 69.16326218 | 69.16326218 | 1.70e−11 |

The reference pole error is $2.75\times10^{-13}$. The last two reduced values differ by about $2.1\times10^{-8}$ in absolute units. The spread measures numerical sensitivity for this branch. It gives no bound on EFT errors or omitted branches.

## 4. Open evolution and curvature

Continue the first pole following [19](19-daughter-region-continuation.md). For $w_0=0.10$, $W_p=0.04772226$ and $a(40)=100.1053$. Starting at $t_i=10^{-3}$ gives about 11.51 e-folds with $\ddot a>0$. Most come from the arbitrary early open-coordinate cutoff. For a constant vacuum $a=H^{-1}\sinh Ht$ this count diverges as $t_i\to0$, even though curvature dominates near the pole.

The solver now also integrates $d\ln a$ only on intervals satisfying **both** $W>|\dot\Phi|^2$ and $\epsilon_g a^2(|\dot\Phi|^2/2+W)>1$. For the exact positive constant solution starting before equality this gives $\max(0,\ln\sinh(Ht_f))$. For the three rows above the corresponding counts at $t_f=40$ are 1.8551, 3.1183 and 4.0604. The first is stable when $t_i$ increases tenfold. The calculation stops at a finite time with positive residual vacuum energy. It supplies neither an exit nor a hot plasma. A zero of $\dot a$ on a negative-energy branch marks turnaround only.

## 5. A global bound excludes radiation domination for these initial data

**[DERIVATION]** A finite time series alone cannot rule out a later exit. The polynomial and the pole energy give a stronger test. Set $z=x^2\ge0$, $d=u-u_F$ and $a_-=a_{\rm high}-2\kappa u_F^2=0.045$. Since $(d+u_F)^2\le2d^2+2u_F^2$ and $\kappa\ge0$,

$$
W\ge w_0+P(z)+\left(\frac{m_u^2}{2}-\kappa z\right)d^2+
\frac{\lambda_u}{4}d^4,\qquad P(z)=\frac{a_-}2 z-\frac{z^2}4+\frac{z^3}6 .
$$

For $z\le m_u^2/(2\kappa)=5$ the two clock terms are nonnegative. For $z>5$, completing the square bounds their sum from below by $-\kappa^2z^2/\lambda_u$. Then $W\ge w_0$ since $z/6\ge1/4+\kappa^2/\lambda_u=0.258$ in this second region. The minimum of $P$ on the half-line occurs at $z_+=(1+\sqrt{1-4a_-})/2=0.95276926$, as follows from $2P'=a_- -z+z^2$ and comparison to $P(0)=0$. Thus everywhere in both fields

$$
W\ge W_{\min}^{\rm bound}\equiv W_b=w_0-0.06135589922\ldots>0 .
$$

Keep this same potential, open Einstein gravity and canonical fields. Even allow internal energy transfer into initially absent perfect fluids with $\rho_i\ge0$ and $-\rho_i\le p_i\le\rho_i$. Assume no further contribution to the stress tensor. Write $K=|\dot\Phi|^2/2$, $\rho=W+K+\sum_i\rho_i$ in units $E_F^4$. On the expanding branch

$$
H^2=a^{-2}+\epsilon_g\rho,\qquad
\dot\rho=-3H\left[2K+\sum_i(\rho_i+p_i)\right]\le0 .
$$

The floor prevents turnaround, so $\rho\le W_p$ throughout regular evolution, where $W_p$ is the pole value and $K(0)=0$. In particular $\rho_R\le W_p-W_b$. The acceleration equation gives

$$
\frac{\ddot a}{a}=\epsilon_g\left[W-2K-\frac12\sum_i(\rho_i+3p_i)\right]
\ge\epsilon_g(3W-2\rho)\ge\epsilon_g(3W_b-2W_p).
$$

| $w_0$ | Lower bound $W_b$ | $W_p$ | Upper bound on $\rho_R/W_b$ | Lower bound on $\ddot a/a$ |
|---:|---:|---:|---:|---:|
| 0.10 | 0.03864410 | 0.04772226 | 0.23492 | 0.00204878 |
| 0.15 | 0.08864410 | 0.10807069 | 0.21915 | 0.00497909 |
| 0.20 | 0.13864410 | 0.18042314 | 0.30134 | 0.00550860 |

The table shows rounded evaluations. The inequalities use the unrounded expressions and numerical pole data. The [test](../tests/test_scientific_bounces.py) checks both regions of the polynomial envelope and the continuation for all three cases. **None can enter a decelerating, radiation-dominated epoch under these assumptions.** The conclusion is insensitive to the transfer rate. Raising $E_F$ alone leaves these dimensionless ratios unchanged. A change to the potential, initial energy, stress tensor or gravitational dynamics would require a new solution and consistency check. This does not exclude other branches. The independent [two-fluid examples](30-coupled-reheating-and-baryogenesis.md) start with a reservoir absent here.

## 6. Why freezing gravity produces extra negative directions

**[DERIVATION]** Suppress all metric variations temporarily and let $h=b'/b$. A scalar harmonic on the unit three-sphere with angular number $\ell$ has the radial Hessian

$$
\mathcal L_\ell=-\partial_r^2-3h\partial_r+W_{,AB}
+\frac{\ell(\ell+2)}{b^2}\mathbf 1 .
$$

Write $v=\Phi'$. Differentiating the background field equations gives $\mathcal L_0v=3h'v$. Subtracting the constraint from $b''/b$ yields $h'=-1/b^2-3\epsilon_g |v|^2/2$. Consequently

$$
\mathcal L_1v=-\tfrac92\epsilon_g |v|^2v,\qquad
\mathcal R_1[v]=-\frac{9\epsilon_g}{2}
\frac{\int b^3 |v|^4 dr}{\int b^3 |v|^2 dr}<0.
$$

Regularity gives $v=O(z)$ at either pole, so the dipole is regular and the integration by parts has no surface term. The radial quadratic form is lower by $3\int b|v|^2dr$ before normalization. The same trial vector belongs to the radial form domain by smoothing it arbitrarily close to the poles. Thus the scalar restriction alone has at least one radial and four dipole negative directions on a nonconstant solution. These are variational bounds. They are **not a count of physical negative modes**. Metric perturbations and the linearized constraints were suppressed, and a radial displacement generally changes the geometry. The flat limit instead gives the translation identity $\mathcal L_1v=0$.

The [independent check](../models/compact_cdl.py) differentiates the sampled velocity numerically and integrates $b^3(|v'|^2+v^T W_{,AB} v)+3b|v|^2$. For the reference mesh and $w_0=0.10$, the normalized dipole form is $-0.004118301$ against $-0.004118090$ from the identity. At the finest mesh it becomes $-0.004118100$. At $w_0=0.15,0.20$ the identities give $-0.002805364$ and $-0.001211427$. This is a direct warning against applying the [flat-space counting rule](33-heavy-singlet-dynamical-matching.md) to a backreacting compact branch.

## Reproduction

Use the [scientific environment](../README.md#5-quickstart--reproduction).

```bash
python3 -B -m models.compact_cdl
python3 -B -m models.compact_cdl --w0 0.1 --nodes 151 --tol 1e-6
python3 -B -m models.compact_cdl --w0 0.1 --nodes 601 --tol 1e-10
python3 -B -m models.compact_cdl --w0 0.1 --kappa 0
python3 -B -m unittest discover -s tests -p test_scientific_bounces.py -v
```

A physical rate still requires the constrained, gauge-fixed scalar–metric fluctuation operator, its regular domain, negative and zero modes, renormalization and a branch comparison. The [flat determinant](27-one-loop-bounce-prefactor.md) has different fields and boundary conditions.
