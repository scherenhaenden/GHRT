# 33 — Does the heavy-singlet match preserve the tunnelling exponent?

**[DERIVATION] [BENCHMARK]** At the $a=0.020$ reference point of [25](25-eft-cutoff-and-radiative-stability-resolution.md), the static comparison at the sextic minimum differs by 3.674%. Solving the two canonical field equations gives a **change in the classical exponent of about 34.23** at fixed parameters. This is a counterexample to using that static check as an error estimate for the decay rate.

## 1. Match the coefficients and the kinetic term

Use the convention in [sextic_uv_completion.py](../models/eft/sextic_uv_completion.py). With canonical $\varphi,S$ and $U(0,0)=0$,

$$
U=\frac{m^2}{2}\varphi^2+\frac{\lambda_\varphi}{4}\varphi^4+
\frac{M_S^2}{2}S^2+\frac{\mu_S}{2} S\varphi^2+\frac{\lambda_p}{4}S^2\varphi^2 .
$$

Here $\mu_S=2\mu_{S\varphi}$ and $\lambda_p=2\lambda_{S\varphi}$ in the notation of [25](25-eft-cutoff-and-radiative-stability-resolution.md). The same singlet must not be added on top of its matched sextic. Let $D_S=M_S^2+\lambda_p\varphi^2/2$. Completing the square gives

$$
S_{\rm eq}=-\frac{\mu_S\varphi^2}{2D_S},\qquad
U_{\rm val}=\frac{m^2}{2}\varphi^2+\frac{\lambda_\varphi}{4}\varphi^4-
\frac{\mu_S^2\varphi^4}{8D_S}.
$$

With $m^2=aE_{\ast}^4/f^2$, match $\lambda_\varphi-\mu_S^2/(2M_S^2)=-(E_{\ast}/f)^4$ and $\lambda_p\mu_S^2/(16 M_S^4)=1/\Lambda_6^2$. Defining $z=\lambda_p\varphi^2/(2M_S^2)$ gives the exact difference

$$
U_{\rm val}-U_6=-\frac{\varphi^6}{\Lambda_6^2}\frac{z}{1+z}.
$$

Thus $z$ controls the stabilizer expansion. The relative error of the **whole potential** also depends on cancellations and is undefined at zeros of $U_6$. The point called `phi_true_ev` in the matching routine is the sextic minimum. The full two-field minimum can shift.

Even a field constrained to follow $S_{\rm eq}$ carries kinetic energy. The induced two-derivative metric along the valley is

$$
Z(\varphi)=1+\left(\frac{dS_{\rm eq}}{d\varphi}\right)^2
=1+\frac{\mu_S^2 M_S^4\varphi^2}{D_S^4}
=1+\frac{16\varphi^2}{\lambda_p\Lambda_6^2(1+z)^4}.
$$

At fixed sextic coefficient and portal, increasing $M_S$ reduces $z$ but leaves a finite $Z-1$. The required $\mu_S\propto M_S^2$ also increases the bare quartic. Taking that limit indefinitely would leave the perturbative model. An equivalent local expansion of tree-level singlet exchange generates a dimension-six derivative interaction at the same operator dimension as the stabilizer.

## 2. Solve the coupled Euclidean equations

Set $x=\varphi/f$, $s=S/f$, $r=E_{\ast}^2 R/f$, $W=U/E_{\ast}^4$. The pair here is **switch and heavy singlet**. The cosmological clock of [32](32-compact-cdl-and-continuation.md) is absent. For $q=(x,s)$ solve

$$
q''+\frac3r q'=\nabla W,\qquad q'(0)=0,\quad q(r_{\max})=0,\qquad
C=2\pi^2\int_0^{r_{\max}}r^3\left(\frac{|q'|^2}{2}+W\right)dr.
$$

[The collocation solver](../models/eft/singlet_bounce.py) starts from the independent flat sextic shooting profile with $S=S_{\rm eq}$ and then varies both fields freely. It imposes $q''(0)=\nabla W(0)/4$ where the gradient is evaluated at the pole fields. It rejects the vacuum, nodes and nonmonotone switch branches. For integrated kinetic and potential terms $K,P$, radial rescaling gives $K+2P=0$ at infinite radius. On the finite ball the correction is $-\pi^2 r_{\max}^4|q'(r_{\max})|^2/2$ for the imposed zero fields. The code checks both $|K+2P|/K$ and the relative surface term.

## 3. Results without refitting

Retain the old calibration $\mathcal A=E_{\ast}^4$ **only** to define a common $f/E_{\ast}=1.469138263$. Set $M_S=\Lambda_6=17.40133$ meV. At $\lambda_p=1$, $\mu_S=4M_S$ and $\lambda_\varphi=7.78534$. The two-field central values are $x_0=0.8334043$ and $s_0=-0.2589596$. The heavy field supplies 5.330% of integrated kinetic energy.

| $\lambda_p$ | Static relative error | $Z$ at sextic minimum | $C_{\varphi,S}$ | $B_{\varphi,S}$ | $\Delta B$ |
|---:|---:|---:|---:|---:|---:|
| 0.80 | 2.949% | 1.6630 | 70.57647 | 328.784 | 43.035 |
| 1.00 | 3.674% | 1.5231 | 68.68619 | 319.978 | 34.229 |
| 1.25 | 4.573% | 1.4113 | 67.13249 | 312.740 | 26.991 |

All three share $C_6=61.338616$ and $B_6=285.748954$. At the central point $\log_{10}[\exp(-\Delta B)]=-14.8655$. The full rate ratio also contains $\mathcal A_{\varphi,S}/\mathcal A_6$. The new two-field determinant is unknown. This comparison concerns one classical branch and does not establish a unique dominant path or a physical UV theory.

| $r_{\max}$ | Initial mesh | Tolerance | $\Delta B$ | Relative virial defect |
|---:|---:|---:|---:|---:|
| 80 | 251 | 1e−6 | 34.228995 | 1.10e−7 |
| 100 | 501 | 1e−8 | 34.229013 | 4.47e−10 |
| 140 | 901 | 1e−9 | 34.229014 | 2.37e−13 |

## 4. Low eigenvalues of the flat coupled Hessian

For the flat pair $q=(x,s)$ take regular perturbations in angular channel $\ell$ and define $z=r^{3/2}\delta q$. In the radial measure $dr$ the operator in units $E_{\ast}^4/f^2$ is

$$
\mathcal H_\ell=-\partial_r^2+\frac{(\ell+1)^2-1/4}{r^2}\mathbf 1+W_{,AB}(q(r)).
$$

The regular solution has $z=O(r^{\ell+3/2})$. The code imposes zero values at the origin and outer cutoff, uses centered differences and retains both off-diagonal mass terms. The lower bound $\min_r\lambda_{\min}(W_{,AB})$ on the discrete spectrum follows from the positive kinetic and centrifugal forms. A sparse eigensolve shifted below that bound targets the first two eigenvalues in each channel. These are independent of the collocation mesh used to solve the background.

| Radius | Intervals | Lowest radial | Next radial | Lowest dipole | Next dipole |
|---:|---:|---:|---:|---:|---:|
| 100 | 1000 | −0.10633518 | 0.02148368 | −1.459e−5 | 0.02264722 |
| 100 | 2000 | −0.10631544 | 0.02148371 | −3.646e−6 | 0.02264723 |
| 100 | 4000 | −0.10631039 | 0.02148371 | −9.116e−7 | 0.02264723 |
| 100 | 8000 | −0.10630910 | 0.02148371 | −2.281e−7 | 0.02264723 |
| 140 | 5600 | −0.10631039 | 0.02075306 | −9.116e−7 | 0.02134707 |

For the reference portal, one resolved negative radial mode persists. The next level moves toward the free light-field threshold $a=0.02$ as the box expands. Differentiating the background equations gives $\mathcal H_1(r^{3/2}q')=0$ on the infinite domain. Its four translations have small discretization errors decreasing by a factor of about four per spacing halving. Treating every negative floating-point value as a distinct instability would misclassify these modes. All $\ell\ge2$ add a positive centrifugal term relative to $\ell=1$. The numerical evidence supports the expected single negative direction for this flat branch. A rigorous continuum spectral enclosure, determinant and comparison with all alternative branches remain outstanding.

## Reproduction

```bash
python3 -B -m models.eft.singlet_bounce
for n in 1000 2000 4000 8000
do
  python3 -B -m models.eft.singlet_bounce --mode-intervals "$n"
done
python3 -B -m models.eft.singlet_bounce --radius 140 --mode-intervals 5600
python3 -B -m models.eft.singlet_bounce --radius 80 --nodes 251 --tol 1e-6
python3 -B -m models.eft.singlet_bounce --radius 140 --nodes 901 --tol 1e-9
python3 -B -m models.eft.singlet_bounce --portal 0.8
python3 -B -m models.eft.singlet_bounce --portal 1.25
```
