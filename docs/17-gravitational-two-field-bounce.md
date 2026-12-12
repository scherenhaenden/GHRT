# 17 — Two-field Coleman–De Luccia bounce with gravity

**Status:** setup and boundary-value specification; see [26 — Two-Field Gravitational CDL Bounce and Open-FLRW Interior](26-two-field-cdl-and-lorentzian-interior.md) and [models/two_field_cdl.py](../models/two_field_cdl.py) for the conditional Minkowski-to-AdS ($V_F = 0$) coupled $(\chi,\varphi,b)$ solver. [32](32-compact-cdl-and-continuation.md) supplies a compact $V_F>0$ branch and finite-time continuation. The coupled physical spectrum, prefactor and hot history remain open. The equations below define the general calculation required; they do not imply that a regular solution exists for every chosen potential.

## 1. Minimal model and what is still unspecified

Use natural units and the reduced Planck mass, with Lorentzian signature $(-,+,+,+)$. A minimal Einstein-frame model of two canonical scalars is

$$
S_L=\int d^4x\sqrt{-g}\left[\frac{M_{\rm Pl}^2}{2}R-\frac12(\nabla\chi)^2-\frac12(\nabla\varphi)^2-V(\chi,\varphi)\right].
$$

For GHRT-VPT, one possible decomposition is

$$
V(\chi,\varphi)=U_{\rm DE}(\chi)+V_{\rm PT}(\varphi,\chi),
\qquad
V_{\rm PT}=V_0(\chi)+E_F^4\,W\!\left(\frac{\varphi}{F};a(\chi)\right),
\quad
W(x;a)=\frac a2x^2-\frac14x^4+\frac16x^6.
$$

This is a parametrization, not a selected or calibrated model. The functions $U_{\rm DE}$, $V_0$, and $a(\chi)$, the scales $E_F,F$, the true- and false-vacuum energies, and any portal or matter terms must be fixed before solving. In particular, the single-field meV benchmark in [the VPT calculations](12-vpt-model-and-calculations.md) does not specify a high-energy two-field potential. During the vacuum-decay calculation, assume other sources are absent or include their stress tensor and scalar couplings explicitly; do not insert a fixed matter density without defining its Euclidean continuation and conservation law.

Let $(\chi_F,\varphi_F)$ be the proposed parent false vacuum. It must be a stationary point, $\nabla V|_F=0$, with a specified metastability and energy $V_F=V(\chi_F,\varphi_F)$. A candidate daughter vacuum or rolling region also needs to be identified. The labels “false” and “true” cannot be assigned from the shape of a one-dimensional slice if the least-action field path can move in both directions.

## 2. Euclidean equations

For an $O(4)$-symmetric ansatz

$$
ds_E^2=d\xi^2+b(\xi)^2d\Omega_3^2,\qquad
\chi=\chi(\xi),\quad\varphi=\varphi(\xi),
$$

the Euclidean scalar equations are

$$
\chi''+3\frac{b'}{b}\chi'=V_{,\chi},\qquad
\varphi''+3\frac{b'}{b}\varphi'=V_{,\varphi}.
$$

The Einstein constraint (the Euclidean Friedmann equation) is

$$
b'^2=1+\frac{b^2}{3M_{\rm Pl}^2}
\left[\frac12(\chi'^2+\varphi'^2)-V\right],
$$

and the independent acceleration equation is

$$
b''=-\frac{b}{3M_{\rm Pl}^2}
\left[\chi'^2+\varphi'^2+V\right].
$$

The constraint must hold along the solution, not just at an endpoint. Differentiating it and using both scalar equations gives the acceleration equation directly where $b'\ne0$. At an isolated regular turning point with $b'=0$, that differentiated relation alone does not determine $b''$; check the acceleration equation there independently or extend it by continuity from neighboring points. This is a useful residual check, not evidence that a solution has been found. For a constant extremum with $V>0$, these signs give $b=H^{-1}\sin(H\xi)$, $H^2=V/(3M_{\rm Pl}^2)$.

## 3. Regularity and asymptotic conditions

The endpoint conditions depend on the energy of the **parent false vacuum**. They are not interchangeable.

### False vacuum de Sitter: $V_F>0$

The regular $O(4)$ geometry is compact. At one pole, choose

$$
b(0)=0,\quad b'(0)=1,\quad \chi'(0)=0,\quad\varphi'(0)=0,
$$

with finite central values $\chi(0),\varphi(0)$. At the second pole $\xi=\xi_{\max}$ require

$$
b(\xi_{\max})=0,\quad b'(\xi_{\max})=-1,\quad
\chi'(\xi_{\max})=\varphi'(\xi_{\max})=0,
$$

and finite fields. The second pole location is part of the solution. A compact bounce action is compared with the compact false-vacuum four-sphere. Depending on the potential and scales, a nonconstant CDL saddle may coexist with the homogeneous Hawking–Moss saddle; one cannot choose between them from the potential barrier height alone.

### False vacuum Minkowski: $V_F=0$

The bounce is noncompact. Impose regular pole conditions at $\xi=0$ as above, and at infinity

$$
(\chi,\varphi)\to(\chi_F,\varphi_F),\quad
(\chi',\varphi')\to(0,0),\quad b'(\xi)\to1,
$$

with the fields on the finite-action/decaying branch of their linearized asymptotic equations. The geometry approaches the flat false-vacuum geometry ($b\sim\xi$ up to subleading backreaction). Define the action difference with a common large-radius cutoff and matched induced boundary geometry before taking the cutoff to infinity.

### False vacuum anti-de Sitter: $V_F<0$

Set $H_A^2=-V_F/(3M_{\rm Pl}^2)>0$. The reference false-vacuum geometry is noncompact, with $b_F(\xi)=H_A^{-1}\sinh(H_A\xi)$, and the bounce must approach $(\chi_F,\varphi_F)$ with finite-action, admissible asymptotic falloffs. Its metric must approach the same asymptotically AdS boundary data. The action difference requires a common cutoff, matched induced metric, the Gibbons–Hawking–York term, and appropriate AdS boundary counterterms (or an equivalent subtraction prescription); subtracting two unregulated bulk integrals is not defined. Whether a decay saddle exists and has finite $B$ depends on the potential, boundary conditions, and gravitational branch.

For either noncompact case, “fields approach the false vacuum” alone is not a complete numerical boundary condition: the mass matrix at the false vacuum fixes the allowed asymptotic modes, and the admissible falloff must be stated. Negative scalar mass eigenvalues in AdS must be compared with the AdS stability bound, not treated using flat-space intuition.

## 4. Euclidean action and decay exponent

With the standard Euclidean continuation, the bulk action is

$$
S_E=\int_{\mathcal M}d^4x\sqrt{g}\left[-\frac{M_{\rm Pl}^2}{2}R+
\frac12(\nabla\chi)^2+\frac12(\nabla\varphi)^2+V\right]
-M_{\rm Pl}^2\int_{\partial\mathcal M}d^3x\sqrt{h}\,K+S_{\rm ct},
$$

where the boundary term is omitted for a smooth compact four-sphere; $S_{\rm ct}$ denotes boundary counterterms when required by the chosen noncompact asymptotics. On the $O(4)$ ansatz, after including the boundary prescription, the reduced bulk integrand is

$$
S_{E,\rm bulk}=2\pi^2\int d\xi\left\{b^3\left[\frac12(\chi'^2+\varphi'^2)+V\right]-3M_{\rm Pl}^2b(b'^2+1)\right\}.
$$

The semiclassical exponent is

$$
B=S_E[\text{bounce}]-S_E[\text{false vacuum}],\qquad \Gamma/{\rm volume}\sim\mathcal A e^{-B}.
$$

For noncompact geometries the two actions are regulated and boundary-matched before subtraction; for compact de Sitter saddles each is evaluated on its own regular compact solution. The determinant/prefactor $\mathcal A$ is a separate calculation. A target value of $B$ or $\Gamma$ used to select $F$, $E_F$, or another parameter is a calibration, not a prediction.

As a normalization check, a constant positive-energy vacuum has $S_E=-24\pi^2M_{\rm Pl}^4/V$. This reproduces the standard Hawking–Moss difference between two constant de Sitter extrema. It does not establish that the homogeneous saddle is the relevant decay solution.

## 5. Solution branches and negative modes

The boundary-value problem may have distinct saddles: a nonconstant CDL bounce, a homogeneous Hawking–Moss configuration, branches with different field-space paths or numbers of oscillations, and no admissible decay saddle (gravitational quenching is possible in some regimes). Numerically, report each converged branch, its boundary conditions, action, field-space trajectory, and convergence. A solution with more than one crossing or oscillation is not automatically a decay saddle.

The usual semiclassical false-vacuum decay interpretation requires the correctly gauge-fixed physical fluctuation problem to have one negative mode, in addition to symmetry zero modes treated separately. For two fields this is a coupled scalar–metric second-variation problem with gravitational constraints; inspecting the potential Hessian alone does not count the bounce's physical negative modes. Even in the homogeneous Hawking–Moss case, a barrier-top Hessian eigenvalue $\mu_i^2<0$ contributes scalar harmonic eigenvalues

$$
\lambda_{\ell,i}=\ell(\ell+3)H^2+\mu_i^2,\qquad \ell=0,1,2,\ldots,
$$

on the four-sphere when scalar and metric perturbations decouple at the constant extremum. Additional negative harmonics occur as $-\mu_i^2$ exceeds $\ell(\ell+3)H^2$. This gives a local diagnostic for that homogeneous saddle, not a substitute for the gauge-fixed spectrum around a nonconstant two-field bounce. See Lavrelashvili (2018) for the negative-mode subtleties in gravitational vacuum decay.

## 6. Lorentzian continuation and limits of interpretation

For a regular bounce with the required reflection symmetry and analytic continuation, continue an angular coordinate on the Euclidean $S^3$ to obtain an $O(3,1)$-symmetric Lorentzian bubble. Evolve the coupled Einstein–Klein–Gordon equations from the continuation surface, enforcing the Lorentzian Hamiltonian constraint. If the interior admits an open-FLRW description, its scale factor and both field trajectories must be obtained from that initial-value problem; they do not follow from the Euclidean action difference alone. Specify the continuation surface and induced field/metric data explicitly in a numerical study.

This continuation describes a candidate downward vacuum decay when the parent is the false vacuum and the interior has lower energy. It does not by itself establish an upward transition, laboratory creation of a high-energy pocket, a hot Big Bang, reheating, baryogenesis, or transfer of information into a causally separate universe. Those are distinct problems and require their own geometry, energy source, matter couplings, and observational consequences.

## 7. Minimum computational report

A future result should provide (i) the full potential and numerical parameter file; (ii) false-vacuum Hessian and energies; (iii) solver, boundary conditions, constraint and scalar-equation residuals; (iv) convergence and branch comparison; (v) regulated, matched $B$ and uncertainty; (vi) the gauge-fixed fluctuation spectrum and negative-mode count; and (vii) Lorentzian continuation data only if it was actually performed. The numerical branches in [26](26-two-field-cdl-and-lorentzian-interior.md) and [32](32-compact-cdl-and-continuation.md) are conditional classical results. Item (vi) remains essential for interpreting them as decay saddles.

## References

- S. Coleman and F. De Luccia, “Gravitational Effects on and of Vacuum Decay,” *Phys. Rev. D* **21**, 3305 (1980), [doi:10.1103/PhysRevD.21.3305](https://doi.org/10.1103/PhysRevD.21.3305).
- G. Lavrelashvili, “The number of negative modes of the Coleman–De Luccia instanton,” *Phys. Rev. D* **98**, 085017 (2018), [doi:10.1103/PhysRevD.98.085017](https://doi.org/10.1103/PhysRevD.98.085017).
- For the existing GHRT benchmark context and distinction between downward CDL decay and upward FGG creation, see [docs/12-vpt-model-and-calculations.md](12-vpt-model-and-calculations.md) and [docs/16-mathematical-audit-and-unification-architectures.md](16-mathematical-audit-and-unification-architectures.md).
