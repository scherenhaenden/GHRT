# 23 — Comparative Tests for Candidate Unification Architectures

**Status:** proposed comparison protocol with conditional calculations. This note does not select a GHRT action or establish viability. Architectures are alternatives unless one complete action demonstrates how they can be combined.

## Question and scientific route

Can a candidate architecture join the scalar $\chi$, Higgs/Standard Model, vacuum transitions, and gravity in one well-defined theory that survives mathematical and observational tests?

For each candidate, another researcher should be able to repeat this sequence from the written inputs:

1. **Specify:** write the full action, fields, metrics, dimensions, symmetries, matter assignment, parameter ranges, and effective-theory cutoff.
2. **Count:** identify gauge constraints and nondynamical fields; derive the quadratic kinetic matrix around a named background.
3. **Vary:** derive every field equation and stress tensor before substituting a solution. Check the total conservation identity from diffeomorphism invariance.
4. **Solve:** state the background and boundary/initial conditions; solve the stationary-point or bounce equations.
5. **Check:** evaluate the full mass/Hessian matrix and, after eliminating constraints, kinetic and gradient matrices. Verify Lorentzian signature and EFT validity.
6. **Predict:** derive at least one observable in the matter frame, then compare with a reference model using the same data and nuisance assumptions.
7. **Decide:** state in advance what result rejects this specified action and parameter region. Passing checks is necessary, not proof that the theory describes nature.

For numerical claims, preserve the code, solver settings, convergence/resolution checks, input data versions, and errors. A potential sketch or a single successful solver run is not reproducible evidence.

## Shared notation and diagnostic

Use $c=\hbar=1$, signature $(-+++ )$, reduced Planck mass $M_{\rm Pl}$, Einstein metric $g_{\mu\nu}$, and matter metric $\widetilde g_{\mu\nu}$. The base conventions and open action assignment are in [02 — Minimal Mathematical Framework](02-mathematical-framework.md).

After gauge and constraint modes are eliminated, a local quadratic scalar sector can be organized as

$$
S^{(2)}=\frac12\int d^4x\,a^3\left[\dot{\delta\Phi}^{I}K_{IJ}\dot{\delta\Phi}^{J}-\frac{\partial_i\delta\Phi^{I}\partial_i\delta\Phi^{J}}{a^2}G_{IJ}-\delta\Phi^{I}M^2_{IJ}\delta\Phi^{J}+\cdots\right].
$$

Positive eigenvalues of $K$ are the local no-ghost condition in this reduced sector; eigenvalues of $K^{-1}G$ give high-frequency squared characteristic speeds. Neither statement alone proves global stability or causality in a curved, time-dependent solution.

## Candidate comparison

| Candidate | Conditional local content | Mechanism proposed | First mathematical checks | Observable route | Unresolved issue |
|---|---|---|---|---|---|
| Scale-invariant Higgs–dilaton | Higgs and one dilaton-like scalar after constraints/frame change | Classical scale symmetry generates gravitational and electroweak scales | Einstein-frame transform; field-space kinetic eigenvalues; extrema; quantum anomaly and loop stability | Dilaton charge, equivalence-principle/fifth-force signal, Higgs couplings, cosmology | Classical symmetry does not establish quantum protection or acceptable scalar charge |
| Two-field clock $\chi$ and transition $\varphi$ | Two modes if both kinetic terms are nondegenerate | Separate cosmological/environmental and high-energy transition scales | Full $2\times2$ Hessian; coupled bounce and fluctuation spectrum; reheating transfer | Correlated scalar response and transition relics/GWs if predicted | Independent scales do not prove a viable bounce, reheating, or radiative stability |
| Covariant 4-form flux | No local 4-form wave mode in four dimensions; a conserved flux labels each source-free branch | Membranes can connect vacuum branches | Fixed-flux boundary term; branch potential; membrane jump; constant-shift response | Branch spacing and membrane nucleation for a specified membrane sector | Fixed flux alone retains full response to an arbitrary bare constant |
| Derivative/disformal coupling | Depends on the full scalar-tensor action | Matter propagation depends on scalar gradients; derivative/CP operators can source signals | Invertibility and Lorentzian metric; full kinetic/gradient matrices; conservation; EFT strong-coupling scale | Relative matter/gravity propagation, clock sensitivities, CP-odd observables | Metric signature does not establish perturbative stability or EFT control |

These are not mutually exclusive labels. Combining them changes the action and requires repeating the entire variation, conservation, stability, and observable analysis. The four proposals and their baseline assumptions appear in [16 — Mathematical Audit](16-mathematical-audit-and-unification-architectures.md).

## Candidate-specific derivations

### A. Scale-invariant Higgs–dilaton

**Hypothesis.** A Jordan action with no explicit mass parameters and a nonminimal curvature coefficient $F(H,\chi)\propto\chi^2$ may generate gravitational and electroweak scales on a symmetry-breaking branch. This does not establish that the symmetry protects the theory after quantization.

**Route to check it.** Start from a fully specified action

$$
\sqrt{-\widetilde g}\left[\frac12F(\Phi)\widetilde R-\frac12G_{AB}(\Phi)\widetilde\nabla\Phi^A\widetilde\nabla\Phi^B-V(\Phi)\right].
$$

On a branch with $F>0$, transform to Einstein frame using $g_{\mu\nu}=F\widetilde g_{\mu\nu}/M_{\rm Pl}^2$. Derive the resulting field-space kinetic metric, compute its eigenvalues and the Einstein-frame potential, then find stationary points and dimensionless mass/coupling ratios. State a regulator and renormalization prescription and calculate whether trace anomalies, thresholds, or loops lift the purported flat direction. A classical Einstein-frame shift symmetry is not, by itself, radiative stability or fifth-force safety. See the [Higgs–dilaton review](https://arxiv.org/abs/2004.00039) and the existing [candidate action](16-mathematical-audit-and-unification-architectures.md).

**Worked kinetic check.** Take two real scalars $(\chi,h)$, $G_{AB}=\delta_{AB}$ and $F=\xi\chi^2$, with $\xi>0$ and $\chi\ne0$. Conformal transformation and integration by parts give

$$
K^{E}_{AB}=\frac{M_{\rm Pl}^2}{F}G_{AB}+\frac{3M_{\rm Pl}^2}{2F^2}F_{,A}F_{,B},\quad V_E=\frac{M_{\rm Pl}^4}{F^2}V_J.
$$

Thus $K^E$ is diagonal here, with eigenvalues $M_{\rm Pl}^2(1+6\xi)/(\xi\chi^2)$ and $M_{\rm Pl}^2/(\xi\chi^2)$. Both are positive on the stated branch. This checks only the classical scalar kinetic sector; it says nothing by itself about the potential, matter coupling, loop corrections, or the singular boundary $\chi=0$. The result follows by substituting $F_{,\chi}=2\xi\chi$, $F_{,h}=0$ into the displayed general formula.

### B. Two-field clock and transition

**Hypothesis.** A specified potential $V(\chi,\varphi)=U_{\rm DE}(\chi)+V_{\rm PT}(\varphi,\chi)$ with canonical kinetic terms can assign separate roles and scales to $\chi$ and $\varphi$.

**Route to check it.** At each proposed vacuum solve $V_{,I}=0$ and calculate all entries/eigenvalues of $M^2_{IJ}=V_{,IJ}$; checking only $V_{,\varphi\varphi}$ can miss an unstable mixed direction. For a metastable state, specify the Euclidean metric ansatz, regular pole conditions, and solve the coupled field equations with the gravitational constraint if gravity is retained. Compute $B=S_E[\mathrm{bounce}]-S_E[\mathrm{false}]$; report constraint residuals, mesh convergence, and the number of negative fluctuation modes. Then trace released energy through a named decay channel to a reheating temperature. A one-dimensional path or a potential plot is not a two-field solution. The gravitational vacuum-decay starting point is [Coleman–De Luccia](https://doi.org/10.1103/PhysRevD.21.3305). See the conditional solutions for [zero](26-two-field-cdl-and-lorentzian-interior.md) and [positive parent energy](32-compact-cdl-and-continuation.md). The physical spectrum is outstanding.

**Worked mixing check.** At a stationary background, suppose the canonical two-field Hessian is $H=\begin{pmatrix}m_\chi^2&\mu^2\\\mu^2&m_\varphi^2\end{pmatrix}$, where $\mu^2$ is a real signed mass-squared parameter. Its eigenvalues are

$$
\lambda_\pm=\frac{m_\chi^2+m_\varphi^2\pm\sqrt{(m_\chi^2-m_\varphi^2)^2+4(\mu^2)^2}}{2}.
$$

For example, set $(m_\chi^2,m_\varphi^2,\mu^2)=(1,4,1)m_0^2$ with $m_0^2>0$. Then $\lambda_\pm=(5\pm\sqrt{13})m_0^2/2>0$. If instead $\mu^2=3m_0^2$, the determinant is $4-9=-5$ in units of $m_0^4$, so one eigenvalue is negative even though both diagonal entries are positive. These are illustrative local Hessians, not fitted GHRT parameters or a bounce. They show precisely why a two-field stability claim requires the mixing term and full stationary background.

### C. Covariant 4-form flux

**Hypothesis.** The field strength $F=dA_3$ can label vacuum branches without local propagating waves in four dimensions; charged membranes can change the branch.

**Route to check it.** From $S_F=-\int\sqrt{-g}\,Z(\chi)F^2/(2\cdot4!)$, vary $A_3$: away from membranes $\nabla_\mu(ZF^{\mu\nu\rho\sigma})=0$. Writing $F=f\epsilon$ gives constant dual displacement $q=Zf$. Include the boundary Legendre term for fixed $q$; then

$$
V_q(\chi)=\Lambda_{\rm bare}+U(\chi)+\frac{q^2}{2Z(\chi)}.
$$

At a stationary vacuum, $V_{q,\chi}=0$, while $\left.\partial V_q(\chi_q)/\partial\Lambda_{\rm bare}\right|_q=1$. So flux alone on a fixed branch does not cancel an arbitrary constant. A membrane branch change and a rule choosing the compensating flux are additional physics. The full fixed-flux derivation is in [06 — Vacuum Degravitation](06-vacuum-degravitation.md); see also [Brown–Teitelboim](https://doi.org/10.1016/0550-3213(88)90559-7).

### D. Derivative and disformal couplings

**Hypothesis.** Matter may couple to $\widetilde g_{\mu\nu}=C(\chi,X)g_{\mu\nu}+D(\chi,X)\partial_\mu\chi\partial_\nu\chi$, or through explicit derivative/CP operators. These terms must appear in an action; “recoil” or a changed clock phase is not an operator specification.

**Route to check it.** For the restricted ansatz $C=A^2>0$, constant $D>0$, and $X=-g^{\mu\nu}\partial_\mu\chi\partial_\nu\chi/2$, the determinant lemma gives

$$
\Delta=1-\frac{2DX}{C},\qquad \det\widetilde g=C^4\Delta\det g.
$$

The metric is degenerate at $\Delta=0$; the Lorentzian domain continuously connected to $Cg_{\mu\nu}$ requires $\Delta>0$. This is only a signature check. Next vary the full matter-plus-gravity action, derive the total conservation law, calculate constrained scalar/tensor kinetic and gradient matrices on the proposed background, check invertibility and characteristic cones for every species, and determine the EFT strong-coupling scale. For a CP operator, derive its source and a specific CP-sensitive observable, then apply laboratory and cosmological bounds. A positive determinant alone proves neither absence of ghosts nor subluminal propagation. Starting references: [Bekenstein 1993](https://arxiv.org/abs/gr-qc/9211017) and [Zumalacárregui & García-Bellido 2014](https://doi.org/10.1103/PhysRevD.89.064046).

## Shared comparison protocol

Before a comparison, freeze:

| Input | Reason |
|---|---|
| Full action, frame, units, field dimensions, and matter assignment | Prevents changing theories mid-derivation and double-counting matter |
| Functions, symmetry, cutoff, parameter ranges and priors | Makes stability and parameter-count comparisons meaningful |
| Background solution and initial/boundary conditions | Predictions and stability belong to a solution, not just an action |
| Observable definitions, data release, covariance and nuisance model | Makes likelihoods comparable and reproducible |
| Algorithms, tolerances, resolution study and provenance | Distinguishes a converged result from a numerical artifact |

Only after these inputs are fixed should fitting begin; see [22 — Parameter Fitting and Falsifiability](22-parameter-fitting-falsifiability.md) and the common [acceptance gates](10-falsification-tests.md).

## Conclusion

This work provides a shared verification path and conditional calculations. For fixed-branch 4-form flux, the arbitrary constant is not canceled. For the restricted disformal ansatz, $\Delta>0$ is a necessary signature condition. The scale-invariant and two-field proposals remain unverified until their loop corrections, full background/bounce solutions, fluctuation spectra, and data comparisons are computed. No architecture is confirmed as GHRT's core.
