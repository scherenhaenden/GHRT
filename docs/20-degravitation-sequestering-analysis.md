# 20 — Degravitation and Vacuum-Energy Sequestering: Covariant Checks

## Scope and status

This note develops the vacuum-energy part of topic 16 from the research agenda. It compares three mathematically distinct ideas: a covariantized infrared filter, a four-form flux coupled to the GHRT scalar, and vacuum-energy sequestering. The first is a diagnostic rather than a complete field theory; the second is a GHRT benchmark and does not sequester an arbitrary constant; the third supplies an explicit candidate action with a different global structure. None is adopted as part of the GHRT core here.

Conventions are signature $(-,+,+,+)$ and $M_{\rm Pl}^{2}=(8\pi G)^{-1}$. Brackets $\langle X\rangle$ denote a spacetime-volume average only when that volume and its boundary prescription are well-defined. Statements below distinguish algebraic identities from candidate assumptions and open checks.

## 1. Why the direct filter prescription is insufficient

The heuristic $G_{\rm eff}(k)\to0$ as $k\to0$ and $G_{\rm eff}(k)\to G_N$ at short scales can be represented schematically by

$$
G_{\mu\nu}=8\pi G_N\,\mathcal F(L^2\Box)T_{\mu\nu}.
$$

This is not yet a covariant theory: one must define the tensor operator, its boundary conditions, and its action on each source. Even if $\mathcal F$ is a scalar function of $\Box$, $\nabla^\mu T_{\mu\nu}=0$ does not imply $\nabla^\mu\mathcal F(\Box)T_{\mu\nu}=0$, because covariant derivatives acting on tensor indices do not commute. The contracted Bianchi identity therefore imposes an additional constraint on any such field equation.

The concrete dust calculation in the GHRT document `06-vacuum-degravitation.md` makes this failure explicit: on a flat matter-dominated FLRW solution, the first correction $\Box T_{\mu\nu}$ has

$$
\dot\rho_{\Box T}+3H(\rho_{\Box T}+p_{\Box T})=\frac{4\rho}{9t^3}\ne0.
$$

Thus a Taylor expansion with a nonzero coefficient of $\Box T_{\mu\nu}$ cannot simply be placed on the right-hand side of Einstein's equation while leaving the left side unchanged. A consistent construction must add compensating terms, use a divergence-free tensor projection with specified Green functions, or change the gravitational equations and their degrees of freedom together.

**Candidate, not a result:** a linearized high-pass response such as $\mathcal F(z)=z/[z+(mL)^2]$ suppresses a constant mode in a chosen flat-background representation, where $z=L^2\Box$ is dimensionless and $m$ has dimensions of inverse length. It does not settle whether the associated propagator has a positive spectral density, whether the retarded kernel is causal on curved backgrounds, or whether the nonlinear equations preserve the constraint algebra. Dvali, Hofmann and Khoury relate infrared degravitation to a massive or resonant graviton scale $m\sim L^{-1}$ and discuss the associated consistency constraints; this is a substantial change to gravity, not a free replacement $G\mapsto G(\Box)$.

## 2. Four-form flux alone: a controlled negative result

Consider the GHRT benchmark with a four-form field strength $F=dA_3$ and action terms

$$
S_F=\int d^4x\sqrt{-g}\left[-\frac{Z(\chi)}{2\,4!}F_{\mu\nu\rho\sigma}F^{\mu\nu\rho\sigma}\right],\qquad Z(\chi)>0.
$$

Away from membrane sources, the three-form equation is $\nabla_\mu(ZF^{\mu\nu\rho\sigma})=0$. In four dimensions write $F_{\mu\nu\rho\sigma}=f\,\epsilon_{\mu\nu\rho\sigma}$. Then the dual displacement $q=Zf$ is constant on each connected source-free branch. At fixed flux, the effective scalar potential is

$$
V_q(\chi)=\Lambda_{\rm bare}+U(\chi)+\frac{q^2}{2Z(\chi)}.
$$

At a constant-field vacuum $\chi_q$ satisfying $\partial_\chi V_q(\chi_q)=0$, a shift $\Lambda_{\rm bare}\mapsto\Lambda_{\rm bare}+C$ does not move $\chi_q$ at fixed $q,U,Z$, and

$$
\frac{\partial V_q(\chi_q)}{\partial\Lambda_{\rm bare}}=1,\qquad R=\frac{4V_q(\chi_q)}{M_{\rm Pl}^2}.
$$

Hence $\partial R/\partial\Lambda_{\rm bare}=4/M_{\rm Pl}^2$: **the fixed-branch four-form does not cancel an arbitrary additive vacuum constant.** Membranes can change $q$, but a rule selecting a compensating branch for every independent $C$ is an extra physical postulate and has not been derived. The fixed-flux boundary Legendre term and sign convention are given in the GHRT document `06-vacuum-degravitation.md`.

## 3. Sequestering as a covariant candidate

### 3.1 Global-constraint form

For a protected matter sector (the original proposal takes the Standard Model), consider the schematic action

$$
S=\int d^4x\sqrt{-g}\left[\frac{M^2}{2}R-\Lambda-\lambda^4\mathcal L_m(\lambda^{-2}g^{\mu\nu},\Phi)\right]
 +\sigma\!\left(\frac{\Lambda}{\lambda^4\mu^4}\right),
$$

where $\Lambda$ and $\lambda$ are rigid variables varied in the action and $\sigma$ is a prescribed differentiable function. Under the original assumptions, the metric equation and global $\lambda$ constraint combine to give

$$
M^2G^\mu{}_{\nu}=T^\mu{}_{\nu}-\frac14\delta^\mu{}_{\nu}\langle T^\alpha{}_{\alpha}\rangle.
\tag{1}
$$

This displays the cancellation without relying on a choice of subtraction scale. Split the protected-sector stress tensor as $T^\mu{}_{\nu}=-V_{\rm vac}\delta^\mu{}_{\nu}+\tau^\mu{}_{\nu}$, with spacetime-constant $V_{\rm vac}$. Then

$$
T^\mu{}_{\nu}-\frac14\delta^\mu{}_{\nu}\langle T^\alpha{}_{\alpha}\rangle
=\tau^\mu{}_{\nu}-\frac14\delta^\mu{}_{\nu}\langle\tau^\alpha{}_{\alpha}\rangle.
\tag{2}
$$

The $-V_{\rm vac}\delta^\mu{}_{\nu}$ term cancels exactly because its trace is $-4V_{\rm vac}$. In (1), conservation also follows algebraically when matter is separately conserved: $\nabla_\mu T^\mu{}_{\nu}=0$ and the averaged trace is constant on spacetime, so $\nabla_\mu(\delta^\mu{}_{\nu}\langle T\rangle)=0$. This check is necessary but does not establish that the global action is the desired microscopic theory.

### 3.2 Local four-form realization

A manifestly local version promotes the rigid multipliers to fields and uses two independent three-form potentials $A_3,\widehat A_3$ with $F_4=dA_3$ and $\widehat F_4=d\widehat A_3$:

$$
\begin{aligned}
S={}&\int d^4x\sqrt{-g}\left[\frac{\kappa^2(x)}2R-\Lambda(x)-\mathcal L_m(g^{\mu\nu},\Phi)\right]\\
&+\int\left[\sigma\!\left(\frac{\Lambda(x)}{\mu^4}\right)F_4
 +\widehat\sigma\!\left(\frac{\kappa^2(x)}{M_{\rm Pl}^2}\right)\widehat F_4\right].
\end{aligned}
\tag{3}
$$

The 4-form terms are metric-independent differential-form integrals, with $F_4=(1/4!)F_{\mu\nu\rho\sigma}dx^\mu\wedge dx^\nu\wedge dx^\rho\wedge dx^\sigma$ and likewise for $\widehat F_4$. The $1/4!$ is already part of the form definition. Their gauge symmetries and field equations force $\Lambda$ and $\kappa^2$ to be constants on shell, provided the corresponding derivatives $\sigma'$ and $\widehat\sigma'$ are nonzero. Varying the metric before imposing these field equations gives

$$
\kappa^2G^\mu{}_{\nu}=T^\mu{}_{\nu}-\Lambda\delta^\mu{}_{\nu}
+(\nabla^\mu\nabla_\nu-\delta^\mu{}_{\nu}\Box)\kappa^2.
$$

Since $\kappa^2$ is constant on shell, its derivative term vanishes. The 4-form equations also imply a global relation

$$
\Lambda=\frac14\langle T^\alpha{}_{\alpha}\rangle+\Delta\Lambda,
\qquad
\Delta\Lambda=-\frac{\mu^4}{2}\frac{\kappa^2\widehat\sigma'}{M_{\rm Pl}^2\sigma'}\frac{\int\widehat F_4}{\int F_4},
$$

and therefore

$$
\kappa^2G^\mu{}_{\nu}=T^\mu{}_{\nu}-\frac14\delta^\mu{}_{\nu}\langle T^\alpha{}_{\alpha}\rangle-\Delta\Lambda\delta^\mu{}_{\nu}.
\tag{4}
$$

The matter equations give $\nabla_\mu T^\mu{}_{\nu}=0$ for minimally coupled matter. As $\langle T\rangle$ and $\Delta\Lambda$ are spacetime constants, the divergence of the right-hand side of (4) vanishes, matching $\nabla_\mu G^\mu{}_{\nu}=0$. A constant protected-sector shift $T^\mu{}_{\nu}\mapsto T^\mu{}_{\nu}-C\delta^\mu{}_{\nu}$ changes $\langle T\rangle\mapsto\langle T\rangle-4C$ and leaves the combination in (4) invariant. The residual $\Delta\Lambda$ is not predicted: it is an integration/flux datum to be measured or otherwise selected.

These are identities within the stated action and boundary assumptions, not a derivation of the action from GHRT. The construction sequesters the specified matter vacuum contributions, while the cited formulation explicitly neglects graviton loops. It does not automatically sequester vacuum terms in sectors omitted from $\mathcal L_m$ or bypass the need to identify the finite residual cosmological constant.

## 4. Causality, stability, and response: what is and is not established

| Check | Result within the candidate | Remaining condition |
|---|---|---|
| Diffeomorphism covariance | Action (3) is a scalar-density plus metric-independent 4-form integrals. | Boundary terms, topology, and admissible flux sectors must be fixed for the problem at hand. |
| Local degrees of freedom in the 4-form sector | A 3-form gauge field in four dimensions has no local propagating polarizations; multiplier equations make $\kappa^2,\Lambda$ constant on shell. | This count does not prove positivity/unitarity of the coupled quantum theory or of added GHRT scalars. |
| Bianchi identity | Equation (4) is divergence-free on shell if matter is conserved and global averages/flux ratios are constants. | Membrane sources, sector exchange, boundaries, or spacetime-dependent couplings require corresponding junction/balance terms. |
| Response to protected constant shift | It cancels identically from (4). | This is limited to the protected matter sector and the assumed treatment of its loops; graviton loops are outside the original argument. |
| Causality | Local differential equations are used for the fields in (3). | The residual term depends on spacetime-integrated fluxes; locality of the action alone does not settle operational causality, initial-value formulation, or quantum completion. |
| Ghost/gradient stability | The bare multiplier/3-form sector adds no local wave modes in the classical construction. | A complete coupled GHRT model still needs a constraint/Hamiltonian analysis and perturbation analysis, especially if $\chi$-dependent couplings or kinetic terms are added. |
| Constant shift and transitions | Cancellation algebra applies to a constant shift over the protected sector. | A phase transition's spacetime-dependent stress and finite history-average contribution remain gravitational sources; derive the transition solution rather than infer universal cancellation. |

No causal prescription for a nonlocal filter follows from (3). Conversely, the absence of local 4-form waves is not itself a proof that a global flux prescription satisfies every desired notion of causality. Those are separate claims and should not be conflated.

## 5. GHRT integration test and decision boundary

The present GHRT framework has a nonminimal scalar/conformal matter coupling and an open action-selection problem. Before embedding (3), one must decide whether all matter, including the Higgs and any portal sector, belongs to the protected sector, and derive its stress tensor in the same frame used to define matter scales. Replacing the Jordan-frame matter action or adding $\chi$-dependent coefficients can change the global constraints and invalidate (1)–(4) as written.

The smallest useful follow-up derivation is to choose a single complete GHRT action, split

$$
T^\mu{}_{\nu}=-V_{\rm vac}\delta^\mu{}_{\nu}+\tau^\mu{}_{\nu},
$$

for every protected species, and rederive (i) the metric equation, (ii) the $\chi$ equation, (iii) the 4-form and multiplier equations, and (iv) the divergence identity including any Einstein/Jordan-frame exchange terms. Then test a finite constant shift $V_{\rm vac}\to V_{\rm vac}+C$ while holding measured non-vacuum data and boundary/flux sector fixed. The acceptance condition is that the local equations and observables other than the allowed residual integration constant are invariant under the shift, with no lost matter/radiation era and no unstable mode in the linearized system.

### Reproducible verification path

1. **Question.** Does a proposed GHRT completion make an additive constant in the protected matter Lagrangian invisible to curvature while preserving the measured response to matter and radiation?
2. **Hypotheses to write down.** State the complete action and frame; list exactly which species are protected; define $T_{\mu\nu}$ and the sign of its vacuum piece; specify spacetime topology, boundary terms, flux sector, and whether matter exchanges energy with $\chi$.
3. **Derive.** Vary the metric, $\chi$, $\Lambda$, $\kappa^2$, and each 3-form potential independently. Only after variation impose on-shell constancy of multiplier fields. Eliminate them to obtain the analogue of (4), keeping every flux and boundary contribution.
4. **Check conservation.** Take $\nabla_\mu$ of both sides of the metric equation. Use the derived matter/field exchange law and form equations, and show each term cancels. In a conformally coupled GHRT model, do this in both frames or transform the exchange identity explicitly.
5. **Check shift response.** Add a symbolic constant $C$ to the protected matter Lagrangian, recompute its stress tensor and trace, and simplify the effective source. The vacuum contribution must cancel algebraically; separately report any change in the residual flux integration constant. Repeat for an unprotected sector as a control: it should gravitate unless another mechanism says otherwise.
6. **Check cosmological response.** Insert homogeneous radiation ($T=0$), dust ($T=-\rho$ in the $(-,+,+,+)$ convention), and a vacuum term into the derived equations. Verify that radiation and dust retain their standard local dilution laws and that the homogeneous equations admit the intended GR limit. Do not infer this from the constant-shift identity alone.
7. **Check stability and initial-value structure.** Linearize the full chosen action about the background, solve lapse/shift/form constraints before counting propagating modes, and inspect kinetic eigenvalues and squared propagation speeds. For a nonlocal filter alternative, state the Green-function prescription and check its retarded support and spectral residues.
8. **Report a falsifiable output.** Once the model is fixed, calculate at least one observable that depends on the residual constant or modified response (for example $H(z)$ or linear growth) and compare with the same background inputs in GR. Give equations, parameter values, numerical method, convergence/error estimate, and a result that could exclude the chosen parameter point.

## 6. Scalar-tensor embedding and a fixed-flux obstruction

**[DERIVATION]** Carry out the constant-shift test for one explicit Jordan branch. Let $K(x)$ have mass dimension two, $P(\chi)=\exp(-2b\chi/M)$ be dimensionless with constant $b$, and let $U=\tfrac12 m^2\chi^2$. Use $K P R/2$ in (3), a canonical Jordan scalar and one minimally coupled Jordan matter functional. The full action for this check is

$$
\int\sqrt{-g}\,d^4x\left[\frac{KP}2R-\frac12(\partial\chi)^2-U-\Lambda\right]
+S_m[g,\psi]+\int\sigma(\Lambda/\mu^4)F_4+\int\widehat\sigma(K/M^2)\widehat F_4 .
$$

Take fixed boundary data admitting the integrations by parts, finite nonzero four-volume $\mathcal V$ and specified fluxes $\mathcal F,\widehat{\mathcal F}$. Nonzero form-function derivatives give $dK=d\Lambda=0$. Varying the multipliers before setting them constant gives

$$
F_4=\frac{\mu^4}{\sigma'}\,{\rm vol}_g,\qquad
\widehat F_4=-\frac{M^2}{2\widehat\sigma'}P R\,{\rm vol}_g.
$$

On this branch the remaining equations are

$$
K[P G_{\mu\nu}+(g_{\mu\nu}\Box-\nabla_\mu\nabla_\nu)P]
=T^m_{\mu\nu}+T^\chi_{\mu\nu}-\Lambda g_{\mu\nu},\qquad
\Box\chi-U_{,\chi}+\tfrac K2 P_{,\chi}R=0 .
$$

Here $T^\chi$ is the canonical scalar stress. The divergence of the left side is $-KR\,\partial_\nu P/2$, exactly the scalar divergence, while $\nabla_\mu T_m^{\mu\nu}=0$. Therefore dust and ideal radiation still dilute as $a_J^{-3}$ and $a_J^{-4}$. The flat Jordan background obeys $3K(PH_J^2+H_J\dot P)=\rho_m+\rho_r+\dot\chi^2/2+U+\Lambda$. These are local equations, subject to the two global flux constraints.

Writing $T=T_m+T_\chi$ for the traces, the integrated equations imply

$$
\Lambda=\frac14\langle T\rangle-\frac{3K}{4}\langle\Box P\rangle
-\frac{\mu^4 K\widehat\sigma'}{2M^2\sigma'}\frac{\widehat{\mathcal F}}{\mathcal F}.
$$

The surface term need not vanish for a finite spacetime region. On $K,P>0$ the Einstein metric is $g_E=KP\,g/M_{\rm Pl}^2$. The scalar kinetic coefficient $M_{\rm Pl}^2/(KP)+(3M_{\rm Pl}^2/2)(P_{,\chi}/P)^2$ is positive and matter sees $A^2=M_{\rm Pl}^2/(KP)$. The Einstein-frame trace exchange follows from [02](02-mathematical-framework.md) after canonical normalization. For $b=0$, $K=M_{\rm Pl}^2$ and $\chi=0$, the local equations reduce to GR with the residual constant, if the prescribed fluxes admit that solution.

**Finite shift test.** Add a constant $C_v$ to the Jordan vacuum energy, keeping the geometry, fields, measured $K$, boundary data and fluxes unchanged. The local metric equation then requires $\Lambda_{\rm new}=\Lambda-C_v$, where the subscript labels a new value. The scalar equation is unchanged. The same cancellation occurs in the Einstein action because $A^4(V_J+\Lambda)$ and its first derivative are unchanged. However the first form constraint requires

$$
\sigma'((\Lambda-C_v)/\mu^4)=\sigma'(\Lambda/\mu^4)
$$

at fixed $\mathcal V$ and $\mathcal F$. For example, $\sigma(z)=e^z$ would require $\mathcal V_{\rm new}/\mathcal V=e^{-C_v/\mu^4}$ at fixed flux. Arbitrary continuous shifts with the same geometry demand constant $\sigma'$ over the shifted interval. Affine $\sigma$ instead fixes $\mathcal V$ directly by flux and sacrifices the generic freedom discussed by [Kaloper et al., footnote 4](https://arxiv.org/pdf/1505.01492#page=5). It is a restricted boundary choice. A spatially varying or phase-dependent energy change cannot in general be absorbed by a constant multiplier.

This disproves exact invariance under the **simultaneous** fixed-data conditions for the exponential example. It does not refute radiative insensitivity of other prescriptions that allow global data to respond. Infinite-volume limits, regulator independence, selection of $K$ and the residual curvature, and quantum stability remain unresolved. The compact examples in [32](32-compact-cdl-and-continuation.md) use ordinary Einstein gravity and do not impose these flux constraints.

## References

1. N. Kaloper and A. Padilla, “Sequestering the Standard Model Vacuum Energy,” *Phys. Rev. Lett.* **112**, 091304 (2014), [arXiv:1309.6562](https://arxiv.org/abs/1309.6562).
2. N. Kaloper and A. Padilla, “Vacuum Energy Sequestering: The Framework and Its Cosmological Consequences,” *Phys. Rev. D* **90**, 084023 (2014), [arXiv:1406.0711](https://arxiv.org/abs/1406.0711).
3. N. Kaloper, A. Padilla, D. Stefanyszyn and G. Zahariade, “A Manifestly Local Theory of Vacuum Energy Sequestering,” *Phys. Rev. Lett.* **116**, 051302 (2016), [arXiv:1505.01492](https://arxiv.org/abs/1505.01492).
4. G. Dvali, S. Hofmann and J. Khoury, “Degravitation of the Cosmological Constant and Graviton Width,” *Phys. Rev. D* **76**, 084006 (2007), [arXiv:hep-th/0703027](https://arxiv.org/abs/hep-th/0703027).
5. Existing GHRT derivations: `docs/06-vacuum-degravitation.md`, `docs/16-mathematical-audit-and-unification-architectures.md`, and `docs/15-research-roadmap.md`.
