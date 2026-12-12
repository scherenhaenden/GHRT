# 28 — Candidate action, disformal exchange and stability

**[DERIVATION] [BENCHMARK]** The diagnostics in [unified_action.py](../models/unified_action.py) refer to specified sectors. A positive bare kinetic metric and a Lorentzian matter metric do not suffice to determine the characteristic speeds. Section 3 gives an explicit unstable example.

## 1. Which action is being varied?

In Einstein variables take $(-,+,+,+)$ and

$$
S=\int\sqrt{-g}\,d^4x\left[
\frac{M_{\rm Pl}^2}{2}R-\frac12(\partial\sigma)^2-\frac12(\partial\varphi)^2-
V(\sigma,\varphi)\right]+S_m[\widetilde g,\Psi],
\quad \widetilde g_{\mu\nu}=C(\sigma)g_{\mu\nu}+D\partial_\mu\sigma\partial_\nu\sigma .
$$

Here $C=A^2>0$, $A=\exp(\sigma/M_{\ast})$, $\alpha=1/M_{\ast}$, $D$ is constant with dimension mass$^{-4}$, and $V=U_{\rm DE}(\sigma)+E_{\ast}^4 W(\varphi/F;a_{\rm eff}(\sigma))$ uses the sextic of [25](25-eft-cutoff-and-radiative-stability-resolution.md). The Higgs occurs once inside $S_m$. This candidate leaves $U_{\rm DE}$ and $a_{\rm eff}$ free. It omits the independent Higgs portal required by [P3](01-postulates.md) and has no decay width or CP source. [32](32-compact-cdl-and-continuation.md) fixes a vacuum subproblem. Replacing the sextic by the heavy singlet gives a different action with a third propagating scalar, as tested in [33](33-heavy-singlet-dynamical-matching.md).

A Jordan gravitational function $\mathcal F=\xi\chi^2$ on the $\chi>0$ branch motivates $M_{\ast}=M_{\rm Pl}\sqrt{6+1/\xi}$, with $\sigma=-M_{\ast}\ln(\chi/\chi_0)$ and $\chi_0=M_{\rm Pl}/\sqrt\xi$. For a canonical **Jordan** pair $(\chi,\varphi)$ the conformal transformation instead gives

$$
K_{AB}^{E}=\frac{M_{\rm Pl}^2}{\xi\chi^2}\operatorname{diag}(1+6\xi,1).
$$

Both entries are positive for $\xi>0$. Canonicalizing $\chi$ alone leaves $K_{\varphi\varphi}=A^2$. The canonical Einstein switch used above would require a Jordan switch kinetic coefficient $\mathcal F/M_{\rm Pl}^2$ in the conformal case. The `kinetic_matrix_eigenvalues` function tests the Jordan-pair example. Its `no_ghost` flag describes only that bare sector with an admissible metric. A disformal interaction is an extra operator.

## 2. Source and Bianchi identity for constant $D$

Define $T^{\mu\nu}=2(\delta S_m/\delta g_{\mu\nu})/\sqrt{-g}$, $d=D/C$, and $Q=(\delta S_m/\delta\sigma)/\sqrt{-g}$. Varying both gradients in $\widetilde g$ and integrating by parts gives

$$
Q=\alpha T-\nabla_\mu(d\,T^{\mu\nu}\partial_\nu\sigma),\qquad
\Box\sigma=V_{,\sigma}-Q,\qquad
\Box\varphi=V_{,\varphi},\qquad
\nabla_\mu T^{\mu\nu}=Q\nabla^\nu\sigma.
$$

The last relation follows from matter diffeomorphism invariance on its equations of motion. In FLRW set $v=\dot\sigma$, $\Delta=1-dv^2$, and use Einstein-frame $\rho,p$. Thus $\dot\rho+3H(\rho+p)=-vQ$ and $\dot v+3Hv+V_{,\sigma}=Q$. Expanding $a^{-3}\partial_t(a^3 d\rho v)$ with $\dot d=-2\alpha d v$ and eliminating both derivatives gives

$$
(\Delta+d\rho)Q=\alpha(3p-\rho)+d\left[3Hv(\rho+p)+\rho(V_{,\sigma}+2\alpha v^2)\right].
$$

For $D=0$ this returns the trace coupling. For dust it agrees with [van de Bruck & Morrice, Eqs. (2.5)–(2.7)](https://arxiv.org/pdf/1501.03073#page=5) in cosmic time. A nonzero $D$ can source the clock even for $T=0$. A varying $D$ would add its own derivative terms.

An independent check follows from $\sqrt{-\widetilde g}/\sqrt{-g}=C^2\sqrt\Delta$ and $T^{\mu\nu}=C^3\sqrt\Delta\,\widetilde T^{\mu\nu}$. In the homogeneous rest frame,

$$
\rho=C^2\widetilde\rho/\sqrt\Delta,\quad p=C^2\sqrt\Delta\,\widetilde p,\quad
\dot{\widetilde\rho}=-3(H+\alpha v)(\widetilde\rho+\widetilde p).
$$

The dot uses Einstein time throughout. `disformal_flrw` obtains $\dot\rho$ by differentiating these relations, with $\dot\Delta=-2dv(\dot v-\alpha v^2)$. The resulting residual $\dot\rho+3H(\rho+p)+vQ$ tests the source independently. The older `bianchi_exchange_residual` is the conformal limit only.

## 3. Principal part with a canonical matter scalar

Replace the matter sector for this check by a Jordan scalar $\psi$ with canonical kinetic term and potential $U_m$. In a local Einstein orthonormal frame set $w=\dot\psi$. The matter Lagrangian per Einstein volume is

$$
-\frac{C\sqrt\Delta}{2}(\partial\psi)^2+
\frac{D}{2\sqrt\Delta}(\partial\sigma\cdot\partial\psi)^2-C^2\sqrt\Delta U_m,\qquad
\Delta=1+d(\partial\sigma)^2 .
$$

Expand to second order in field derivatives about a homogeneous point and complete squares. For $q=\delta\psi+(d v w/\Delta)\delta\sigma$, the highest-derivative terms are

$$
2\mathcal L_{\rm pr}^{(2)}=
\left(1+\frac{d\rho}{\Delta}\right)\delta\dot\sigma^2
-\left(1-\frac{dp}{\Delta}\right)|\nabla\delta\sigma|^2
+\frac{C}{\sqrt\Delta}\left[\dot q^2-\Delta|\nabla q|^2\right].
$$

The canonical switch adds a luminal principal part. Thus $c_q^2=\Delta$ and $c_\sigma^2=(\Delta-dp)/(\Delta+d\rho)$, consistent with [van de Bruck, Koivisto & Longden, Eqs. (3.3)–(3.5)](https://arxiv.org/pdf/1510.01650#page=11). Positivity requires $\Delta>0$, $\Delta+d\rho>0$ and $\Delta-dp>0$. At a zero coefficient, the regular high-frequency analysis breaks down.

In fixed units take $C=D=1$, $v=1/2$, $\rho=2$, $p=1$. Then $\Delta=3/4$, $K_\sigma=11/3$ and $G_\sigma=-1/3$, giving **$c_\sigma^2=-1/11$**. A canonical Jordan scalar realizes this point with $\widetilde\rho=\sqrt3$, $\widetilde p=2/\sqrt3$. This counterexample concerns the classical equations. At densities of order the disformal scale to the fourth power, omitted operators may also matter. The [tests](../tests/test_unified_action.py) independently calculate directional second derivatives of the local action. Standard Model perturbations, gravity constraints on finite wavelengths and radiative stability need their own checks.

## 4. Physical clocks, survival and the vacuum term

For homogeneous $\sigma$ one has $dt_J=A\sqrt\Delta\,dt$, $a_J=Aa$ and $H_J=(H+\alpha v)/(A\sqrt\Delta)$. A comoving rest phase is $-m_J\int A\sqrt\Delta\,dt$. This modifies the time conversion used in [21](21-compton-phase-clock-observables.md). Universal co-located ratios still cancel the common lapse. A point moving with Einstein-frame physical speed $v_p$ has $d\tau_J=A\sqrt{\Delta-v_p^2}\,dt$. A single conformal mass replacement cannot capture that dependence.

For a prescribed invariant event count, $\Gamma_J=\Gamma_E/(A^4\sqrt\Delta)$, hence $\Gamma_J/H_J^4=(\Gamma_E/H^4)\Delta^{3/2}/(1+\alpha v/H)^4$ where both rates of expansion are nonzero. A wall with physical speed $v_J$ has $dr/dt=v_J\sqrt\Delta/a$ in flat comoving space. Using that same trajectory and four-volume gives the same survival integral in either frame. Its actual dynamics need separate justification. For $D=0$ this reduces to [18](18-phase-survival.md).

A constant Jordan energy induces $A^4\sqrt\Delta\,V_J$ in the Einstein action. Even at $D=0$, a subtraction scale proportional to $A$ removes field dependence from the logarithm alone. The local curvature of $A^4 V_J$ equals $16 A^4 V_J/M_{\ast}^2$. The [radiative audit](25-eft-cutoff-and-radiative-stability-resolution.md) therefore keeps naturalness open for fixed Jordan masses. The scalar-tensor flux test in [20](20-degravitation-sequestering-analysis.md) specifies how a constant shift acts.

```bash
python3 -B models/unified_action.py
python3 -B -m unittest discover -s tests -p test_unified_action.py -v
```
