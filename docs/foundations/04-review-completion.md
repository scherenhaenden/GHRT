# 4. Resolution of review points

These derivations complete the benchmark of [01](01-single-action.md), [02](02-variation-conservation.md), and [03](03-trace-source.md) with explicit choices. They retain the $(-,+,+,+)$ signature and natural units. The chosen potential and plasma are calculable examples, with parameters still free.

## 1. Convention for vacuum energy

We write the renormalized SM vacuum energy in the Jordan frame as $v_J$, constant in Jordan-frame variables. We separate its action as

$$S_{\rm SM}=S_{\rm SM}^{\rm sub}-\int d^4x\sqrt{-\widetilde g}\,v_J.$$

The pressure of the subtracted sector is defined by $P_J^{\rm sub}(T_J)=P_J(T_J)-P_J(0)$, with $P_J(0)=-v_J$. Its thermal trace is $\Theta_J^{\rm sub}=T_J\partial_{T_J}P_J^{\rm sub}-4P_J^{\rm sub}$. The Einstein-frame action now contains the full potential

$$V_{\rm total}=U_{\rm DE}(\chi)+V_{\rm PT}(\chi,\varphi)+A^4(\chi)v_J.$$

The derivative of the last contribution is $4\alpha A^4v_J$. Equivalently, one may keep the vacuum inside $S_{\rm SM}$, whose vacuum trace is $T_E=-4A^4v_J$, and the source $-\alpha T_E$ again gives $4\alpha A^4v_J$. Both representations agree when the subtraction is applied once. A thermal table with $P(T)-P(0)$ must be accompanied by $v_J$ and by the Einstein-frame constant in $U_{\rm DE}$, both renormalized under a consistent convention. The experimental condition on the total vacuum energy remains a condition on its parameters. The thermal subtraction used here is that of [Laine and Meyer](https://arxiv.org/abs/1503.04935).

## 2. Joint stability of the potential

To make the benchmark concrete we take $V_0,F,\chi_c,\kappa,\lambda_\chi>0$ and

$$U_{\rm DE}=\Lambda_E+\frac{m_\chi^2}{2}\chi^2+\frac{\lambda_\chi}{4}\chi^4,\qquad m_\chi^2\in\mathbb R.$$

We write $z=(\varphi/F)^2\geq0$ and $a=a_{\rm high}-\kappa\chi^2/\chi_c^2$. At fixed $\chi$, the outer extrema satisfy $z^2-z+a=0$. For $|\chi|\to\infty$ the positive root satisfies $z\sim\sqrt\kappa|\chi|/\chi_c$. Substituting $a=z-z^2$ into $V_{\rm PT}/V_0=az/2-z^2/4+z^3/6$ gives $z^2/4-z^3/3$. Therefore,

$$\min_\varphi V_{\rm PT}\sim-\frac{V_0\kappa^{3/2}}{3\chi_c^3}|\chi|^3.$$

The positive term $\lambda_\chi\chi^4/4$ dominates that cubic, while for bounded $\chi$ the term $V_0\varphi^6/(6F^6)$ dominates as $|\varphi|\to\infty$. Thus the polynomial potential $U_{\rm DE}+V_{\rm PT}$ is coercive and bounded from below. This proof requires the specified signs and refers to the classical truncation. If $A^4v_J$ is included explicitly, the same global conclusion holds for $v_J\geq0$. For $v_J<0$, the negative exponential dominates at large $|\chi|$ and the polynomial choice is not globally stable. In an EFT with a finite cutoff, stability must be checked within its physical domain rather than automatically extrapolating the polynomial beyond it. The local minimum and its mass matrix depend on the parameters and on the ambient density.

## 3. Full equations in the Jordan frame

We define $g_{\mu\nu}=A^{-2}\widetilde g_{\mu\nu}$, keep the same scalar fields, and set $V=U_{\rm DE}+V_{\rm PT}$, with the SM vacuum inside $S_{\rm SM}$. After transforming the curvature and integrating the divergence term by parts, the action is

$$S=\int d^4x\sqrt{-\widetilde g}\left[\frac12\mathcal F\widetilde R-\frac12 K(\widetilde\partial\chi)^2-\frac12 L(\widetilde\partial\varphi)^2-W\right]+S_{\rm SM}[\widetilde g,\Psi],$$

$$\mathcal F=M_{\rm Pl}^2A^{-2},\quad K=A^{-2}(1-6M_{\rm Pl}^2\alpha^2),\quad L=A^{-2},\quad W=A^{-4}V.$$

Here $\alpha=d\ln A/d\chi$. The sign of $K$ alone does not determine the presence of a ghost, since $\chi$ mixes kinetically with the metric. The inverse transformation recovers the canonical Einstein-frame kinetic terms for $A>0$.

Varying the metric and both fields, with Jordan-frame derivatives and indices, gives

$$\begin{aligned}
\mathcal F\widetilde G_{\mu\nu}={}&\widetilde T^{\rm SM}_{\mu\nu}+K\left(\partial_\mu\chi\partial_\nu\chi-\tfrac12\widetilde g_{\mu\nu}(\widetilde\partial\chi)^2\right)\\
&+L\left(\partial_\mu\varphi\partial_\nu\varphi-\tfrac12\widetilde g_{\mu\nu}(\widetilde\partial\varphi)^2\right)-\widetilde g_{\mu\nu}W
+\widetilde\nabla_\mu\widetilde\nabla_\nu\mathcal F-\widetilde g_{\mu\nu}\widetilde\Box\mathcal F,\\
0={}&K\widetilde\Box\chi+\tfrac12K_{,\chi}(\widetilde\partial\chi)^2-\tfrac12L_{,\chi}(\widetilde\partial\varphi)^2+\tfrac12\mathcal F_{,\chi}\widetilde R-W_{,\chi},\\
0={}&\widetilde\nabla_\mu(L\widetilde\nabla^\mu\varphi)-W_{,\varphi},\qquad
\frac{\delta S_{\rm SM}}{\delta\Psi}=0,\qquad \widetilde\nabla_\mu\widetilde T^{\mu\nu}_{\rm SM}=0.
\end{aligned}$$

SM conservation follows from diffeomorphism invariance once its field equations are satisfied. To check equivalence, $\mathcal F_{,\chi}=-2\alpha\mathcal F$ and $W_{,\chi}=A^{-4}(V_{,\chi}-4\alpha V)$. Taking the trace of the metric equation allows eliminating $\widetilde R$ from the $\chi$ equation and recovers the source $-\alpha T_E$, with $T_E=A^4\widetilde T$. In the constant $A=1$ limit, $\mathcal F=M_{\rm Pl}^2$, $K=L=1$, and the canonical Einstein-frame equations are recovered. See the frame transformation in [Catena, Pietroni, and Scarabello](https://arxiv.org/abs/astro-ph/0604492).

## 4. Electron threshold and anomaly in a chosen plasma

We choose QED in equilibrium with photons and a Dirac fermion of Jordan-frame mass $m_e$, zero chemical potential, and subtracted vacuum pressure. This is a reference sector, not the full SM equation of state. At free order, with $y=m_e/T_J$ and degeneracy four,

$$\Theta_{J,e}^{(0)}=\frac{4m_e^2T_J^2}{2\pi^2}\int_0^\infty dx\,\frac{x^2}{\sqrt{x^2+y^2}}\frac{1}{e^{\sqrt{x^2+y^2}}+1}.$$

The free photon contributes zero trace. As $y\to0$, the integral approaches $\pi^2/12$, so $\Theta_{J,e}^{(0)}\to m_e^2T_J^2/6$. For $y\gg1$, the gas in chemical equilibrium is exponentially suppressed, $\Theta_{J,e}^{(0)}\simeq4m_e(m_eT_J/2\pi)^{3/2}e^{-m_e/T_J}$. The integral describes the $T_J\sim m_e$ threshold continuously.

To isolate an explicit interacting term, we also take the ultrarelativistic limit $T_J\gg m_e$, weak coupling, and one Dirac species. The two-loop QED pressure is

$$P_J/T_J^4=\frac{11\pi^2}{180}-\frac{5e^2(T_J)}{288}+O(e^3),\qquad \beta(e)=\frac{de}{d\ln T_J}=\frac{e^3}{12\pi^2}+O(e^5).$$

Using $\Theta_J=T_J^5d(P_J/T_J^4)/dT_J$ at fixed physical parameters, the leading anomaly contribution is

$$\Theta_{J,{\rm anom}}=-\frac{5e^4(T_J)}{1728\pi^2}T_J^4+O(e^5T_J^4).$$

The negative sign corresponds to QED with this $\Theta=\rho-3p$ convention and at the indicated order. The pressure used corresponds to the massless one-species QED gas studied by [Parwani and Corianò](https://arxiv.org/abs/hep-ph/9409269). The complete equation of state includes mass and interaction corrections as well as other species. The free massive term is valid across the threshold, whereas the anomaly term shown is asymptotic for $T_J\gg m_e$ and does not constitute a uniform formula near the threshold.

With this convention, the Einstein-frame source is $\alpha A^4(4v_J+\Theta_J^{\rm sub})$. In the ultrarelativistic window of the example, the approximation is obtained by summing the free-mass and anomaly contributions shown, with mixed and higher-order corrections still pending. A complete interacting pressure should replace this approximation and avoids double-counting its kinetic terms. The choice of $v_J$, the parameters, and a complete SM equation of state determines a concrete cosmological application.
