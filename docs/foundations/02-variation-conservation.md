# 2. Field variation and conservation

**Status:** conditional derivation for the action in [01](01-single-action.md). The conclusions are equations of that choice, not model validation.

## Scalar variation

With $T^{\rm SM}_{\mu\nu}=-(2/\sqrt{-g})\,\delta S_{\rm SM}/\delta g^{\mu\nu}$ and $T_{\rm SM}=g^{\mu\nu}T^{\rm SM}_{\mu\nu}$, varying $\chi$ at fixed $g_{\mu\nu}$ changes the matter metric by $\delta\widetilde g_{\mu\nu}=2\alpha\widetilde g_{\mu\nu}\delta\chi$, where $\alpha=d\ln A/d\chi=\chi/M^2$. Then

$$
\frac{1}{\sqrt{-g}}\frac{\delta S_{\rm SM}}{\delta\chi}=\alpha T_{\rm SM},\qquad
T_{\rm SM}=A^4\widetilde T^\mu{}_{\mu}.
$$

The factor $A^4$ comes from the four-dimensional volume element, so the trace is not frame-invariant. Varying the kinetic terms and integrating by parts, with vanishing variations on the boundary, the coefficients of $\delta\chi$ and $\delta\varphi$ must vanish pointwise:

$$
\boxed{\Box\chi=U_{{\rm DE},\chi}+V_{{\rm PT},\chi}-\alpha T_{\rm SM}},\qquad
\boxed{\Box\varphi=V_{{\rm PT},\varphi}}.
$$

Writing $x=\varphi/F$, the chosen potential gives $V_{,\varphi}=V_0(a_{\rm eff}x-x^3+x^5)/F$ and $V_{,\chi}=-V_0\kappa\chi x^2/\chi_c^2$. For dust, $T\simeq-\rho$ and the matter source in the $\chi$ equation is $+\alpha\rho$. No direct $\varphi$ source appears because there is no $\varphi$–SM operator.

## Metric variation and Bianchi check

Varying $g^{\mu\nu}$ gives

$$
M_{\rm Pl}^2G_{\mu\nu}=T^{\rm scal}_{\mu\nu}+T^{\rm SM}_{\mu\nu},
$$

$$
T^{\rm scal}_{\mu\nu}=\partial_\mu\chi\partial_\nu\chi+
\partial_\mu\varphi\partial_\nu\varphi-g_{\mu\nu}\left[
\tfrac12(\partial\chi)^2+\tfrac12(\partial\varphi)^2+U_{\rm DE}+V_{\rm PT}\right].
$$

To verify the signs, we take the divergence of the scalar stress-energy tensor. The identity for a canonical scalar is $\nabla_\mu T_X^{\mu\nu}=(\Box X-V_{,X})\nabla^\nu X$. Using both equations of motion yields

$$
\nabla_\mu T_{\rm scal}^{\mu\nu}=-\alpha T_{\rm SM}\nabla^\nu\chi.
$$

By the geometric Bianchi identity $\nabla_\mu G^{\mu\nu}=0$, the Einstein equation requires and satisfies

$$
\boxed{\nabla_\mu T_{\rm SM}^{\mu\nu}=+\alpha T_{\rm SM}\nabla^\nu\chi},\qquad
\nabla_\mu(T_{\rm scal}^{\mu\nu}+T_{\rm SM}^{\mu\nu})=0.
$$

The check is explicit: the loss/gain of the scalar sector is opposite to that of matter, so the total is conserved. In the Jordan frame, when the microscopic SM equations of motion are satisfied, $\widetilde\nabla_\mu\widetilde T^\mu{}_{\nu}=0$. Lower-index tensors obey $T^{\rm SM}_{\mu\nu}=A^2\widetilde T^{\rm SM}_{\mu\nu}$; for fluids, $\rho_E=A^4\widetilde\rho$ and $p_E=A^4\widetilde p$.

## Second check: FLRW balance and limits

In $ds^2=-dt^2+a^2d\mathbf x^2$, the time component of the exchange law becomes

$$
\dot\rho_E+3H(\rho_E+p_E)=-\alpha T_{\rm SM}\dot\chi
=\alpha(\rho_E-3p_E)\dot\chi.
$$

Multiplying the homogeneous scalar equations by $\dot\chi$ and $\dot\varphi$, respectively, gives the opposite balance

$$
\dot\rho_{\rm scal}+3H(\rho_{\rm scal}+p_{\rm scal})
=+\alpha T_{\rm SM}\dot\chi,
$$

which cancels the matter exchange. Ideal classical radiation ($T=0$) does not exchange energy conformally; anomalies, interactions, and mass thresholds can alter that trace. In the $\alpha=0$ limit, the sectors are separately conserved. This limit check and the Bianchi check verify signs without solving initial conditions or a cosmological trajectory.

The microscopic SM equations are the variational equations of its Jordan-frame action, not a single fluid equation. Open items remain: $U_{\rm DE}$, parameters, quantum treatment of the trace, reheating channel, and phenomenological adequacy. See [03 — trace source](03-trace-source.md), and the earlier outlines in [02](../02-mathematical-framework.md) and [16](../16-mathematical-audit-and-unification-architectures.md).
