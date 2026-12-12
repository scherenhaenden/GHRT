# 1. Single action: benchmark and sector assignment

**Status:** conditional benchmark for derivation; not a confirmed unique action or an observationally validated model.

## Conventions and action

We use $c=\hbar=1$, signature $(-,+,+,+)$, and reduced Planck mass $M_{\rm Pl}=(8\pi G)^{-1/2}$. $g_{\mu\nu}$ is the Einstein-frame metric; the entire Standard Model (SM), including the Higgs, sees the Jordan metric $\widetilde g_{\mu\nu}=A^2(\chi)g_{\mu\nu}$, where

$$A(\chi)=\exp\!\left(\frac{\chi^2}{2M^2}\right),\qquad M>0.$$

The reference action is

$$
\boxed{S=\int d^4x\sqrt{-g}\left[\frac{M_{\rm Pl}^2}{2}R-
\frac12(\partial\chi)^2_{\!L}-\frac12(\partial\varphi)^2_{\!L}
-U_{\rm DE}(\chi)-V_{\rm PT}(\varphi,\chi)\right]
+S_{\rm SM}[\widetilde g_{\mu\nu},\Psi_{\rm SM}]}
$$

Here $(\partial X)^2_{\!L}\equiv g^{\mu\nu}\partial_\mu X\partial_\nu X$, so the sign of each kinetic term is $-\frac12(\partial X)^2_{\!L}$ for the chosen signature. The transition benchmark is

$$
V_{\rm PT}=V_0\left[\frac{a_{\rm eff}(\chi)}2\left(\frac{\varphi}{F}\right)^2-
\frac14\left(\frac{\varphi}{F}\right)^4+\frac16\left(\frac{\varphi}{F}\right)^6\right],\qquad
a_{\rm eff}=a_{\rm high}-\kappa\frac{\chi^2}{\chi_c^2}.
$$

## Dimensional check and assignment

In mass units, $[\chi]=[\varphi]=[M]=[F]=[\chi_c]=[M_{\rm Pl}]=1$; $[U_{\rm DE}]=[V_0]=4$; $a_{\rm high}$, $\kappa$, $A$, and $a_{\rm eff}$ are dimensionless. Thus $[R]=2$ gives $[M_{\rm Pl}^2R]=4$, $[\partial X]=2$ makes the kinetic terms dimension four, and $\varphi/F$, $\chi/\chi_c$, and the exponent of $A$ are dimensionless. The Lagrangian density is homogeneously of mass dimension four. The coefficient of the $\varphi^6$ operator is $V_0/(6F^6)$, of dimension $-2$; this is an EFT whose cutoff and field range remain to be fixed.

The assignment avoids double counting directly: all matter, with its interactions, appears once in $S_{\rm SM}[\widetilde g,\Psi_{\rm SM}]$. The factor $\sqrt{-\widetilde g}=A^4\sqrt{-g}$ is included there. No additional $S_m$ with the same fields and no $\chi$–Higgs portal term are added on top of this universal SM action. Varying this single functional will induce the trace coupling.

Gravity and the two canonical scalars live in the Einstein frame. $\varphi$ does not couple directly to the SM; therefore this action does not derive a reheating channel. $U_{\rm DE}(\chi)$ remains generic because no unique function has been selected. The action is diffeomorphism-invariant and SM gauge-invariant; the transition potential is even in $\varphi$. The $\chi\to-\chi$ symmetry of the full setup holds only if $U_{\rm DE}$ is even.

## Omitted operators and scope

Additional portals, disformal couplings, and non-minimal couplings to curvature are omitted as part of this choice; the listed symmetries do not in general forbid all such operators. Curvature and SM loops may also require counterterms in a curved-spacetime EFT. The even form of $A$ does not establish naturalness or radiative protection of the $\chi$ mass. If operators are added, the action changes and the variation, trace source, and equivalence checks must be repeated.

The audit path is: inventory fields and frames once; check dimensions term by term; vary the Jordan metric with respect to $\chi$ to obtain its unique SM source; and state which allowed operators have been omitted. Open items remain: $U_{\rm DE}$, parameters, EFT cutoff and domain of validity, quantum corrections, initial conditions, reheating interaction, and comparison with observations. See [02 — variation and conservation](02-variation-conservation.md) and [03 — trace source](03-trace-source.md). This setup is related to [02 — mathematical framework](../02-mathematical-framework.md), [03 — Higgs sector](../03-higgs-vacuum-sector.md), [04 — trace coupling](../04-trace-coupling.md), and [16 — audit](../16-mathematical-audit-and-unification-architectures.md); the portals discussed there lie outside this benchmark.
