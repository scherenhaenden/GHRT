# 06 — Vacuum Degravitation: Open Problem

Original hypothesis: strictly constant vacuum-energy contributions might be treated differently from varying gravitational sources. As a spatial-Fourier schema:

$$
G_{\rm eff}(k) \to 0 \text{ if } kL \to 0; \qquad G_{\rm eff}(k) \to G_N \text{ if } kL \gg 1.
$$

This schema does **not** by itself define a covariant, causal, stable theory compatible with perturbations; spatial $k = 0$ is not trivially equivalent to a local covariant operator. Indiscriminately eliminating all constant vacuum energy would also shut off de Sitter expansion and the energy required for an inflationary phase.

One must distinguish:
- absolute vacuum energy and renormalization;
- differences $\Delta V$ between minima with a possible dynamical effect;
- metastable states with approximate equation of state $p = -\rho$;
- a measured effective constant $\Lambda$;
- possible nonlocal filters and their boundary conditions.

Construction criteria: specify a full action or covariant equations of motion; verify Bianchi identities, stress-energy conservation, absence of ghosts, causality, recovery of GR where measured, and coherent cosmological behavior. GHRT-VPT **has not solved this problem**.

A distinct complementary question is whether expansion-dependent causal connectivity could add a time-varying *effective contribution* to cosmic acceleration (P8; see [the exploratory note](35-causal-connectivity-cosmological-expansion.md)). That possibility does not by itself suppress or cancel a constant vacuum-energy shift, so it is not a degravitation solution.

## Conservation check for a covariant filter

In a homogeneous FLRW background, the vacuum, nonrelativistic matter, and radiation all have spatial Fourier support at $\mathbf{k}=0$. A universal multiplier with $G_{\rm eff}(0)=0$ would therefore remove all three from the homogeneous gravitational source. Their densities can still have different time dependence.

A covariant starting point is a filter $\mathcal F(L^2\Box)$ acting on the source tensor, where $\Box=g^{\alpha\beta}\nabla_\alpha\nabla_\beta$. Metric compatibility gives $\Box(-\rho_{\rm vac} g_{\mu\nu})=0$ for any constant $\rho_{\rm vac}$. A filter that acts by $\mathcal F(0)$ on this kernel treats every such source alike. Setting $\mathcal F(0)=0$ also suppresses the source of a strictly constant inflationary plateau or an effective cosmological constant if it enters through the same filter.

### Counterexample on a matter dominated background

Consider the direct substitution $G_{\mu\nu}=8\pi G_N\,\mathcal F(L^2\Box)T_{\mu\nu}$ with separately conserved matter and the usual Einstein tensor on the left. The contracted Bianchi identity requires the filtered source to be divergence free. Covariance alone does not imply this. The following check uses the term proportional to $\Box T_{\mu\nu}$, which would occur in an expansion with $\mathcal F'(0)\ne0$.

Use the spatially flat FLRW metric $ds^2=-dt^2+b(t)^2\delta_{ij}dx^i dx^j$, with $H=\dot b/b$. For a homogeneous perfect fluid, write $T_{00}=\rho$ and $T_{ij}=p\,g_{ij}$. The connection coefficients $\Gamma^0{}_{ij}=H g_{ij}$ and $\Gamma^i{}_{0j}=H\delta^i{}_j$ give $\nabla_i T_{0j}=-H(\rho+p)g_{ij}$. Taking the second covariant derivative, the components of $S_{\mu\nu}=\Box T_{\mu\nu}$ are $S_{00}=\rho_S$, $S_{0i}=0$, and $S_{ij}=p_S g_{ij}$, with

$$
\rho_S=-\ddot\rho-3H\dot\rho+6H^2(\rho+p),\qquad
p_S=-\ddot p-3H\dot p+2H^2(\rho+p).
$$

Take the flat GR dust solution $b\propto t^{2/3}$, $p=0$, and $\rho\propto t^{-2}$ for $t>0$. It satisfies $\dot\rho+3H\rho=0$. Substitution gives

$$
\rho_S=\frac{2\rho}{3t^2},\qquad
p_S=\frac{8\rho}{9t^2},\qquad
\dot\rho_S+3H(\rho_S+p_S)=\frac{4\rho}{9t^3}\ne0.
$$

Thus $L^2\Box T_{\mu\nu}$ cannot by itself serve as a conserved source. This rules out treating the replacement of $\mathbf{k}$ by a covariant wave operator as a complete prescription. Any candidate that keeps the Einstein tensor on the left must supply a divergence free total effective source, including any compensating terms, and demonstrate that it preserves the matter and radiation eras.

For the filter motivation and the conservation issue in more complete proposals, see [Dvali, Hofmann, and Khoury (2007)](https://doi.org/10.1103/PhysRevD.76.084006) and [Patil (2009), section 2](https://arxiv.org/abs/0801.2151).

## Vacuum energy from a four-form at fixed flux

Consider the four-form of [Architecture 3](16-mathematical-audit-and-unification-architectures.md#architecture-3--covariant-4-form-gauge-field--quantized-vacuum-cascade), with kinetic term $-Z(\chi)F^2/(2\cdot4!)$ and $Z(\chi)>0$. In a region without membrane sources, the equation for the three-form potential $A_3$ is $\nabla_\mu(ZF^{\mu\nu\rho\sigma})=0$. In four Lorentzian dimensions write $F_{\mu\nu\rho\sigma}=f\,\epsilon_{\mu\nu\rho\sigma}$, where $\epsilon$ is the metric volume tensor. It follows that $q=Zf$ is constant in each connected source-free region. Here fixed flux means fixing this conserved dual displacement $q$, which is conjugate to $A_3$.

Since $F^2=-4!f^2$ in signature $(-,+,+,+)$, the original stress tensor and scalar equation give

$$
T^{(F)}_{\mu\nu}=-\frac{q^2}{2Z}g_{\mu\nu},\qquad
\Box\chi=U_{,\chi}+\frac{Z_{,\chi}}{2\cdot4!}F^2
=\partial_\chi\left(U+\frac{q^2}{2Z}\right)_{q}.
$$

Both variations are reproduced by a scalar potential $V_q(\chi)=\Lambda_{\rm bare}+U(\chi)+q^2/(2Z(\chi))$, where $\Lambda_{\rm bare}$ denotes a bare energy density. Substituting the flux solution into the bulk Lagrangian alone would give the opposite sign for the flux contribution to the potential. In the fixed-flux variational problem one adds the boundary Legendre term

$$
S_{\partial}=\frac{1}{3!}\int_{\partial\mathcal M} d\Sigma_\mu\, ZF^{\mu\nu\rho\sigma}A_{\nu\rho\sigma}.
$$

Its variation exchanges fixed $A_3$ for fixed conjugate flux, and in a source-free region it equals $\int d^4x\sqrt{-g}\,ZF^2/4!$ on shell by the flux equation and $F=dA_3$. This reverses the sign of the reduced Lagrangian term and gives the potential above. [Bousso and Polchinski (2000), section 2](https://arxiv.org/abs/hep-th/0004134)

At a constant-field vacuum $\chi_q$ on a specified flux branch, $V_{q,\chi}(\chi_q)=0$. A constant shift of $\Lambda_{\rm bare}$ at fixed $q$, $U$, and $Z$ leaves the stationary field value unchanged and gives

$$
\left.\frac{\partial V_q(\chi_q)}{\partial\Lambda_{\rm bare}}\right|_q=1,\qquad
R=\frac{4V_q(\chi_q)}{M_{\rm Pl}^2}
$$

in an Einstein vacuum with no other sources. The curvature therefore responds directly to a constant shift. A membrane can move the system to a different flux branch, while cancellation across shifts would require a rule selecting or adjusting the branch. The sequestering construction of [Kaloper et al. (2015)](https://arxiv.org/abs/1505.01492) instead includes auxiliary fields whose equations impose global constraints.
