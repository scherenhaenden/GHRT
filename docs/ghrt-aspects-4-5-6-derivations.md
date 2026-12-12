# Mathematical work on GHRT aspects 4, 5, and 6

This note develops three conditional calculations from the research list. They are benchmarks under stated assumptions; none validates GHRT or supplies a fitted observational prediction. Conventions follow [`02-mathematical-framework.md`](02-mathematical-framework.md): natural units, signature $(-,+,+,+)$, reduced $M_{\rm Pl}$, Einstein metric $g_{\mu\nu}$ and Jordan metric $\widetilde g_{\mu\nu}=A^2(\chi)g_{\mu\nu}$.

## 4. Environmental potential: spherical symmetron threshold

Take the reference symmetron effective potential

$$
U_{\rm eff}=U_0+\frac12\left(\frac{\rho(r)}{M^2}-\mu^2\right)\chi^2+\frac{\lambda}{4}\chi^4,\qquad \lambda>0.
$$

For a static canonical field, the quadratic fluctuation operator about $\chi=0$ is $\mathcal L=-\nabla^2+\rho/M^2-\mu^2$. The symmetric state loses linear stability when the lowest eigenvalue crosses zero. Consider a spherical low-density cavity of radius $R$ and density $\rho_{\rm in}<\mu^2M^2$, surrounded by a uniform wall with $\rho_{\rm w}>\mu^2M^2$. Define $\mu_{\rm in}^2=\mu^2-\rho_{\rm in}/M^2$ and $m_{\rm w}^2=\rho_{\rm w}/M^2-\mu^2$.

At threshold, the nodeless radial mode solves $\mathcal L\psi=0$. The radial Laplacian is $\nabla^2\psi=\psi''+2\psi'/r$. Set $u=r\psi$; then $r\nabla^2\psi=u''$. Hence the interior equation is $u''+\mu_{\rm in}^2u=0$ and regularity at the origin ($u(0)=0$) selects $u_{\rm in}=C\sin(\mu_{\rm in}r)$. In the wall, $u''-m_{\rm w}^2u=0$ and decay at infinity selects $u_{\rm w}=D e^{-m_{\rm w}(r-R)}$. Dividing by $r$ gives $\psi_{\rm in}=C\sin(\mu_{\rm in}r)/r$ and $\psi_{\rm w}=D e^{-m_{\rm w}(r-R)}/r$.

There is no surface delta source, so $\psi$ and $\psi'$ are continuous at $R$. Their logarithmic derivatives are $\mu_{\rm in}\cot(\mu_{\rm in}R)-1/R$ inside and $-m_{\rm w}-1/R$ outside. Equating them cancels the shared $-1/R$ term and yields

$$
\mu_{\rm in}\cot(\mu_{\rm in}R_c)=-m_{\rm w}.
$$

The first nodeless root has $\pi/2<\mu_{\rm in}R_c<\pi$. As $m_{\rm w}/\mu_{\rm in}\to\infty$, $R_c\to\pi/\mu_{\rm in}$, the Dirichlet ground-state radius of a 3D ball. As $m_{\rm w}/\mu_{\rm in}\to0^+$, $R_c\to\pi/(2\mu_{\rm in})$; at exactly zero wall mass the exterior $1/r$ zero-energy mode is not square-integrable, so it is a marginal resonance. The limits check the matching equation. For a smooth profile, replace the step solution by the lowest eigenvalue of $-r^{-2}\partial_r(r^2\partial_r)+\rho(r)/M^2-\mu^2$ with regular center and decaying exterior; a negative Rayleigh quotient for any trial function proves instability. These are thresholds, not nonlinear broken-phase profiles or a calculation for GHRT-VPT. The nonlinear equation and realistic density profiles remain to be solved. See [Hinterbichler and Khoury (2010)](https://doi.org/10.1103/PhysRevLett.104.231301) and [Taddei, Catena, and Pietroni (2014)](https://doi.org/10.1103/PhysRevD.89.023523).

## 5. Fifth force: extended spherical source and charge

Use the polynomial symmetron potential above, which follows from the quadratic coupling expansion $A(\chi)=1+\chi^2/(2M^2)+O(\chi^4/M^4)$, and a uniform sphere of radius $R$. Here $\rho_{\rm in}$ and $\rho_{\rm out}$ denote the conserved densities $\rho_{\ast}$ used in the effective potential of [`02-mathematical-framework.md`](02-mathematical-framework.md); replacing them by Einstein-frame physical densities is only a leading-order approximation when $A\simeq1$. The coupling expansion requires $|\chi|/M\ll1$ across the profile. If that condition fails, retain the chosen exact $A(\chi)$ and recompute the effective potential and its minima. Require $\rho_{\rm in}/M^2>\mu^2$ and $\rho_{\rm out}<\mu^2M^2$. The exterior minimum and curvatures are

$$
\chi_b=\sqrt{\frac{\mu^2-\rho_{\rm out}/M^2}{\lambda}},\quad m_{\rm out}^2=2(\mu^2-\rho_{\rm out}/M^2),\quad m_{\rm in}^2=\rho_{\rm in}/M^2-\mu^2.
$$

The static radial field equation is $\chi''+2\chi'/r=(\rho/M^2-\mu^2)\chi+\lambda\chi^3$. For a quadratic matching benchmark, drop the cubic term near the symmetric interior minimum, which requires $\lambda\chi^2\ll m_{\rm in}^2$ in the interior, and linearize outside around $\chi_b$. The exterior expansion is controlled only where $|\chi-\chi_b|\ll\chi_b$. Regularity at $r=0$ and decay at infinity then give

$$
\chi_{\rm in}=\chi_R\frac{R}{r}\frac{\sinh(m_{\rm in}r)}{\sinh(m_{\rm in}R)},\qquad
\chi_{\rm out}=\chi_b+(\chi_R-\chi_b)\frac{R}{r}e^{-m_{\rm out}(r-R)}.
$$

At $R$, the logarithmic derivatives are $m_{\rm in}\coth(m_{\rm in}R)-1/R$ and $m_{\rm out}+1/R$ (the latter multiplies $\chi_b-\chi_R$). Matching $\chi'$ therefore gives

$$
\frac{\chi_R}{\chi_b}=\frac{1+m_{\rm out}R}{m_{\rm in}R\coth(m_{\rm in}R)+m_{\rm out}R}.
$$

This is the algebraic step that turns the two regular solutions into a source profile. For $x=m_{\rm in}R\ll1$, $x\coth x=1+x^2/3+\cdots$, so the surface field approaches the ambient value. This statement concerns the field value; it is not by itself a proof that the normalized charge is unity. For $x\gg1$, the linear-matching formula gives $\chi_R/\chi_b\simeq(1+y)/(x+y)$ with $y=m_{\rm out}R$, and the central field $\chi(0)=\chi_R x/\sinh x$ is exponentially suppressed. The surface field is strongly suppressed only when $x\gg1+y$. In that hierarchy, $|\chi_R-\chi_b|/\chi_b$ approaches one, so the exterior linearization fails at the surface. Treat the large-$x$ profile as a diagnostic ansatz there, not a controlled solution; the nonlinear radial boundary-value problem is required for a quantitative charge.

Define the exterior charge by $\chi-\chi_b=-q_{\rm eff}e^{-m_{\rm out}r}/(4\pi r)$. Reading the coefficient from the matched exterior profile gives

$$
q_{\rm eff}=4\pi R\chi_b\left(1-\frac{\chi_R}{\chi_b}\right)e^{m_{\rm out}R}.
$$

The unscreened point-source normalization is $q_0=\alpha_b M_{\rm body}$, where $\alpha_b=\chi_b/M^2$ and $M_{\rm body}=4\pi\rho_{\rm in}R^3/3$. Thus

$$
Q_{\rm eff}=\frac{q_{\rm eff}}{q_0}=\frac{3M^2}{\rho_{\rm in}R^2}e^{m_{\rm out}R}\left(1-\frac{\chi_R}{\chi_b}\right).
$$

The small-$x$ expansion of the same matching formula gives

$$
Q_{\rm eff}\simeq\frac{e^y}{1+y}\left(1-\frac{\mu^2M^2}{\rho_{\rm in}}\right),\qquad x\ll1.
$$

Thus, provided the interior linearization condition stated above also holds, a small surface excursion becomes a unit point-source charge only with the additional long-range condition $y=m_{\rm out}R\ll1$ and interior density well above the critical density, $\rho_{\rm in}\gg\mu^2M^2$. For the formally strong-screening limit $y\ll1$, $x\gg1$, and $\rho_{\rm in}/M^2\gg\mu^2$, the linear formula gives $Q_{\rm eff}\simeq3M^2/(\rho_{\rm in}R^2)\ll1$. This has the standard thin-shell scaling found in spherical symmetron analyses, but this linear matching does not control its coefficient in that limit. The nonlinear profile must establish the charge for a chosen GHRT coupling. [Davis et al. (2012)](https://doi.org/10.1088/0004-637X/748/1/61), [Taddei et al. (2014)](https://doi.org/10.1103/PhysRevD.89.023523).

For two bodies in the same linear exterior, write $q_i=Q_i\alpha_bm_i$. Their Yukawa potential is $V_\chi=-q_1q_2e^{-m_{\rm out}r}/(4\pi r)$. Differentiating gives a factor $(1+m_{\rm out}r)e^{-m_{\rm out}r}$; dividing the force by $F_N=Gm_1m_2/r^2$ yields

$$
\frac{F_\chi}{F_N}=2\beta_b^2Q_1Q_2(1+m_{\rm out}r)e^{-m_{\rm out}r},\qquad \beta_b=M_{\rm Pl}\alpha_b.
$$

This returns the point-source result for $Q_1=Q_2=1$. A specified experiment approaches GR when this product is sufficiently small or the scalar range is short compared with separation. Both source and test-body charges matter. The derivation assumes a sharp density step, static weak gravity, a perturbative quadratic matter coupling, and linearization near both minima wherever the matched solutions are used. The interior condition is $\lambda\chi^2\ll m_{\rm in}^2$; the exterior condition is $|\chi-\chi_b|\ll\chi_b$, which specifically fails at a strongly screened surface. A quantitative prediction then requires the nonlinear radial equation, realistic density profiles, and an experimental comparison. This benchmark supplies no exclusion and does not resolve the parameter tension in `docs/05-screening.md`.

## 6. Homogeneous background: evolution and acceleration

Assume a flat Einstein-frame FLRW metric, canonical homogeneous $\chi$, universally coupled dust, and separately conserved radiation of negligible trace. Write $\alpha=d\ln A/d\chi$. The dimensional equations are

$$
\ddot\chi+3H\dot\chi+U_{,\chi}=-\alpha\rho_E,\quad
\dot\rho_E+3H\rho_E=\alpha\dot\chi\rho_E,
$$

$$
3M_{\rm Pl}^2H^2=\rho_E+\rho_r+\frac12\dot\chi^2+U,\qquad
-2M_{\rm Pl}^2\dot H=\rho_E+\frac43\rho_r+\dot\chi^2.
$$

Multiplying the scalar equation by $\dot\chi$ shows that its energy balance contains $-\alpha\dot\chi\rho_E$, which cancels the positive exchange in the dust equation. This is the background conservation check; radiation obeys $\dot\rho_r+4H\rho_r=0$ in the zero-trace limit.

Assume $U(\chi)>0$ along the entire trajectory; this is required by $y=\sqrt U/(\sqrt3M_{\rm Pl}H)$ and $\lambda=-M_{\rm Pl}U_{,\chi}/U$. Let $N=\ln a_E$, $x=\dot\chi/(\sqrt6M_{\rm Pl}H)$, $y=\sqrt U/(\sqrt3M_{\rm Pl}H)$, $\Omega_m=\rho_E/(3M_{\rm Pl}^2H^2)$, $\Omega_r=\rho_r/(3M_{\rm Pl}^2H^2)$, $\lambda=-M_{\rm Pl}U_{,\chi}/U$, $\beta=M_{\rm Pl}\alpha$, and $h_N=d\ln H/dN$. The Friedmann constraint gives $x^2+y^2+\Omega_m+\Omega_r=1$; Raychaudhuri gives $h_N=-3x^2-3\Omega_m/2-2\Omega_r$. Differentiating the normalized variables and inserting the dimensional balances produces

$$
\begin{aligned}
x'&=-3x+\sqrt{3/2}\lambda y^2-\sqrt{3/2}\beta\Omega_m-xh_N,\\
y'&=y[-\sqrt{3/2}\lambda x-h_N],\\
\Omega_m'&=\Omega_m[-3+\sqrt6\beta x-2h_N],\\
\Omega_r'&=\Omega_r[-4-2h_N],\\
\chi'&=\sqrt6M_{\rm Pl}x.
\end{aligned}
$$

Prime means $d/dN$. The coupling term in $\Omega_m'$ follows directly from the dust exchange law. Accelerated Einstein-frame expansion requires $\ddot a_E/(a_EH^2)=1+h_N>0$, equivalently

$$
w_{\rm eff,E}=-1-\frac23h_N=-1+2x^2+\Omega_m+\frac43\Omega_r<-\frac13.
$$

This is a condition on the total background; $w_\chi<-1/3$ alone is insufficient if the scalar abundance is too small. For a varying conformal factor, matter measures $\widetilde a=Aa_E$ and $dt_J=A dt_E$. Therefore, with $a_{E,0}=1$, $s=d\ln A/dN=\sqrt6\beta x$, and $C=1+s$,

$$
1+z_J=\frac{A_0}{A(N)e^N},\qquad H_J=\frac{H_E}{A}C.
$$

These relations explain how to turn a numerical Einstein-frame trajectory into observable redshift and expansion; they also show why $z_J$ is not generally $e^{-N}-1$. The ordinary expanding Jordan branch requires $C>0$. A Jordan acceleration check can use $K_J=(h_N-s+C'/C)/C$, $q_J=-1-K_J$ and require $q_J<0$.

Initial values $\chi_i,x_i,\Omega_{m,i},\Omega_{r,i}$ must satisfy $y_i^2=1-x_i^2-\Omega_{m,i}-\Omega_{r,i}\ge0$. The exact reference limit $A=1$, $\chi'=0$, and $U=U_0>0$ recovers flat $\Lambda$CDM by construction. A rolling scalar with $\beta\to0$ is minimally coupled quintessence, not necessarily $\Lambda$CDM. No numerical integration or parameter fit is claimed here; choosing $U,A$, matter content, initial data, and then integrating are still required to obtain $H_J(z_J)$, $\chi(z_J)$, and the Einstein-frame quantity $w_{\rm eff,E}(z_J)$. Fifth-force, stability, and perturbation constraints remain open. Reference values in `docs/07-cosmology.md` are calibration inputs, not GHRT predictions.
