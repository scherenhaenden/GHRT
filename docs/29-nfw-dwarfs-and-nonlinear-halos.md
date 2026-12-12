# 29 — NFW halos, scalar forces and scale-dependent growth

**[DERIVATION] [BENCHMARK]** Sections 1 and 2 compare illustrative shell prescriptions in [nfw_and_halos.py](../models/screening/nfw_and_halos.py). Section 3 solves the nonlinear boundary-value problem independently. Section 4 tests how much the inferred growth depends on the weighting and explains the connection to the smoothed variance.

## 1. NFW Halo Potential and Thin-Shell Screening Radius

For a virialized NFW dark-matter halo with virial mass $M_{200}$, concentration $c = R_{200}/r_s$, and scale radius $r_s$, the density profile and enclosed mass are

$$
\rho_{\rm NFW}(r) = \frac{\rho_s}{(r/r_s)(1 + r/r_s)^2}, \qquad
M(<r) = 4\pi \rho_s r_s^3 f_{\rm NFW}(r/r_s), \qquad
f_{\rm NFW}(x) = \ln(1 + x) - \frac{x}{1 + x}.
$$

For an NFW profile extended to infinity, the dimensionless Newtonian potential depth $|\Phi_N(r)|/c_{\rm light}^2$ (with $\Phi_N(\infty)=0$) is

$$
\Phi_{\rm NFW}(r) = \frac{4\pi G \rho_s r_s^2}{c_{\rm light}^2} \frac{\ln(1 + r/r_s)}{r/r_s} = \Phi_s \, g_{\rm NFW}(r/r_s), \qquad
\Phi_s = \frac{G M_{200}}{c_{\rm light}^2 R_{200}} \frac{c}{f_{\rm NFW}(c)},
$$

where $g_{\rm NFW}(x) = \ln(1 + x)/x$ decreases monotonically from $g_{\rm NFW}(0) = 1$ to $0$ as $x \to \infty$.

An illustrative potential threshold estimates where a halo transitions from its symmetry-restored ($\chi \approx 0$) core to the symmetry-broken ($\chi \approx \chi_b$) exterior at the screening radius $r_{\rm scr}$ defined by

$$
\Phi_{\rm NFW}(r_{\rm scr}) = \Phi_{\rm crit} \equiv \frac{1}{2}\left(\frac{M}{M_{\rm Pl}}\right)^2.
$$

If $\Phi_{\rm crit} \ge \Phi_s$, then $\Phi_{\rm NFW}(r) \le \Phi_{\rm crit}$ everywhere and the proxy labels the halo unscreened ($r_{\rm scr} = 0$, $Q_{\rm NFW} = 1$). Otherwise, the unscreened outer mass fraction within $R_{200}$ is

$$
Q_{\rm NFW} = 1 - \frac{M(<\min(r_{\rm scr}, R_{200}))}{M_{200}} = \max\!\left(0,\; 1 - \frac{f_{\rm NFW}(\min(r_{\rm scr}/r_s, c))}{f_{\rm NFW}(c)}\right).
$$

## 2. Milky Way vs. Dwarf Galaxies and Uniform-Sphere Contrast

Evaluating `nfw_screening_analysis()` in [nfw_and_halos.py](../models/screening/nfw_and_halos.py) with Planck 2018 reference cosmology ($H_0 = 67.4\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\Omega_m = 0.315$, $a_{\ast} = 0.25$) for:

- **Milky Way:** $M_{200} = 1.3\times 10^{12}\,M_\odot$, $c = 10$, $R_{200} = 220\,\mathrm{kpc}$ ($\Phi_{\rm vir} = 2.83\times 10^{-7}$, $\Phi_s = 1.90\times 10^{-6}$, $\Phi_{\rm NFW}(R_{200}) = 4.55\times 10^{-7}$);
- **Classical Dwarf:** $M_{200} = 10^9\,M_\odot$, $c = 15$, $R_{200} = 21.16\,\mathrm{kpc}$ ($\Phi_{\rm vir} = 2.26\times 10^{-9}$, $\Phi_s = 1.85\times 10^{-8}$, $\Phi_{\rm NFW}(R_{200}) = 3.42\times 10^{-9}$);
- **Ultra-Faint Dwarf (UFD):** $M_{200} = 10^7\,M_\odot$, $c = 20$, $R_{200} = 4.56\,\mathrm{kpc}$ ($\Phi_{\rm vir} = 1.05\times 10^{-10}$, $\Phi_s = 1.00\times 10^{-9}$, $\Phi_{\rm NFW}(R_{200}) = 1.53\times 10^{-10}$),

yields the following contrast against the uniform-sphere thin-shell estimate $Q_{\rm uni,TS} = \min(1, \Phi_{\rm crit}/\Phi_{\rm vir})$:

| Halo | $M/M_{\rm Pl}$ | $\Phi_{\rm crit}$ | $r_{\rm scr}\,[\mathrm{kpc}]$ | $r_{\rm scr}/R_{200}$ | $Q_{\rm NFW}$ | $Q_{\rm uni,TS}$ | Regime |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Milky Way | $1.0\times 10^{-5}$ | $5.00\times 10^{-11}$ | $1.10\times 10^7$ | $4.98\times 10^4$ | $0.0000$ | $0.0002$ | Core screened past $R_{200}$ |
| Milky Way | $1.0\times 10^{-4}$ | $5.00\times 10^{-9}$ | $6.70\times 10^4$ | $304.8$ | $0.0000$ | $0.0177$ | Core screened past $R_{200}$ |
| Milky Way | $1.4\times 10^{-4}$ | $9.80\times 10^{-9}$ | $3.09\times 10^4$ | $140.5$ | $0.0000$ | $0.0347$ | Core screened past $R_{200}$ |
| Milky Way | $3.0\times 10^{-4}$ | $4.50\times 10^{-8}$ | $5.05\times 10^3$ | $23.0$ | $0.0000$ | $0.1591$ | Core screened past $R_{200}$ |
| Classical Dwarf | $1.0\times 10^{-5}$ | $5.00\times 10^{-11}$ | $4.17\times 10^3$ | $197.0$ | $0.0000$ | $0.0221$ | Core screened past $R_{200}$ |
| Classical Dwarf | $5.0\times 10^{-5}$ | $1.25\times 10^{-9}$ | $86.1$ | $4.07$ | $0.0000$ | $0.5526$ | Core screened past $R_{200}$ |
| Classical Dwarf | $1.0\times 10^{-4}$ | $5.00\times 10^{-9}$ | $11.58$ | $0.547$ | $0.2758$ | $1.0000$ | Partially screened |
| Classical Dwarf | $1.4\times 10^{-4}$ | $9.80\times 10^{-9}$ | $3.08$ | $0.146$ | $0.7423$ | $1.0000$ | Partially screened |
| Classical Dwarf | $3.0\times 10^{-4}$ | $4.50\times 10^{-8}$ | $0.00$ | $0.000$ | $1.0000$ | $1.0000$ | Unscreened |
| Ultra-Faint Dwarf | $1.0\times 10^{-5}$ | $5.00\times 10^{-11}$ | $20.67$ | $4.54$ | $0.0000$ | $0.4762$ | Core screened past $R_{200}$ |
| Ultra-Faint Dwarf | $\ge 5.0\times 10^{-5}$ | $\ge 1.25\times 10^{-9}$ | $0.00$ | $0.000$ | $1.0000$ | $1.0000$ | Unscreened |

Interpretation within these two prescriptions only

1. **Cusp-induced partial screening in classical dwarfs:** At $M/M_{\rm Pl} = 10^{-4}$ and $1.4\times 10^{-4}$, a uniform sphere predicts $\Phi_{\rm vir} < \Phi_{\rm crit}$ ($Q_{\rm uni,TS} = 1$), whereas the NFW $1/r$ cusp deepens the central potential to $\Phi_s \approx 8.2\,\Phi_{\rm vir}$, screening the inner $55\%$ ($15\%$) of $R_{200}$ and leaving an unscreened outer envelope with $Q_{\rm NFW} = 0.28$ ($0.74$).
2. **Persistence of unscreened ultra-faint dwarfs:** For $M/M_{\rm Pl} \ge 5\times 10^{-5}$, even the NFW cusp of a $10^7\,M_\odot$ UFD has $\Phi_s = 1.00\times 10^{-9} < \Phi_{\rm crit}$, so the proxy gives unit charge for these inputs.
3. **Milky Way envelope:** Because $\Phi_{\rm NFW}(R_{200}) = 4.55\times 10^{-7} > \Phi_{\rm crit}$ across the entire $M/M_{\rm Pl} \le 3\times 10^{-4}$ range, the proxy assigns zero charge throughout $r \le R_{200}$.

## 3. Nonlinear boundary-value solution for the isolated halo

**[DERIVATION] [BENCHMARK]** [nfw_profile.py](../models/screening/nfw_profile.py) solves for the force directly. Specify an NFW excess in conserved auxiliary density inside $R=R_{200}$ and zero excess outside. The homogeneous exterior is at its static positive minimum. The untruncated Newtonian depth above is a different boundary assumption. The proxy $Q_{\rm NFW}$ counts mass, whereas $F_\chi/F_N$ is the local acceleration ratio for an unscreened test particle.

Write $x=r/R$, $t=\ln x$, $u=\chi/v$, $m=M/M_{\rm Pl}$, $b=(\beta_v m)^2$, $A=e^{bu^2/2}$ and $f(u)=u(u^2-1+a_{\ast}^3 A)$. Normalize the NFW shape to the enclosed excess mass and let $\Phi_{\rm vir}=GM_{200}/(Rc_{\rm light}^2)$. The spherical equation of [the uniform calculation](ghrt-aspects-4-5-6-derivations.md) becomes

$$
u_{tt}+u_t=k_R^2 x^2[f(u)-f(u_b)]
+\mathbf{1}_{x<1}\frac{J x}{(1+c x)^2}uA,\qquad
J=\frac{2\Phi_{\rm vir} c^2}{m^2 f_{\rm NFW}(c)},\quad
k_R^2=\left(\frac{R H_{\rm ref}}{c_{\rm light}}\right)^2\frac{3\Omega_m}{a_{\ast}^3 m^2}.
$$

Here $c$ is concentration. Integrating the excess coefficient over $0<x<1$ in the radial flux equation gives $2\Phi_{\rm vir}/m^2$, just as for a uniform sphere of equal mass. A cusp has $u_x(0^+)=J u(0) A(u(0))/2$ by matching $1/x$ terms. The solver imposes its leading small-$x$ expansion at $10^{-8}$, matches $u,u_t$ at $x=1$ and sets $u_t=-(1+m_b R x)(u-u_b)$ at $x_{\max}=\max(2.5,1+18/(m_b R))$, with $m_b R=k_R\sqrt{f'(u_b)}$.

For $x\ge1$ the force ratio is $b x u u_t/\Phi_{\rm vir}$. With the same cosmological parameters as above, $m=10^{-4}$ and $\beta_v=1$, the numerical solutions give

| Halo | $m_b R$ | $u(10^{-8})$ | $u(1)$ | $F_\chi/F_N$ at $R$ | At $2R$ |
|---|---:|---:|---:|---:|---:|
| Milky Way | 5.397 | below absolute tolerance | 0.53931 | 0.04534 | 0.001040 |
| Classical dwarf | 0.519 | 0.09024 | 0.84054 | 0.84080 | 0.77452 |
| Ultra-faint dwarf | 0.112 | 0.82570 | 0.97463 | 1.80790 | 1.79739 |

Increasing the initial mesh from 401 to 801 nodes, changing the inner radius to $10^{-9}$, extending the tail to 24 lengths and tightening tolerance from $10^{-7}$ to $10^{-9}$ changes the $2R$ ratios by less than $10^{-7}$ absolute. The [test](../tests/test_scientific_bounces.py) also integrates the interior source and compares the surface flux $x^2u_x$ independently. These results neglect host environments, disks, self-screening of tracers and time dependence. No galaxy has been fitted.

## 4. Per-mode growth and smoothing

The quasistatic response in [topic 7](topic7-linear-perturbations.md) is

$$
G_{\rm eff}/G_N=1+2\beta_b^2 Q^2 k^2/(k^2+a^2m_b^2).
$$

For $Q=1$ it increases monotonically with $k$ at fixed mass. The Compton wavenumber marks **half the asymptotic enhancement**. In the [halo diagnostic](../models/screening/nfw_and_halos.py) a single-scale prescription uses $M_h=(4\pi/3)\bar\rho_m(\pi/k)^3$ and $Q=\min(1,\Phi_{\rm crit}/\Phi_{\rm vir})$. The alternative uses a weighted mean of the shell proxies in section 1. It holds the resulting charge fixed across the growth history. The integration uses 160 equal log-mass bins from $10^7$ to $10^{15} M_\odot$ with relative weights

$$
w(M,k)=\nu e^{-\nu^2/2}(M/M_0)|u_{\rm NFW}(k|M)|^2,\quad
\nu=(M/M_0)^{0.22},\quad M_0=3\times10^{12} M_\odot .
$$

Here $u_{\rm NFW}$ is the mass-normalized spherical Fourier transform truncated at $R_{200}$. The assumed concentration is $10(M/10^{12}M_\odot)^{-0.1}$ clipped to $[3.5,25]$. The former additive weight floor has been removed. This is a sensitivity test. It does not derive $Q(k,a)$ from the nonlinear field solutions in section 3.

| $k$ in inverse Mpc | $Q_{\rm single}$ | $Q_{\rm weighted}$ | Linear $G_{\rm eff}/G_N$ | Linear $fD$ ratio | Single $fD$ ratio | Weighted $fD$ ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.0074 | 1.44e−6 | 1.0033 | 1.0162 | 1.0000 | 1.0000 |
| 5 | 0.1851 | 5.31e−6 | 1.0785 | 1.2762 | 1.0090 | 1.0000 |
| 10 | 0.7404 | 1.75e−5 | 1.2805 | 1.7073 | 1.3663 | 1.0000 |
| 24.5324 | 1.0000 | 1.12e−4 | 1.9844 | 2.5451 | 2.5451 | 1.0000 |
| 50 | 1.0000 | 5.86e−4 | 2.5868 | 2.9983 | 2.9983 | 1.0000 |

Ratios compare $f(k)D(k)$ to the same mode in the reference cosmology, with the same initial normalization. These numbers depend strongly on the prescription. They cannot establish agreement with a measured nonlinear $P(k)$ or $f\sigma_8$. Legacy `fs8_ratio` fields expose this per-mode diagnostic.

For scale-dependent growth at a **common Jordan epoch**, use $f=\partial\ln D/\partial\ln a_J$, initial dimensionless power $\mathcal P_i=k^3P_i/(2\pi^2)$ and $W_R=3(\sin z-z\cos z)/z^3$, $z=kR$. Then

$$
\sigma_R^2=\int d\ln k\,\mathcal P_i D^2 W_R^2,\quad
\frac{d\sigma_R}{d\ln a_J}=\frac{1}{\sigma_R}\int d\ln k\,\mathcal P_i D^2 f W_R^2 .
$$

[smoothed_growth](../models/perturbations/linear_growth.py) implements both integrals on a supplied grid. For scale-independent $f$ the second reduces to $f\sigma_R$. At $R=8h^{-1}$ Mpc a physical result requires a normalized input spectrum, converged integration tails and validated transfer functions. Interpreting a redshift-space survey requires its window and bias model as well.

```bash
python3 -B models/screening/nfw_and_halos.py
python3 -B -m models.screening.nfw_profile
python3 -B -m unittest discover -s tests -p test_scientific_bounces.py -v
```
