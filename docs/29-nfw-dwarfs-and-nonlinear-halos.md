# 29 — NFW Halos, Dwarf Galaxies, and Nonlinear Halo Screening in $P(k)$

**Status:** `[DERIVATION]` + `[BENCHMARK]` — extends the uniform-sphere screening diagnostics in [05-screening.md](05-screening.md) and the linear perturbation baseline in [topic7-linear-perturbations.md](topic7-linear-perturbations.md) to Navarro-Frenk-White (NFW) dark-matter halos and nonlinear halo-model structure growth, implemented in [nfw_and_halos.py](../models/screening/nfw_and_halos.py).

## 1. NFW Halo Potential and Thin-Shell Screening Radius

For a virialized NFW dark-matter halo with virial mass $M_{200}$, concentration $c = R_{200}/r_s$, and scale radius $r_s$, the density profile and enclosed mass are

$$
\rho_{\rm NFW}(r) = \frac{\rho_s}{(r/r_s)(1 + r/r_s)^2}, \qquad
M(<r) = 4\pi \rho_s r_s^3 f_{\rm NFW}(r/r_s), \qquad
f_{\rm NFW}(x) = \ln(1 + x) - \frac{x}{1 + x}.
$$

The exact dimensionless Newtonian gravitational potential depth $|\Phi_N(r)|/c^2$ (with $\Phi_N(\infty)=0$) is

$$
\Phi_{\rm NFW}(r) = \frac{4\pi G \rho_s r_s^2}{c^2} \frac{\ln(1 + r/r_s)}{r/r_s} = \Phi_s \, g_{\rm NFW}(r/r_s), \qquad
\Phi_s = \frac{G M_{200}}{c^2 R_{200}} \frac{c}{f_{\rm NFW}(c)},
$$

where $g_{\rm NFW}(x) = \ln(1 + x)/x$ decreases monotonically from $g_{\rm NFW}(0) = 1$ to $0$ as $x \to \infty$.

In the Khoury-Weltman / Hinterbichler symmetron thin-shell approximation, a halo transitions from its symmetry-restored ($\chi \approx 0$) core to the symmetry-broken ($\chi \approx \chi_b$) exterior at the screening radius $r_{\rm scr}$ defined by

$$
\Phi_{\rm NFW}(r_{\rm scr}) = \Phi_{\rm crit} \equiv \frac{1}{2}\left(\frac{M}{M_{\rm Pl}}\right)^2.
$$

If $\Phi_{\rm crit} \ge \Phi_s$, then $\Phi_{\rm NFW}(r) < \Phi_{\rm crit}$ everywhere and the halo is completely unscreened ($r_{\rm scr} = 0$, $Q_{\rm NFW} = 1$). Otherwise, the unscreened outer mass fraction within $R_{200}$ is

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

Key physical differences from the uniform-sphere idealization:

1. **Cusp-induced partial screening in classical dwarfs:** At $M/M_{\rm Pl} = 10^{-4}$ and $1.4\times 10^{-4}$, a uniform sphere predicts $\Phi_{\rm vir} < \Phi_{\rm crit}$ ($Q_{\rm uni,TS} = 1$), whereas the NFW $1/r$ cusp deepens the central potential to $\Phi_s \approx 8.2\,\Phi_{\rm vir}$, screening the inner $55\%$ ($15\%$) of $R_{200}$ and leaving an unscreened outer envelope with $Q_{\rm NFW} = 0.28$ ($0.74$).
2. **Persistence of unscreened ultra-faint dwarfs:** For $M/M_{\rm Pl} \ge 5\times 10^{-5}$, even the NFW cusp of a $10^7\,M_\odot$ UFD has $\Phi_s = 1.00\times 10^{-9} < \Phi_{\rm crit}$, so UFDs remain completely unscreened unless $M \lesssim 10^{-5} M_{\rm Pl}$.
3. **Milky Way envelope:** Because $\Phi_{\rm NFW}(R_{200}) = 4.55\times 10^{-7} > \Phi_{\rm crit}$ across the entire $M/M_{\rm Pl} \le 3\times 10^{-4}$ range, the Milky Way is screened throughout $r \le R_{200}$.

## 3. Nonlinear Halo-Model Suppression of $G_{\rm eff}(k)$ and $P(k)$

In linear perturbation theory ([topic7-linear-perturbations.md](topic7-linear-perturbations.md)), the quasi-static effective Newton constant is

$$
\frac{G_{\rm eff,lin}(k, a)}{G_N} = 1 + 2\beta_b^2(a)\,\frac{k^2}{k^2 + a^2 m_b^2(a)}.
$$

For $M/M_{\rm Pl} = 10^{-4}$ ($\beta_v = 1$, $a_{\ast} = 0.25$), the present-day comoving Compton scale is $a m_b(z=0) = 24.53\,\mathrm{Mpc}^{-1}$, where linear theory predicts $G_{\rm eff,lin}/G_N = 1.984$ and a $2.37\times$ enhancement in $f\sigma_8$ (with dynamical background roll; $2.55\times$ in the instantaneous quasi-static minimum).

In the nonlinear regime, virialized halos suppress the scalar fifth force via

$$
\frac{G_{\rm eff,NL}(k, a)}{G_N} = 1 + 2\beta_b^2(a)\,Q_{\rm eff,halo}^2(k)\,\frac{k^2}{k^2 + a^2 m_b^2(a)}.
$$

We compare two prescriptions in `nonlinear_halo_growth_factor()` ([nfw_and_halos.py](../models/screening/nfw_and_halos.py)):

1. **Single-scale virialized halo ($Q_{\rm 1sc}$):** Associating wavenumber $k$ with $M_h(k) = \frac{4\pi}{3}\bar\rho_m (\pi/k)^3$ and $Q_{\rm 1sc}(k) = \min(1, \Phi_{\rm crit}/\Phi_{\rm vir}(M_h))$ transitions at $k_{\rm unscreen} \approx 11.62\,\mathrm{Mpc}^{-1}$ for $M = 10^{-4} M_{\rm Pl}$. Scales $k \le 5\,\mathrm{Mpc}^{-1}$ are strongly screened ($G_{\rm eff,1sc}/G_N \le 1.003$), while isolated $3.5\times 10^8\,M_\odot$ halos at $k = 24.53\,\mathrm{Mpc}^{-1}$ would still have $\Phi_{\rm vir} = 1.12\times 10^{-9} < \Phi_{\rm crit}$.
2. **NFW halo-model mass-weighted charge ($Q_{\rm HM}$):** Weighting $Q_{\rm NFW}(M_h)$ by the halo mass function and $|u_{\rm NFW}(k|M_h)|^2$ across $M_h \in [10^7, 10^{15}]\,M_\odot$ accounts for the fact that nonlinear $P(k)$ at $k \sim 24.5\,\mathrm{Mpc}^{-1}$ is dominated by the inner NFW structure of massive halos ($10^{11}\text{--}10^{14}\,M_\odot$). At $k = 24.53\,\mathrm{Mpc}^{-1}$, this yields $Q_{\rm HM} = 1.5\times 10^{-3}$, suppressing $G_{\rm eff,NL}/G_N$ from $1.984$ down to $1.0000$ and $f\sigma_8/(f\sigma_8)_{\Lambda\mathrm{CDM}}$ from $2.55$ ($2.37$ dynamical) down to $1.0000$.

| $k\,[\mathrm{Mpc}^{-1}]$ | $M_h(k)\,[M_\odot]$ | $Q_{\rm 1sc}$ | $Q_{\rm HM}$ | $G_{\rm eff,lin}/G_N$ | $G_{\rm eff,1sc}/G_N$ | $G_{\rm eff,HM}/G_N$ | $(f\sigma_8)_{\rm lin}$ | $(f\sigma_8)_{\rm 1sc}$ | $(f\sigma_8)_{\rm HM}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $0.10$ | $5.16\times 10^{15}$ | $0.0001$ | $0.0000$ | $1.0000$ | $1.0000$ | $1.0000$ | $1.0002$ | $1.0000$ | $1.0000$ |
| $1.00$ | $5.16\times 10^{12}$ | $0.0074$ | $0.0000$ | $1.0033$ | $1.0000$ | $1.0000$ | $1.0162$ | $1.0000$ | $1.0000$ |
| $5.00$ | $4.13\times 10^{10}$ | $0.1851$ | $0.0001$ | $1.0785$ | $1.0027$ | $1.0000$ | $1.2762$ | $1.0090$ | $1.0000$ |
| $10.00$ | $5.16\times 10^9$ | $0.7404$ | $0.0002$ | $1.2805$ | $1.1538$ | $1.0000$ | $1.7073$ | $1.3663$ | $1.0000$ |
| $24.53$ | $3.49\times 10^8$ | $1.0000$ | $0.0015$ | $1.9844$ | $1.9844$ | $1.0000$ | $2.5451$ | $2.5451$ | $1.0000$ |
| $50.00$ | $4.13\times 10^7$ | $1.0000$ | $0.0073$ | $2.5868$ | $2.5868$ | $1.0001$ | $2.9983$ | $2.9983$ | $1.0001$ |

Thus, nonlinear halo screening resolves the apparent linear $2.37\times$ $f\sigma_8$ peak at $k \approx 24.5\,\mathrm{Mpc}^{-1}$ in $P(k)$, while leaving isolated ultra-faint dwarf galaxies ($M_{200} \sim 10^7\,M_\odot$) unscreened for $M \gtrsim 5\times 10^{-5} M_{\rm Pl}$ as the primary small-scale astrophysical discriminator.
