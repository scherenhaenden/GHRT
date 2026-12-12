# 30 — Coupled reheating, baryogenesis and the electron EDM

**[DERIVATION] [BENCHMARK]** [reheating_baryogenesis.py](../models/reheating_baryogenesis.py) tests three independent assumptions. There is no computed transfer from the open interior of [32](32-compact-cdl-and-continuation.md) to either CP source. The energy inequality in [32, section 5](32-compact-cdl-and-continuation.md) rules out radiation domination at those three points even with internal transfer into ordinary positive-energy fluids. The reheating model here starts in a separate flat FRW patch with a prescribed energy reservoir and constant width.

## 1. Expansion and decay

For $\rho_i=E_i^4$, $H_i^2=\rho_i/(3 M_{\rm Pl}^2)$, define $y_j=\rho_j/\rho_i$, $h=H/H_i=\sqrt{y_\varphi+y_R}$, $\gamma=\Gamma_\varphi/H_i$, $N=\ln(a/a_i)$ and $\tau=H_i t$. The two-fluid approximation of [topic 13](topic-13-reheating-and-thermal-history.md) gives

$$
y_\varphi'=-[3(1+w_\varphi)+\gamma/h]y_\varphi,\qquad
y_R'=-4y_R+\gamma y_\varphi/h,\qquad \tau'=1/h.
$$

All decay energy enters radiation. The parameter `xi_budget` only labels the comparison $T_{\rm budget}=[30\xi\rho_i/(\pi^2g_{\ast})]^{1/4}$. It does not introduce an invisible sector. The integrated identity $y_\varphi+y_R+\int[3(1+w_\varphi)y_\varphi+4y_R]dN=1$ checks bookkeeping. Since RK4 updates the work variable with the same stages, a small residual alone says little about accuracy.

**Independent solution.** At $w_\varphi=1/3$ and initial radiation fraction $r_i$, the total dilutes as $e^{-4N}$, $\tau=(e^{2N}-1)/2$ and $y_\varphi=(1-r_i)e^{-4N-\gamma\tau}$. For $r_i\le1/2$ the equality event is

$$
N_{\rm eq}=\frac12\ln\!\left[1+\frac{2}{\gamma}\ln(2(1-r_i))\right],
\quad T_{\rm eq}=\left(\frac{15\rho_i}{\pi^2g_{\ast}}\right)^{1/4}e^{-N_{\rm eq}} .
$$

The code resolves a crossing within a step by bisection. The [tests](../tests/test_reheating_baryogenesis.py) exercise three initial fractions and reject a claimed temperature pass when equality was never reached.

## 2. Temperature diagnostics

The peak follows the largest sampled $y_R$. The conventional radiation-dominated temperature for $\Gamma_\varphi=3H$ is $T_{\rm RH}=[10M_{\rm Pl}^2\Gamma_\varphi^2/(\pi^2 g_{\ast})]^{1/4}$. The $\Gamma_\varphi=H$ convention increases this by $\sqrt3$. The reference $T_{\rm RH}>5.96$ MeV is scenario-dependent, from [Barbieri et al.](https://arxiv.org/abs/2501.01369). `passes_bbn_t_rh` tests a temperature threshold for $\gamma<1$ with a resolved equality and a sufficient sampled peak. Neutrino distributions and nuclear abundances have not been computed.

For $w_\varphi=0$, $r_i=0$, $\xi=1$ and fixed $g_{\ast}=10.75$ throughout, the following are numerical checks. The fixed degree count is especially unrealistic at the peak.

| $E_i$ in GeV | $\Gamma_\varphi$ in GeV | $T_{\max}$ in GeV | $T_{\rm RH}$ in MeV | $T_{\rm eq}$ in MeV |
|---:|---:|---:|---:|---:|
| $10^9$ | $10^{-20}$ | 6378.3 | 86.461 | 95.913 |
| $10^4$ | $10^{-21}$ | 11.342 | 27.342 | 30.330 |

For the first row reducing the maximum step from 0.01 to 0.005 changes $T_{\rm eq}$ by $2.2\times10^{-6}$ MeV. The historical $a=0.180$ case still needs $\rho_R(5.96\,{\rm MeV})/u_\Lambda=1.771318\times10^{38}$, or $6.236848\times10^{40}$ times the available $\Delta U$. The high-scale rows assume an independent reservoir.

## 3. CP sources and an analytic exclusion within the assumed scaling

[Topic 15](topic-15-cp-baryogenesis-edm.md) defines the operators. Benchmark A assumes $Y_{\rm est}=\kappa_{\rm sph}\dot\varphi T^2/(\Lambda_{B+L}s)$. With a constant dimensionless source and washout $g=\Gamma_{\rm wash}/H$ for one unit of $Ht$, the exact solution for zero initial asymmetry is $Y=Y_{\rm est}(1-e^{-g})/g$, continuous at zero. This returns $\eta_B=7.04Y=6.22\times10^{-10}$ for the chosen inputs. The source and duration were supplied.

Benchmark B uses $h=v(1+\tanh(z/L_w))/2$. Maximizing $hh'$ gives $\tanh(z/L_w)=1/3$ and $\max hh'=8v^2/(27L_w)$. To leading order $\widetilde\kappa_t={\rm Im}(C_{tH})v^2/(y_t\Lambda^2)=2\Delta\theta_t$. Assume $\eta_B=10^{-6}\kappa_{\rm EWBG}\Delta\theta_t$ for this sensitivity exercise.

For a Standard Model electron Yukawa, keeping only the photon–Higgs term of [Brod, Haisch & Zupan, Eqs. (2.2)–(2.4)](https://arxiv.org/pdf/1310.1385#page=4), use

$$
g(z)=\frac{z}{2}\int_0^1\frac{\ln[x(1-x)/z]}{x(1-x)-z}dx,\qquad
\frac{|d_e|}{e}=\frac{\alpha_{\rm em} Q_t^2 N_c}{8\pi^3}
\frac{m_e}{v^2}|\widetilde\kappa_t|g(m_t^2/m_h^2).
$$

Their $f_1=2g$ gives 2.764 at their comparison masses. With the repository masses the coefficient is $d_0=9.357\times10^{-27}\,e\,{\rm cm}$ per unit $|\widetilde\kappa_t|$. The earlier $12\pi^3$ denominator understated the magnitude. For $\operatorname{Im}(C_{tH})=1$, $\Lambda=1$ TeV and $\kappa_{\rm EWBG}=0.02$, $\eta_B=6.11\times10^{-10}$ and $|d_e|=5.72\times10^{-28}\,e\,{\rm cm}$.

Eliminating the Wilson coefficient gives $|\eta_B|<10^{-6}|\kappa_{\rm EWBG}|d_{\rm lim}/(2d_0)$. With the [HfF$^+$ reference limit](https://doi.org/10.1126/science.adg4084) $d_{\rm lim}=4.1\times10^{-30}\,e\,{\rm cm}$, this is **$4.38\times10^{-12}$** at the chosen efficiency. Changing only the coefficient or cutoff cannot reach the target in this ansatz. Cancellations, other operators, running and a physical transport calculation could change that conclusion.

```bash
python3 -B models/reheating_baryogenesis.py
python3 -B -m unittest discover -s tests -p test_reheating_baryogenesis.py -v
```
