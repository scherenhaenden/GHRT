# Coupled Dynamical Reheating, BBN $T_{\rm RH}$, and Baryogenesis/EDM Benchmarks

## 1. Scope and Status

This note documents the numerical implementation in [reheating_baryogenesis.py](../models/reheating_baryogenesis.py) for:

1. **Coupled dynamical reheating** in an expanding FRW interior, building on [Topic 13](topic-13-reheating-and-thermal-history.md).
2. **Present dark-energy vs. BBN deficit** ($T_{\rm RH} > 5.96\,\mathrm{MeV}$) and high-energy parent pocket benchmarks.
3. **Baryogenesis and EDM transport benchmarks** (Benchmark A sphaleron bias and Benchmark B CP-odd top Yukawa $C_{tH}/\Lambda^2$), building on [Topic 15](topic-15-cp-baryogenesis-edm.md).

These benchmarks quantify the dynamical temperature hierarchy, covariant energy conservation, and the tension between $\eta_B \simeq 6.13 \times 10^{-10}$ and the HfF$^+$ electron EDM bound $|d_e| < 4.1 \times 10^{-30}\,e\,\mathrm{cm}$.

---

## 2. Coupled Dynamical Reheating System

Following [Topic 13](topic-13-reheating-and-thermal-history.md), the perturbative decay of an oscillating transition field $\varphi$ with effective equation of state $w_\varphi$ and decay width $\Gamma_\varphi$ into a relativistic radiation bath $\rho_R$ satisfies:
$$
\dot\rho_\varphi + 3H(1 + w_\varphi)\rho_\varphi = -\Gamma_\varphi \rho_\varphi,
\qquad
\dot\rho_R + 4H\rho_R = +\Gamma_\varphi \rho_\varphi,
\qquad
H^2 = \frac{\rho_\varphi + \rho_R}{3 M_{\rm Pl}^2}.
$$
Defining dimensionless densities $y_\varphi = \rho_\varphi / \rho_{\rm init}$, $y_R = \rho_R / \rho_{\rm init}$, $h = H / H_{\rm init} = \sqrt{y_\varphi + y_R}$, and $\gamma = \Gamma_\varphi / H_{\rm init}$, the system is integrated via adaptive fourth-order Runge--Kutta (RK4) in e-folds $N = \ln(a / a_{\rm init})$:
$$
\frac{dy_\varphi}{dN} = -3(1 + w_\varphi)y_\varphi - \frac{\gamma}{h} y_\varphi,
\qquad
\frac{dy_R}{dN} = -4 y_R + \frac{\gamma}{h} y_\varphi,
\qquad
\frac{d\tau}{dN} = \frac{1}{h},
$$
where $\tau = H_{\rm init} t$. Local covariant energy conservation $\nabla_\mu T_{\rm total}^{\mu 0} = 0$ is verified at every step by tracking the integrated expansion work $W(N) = \int_0^N [3(1 + w_\varphi)y_\varphi + 4 y_R]\,dN'$ and checking $|y_\varphi(N) + y_R(N) + W(N) - 1| < 10^{-11}$.

### Temperature Conventions

During gradual transfer ($\Gamma_\varphi \ll H_{\rm init}$), three distinct temperatures appear:

- **$T_{\rm budget}$**: Ideal instantaneous conversion of $\xi\,\rho_{\rm init}$ without Hubble dilution,
  $$T_{\rm budget} = \left(\frac{30\,\xi\,\rho_{\rm init}}{\pi^2 g_\ast}\right)^{1/4}.$$
- **$T_{\max}$**: Maximum plasma temperature reached dynamically during gradual decay ($\propto (\Gamma_\varphi H_{\rm init} M_{\rm Pl}^2)^{1/4}$).
- **$T_{\rm RH}$**: Conventional radiation-domination temperature defined by $\Gamma_\varphi = 3 H(T_{\rm RH})$,
  $$T_{\rm RH} = \left(\frac{10 M_{\rm Pl}^2 \Gamma_\varphi^2}{\pi^2 g_\ast}\right)^{1/4},$$
  compared against the $95\%$ CL bound $T_{\rm RH} > 5.96\,\mathrm{MeV}$ from Barbieri et al. (2025). (For reference, `solve_coupled_reheating` also reports the $\Gamma_\varphi = H$ convention $T_{\rm RH}^{(H)} = 3^{1/2} T_{\rm RH}$ and the dynamical equality temperature $T_{\rm eq}$ where $\rho_R = \rho_\varphi$.)

For perturbative decay ($\Gamma_\varphi < H_{\rm init}$), the hierarchy $T_{\rm budget} > T_{\max} \ge T_{\rm RH}$ holds universally.

---

## 3. Present Dark-Energy Deficit vs. High-Energy Pocket

With $E_\ast = u_\Lambda^{1/4} = 2.240365323\,\mathrm{meV}$, $g_\ast = 10.75$, and $\Delta U / u_\Lambda = 0.002840086$:
$$
\frac{\rho_R(5.96\,\mathrm{MeV})}{u_\Lambda} = 1.771318 \times 10^{38},
\qquad
\frac{\rho_R(5.96\,\mathrm{MeV})}{\Delta U} = 6.236848 \times 10^{40} \simeq 6.24 \times 10^{40}.
$$
Present dark energy alone cannot supply a BBN-compatible hot phase. By contrast, a high-energy parent pocket (for example $V_{\rm parent}^{1/4} = 10^9\,\mathrm{GeV}$ with $\Gamma_\varphi = 10^{-20}\,\mathrm{GeV}$, or $V_{\rm parent}^{1/4} = 10\,\mathrm{TeV}$ with $\Gamma_\varphi = 10^{-21}\,\mathrm{GeV}$) dynamically achieves $T_{\rm RH} > 5.96\,\mathrm{MeV}$ and $T_{\rm eq} > 5.96\,\mathrm{MeV}$ with perturbative $\Gamma_\varphi / H_{\rm init} \ll 1$.

---

## 4. Baryogenesis and Barr--Zee EDM Benchmarks

In `evaluate_cp_baryogenesis_and_edm`, two conditional EFT benchmarks from [Topic 15](topic-15-cp-baryogenesis-edm.md) are evaluated against $\eta_B \simeq 6.13 \times 10^{-10}$ ($Y_B = \eta_B / 7.04 \simeq 8.71 \times 10^{-11}$) and $|d_e| < 4.1 \times 10^{-30}\,e\,\mathrm{cm}$:

1. **Benchmark A (derivative sphaleron bias)**: $\mathcal{L}_{\rm CP}^{(A)} = (\partial_\mu \varphi / \Lambda_{B+L}) J_{B+L}^\mu$ gives chemical bias $\mu_{B+L} = \dot\varphi / \Lambda_{B+L}$ and yield $Y_B \sim \kappa_{\rm sph} \mu_{B+L} T_{\rm RH}^2 / s$, evolved through the Boltzmann washout ODE $\dot n_B + 3 H n_B = S_{\rm CP} - \Gamma_{\rm wash} n_B$.
2. **Benchmark B (CP-odd top Yukawa)**: $\mathcal{L} \supset -(C_{tH}/\Lambda^2)(H^\dagger H)\bar Q_3 \widetilde H t_R + \mathrm{h.c.}$ induces a wall phase gradient
   $$\partial_z \arg m_t \simeq \frac{\operatorname{Im} C_{tH}}{y_t \Lambda^2} h h',$$
   and a two-loop Barr--Zee electron EDM proportional to $\tilde\kappa_t = \operatorname{Im} C_{tH}\, v^2 / (y_t \Lambda^2)$:
   $$|d_e^{\rm BZ}| = \frac{e\,\alpha_{\rm em} Q_t^2 N_c}{12\pi^3} \frac{m_e}{v^2} |\tilde\kappa_t|\, g\!\left(\frac{m_t^2}{m_h^2}\right).$$
   At $\Lambda = 1\,\mathrm{TeV}$ and $\operatorname{Im} C_{tH} = 1.0$, Benchmark B reaches $\eta_B \simeq 6.11 \times 10^{-10}$ under standard EWBG transport efficiency, but yields $|d_e^{\rm BZ}| \simeq 3.81 \times 10^{-28}\,e\,\mathrm{cm}$, exceeding the HfF$^+$ limit by nearly two orders of magnitude. Suppressing $\operatorname{Im} C_{tH}$ (or raising $\Lambda$) satisfies the EDM bound, requiring enhanced wall transport or a separate baryogenesis sector to remain jointly viable.

---

## 5. Reproduction

Run the CLI and unit tests from the repository root:

```bash
python3 -B models/reheating_baryogenesis.py
python3 -B -m unittest tests/test_reheating_baryogenesis.py -v
```
