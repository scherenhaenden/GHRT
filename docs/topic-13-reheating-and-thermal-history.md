# Topic 13 — Thermal history and reheating

## Scope and status

This note formulates a calculable energy budget and the system needed for a specific reheating architecture. GHRT has not selected a transition potential, nucleation rate or decay channel. Present dark-energy density cannot by itself supply a BBN-compatible hot phase in the benchmark below.

[Barbieri et al. (2025)](https://arxiv.org/abs/2501.01369) obtain $T_{\rm RH}>5.96\,\mathrm{MeV}$ at 95% confidence for their model classes, parameterization and datasets. This is not a universal bound on bubble geometries.

## 1. Definitions and local energy balance

Use natural units $c=\hbar=k_B=1$. Suppose a bubble continuation yields a homogeneous FRW region with scale factor $a(t)$ and $H=\dot a/a$. Separate the transition source $\varphi$ from the thermal electromagnetic bath:
$$
\dot\rho_\varphi+3H(\rho_\varphi+p_\varphi)=-Q,\qquad
\dot\rho_{\rm em}+3H(\rho_{\rm em}+p_{\rm em})=Q_{\rm em}.
$$
For relativistic radiation in equilibrium,
$$
p_{\rm em}=\rho_{\rm em}/3,\qquad
\rho_{\rm em}(T_\gamma)=\frac{\pi^2}{30}g_{\ast,\rm em}(T_\gamma)T_\gamma^4,\qquad
\dot\rho_{\rm em}+4H\rho_{\rm em}=Q_{\rm em}.
$$
Other species receive sources $Q_i$; local energy conservation requires $\sum_i Q_i=Q$, including any separately tracked wall or field energy. Friedmann uses the total gravitating density:
$$
H^2=\frac{\rho_{\rm tot}}{3M_{\rm Pl}^2}-\frac{k}{a^2},\qquad
\rho_{\rm tot}=\rho_\varphi+\rho_{\rm em}+\rho_\nu+\rho_\chi+\cdots.
$$
$M_{\rm Pl}$ is the reduced Planck mass and $k$ the spatial curvature. A CDL bubble does not by itself establish a homogeneous FRW interior or its initial conditions; the geometry must be derived before applying these equations to GHRT.

For an oscillating field decaying perturbatively, an illustrative benchmark is
$$
\dot\rho_\varphi+3H(1+w_\varphi)\rho_\varphi=-\Gamma_\varphi\rho_\varphi,\qquad
\dot\rho_R+4H\rho_R=\Gamma_\varphi\rho_\varphi.
$$
Here $\Gamma_\varphi$ is the decay width and $w_\varphi$ the effective equation of state. These equations are not derived from the current GHRT action. A first-order transition instead requires deriving $Q$ from walls, collisions, field excitations and particle couplings.

## 2. Temperature from an energy budget

If $\Delta\rho_{\rm src}$ supplies a relativistic equilibrium bath and $\xi$ is the net fraction in that bath at the specified time,
$$
\rho_R=\xi\Delta\rho_{\rm src}=\frac{\pi^2}{30}g_{\ast}(T)T^4,\qquad
T_{\rm budget}=\left[\frac{30\xi\Delta\rho_{\rm src}}{\pi^2g_{\ast}(T_{\rm budget})}\right]^{1/4}.
$$
This is an energy conversion, not a calculation of $\xi$, expansion work, bubble gravitational energy or thermalization. The dynamical solution must determine $\Delta\rho_{\rm src}$; it is not automatically the difference between potential values.

For a standard equilibrium bath near MeV temperatures, $g_{\ast}=10.75$ for photons, $e^\pm$ and three relativistic neutrino flavors. With $E_{\ast}=u_\Lambda^{1/4}=2.240365\,\mathrm{meV}$ and the 5.96 MeV reference,
$$
\frac{\rho_R(5.96\,\mathrm{MeV})}{u_\Lambda}=\frac{\pi^2}{30}(10.75)\left(\frac{5.96\,\mathrm{MeV}}{E_{\ast}}\right)^4=1.771318\times10^{38}.
$$
The repository benchmark has $\Delta U=0.002840086\,u_\Lambda$. Even with complete conversion and no expansion losses, the required source relative to this potential difference is
$$
\frac{\rho_R}{\Delta U}=\frac{1.771318\times10^{38}}{0.002840086}\simeq6.24\times10^{40}.
$$
For comparison, `docs/12-vpt-model-and-calculations.md` gives $28.866\,\mathrm K$ for ideal conversion of $u_\Lambda$ to a photon bath with $g_{\ast}=2$. That is a budget temperature, not reheating of the full Standard Model.

## 3. Meaning and calculation of $T_{\rm RH}$

During gradual transfer, maximum plasma temperature, temperature at the end of transfer, and a conventionally defined reheating temperature need not coincide. Barbieri et al. define $\Gamma_\varphi=3H(T_{\rm RH})$ and assume radiation domination from that point, yielding
$$
H(T_{\rm RH})=\sqrt{\frac{\pi^2g_{\ast}(T_{\rm RH})}{90}}\frac{T_{\rm RH}^2}{M_{\rm Pl}}.
$$
The 5.96 MeV bound can be applied only when the history and definition are comparable; it is not automatically $T_{\rm budget}$.

A GHRT calculation must jointly evolve the field or wall, continuity equations with $Q_i$, the derived interior geometry and Friedmann equation, and thermalization rates. In a decay benchmark $Q_i=B_i\Gamma_\varphi\rho_\varphi$, with branching fractions $\sum_iB_i=1$. For a wall, transfer fractions must follow from transition operators and collision kinetics. Inputs include the action, potentials, initial state and energy, interior boundary conditions, particle masses and couplings, transfer rates, electromagnetic/neutrino/hadronic branching fractions, and an operational $T_{\rm RH}$. Verify $\nabla_\mu T^{\mu\nu}_{\rm total}=0$.

## 4. Neutrinos and BBN

A photon temperature of a few MeV alone does not guarantee a standard history. Incomplete neutrino thermalization changes their momentum distributions and the weak neutron–proton conversion rates. Helium $Y_p$ and deuterium D/H depend on expansion, neutrino spectra, baryon density and injected products. An integrated $N_{\rm eff}$ alone does not capture all spectral effects.

In another benchmark, [Hasegawa et al.](https://arxiv.org/abs/1908.10189) study particles of 10 GeV–100 TeV and find $T_{\rm RH}\gtrsim1.8\,\mathrm{MeV}$ for 100% radiative decay and $T_{\rm RH}\gtrsim4$–$5\,\mathrm{MeV}$ for the 100% hadronic cases considered. The results depend on channel and mass; they are not a universal bound.

A quantitative comparison requires kinetic evolution of $f_{\nu_\alpha}(p,t)$ including relevant oscillations, $N_{\rm eff}$ and weak rates, a BBN network for $Y_p$ and D/H, and comparison with CMB and structure. Report the temperature convention, channels and branching fractions, priors, datasets, confidence level and nuclear uncertainties. Barbieri et al.'s bound does not automatically validate a bubble with different initial conditions or products.

## 5. Results and open questions

Under the stated benchmarks, neither present $u_\Lambda$ nor the GHRT-VPT $\Delta U$ supplies the reference radiation density: the respective ratios are $1.77\times10^{38}$ and $6.24\times10^{40}$ before inefficiency and dynamical losses. A high-energy parent, suitable nucleation and interior geometry, interior inflation, transfer to the SM, thermalization and compatibility with BBN/CMB remain unestablished. The two-field high-energy sector is a research architecture, not a computed solution.

Next fix the potential and transition couplings, solve the gravitational bounce and Lorentzian continuation, derive $Q_i$, integrate expansion and transfer, and use the output in neutrino and BBN calculations. Only then can reheating and hot-universe compatibility be evaluated as model predictions.

## 6. Reproduction path

1. Use natural units and $E_{\ast}=2.240365323\,\mathrm{meV}$; convert $5.96\,\mathrm{MeV}=5.96\times10^9\,\mathrm{meV}$.
2. Insert $g_{\ast}=10.75$ in $(\pi^2/30)g_{\ast}(T/E_{\ast})^4$ to obtain $1.771318\times10^{38}$.
3. Divide by $\Delta U/u_\Lambda=0.002840086$ to obtain $6.24\times10^{40}$. Inefficient conversion increases the required initial source; this is a budget, not a dynamical solution.
4. Distinguish $T_{\rm budget}$ from the $\Gamma_\varphi=3H$ convention and solve the time evolution before comparison.
5. Derive the $Q_i$ from an action, check $\sum_iQ_i=Q$ and covariant total conservation, and solve the interior geometry.
6. Evolve neutrino spectra, weak rates and the BBN network and compare $Y_p$, D/H, CMB and structure with specified data and uncertainties.

## Sources

- N. Barbieri et al., [Current constraints on cosmological scenarios with very low reheating temperatures](https://arxiv.org/abs/2501.01369): definition of $T_{\rm RH}$, neutrino kinetics, BBN and combined limit.
- T. Hasegawa et al., [MeV-scale reheating temperature and thermalization of oscillating neutrinos by radiative and hadronic decays of massive particles](https://arxiv.org/abs/1908.10189): decay-channel dependence, neutrino oscillations and self-interactions, and BBN.
- GHRT benchmark inputs: `docs/12-vpt-model-and-calculations.md` and `docs/16-mathematical-audit-and-unification-architectures.md`.
