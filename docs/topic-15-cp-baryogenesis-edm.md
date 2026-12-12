# Topic 15 — CP violation, baryogenesis and EDMs in GHRT

## Scope and status

This note develops two conditional EFT benchmarks: a derivative source coupled to the transition field, and a CP-odd top Yukawa operator. Neither has been selected for GHRT. No thermal solution, wall profile, transport calculation or baryon-asymmetry prediction is provided. For dynamical baryogenesis from an initially symmetric state under the usual CPT assumptions, the Sakharov conditions require baryon-number violation, C and CP violation, and departure from equilibrium. A time-dependent background requires a careful treatment of those assumptions.

The observed reference value is
$$
\eta_B\equiv\frac{n_B-n_{\bar B}}{n_\gamma}\simeq6.1\times10^{-10}.
$$
For a standard history after the last entropy-producing episode, $s=(2\pi^2/45)g_{\ast s}T^3$ and $s/n_\gamma\simeq7.04$, so $Y_B\equiv(n_B-n_{\bar B})/s\simeq\eta_B/7.04\simeq8.7\times10^{-11}$. Later reheating or decays require evolving baryon number and entropy explicitly. [Pitrou et al.](https://doi.org/10.1088/1475-7516/2020/03/010) obtain $(6.129\pm0.039)\times10^{-10}$ for their cited CMB+BBN+D analysis; [Planck 2018](https://arxiv.org/abs/1807.06209) reports the cosmological baryon density within its stated statistical framework.

## Benchmark A: transition field and sphaleron bias

Let $\varphi$ be a canonically normalized real field of mass dimension one, taken CP-odd in this benchmark. A gauge-invariant dimension-five operator is
$$
\mathcal L_{\rm CP}^{(A)}=\frac{\partial_\mu\varphi}{\Lambda_{B+L}}J_{B+L}^{\mu}
=-\frac{\varphi}{\Lambda_{B+L}}\partial_\mu J_{B+L}^{\mu}+\text{boundary term}.
$$
The second expression follows by integrating $\partial_\mu(\varphi J^\mu)=\partial_\mu\varphi J^\mu+\varphi\partial_\mu J^\mu$ by parts with suitable boundary conditions. The SM $B+L$ current has an electroweak anomaly. In an appropriate homogeneous-background description with active sphalerons, the source acts as a chemical bias of order $\mu_{B+L}=\dot\varphi/\Lambda_{B+L}$; its sign depends on conventions. Since $[\dot\varphi]=\mathrm{mass}^2$ and $[\Lambda]=\mathrm{mass}$, $[\mu]=\mathrm{mass}$. A wall source depends on its spacetime profile and velocity in the plasma. See [Cohen, Kaplan and Nelson (1991)](https://doi.org/10.1016/0370-2693(91)91711-4) and [Cohen and Kaplan (1987)](https://doi.org/10.1016/0370-2693(87)91197-4).

CP assignments matter: for CP-odd $\varphi$, the derivative operator can be CP-even, while a background selecting a sign of $\dot\varphi$ can break CP spontaneously. For CP-even $\varphi$, the coupling is explicitly CP-odd. The model must explain the background and whether domains of opposite sign cancel the global asymmetry.

The anomalous sector can alternatively be parameterized by
$$
\mathcal L_{\rm top}=\frac{c_W\varphi}{f_\varphi}\frac{g^2}{32\pi^2}W^a_{\mu\nu}\widetilde W^{a\mu\nu},\qquad
\widetilde W^{a\mu\nu}=\tfrac12\epsilon^{\mu\nu\rho\sigma}W^a_{\rho\sigma},\qquad [f_\varphi]=[\Lambda_{B+L}]=\mathrm{mass}.
$$
$W\widetilde W$ has dimension four. Matching the two terms requires the explicit anomaly normalization and generation count. If they represent the same anomaly, adding both as independent sources double counts it. Additional nonconserved currents and processes must be declared.

SM electroweak sphalerons violate $B+L$ but conserve $B-L$. If $B-L$ is exactly conserved, $\partial_\mu\varphi J_{B-L}^\mu$ is a total derivative after integration by parts; it cannot by itself generate $B-L$. A $B-L$ mechanism needs additional violation, such as a specified Majorana-neutrino sector. This limits the exploratory ansatz in `docs/16-mathematical-audit-and-unification-architectures.md`.

For small chemical potential, a relativistic species has $n_i-\bar n_i\simeq g_i\mu_iT^2/6$ for fermions and $g_i\mu_iT^2/3$ for bosons. The final baryon density requires the full chemical-potential network, fast reactions, sphaleron rates and freeze-out. Schematically,
$$
\dot n_B+3Hn_B=S_{\rm CP}(z,t)-\Gamma_{\rm wash}(T)n_B,\qquad
Y_B^{\rm final}=\left.\frac{n_B}{s}\right|_{\rm after\ last\ entropy\ production},
$$
where $n_B$ denotes net baryon number in this equation. The source must follow from the operator, bubble solution and transport; it is not universal. Conventional electroweak baryogenesis also requires conditions suppressing washout in the broken phase. Relevant inputs include $T_n$, $v(T)/T$, wall velocity $v_w$, wall width $L_w$, CP coefficient and particle content, none fixed in GHRT.

## Benchmark B: CP-odd top Yukawa operator

In a basis where the top Yukawa is real and positive, consider the gauge-invariant dimension-six operator
$$
\mathcal L\supset-y_t\bar Q_3\widetilde Ht_R-\frac{C_{tH}}{\Lambda^2}(H^\dagger H)\bar Q_3\widetilde Ht_R+\text{h.c.},\qquad \widetilde H=i\sigma_2H^*.
$$
$\operatorname{Im}C_{tH}$ is CP-odd in this basis. Rephasing moves phases between operators, so a complete model must specify other Yukawas and CP invariants. For $H=(0,h(z)/\sqrt2)^T$,
$$
m_t(z)=\frac{y_th(z)}{\sqrt2}+\frac{C_{tH}h^3(z)}{2\sqrt2\Lambda^2}.
$$
Write $m_t=a+b$, with $a=y_th/\sqrt2$ and $b=C_{tH}h^3/(2\sqrt2\Lambda^2)$. At first order in $1/\Lambda^2$,
$$
\operatorname{Im}(m_t^*m_t')=\operatorname{Im}(ab'+b^*a')
=\frac{y_t\operatorname{Im}C_{tH}}{2\Lambda^2}h^3h'+O(\Lambda^{-4}).
$$
Indeed, $ab'=3y_tC_{tH}h^3h'/(4\Lambda^2)$ and $b^*a'=y_tC_{tH}^*h^3h'/(4\Lambda^2)$, leaving the factor $1/2$. If $|C_{tH}|h^2/\Lambda^2\ll y_t$, then $|m_t|^2\simeq y_t^2h^2/2$ and
$$
\partial_z\arg m_t\simeq\frac{\operatorname{Im}C_{tH}}{y_t\Lambda^2}hh'.
$$
These are wall-dependent CP-odd quantities, not the transport source or $Y_B$. A thermal transport calculation is still required. [Balázs, White and Yue (2017)](https://arxiv.org/abs/1612.01270) illustrate the dependence of baryon asymmetry and EDMs on EFT operators and wall assumptions; their benchmark parameters are not GHRT predictions.

## EDMs as complementary observables

Normalize a fermion electric dipole interaction as
$$
\mathcal L_{\rm EDM}=-\frac{i}{2}d_f\bar f\sigma^{\mu\nu}\gamma^5fF_{\mu\nu}.
$$
$\operatorname{Im}C_{tH}$ can induce leptonic and hadronic EDMs through operator mixing and loops, including Barr–Zee diagrams. A $\varphi W\widetilde W$ operator alone does not determine $d_e$: its prediction depends on the mass, mixing, further couplings, EFT thresholds and Wilson-coefficient running.

The [PDG 2025 review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-conservation-laws.pdf) lists $|d_e|<4.1\times10^{-30}\,e\,\mathrm{cm}$ at 90% CL from HfF$^+$, $|d_n|<1.8\times10^{-26}\,e\,\mathrm{cm}$ at 90% CL and $|d_{^{199}\mathrm{Hg}}|<7.4\times10^{-30}\,e\,\mathrm{cm}$ at 95% CL. The HfF$^+$ result is from [Roussy et al. (2023)](https://doi.org/10.1126/science.adg4084). Mapping these observables to GHRT coefficients requires a specified theory and matching.

## Verification path and outstanding work

1. Specify the matter and transition action without double counting; declare CP parities, symmetries, anomalies and EFT cutoffs.
2. Select $V_{\rm eff}(H,\varphi,\chi;T)$ and calculate $T_n$, wall profiles, $L_w$, $v_w$, released energy and transfer to plasma.
3. Calculate transport and reaction/sphaleron rates before, during and after the transition, including washout and any $B-L$ violation.
4. Evolve net baryon number and entropy through all later entropy production; compare the final $\eta_B$ with BBN and $N_{\rm eff}$ constraints.
5. Match and run CP operators to EDM scales, calculate electron, neutron and relevant atomic observables, and compare the same point with collider data.
6. Scan parameters with transition and transport uncertainties. A benchmark reaching $\eta_B$ alone does not establish joint viability.

The results are a conditional parametrization and wall-profile derivation. GHRT has no calculated baryogenesis mechanism here; the thermal transition, transport and asymmetry survival remain open.
