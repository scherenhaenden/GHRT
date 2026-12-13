# Granular Higgs Recoil Theory (GHRT)

> [!NOTE]
> **Epistemic Status:** GHRT is an **exploratory, unvalidated physics research program**. Nothing in this repository constitutes a confirmed physical theory, a peer-reviewed result, or an engineering blueprint. All equations, toy benchmarks, and open tensions are documented transparently so failures are discovered early.

**[Project review and evidence by gate](docs/31-project-review.md)** · 2026-12-12

The [compact two-field solutions](docs/32-compact-cdl-and-continuation.md) give three classical examples with positive parent energy. A global bound excludes radiation domination in all three if the same potential and energy budget are retained. The [heavy-singlet comparison](docs/33-heavy-singlet-dynamical-matching.md) shows that a small static potential error can coexist with a large shift in the tunnelling exponent. These are separate models. No single action has passed all of the physical tests.

**Granular Higgs Recoil Theory (GHRT)** investigates whether the physical vacuum can be modeled as a dynamical scalar-tensor degree of freedom $\chi$ that responds to the trace of the matter stress-energy tensor $T = T^\mu{}_\mu$, connects to the Higgs sector, and admits environmental screening, vacuum-energy mechanisms, and an explicitly speculative extension called **GHRT-VPT** (Vacuum Phase Transitions).

---

## Program Architecture

```mermaid
flowchart TD
    Core["Minimal Scalar-Tensor Core<br/>S_core: Einstein g_μν + Jordan A²(χ)g_μν"] --> Found["Foundations (01–04)<br/>Action, Conservation, Trace"]
    Core --> Trace["Trace Coupling & Perturbations<br/>□χ = U_,χ - α T_E, Linear Growth"]
    Core --> Screen["Environmental Screening<br/>Symmetron Sphere & Background"]
    Core --> Higgs["Higgs Sector & CP<br/>Portal, Reheating, Baryogenesis"]
    Core --> Degrav["Vacuum Degravitation<br/>4-Form Flux & Sequestering"]
    Core --> VPT["GHRT-VPT Extension<br/>6th-Order Potential, CDL & Survival"]
    Found --> Gates["Falsification Gates (G1–G7)<br/>Clocks, Fitting & Architectures"]
    Trace --> Gates
    Screen --> Gates
    Higgs --> Gates
    Degrav --> Gates
    VPT --> Gates
    Gates --> Bench["Solvers & Benchmarks<br/>models/ & research/"]
```

## Interactive field explorer

Download the [field-widget folder](field-widget/) and open index.html locally. The rotatable 3D laboratory restores six GHRT experiments and adds Gaussian matter sources, a prescribed gravitational wave and a schematic gluon flux tube. The original 2D map remains available. See [controls, equations and limitations](field-widget/README.md).

---

## 1. The Central Idea & Mathematical Core

GHRT introduces a hypothetical canonical scalar field $\chi$, distinct from the observed $125\text{ GeV}$ Higgs excitation $h$. Matter couples universally (at the baseline level) to the Jordan-frame metric

$$
\widetilde g_{\mu\nu} = A^2(\chi)\,g_{\mu\nu},
$$

while gravity is formulated in the Einstein frame with signature $(-,+,+,+)$ and reduced Planck mass $M_{\rm Pl} = (8\pi G)^{-1/2}$:

$$
S_{\rm core} = \int d^4x\,\sqrt{-g}\left[\frac{M_{\rm Pl}^2}{2}R - \frac{1}{2}(\partial\chi)^2 - U(\chi)\right] + S_m\left[A^2(\chi)g_{\mu\nu},\psi\right].
$$

Varying with respect to $\chi$ gives the Einstein-frame scalar equation

$$
\Box\chi = U_{,\chi}(\chi) - \alpha(\chi)T_E, \qquad \alpha(\chi) \equiv \frac{d\ln A}{d\chi}, \qquad \beta(\chi) \equiv M_{\rm Pl}\,\alpha(\chi).
$$

For a perfect fluid, $T_E = -\rho_E + 3p_E$:
- **Nonrelativistic dust ($p_E \approx 0$):** $T_E = -\rho_E$, yielding an effective potential $U_{\rm eff}(\chi;\rho_{\ast}) = U(\chi) + \rho_{\ast}[A(\chi) - 1]$ at fixed conserved auxiliary density $\rho_{\ast} = \rho_E/A = A^3\widetilde\rho$.
- **Ideal radiation ($p_E = \rho_E/3$):** classical trace vanishes ($T_E = 0$), though quantum trace anomalies and Standard Model mass-threshold kicks $\Sigma(T)$ remain nonzero.
- **Relativistic massive gas:** $|T_E|/\rho_E = \gamma^{-2}$ for an isotropic monoenergetic population.

This provides a covariant restatement of GHRT's original “Slip-Stream” intuition without introducing a preferred rest frame or a literal vacuum lattice. It does **not** by itself imply drag, friction, energy loss, or a new interaction cross-section.

---

## 2. The GHRT-VPT Extension & Benchmark Audit

To study first-order vacuum transitions rather than continuous symmetron symmetry breaking, the exploratory **GHRT-VPT** extension introduces a sixth-order effective potential ($y = \chi/f$):

$$
U_{\rm eff}(y;\rho_{\ast}) = U_0 + E_{\ast}^4\left[a(\rho_{\ast})\frac{y^2}{2} - \frac{y^4}{4} + \frac{y^6}{6}\right], \qquad a(\rho_{\ast}) = a_0 + \frac{\rho_{\ast} f^2}{M^2 E_{\ast}^4},
$$

and a two-field generalization $(\chi,\varphi)$ separating the cosmological sensor $\chi$ from a high-energy transition field $\varphi$ (see [docs/12-vpt-model-and-calculations.md](docs/12-vpt-model-and-calculations.md) and [docs/16-mathematical-audit-and-unification-architectures.md](docs/16-mathematical-audit-and-unification-architectures.md)).

### Benchmark calculations and open tensions

The algebraic benchmark and flat-space rate comparison can be reproduced with [models/vpt_benchmark.py](models/vpt_benchmark.py) and [models/vpt_nucleation.py](models/vpt_nucleation.py).

| Metric / Tension | Value (Toy Benchmark at $a=0.180$) | Scientific Implication |
| :--- | :--- | :--- |
| Dark-energy reference scale $E_{\ast}$ | $2.240365\text{ meV}$ | Calibrated to Planck 2018 $\Lambda$CDM ($H_0 = 67.4\text{ km/s/Mpc}$, $\Omega_\Lambda = 0.685$); **not** a GHRT prediction |
| Degenerate wall tension $\sigma_{\rm deg}$ | $\frac{9}{64\sqrt{3}}\,f E_{\ast}^2 \approx 0.08119\,f E_{\ast}^2$ | Exact analytical integral at $a = 3/16$ |
| Bounce action coefficient $B/(f/E_{\ast})^4$ | $252724.004$ (thin wall), $294129.160$ (numerical flat $O(4)$) | The numerical coefficient is $16.38\%$ larger. At the original $f=0.410822\,\mathrm{meV}$ and assumed prefactor $E_{\ast}^4$, the numerical rate is $\varepsilon=4.65747\times10^{-24}$. The target $\varepsilon=10^{-3}$ gives $f=0.395531\,\mathrm{meV}$. |
| Mass hierarchy $m_\chi / (\hbar H_\infty)$ | $4.36 \times 10^{30}$ | Single field cannot simultaneously slow-roll on Hubble scales and nucleate at $\text{meV}$ scales |
| Sextic suppression scale | The original $a=0.180$ case gives $\Lambda_6=0.0338$ meV and $\lambda_4\simeq884$. At $a=0.020$, $\Lambda_6=17.40$ meV and $\lambda_4=0.215$. | The [static diagnostic](docs/25-eft-cutoff-and-radiative-stability-resolution.md) fails at $0.180$ and is marginal at $0.080$. Even at $0.020$ the matched singlet changes $B$ by $34.23$ at fixed parameters. |
| Fifth-force coupling $\beta$ ($\Delta a = 0.01$) | $1.13 \times 10^{29}$ (at $M = 2.79\text{ meV}$) | Severe fifth-force tension unless heavily screened; at $M = M_{\rm Pl}$, $\Delta a \approx 1.31 \times 10^{-62}$ |
| Reheating energy deficit vs. BBN | $u_{\rm rad}(5.96\text{ MeV}) / u_\Lambda \approx 1.77 \times 10^{38}$ | Present dark energy ($T_{\Delta U} \approx 6.66\text{ K}$) cannot power a hot Big Bang; requires a high-energy sector |
| Worldline survival at $10^{14}\,\mathrm{yr}$ | $P=4.21608\times10^{-11}$ at the target rate. $1-P=1.11265\times10^{-19}$ with the original $f$ and the numerical action. | Both use the constant-$H_\infty$ de Sitter calculation with walls at speed $c$. The volume criterion concerns expected false-vacuum volume. |

---

## 3. Structural Corrections & Unification Architectures

An independent audit ([docs/16-mathematical-audit-and-unification-architectures.md](docs/16-mathematical-audit-and-unification-architectures.md)) identified six structural corrections (`S1`–`S6`) needed in the baseline postulates and proposed four symmetry-driven coupling architectures:

1. **Scale-invariant Higgs–dilaton.** Test which masses scale with the dilaton and whether the physical scalar charge survives. A PPN precision cut alone leaves the mass problem open.
2. **Two-scalar clock and switch.** Separate the cosmological sensor $\chi$ from a transition field $\varphi$. The second scale is an input. Cross-loop stability, environmental triggering, energy transfer and a viable hot history require a common model.
3. **Covariant 4-Form Flux & Vacuum Cascade:** A fixed flux contributes $q^2/[2Z(\chi)]$ to the vacuum energy. Suppressing arbitrary vacuum-energy shifts requires an additional mechanism.
4. **Derivative / Axial CP & Disformal Metric Couplings:** Explores derivative CP operators and matter propagation on a disformal metric, whose signature and causal cone depend on the scalar background.

---

## 4. Repository Map

### Core Theory & Formalism
- [docs/00-concept.md](docs/00-concept.md) — Conceptual motivation, provenance of ideas, and epistemic discipline.
- [docs/01-postulates.md](docs/01-postulates.md) — Candidate postulates `P1`–`P8` and their evidential status.
- [docs/02-mathematical-framework.md](docs/02-mathematical-framework.md) — Einstein/Jordan frames, scalar-tensor action, FLRW equations, and $O(4)$ Coleman–De Luccia system.
- [docs/03-higgs-vacuum-sector.md](docs/03-higgs-vacuum-sector.md) — Higgs portals, dimensional analysis, CP violation, and radiative stability.
- [docs/04-trace-coupling.md](docs/04-trace-coupling.md) — Conformal coupling to $T^\mu{}_\mu$ and relativistic/dust regimes.
- [docs/05-screening.md](docs/05-screening.md) — Symmetron screening benchmark and fifth-force constraints.
- [docs/06-vacuum-degravitation.md](docs/06-vacuum-degravitation.md) — The unsolved constant-vacuum degravitation problem.
- [docs/07-cosmology.md](docs/07-cosmology.md) — Cosmic acceleration, the complementary P8 hypothesis, false-vacuum volume growth, and daughter regions.
- [docs/08-time-compton-phase.md](docs/08-time-compton-phase.md) — Proper time, Compton frequency, and phase modulation.
- [docs/09-observational-constraints.md](docs/09-observational-constraints.md) — Cosmological, gravitational, particle-physics, and reheating constraints.
- [docs/10-falsification-tests.md](docs/10-falsification-tests.md) — Logic gates `G1`–`G7` and model rejection criteria.
- [docs/foundations/README.md](docs/foundations/README.md) — Foundational derivations index: [01-single-action.md](docs/foundations/01-single-action.md), [02-variation-conservation.md](docs/foundations/02-variation-conservation.md), [03-trace-source.md](docs/foundations/03-trace-source.md), and [04-review-completion.md](docs/foundations/04-review-completion.md).
- [docs/ghrt-aspects-4-5-6-derivations.md](docs/ghrt-aspects-4-5-6-derivations.md) — Conditional derivations for spherical symmetron thresholds, screened-body scalar charge and force, and homogeneous cosmological evolution.
- [docs/topic7-linear-perturbations.md](docs/topic7-linear-perturbations.md) — Linear cosmological perturbations (conditional baseline) and quasistatic growth equation.

### GHRT-VPT, Audits & Roadmap
- [docs/12-vpt-model-and-calculations.md](docs/12-vpt-model-and-calculations.md) — Sixth-order VPT potential, thin-wall derivations, thermal budgets, and two-field architecture.
- [docs/13-intelligence-and-cosmic-continuity.md](docs/13-intelligence-and-cosmic-continuity.md) — Motivating AI cosmic-continuity thought experiment, Landauer/Gibbons–Hawking bounds, and causal-horizon limits.
- [docs/14-audit-and-corrections-2026-11-21.md](docs/14-audit-and-corrections-2026-11-21.md) — Critical audit (`C1`–`C6`, `E1`–`E6`, `O1`–`O6`).
- [docs/15-research-roadmap.md](docs/15-research-roadmap.md) — Sequenced Stages 0–6 with explicit acceptance criteria.
- [docs/16-mathematical-audit-and-unification-architectures.md](docs/16-mathematical-audit-and-unification-architectures.md) — Independent mathematical verification ($O(4)$ bounce check), six structural corrections (`S1`–`S6`), and four unification architectures.
- [docs/17-gravitational-two-field-bounce.md](docs/17-gravitational-two-field-bounce.md) — Two-field gravitational boundary conditions, action subtraction and criteria for interpreting a classical solution.
- [docs/18-phase-survival.md](docs/18-phase-survival.md) — Derivation of worldline survival and expected false-vacuum volume for time-dependent expansion, rate, and wall speed.
- [docs/19-daughter-region-continuation.md](docs/19-daughter-region-continuation.md) — Step-by-step conditional continuation of a regular CDL solution to an open-FLRW interior and the extra conditions for a hot history.
- [docs/20-degravitation-sequestering-analysis.md](docs/20-degravitation-sequestering-analysis.md) — Degravitation and vacuum-energy sequestering: covariant filter obstruction, 4-form check, and sequestering comparison.
- [docs/21-compton-phase-clock-observables.md](docs/21-compton-phase-clock-observables.md) — Operational Compton phase, Jordan-lapse redshift, and clock-comparison observables.
- [docs/22-parameter-fitting-falsifiability.md](docs/22-parameter-fitting-falsifiability.md) — Parameter-fitting and falsifiability protocol across observation blocks.
- [docs/23-unification-architectures-comparison.md](docs/23-unification-architectures-comparison.md) — Comparative tests for the four candidate unification architectures.
- [docs/24-audit-consensus-and-verification-2026-12-12.md](docs/24-audit-consensus-and-verification-2026-12-12.md) — Historical branch ledger. Its percentages and scientific conclusions are superseded by the project review.
- [docs/25-eft-cutoff-and-radiative-stability-resolution.md](docs/25-eft-cutoff-and-radiative-stability-resolution.md) — Static sextic hierarchy, singlet matching, loop sensitivity, PPN conditions and clock–switch mass bounds.
- [docs/26-two-field-cdl-and-lorentzian-interior.md](docs/26-two-field-cdl-and-lorentzian-interior.md) — Coupled two-field $(\chi, \varphi, b)$ gravitational CDL bounce ($V_F=0 \to \text{AdS}$) and Lorentzian $k=-1$ open-FLRW interior continuation.
- [docs/27-one-loop-bounce-prefactor.md](docs/27-one-loop-bounce-prefactor.md) — Flat single-field determinant with translations removed, finite local subtraction and angular cutoff checks.
- [docs/28-unified-action-and-ghost-stability.md](docs/28-unified-action-and-ghost-stability.md) — Conformal and disformal variations, matter exchange, physical clocks and a gradient instability with valid metric signature.
- [docs/29-nfw-dwarfs-and-nonlinear-halos.md](docs/29-nfw-dwarfs-and-nonlinear-halos.md) — Shell estimates, nonlinear isolated NFW forces, per-mode growth and window-averaged variance.
- [docs/30-coupled-reheating-and-baryogenesis.md](docs/30-coupled-reheating-and-baryogenesis.md) — Reheating equality, an exact dilution test and the CP benchmark constrained by the electron EDM.
- [docs/31-project-review.md](docs/31-project-review.md) — Project-wide decisions, evidence, reproducibility and remaining tests.
- [docs/32-compact-cdl-and-continuation.md](docs/32-compact-cdl-and-continuation.md) — Positive parent energy, free boundaries, action checks and open expansion.
- [docs/33-heavy-singlet-dynamical-matching.md](docs/33-heavy-singlet-dynamical-matching.md) — Coupled switch–singlet action and low fluctuation eigenvalues.
- [docs/34-nonlinear-planar-symmetron.md](docs/34-nonlinear-planar-symmetron.md) — Nonlinear planar cavity and walls, bifurcation, scalar stability and bulk-referenced pressure.
- [docs/35-causal-connectivity-cosmological-expansion.md](docs/35-causal-connectivity-cosmological-expansion.md) — Complementary P8 hypothesis, evolving effective cosmological contribution, preliminary ansatz, consistency conditions, and falsification path.
- [Density phase diagram](docs/topic8-vpt-density-phase-diagram.md) and [flat $O(4)$ bounce and rate calibration](docs/topic9-flat-o4-bounce-scan.md) — Sextic-potential thresholds, numerical action, and propagation to survival.

### Worked Notes for Research Topics 13–15
- [Reheating and thermal history](docs/topic-13-reheating-and-thermal-history.md) — Energy budget, reheating definitions, neutrino thermalization, and BBN checks.
- [Higgs portal and radiative stability](docs/topic-14-higgs-portal-radiative-stability.md) — Conditional mass, mixing, and radiative-stability calculations.
- [CP, baryogenesis, and EDM](docs/topic-15-cp-baryogenesis-edm.md) — CP-odd EFT benchmarks, baryon-asymmetry pathway, and EDM constraints.

### Solvers, Benchmarks, Literature & Provenance
- [models/vpt_benchmark.py](models/vpt_benchmark.py) — Reproducible Python standard-library benchmark and algebraic assertions (with [models/vpt_phase_diagram_sweep.py](models/vpt_phase_diagram_sweep.py), [models/vpt_bounce_scan.py](models/vpt_bounce_scan.py), [models/vpt_nucleation.py](models/vpt_nucleation.py), and [models/vpt_prefactor.py](models/vpt_prefactor.py)).
- [models/background/symmetron_background.py](models/background/symmetron_background.py) — Pure-stdlib flat FLRW Einstein-frame symmetron background solver.
- [models/perturbations/linear_growth.py](models/perturbations/linear_growth.py) — Sub-Hubble dust growth and top-hat integration for a supplied initial spectrum.
- [models/screening/symmetron_sphere.py](models/screening/symmetron_sphere.py) — Pure-stdlib spherical symmetron screening solvers (cavity threshold, linear-matched charge, nonlinear 2-domain BVP, and Cassini PPN diagnostic).
- [models/screening/planar_cavity.py](models/screening/planar_cavity.py) — Pure-stdlib nodeless symmetron profile between infinite planar walls, with full quartic and approximate linear walls.
- [models/screening/nfw_and_halos.py](models/screening/nfw_and_halos.py) — NFW shell and halo weight diagnostics.
- [models/cdl_bounce.py](models/cdl_bounce.py) — Pure-stdlib gravitational $O(4)$ Coleman–De Luccia bounce solver ($V_F=0 \to V_T<0$), Hawking–Moss negative-mode counter, and 2-field Hessian diagnostic.
- [models/two_field_cdl.py](models/two_field_cdl.py) — Pure-stdlib coupled 2-field $(\chi, \varphi, b)$ gravitational CDL bounce ($V_F=0 \to \text{AdS}$) and Lorentzian $k=-1$ open-FLRW interior evolution.
- [models/unified_action.py](models/unified_action.py) — Conformal kinetic sector, disformal propagation, Jordan transport and stability diagnostics.
- [models/reheating_baryogenesis.py](models/reheating_baryogenesis.py) — Pure-stdlib coupled dynamical reheating ODE solver and sphaleron / $C_{tH}$ Barr–Zee EDM evaluator.
- [models/eft/sextic_uv_completion.py](models/eft/sextic_uv_completion.py) — Tree-level heavy-singlet matching and hierarchy tests.
- [models/eft/radiative_stability.py](models/eft/radiative_stability.py) — One-loop sensitivity, dilaton PPN check, shift-symmetry assumptions and trigger bounds.
- [Compact saddles](models/compact_cdl.py), [singlet bounce](models/eft/singlet_bounce.py) and [nonlinear NFW field](models/screening/nfw_profile.py) — Optional NumPy and SciPy solvers.
- [research/expansion-screening-2026-12-12/README.md](research/expansion-screening-2026-12-12/README.md) — Joint exploratory package on late-time Jordan-frame expansion and spherical screening with shared symmetron parameters (includes the compiled Spanish report [GHRT-expansion.pdf](research/expansion-screening-2026-12-12/GHRT-expansion.pdf)).
- [papers/literature-review.md](papers/literature-review.md) — Primary literature references with DOIs/arXiv links.
- [archive/](archive/README.md) — Unedited historical source texts (preserved in original Spanish for provenance).
- [docs/11-manual-correcciones-v0.1.md](docs/11-manual-correcciones-v0.1.md) — Preserved correction manual (in Spanish) for the earlier v0.1 master document.
- `notebooks/` — Populated reproducible Jupyter notebooks ([chi-evolution.ipynb](notebooks/chi-evolution.ipynb), [friedmann.ipynb](notebooks/friedmann.ipynb), [parameter-scan.ipynb](notebooks/parameter-scan.ipynb)) exercising the stdlib solvers and benchmark modules.
- `manuscript/GHRT.tex` — Minimal LaTeX scaffold, **not** the source of any prior master PDF.
- [REPOSITORY_AUDIT.md](REPOSITORY_AUDIT.md) — Tracked-content and publication audit.

---

## 5. Quickstart & Reproduction

No external packages are required to run the algebraic benchmark and pure-stdlib solver modules:

```bash
python3 models/vpt_benchmark.py
python3 models/vpt_phase_diagram_sweep.py
python3 models/vpt_bounce_scan.py
python3 models/vpt_nucleation.py
python3 models/vpt_prefactor.py --values 0.02 0.05
python3 models/background/symmetron_background.py
python3 models/perturbations/linear_growth.py
python3 models/screening/symmetron_sphere.py
python3 -B -m models.screening.planar_cavity
python3 models/screening/nfw_and_halos.py
python3 models/cdl_bounce.py
python3 models/two_field_cdl.py --a-high 0.055 --kappa 0.02 --u-f 0.5 --eps-g 0.005 --r-max 45
python3 models/unified_action.py
python3 models/reheating_baryogenesis.py
python3 models/eft/sextic_uv_completion.py
python3 models/eft/radiative_stability.py
python3 -m unittest discover -s tests -v
```

The historical `vpt_nucleation.py` comparison assumes a prefactor and a prescribed de Sitter background. `vpt_prefactor.py` evaluates a different flat scalar benchmark. Neither supplies the coupled gravitational rate.

### Scientific environment

For the additional collocation, spectrum and halo checks use the pinned dependencies. From the repository root, create a separate environment and run the complete suite.

```bash
python3 -m venv ../ghrt-science
source ../ghrt-science/bin/activate
python3 -m pip install -r research/expansion-screening-2026-12-12/requirements.txt
python3 -B -m unittest discover -s tests -v
python3 -B -m models.compact_cdl
python3 -B -m models.eft.singlet_bounce
python3 -B -m models.screening.nfw_profile
```

The standard-library run skips the scientific tests when dependencies are absent. [CI](.github/workflows/ci.yml) runs both configurations on pushes to `master`.

### Epistemic Tagging Convention
All technical claims in the documentation are categorized using:
- `[LITERATURE]` — Established results from peer-reviewed physics literature.
- `[DERIVATION]` — Analytical consequences derived from explicit actions/conventions.
- `[BENCHMARK]` — Calibrated or toy numerical values for order-of-magnitude testing.
- `[GHRT HYPOTHESIS]` — Unproven theoretical proposals specific to GHRT / GHRT-VPT.
- `[SPECULATION]` — Long-term conceptual questions without an established physical mechanism.

---

## 6. Provenance & License

**Origin of the intuition:** GHRT grew out of the author's early physical intuitions (from ages 4–6): (1) that no physical system can occupy a state of strictly zero motion or zero energy (motivated by noticing how a parked car still vibrates at idle and by the undefined ratio when comparing finite speeds to $0$), and (2) that smaller structures resist deformation and subdivision more strongly, requiring disproportionately higher energy and finer probes as scale decreases. Those motivating intuitions are historical background rather than formal derivations; the repository's equations test whether any covariant scalar-tensor or vacuum-transition dynamics can make parts of that intuition precise.

The earlier v0.1 correction manual (`docs/11-manual-correcciones-v0.1.md`) and `archive/` texts are preserved as *source history*; this repository does not claim to be a complete transcription of the author's external master PDFs. External narrative videos referenced in [docs/13-intelligence-and-cosmic-continuity.md](docs/13-intelligence-and-cosmic-continuity.md) pertain only to that separate cosmic-continuity thought experiment, not to the core origin of GHRT.

**License:** No license has been selected. The repository's public visibility does not grant third-party permission to reuse or redistribute its contents; licensing and attribution terms remain to be decided by the project owner.
