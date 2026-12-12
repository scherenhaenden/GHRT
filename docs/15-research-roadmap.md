# 15 — Scientific Roadmap (GHRT / GHRT-VPT)

## Stage 0 — Consolidate provenance and baseline

Preserve the manual `docs/11-manual-correcciones-v0.1.md`, external historical versions v0.1/v0.1.1/v0.1.2, and the November notes without presenting the repository as a complete source of the master PDF. Tag literature/derivations/hypotheses. Use $(-,+,+,+)$, Einstein/Jordan frames, and consistent units.

## Stage 1 — Self-consistent effective model

Fix whether Standard Model sectors couple conformally in a universal way and in which action the Higgs is placed. Specify $U_{\rm DE}(\chi)$, $V_{\rm PT}(\varphi,\chi)$, $A(\chi)$, $\mathcal{L}_{\rm portal}$, and $\mathcal{L}_{\rm CP}$ with dimensions, symmetries, parameters, and EFT domain. Derive equations by full variation; verify the Bianchi identity. Do not invent “granularity” physics without an operator and a prediction.

**Acceptance:** unambiguous action, consistent dimensions, conservation, and recovery of GR in a controlled regime.

Conditional foundation and architecture notes for this stage:
- [Foundational derivations](foundations/README.md) ([01-single-action.md](foundations/01-single-action.md)–[04-review-completion.md](foundations/04-review-completion.md)): single-action sector accounting, frame variation and conservation, thermal trace sources, and Jordan-frame/QED plasma checks.
- [Degravitation and sequestering analysis](20-degravitation-sequestering-analysis.md): covariant filter obstruction, fixed-flux 4-form check, and sequestering comparison.
- [Unification architectures comparison](23-unification-architectures-comparison.md): shared comparison protocol across the four candidate architectures.
- [EFT cutoff & radiative stability resolution](25-eft-cutoff-and-radiative-stability-resolution.md) (`models/eft/sextic_uv_completion.py`, `models/eft/radiative_stability.py`): resolves the sextic VPT cutoff (`EFT_BROKEN` at `a=0.180` vs. `EFT_VALID` thick-wall window at `a=0.020` with heavy-singlet UV completion) and classifies `VALID_EFT_TUNED` ($\mathbb{Z}_2$ symmetron) vs. `PASS_NATURAL` (Higgs–dilaton, disformal pNGB).

These notes test consistency conditions and do not yet select a single final GHRT action.

## Stage 2 — Benchmark testing

Use `models/vpt_benchmark.py` to verify extrema and scales. Run independent sweeps in $a$, $f/E_{\ast}$, $M$, and coupling terms; separate target-input rate from predicted rate. Build a thin-wall sensitivity test against a flat $O(4)$ bounce calculation.

**Acceptance:** tested code and error plots/models, not only hand calculations.

Implemented benchmarks and notes for this stage:
- [models/vpt_benchmark.py](../models/vpt_benchmark.py), [models/vpt_phase_diagram_sweep.py](../models/vpt_phase_diagram_sweep.py), [models/vpt_bounce_scan.py](../models/vpt_bounce_scan.py), and [models/vpt_nucleation.py](../models/vpt_nucleation.py).
- [Density phase diagram](topic8-vpt-density-phase-diagram.md), [flat O(4) bounce scan](topic9-flat-o4-bounce-scan.md), and [phase survival](18-phase-survival.md).

## Stage 3 — Gravity and geometry

Jointly solve $b(\xi)$, $\chi(\xi)$, $\varphi(\xi)$ and regularity conditions; compute $B$ with gravity and the prefactor. Classify false-vacuum decay branches and the laboratory inflationary false-vacuum scenario. Continue to Lorentzian geometry and obtain interior FRW if it exists.

**Acceptance:** discretization-independent numerical solution, finite and controlled $B$, causal classification.

Current derivations and solver scope for this stage:
- [Two-field CDL bounce with gravity](17-gravitational-two-field-bounce.md) and [daughter-region continuation](19-daughter-region-continuation.md): conditional Euclidean equations, regularity, action subtraction, and open-FLRW continuation criteria.
- [models/cdl_bounce.py](../models/cdl_bounce.py): pure-stdlib 1-field Minkowski-to-AdS ($V_F = 0 \to V_T < 0$) gravitational CDL bounce solver, Hawking–Moss negative-mode counter, and 2-field Hessian mixing diagnostic.
- [models/two_field_cdl.py](../models/two_field_cdl.py) and [26 — Two-field CDL bounce and open-FLRW interior](26-two-field-cdl-and-lorentzian-interior.md): coupled $(\chi, \varphi, b)$ Minkowski-to-AdS CDL bounce solver (via $\kappa$-homotopy and $2\times 2$ block-Thomas Newton) and Lorentzian $k=-1$ open-FLRW interior evolution. Compact de Sitter ($V_F > 0$) two-field free-boundary CDL bounces and the 1-loop fluctuation prefactor remain open.

## Stage 4 — Particle physics and hot universe

Thermal potential terms, reheating channel, $T_{\rm RH}$, neutrino/BBN history, baryogenesis (Sakharov), EDM bounds, Higgs mixing, and naturalness. Compute the primordial spectrum; do not substitute an arbitrarily fixed $\delta\rho/\rho$.

**Acceptance:** thermal history compatible with data and allowed parameters.

Current calculation notes for three parts of this stage:

- [Reheating and thermal history](topic-13-reheating-and-thermal-history.md): derives the energy-to-temperature budget and specifies the coupled transfer, neutrino, and BBN calculation still needed.
- [Higgs portal and radiative stability](topic-14-higgs-portal-radiative-stability.md) and [EFT cutoff & radiative stability resolution](25-eft-cutoff-and-radiative-stability-resolution.md) (`models/eft/radiative_stability.py`): compares explicit portal benchmarks, quantifies the SM 1-loop trace-anomaly fine-tuning (`VALID_EFT_TUNED`, $\Delta_{\rm FT} \sim 10^{52}$), and identifies `PASS_NATURAL` symmetry-protected windows and clock–switch cross-loop bounds.
- [CP, baryogenesis, and EDM](topic-15-cp-baryogenesis-edm.md): follows candidate CP operators toward a baryon asymmetry and laboratory EDMs, while identifying the missing transition and transport inputs.

These are worked conditional calculations, not a selected GHRT action or a pass of Stage 4. Each note states its assumptions, units, derivation path, and outstanding checks.

## Stage 5 — Observational tests

Cosmological perturbations, CMB, BAO, growth, gravitational lensing, local fifth force, equivalence principle, pulsars/GWs as applicable to the model. Publish predictive posteriors and compare against $\Lambda$CDM under identical statistical criteria.

**Acceptance:** falsifiable predictions and reproducible documentation.

Current conditional derivations, solvers, and protocols for this stage:
- [Aspects 4, 5, and 6 derivations](ghrt-aspects-4-5-6-derivations.md), [linear perturbations](topic7-linear-perturbations.md), [Compton phase and clock observables](21-compton-phase-clock-observables.md), and [parameter fitting and falsifiability protocol](22-parameter-fitting-falsifiability.md).
- Pure-stdlib solvers: [symmetron_background.py](../models/background/symmetron_background.py) (flat FLRW background), [linear_growth.py](../models/perturbations/linear_growth.py) (sub-Hubble growth), and [symmetron_sphere.py](../models/screening/symmetron_sphere.py) (spherical cavity threshold, linear charge, nonlinear 2-domain BVP, and Cassini PPN diagnostic).
- Exploratory joint package: [expansion-screening-2026-12-12](../research/expansion-screening-2026-12-12/README.md). Full CMB, BAO, and weak-lensing likelihood posteriors remain open.

## Stage 6 — Informational question (separate)

Only once an established daughter geometry exists: define a physical information channel with degrees of freedom, capacity, parent $\to$ daughter state map, observable recovery, entropy, and causality. Do not confuse transmission of global parameters with transfer of memory or personal continuity.

The goal is **to discover failures early**, not to retroactively fit every phenomenon into GHRT.

For the consolidated mathematical verification, structural hypothesis corrections (`S1`–`S6`), and candidate unification architectures (Scale-Invariant Higgs–Dilaton, Clock & Switch $\chi$–$\varphi$, Covariant 4-Form Flux, and Derivative/Disformal Couplings), see `docs/16-mathematical-audit-and-unification-architectures.md`.
