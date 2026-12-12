# 19 — Parameter Fitting and Falsifiability Protocol

**Status:** `[PROPOSED ANALYSIS PROTOCOL]` / `[NOT A FIT]`. This note defines a reproducible route for testing a fully specified GHRT model. It reports no GHRT posterior, exclusion, forecast, or likelihood value.

## 1. Scope and prerequisites

The scientific question is whether one fixed action and one set of initial/boundary conditions can account for declared observations while predicting at least one observable that differs from a reference model. Recalibrating parameters independently for each phenomenon is not a joint test.

The current GHRT repository does not yet define a unique likelihood-ready action. Before inference, fix: (1) action and frame conventions, including matter-sector couplings; (2) explicit forms and parameters of $U_{\rm DE}(\chi)$, $A(\chi)$, $V_{\rm PT}(\varphi,\chi)$ and portal/derivative operators; (3) initial conditions, radiation/neutrino treatment, and transition/reheating history as applicable; (4) EFT domain, perturbation equations, nonlinear prescription and screening solution; (5) priors and discrete architecture choices. Distinct actions are distinct models, not points in one continuous scan. See the repository's [minimal framework](https://github.com/scherenhaenden/GHRT/blob/master/docs/02-mathematical-framework.md), [cosmology notes](https://github.com/scherenhaenden/GHRT/blob/master/docs/07-cosmology.md), [screening analysis](https://github.com/scherenhaenden/GHRT/blob/master/docs/05-screening.md) and [roadmap](https://github.com/scherenhaenden/GHRT/blob/master/docs/15-research-roadmap.md). Existing $\Lambda$CDM values are reference calibrations, not GHRT predictions.

## 2. Parameters and predicted observables

For a selected architecture $M$, let $\theta_M$ be physical parameters and initial conditions, and $\eta$ experiment nuisance parameters. The forward calculation predicts the actual data-level vector used by a released likelihood:

$$\mathbf t_M(\theta_M,\eta)=\{t_1,\ldots,t_n\},\qquad \mathbf d=\{d_1,\ldots,d_n\}.$$

Publish one row per parameter: symbol, definition, units, prior, fixed/fitted status, and which action term or initial condition it controls. At minimum resolve:

| Block | Declare |
| --- | --- |
| Gravity/standard cosmology | $M_{\rm Pl}$ convention; physical baryon/CDM densities; $H_0$ or equivalent present condition; neutrino masses/hierarchy and radiation; primordial amplitude and tilt. Avoid redundant parameterizations. |
| GHRT background scalar | Explicit $U_{\rm DE}(\chi)$ and coefficients; explicit $A(\chi)$ and scales; present field value and initial value/velocity or a stated attractor/boundary condition. |
| Transition sector | Whether $\varphi$ exists; $V_{\rm PT}$ coefficients/scales (including $a,f,E_*$ for VPT); cross-couplings; vacuum branch and nucleation/reheating assumptions. |
| Perturbations/local gravity | Kinetic matrix and sound speeds implied by the action; environmental mass and scalar charge; screening/profile prescription; non-universal matter sensitivities. Derive these when fixed by the action rather than retuning them. |
| Experimental nuisances | Calibration, foreground, bias, intrinsic-alignment, selection, and covariance parameters specified by each likelihood. Keep common nuisance assumptions equal in model comparisons. |

Report parameters unconstrained by selected data; do not silently drop them after seeing a posterior. Do not fit derived summaries together with the underlying data when they encode the same information. In particular, avoid combining CMB distance priors and the same CMB spectra as independent data. For BAO ratios involving the sound horizon, calculate $r_d$ from the fitted early-universe model or specify its external calibration and likelihood.

## 3. Likelihood and posterior

Partition observations into independent blocks $D_k$ only when justified by the data products. For a Gaussian block with covariance $C_k$:

$$-2\ln\mathcal L_k=\mathbf r_k^{\mathsf T}C_k^{-1}\mathbf r_k+\ln|C_k|+N_k\ln(2\pi),\qquad \mathbf r_k=\mathbf d_k-\mathbf t_k(\theta,\eta_k).$$

Use the released likelihood instead for non-Gaussian data, parameter-dependent covariance, or map/simulation operations. Preserve released covariance and nuisance model: a diagonal approximation changes the inference. Use joint likelihoods/covariances for jointly released probes to avoid double-counting objects, calibration, or sky modes.

For conditionally independent blocks,

$$\mathcal L(D\mid\theta,\eta,M)=\prod_k\mathcal L_k(D_k\mid\theta,\eta_k,M),\qquad p(\theta,\eta\mid D,M)\propto\mathcal L(D\mid\theta,\eta,M)\pi(\theta,\eta\mid M).$$

Report prior ranges and parameterization with posterior intervals: flat priors in $f$ and $\log f$ differ, and Bayesian evidence depends on that choice. For a discrete architecture, $Z_M=\int\mathcal L(D\mid\theta,\eta,M)\pi(\theta,\eta\mid M)\,d\theta\,d\eta$. Bayes factors must state prior volumes and compared models. Profile likelihood, posterior intervals, and evidence are different quantities; best-fit $\chi^2$ alone does not penalize flexibility.

## 4. Observation blocks and model interface

This is a proposed block structure, not a claim that current GHRT code predicts every item.

| Block | Data-level observables | Required calculation |
| --- | --- | --- |
| Expansion | SN Ia distance moduli/covariance; BAO $D_M/r_d$, $D_H/r_d$ or released combinations; calibrated $H(z)$ only with calibration/covariance modeled | Jordan-frame distances, $H(z)$ and $r_d$ from the fitted early universe. Respect supernova absolute-magnitude degeneracy and BAO compression assumptions. |
| CMB/lensing | Released temperature/polarization spectra and lensing reconstruction likelihood | Recombination background, perturbation transfer functions, foreground treatment and lensing potential. Late-time-only calculations do not constitute a CMB fit. |
| Growth/clustering | RSD $f\sigma_8(z)$ or full-shape clustering; weak-lensing shear/convergence and galaxy–galaxy lensing | Linear growth, modified Poisson/slip relations, scale dependence, plus bias, intrinsic alignment and validated nonlinear predictions over retained scales. |
| Local gravity/clocks | Equivalence-principle differential acceleration; torsion-balance/atom-interferometer observables; clock ratios/redshift residuals | Scalar charges, finite range, extended-body screening and apparatus geometry; predict operational clock ratios. Universal conformal factors can cancel in co-located ratios. |
| Particle/transition | Collider, Higgs-mixing, fifth-force and radiative-stability constraints; gravitational-wave/thermal-transition observables only if predicted | Compute operator-specific signals and map the same couplings to all channels. Do not treat naturalness as experimental likelihood without a quantitative criterion. |
| Early thermal history | BBN light-element/neutrino constraints and CMB initial conditions where relevant | Reheating/energy transfer from explicit decay channel, expansion rate and thermalization. Assumed $T_{\rm RH}$ is not a prediction. |

Pin every data vector, likelihood, covariance and paper by version/hash. The [Planck Legacy Archive](https://pla.esac.esa.int/) hosts the 2018 legacy release; official [DESI DR1 BAO cosmology products](https://data.desi.lbl.gov/doc/releases/dr1/vac/bao-cosmo-params/) publish chains and point to likelihoods. DR1 is an illustrative, reproducible baseline, not a claim that it is the latest release. The official [DESI DR2 cosmology products](https://www.desi.lbl.gov/2025/10/06/desi-dr2-cosmology-chains-and-data-products-released/) provide a later alternative; choose the release and compatible likelihood before fitting, document overlap, and compare DR1 and DR2 as separate robustness runs rather than treating overlapping samples as independent.

## 5. Identifiability, degeneracies and scan design

At declared fiducial points estimate the sensitivity matrix and Fisher information for Gaussian blocks:

$$J_{ij}=\frac{\partial t_i}{\partial\theta_j},\qquad F_{ab}=J_{ia}(C^{-1})_{ij}J_{jb}.$$

Nearly dependent columns of $J$ indicate local degeneracies. This is diagnostic only: nonlinearities, boundaries, non-Gaussian likelihoods and priors can invalidate a Gaussian Fisher summary. Follow with posterior/profile scans and posterior predictive checks.

Investigate at least these expected degeneracies: $H_0$ versus sound-horizon calibration; background-potential shape and scalar initial conditions versus distances; conformal coupling, scalar range, environment and screening versus local tests; primordial amplitude versus CMB optical depth; growth amplitude versus galaxy bias; scalar growth modifications versus neutrino mass, matter density and nonlinear/baryonic nuisance effects; VPT barrier/tilt/field scale versus bounce action and prefactor; reheating efficiency versus released transition energy.

Stage the calculation:

1. **Well-posedness:** dimension-check action and enforce declared stability, Lorentzian-signature, EFT and branch conditions.
2. **Background screen:** solve homogeneous equations; flag numerical failures or violations of stated consistency/domain conditions. These are model-consistency cuts, not observational exclusions.
3. **Perturbations:** calculate linear observables with convergence and scale-domain checks; include nonlinear scales only with a validated prescription.
4. **Local/transition calculations:** evaluate screening, clocks, bounce and reheating from the same parameter draw; do not independently recalibrate them after fitting cosmology.
5. **Inference:** use declared broad scans/prior predictive sampling and a suitable sampler with independent convergence diagnostics. Publish seeds, environment, tolerances, chains and rejection reasons.
6. **Robustness:** rerun documented prior, likelihood, nuisance and numerical-tolerance variants; report instabilities rather than selecting a favorable run.

The final action and data determine scan ranges and sampler; this note invents no numeric ranges. Each artifact should record source revision, model/action label, data and likelihood hashes, parameter transforms/priors, solver tolerances, random seeds, and output-chain checksums.

## 6. Scientific checking path and falsifiability

For each claim, preserve this chain so another researcher can repeat it:

1. **Question:** name one observable and its data block (e.g. does a specified conformal coupling change $f\sigma_8(z)$?).
2. **Hypothesis:** write selected action, parameter values/ranges, initial conditions, and precise competing $\Lambda$CDM model. State what is measured and predicted.
3. **Derivation:** show how the action gives background/perturbation equations and how they map to the data-level observable; identify approximations and scale cuts.
4. **Concrete checks:** verify dimensions and GR/standard-cosmology limits; check conservation, stability and solver convergence; compare with released likelihood/covariance; inspect residuals/posterior-predictive draws; repeat declared nuisance/prior variants. Mark each pass/fail/not evaluated with artifact/output location.
5. **Result:** report interval or likelihood comparison only after checks, with data/model version and uncertainty. Call results on fitted data “fits”; reserve “prediction” for held-out data.
6. **Limits:** state architecture, parameter domain, EFT/scale range, data release, approximations and untested sectors. Failure here cannot be generalized to all GHRT architectures.

Before comparison, archive/freeze the action, priors, data versions, nuisance policy and held-out observables. Compare $\Lambda$CDM and GHRT with the same likelihoods, nuisance freedom, masks, scale cuts and selection assumptions. Report goodness of fit, residual/posterior-predictive checks, complexity/evidence, and computational failures. State in advance what result rejects the specified architecture. A model able to accommodate every outcome using unbounded functions or added sectors is not predictive under this protocol.

Parameters fitted to one subset may generate a held-out prediction, but held-out data cannot be used to retune GHRT before scoring. A value chosen to reproduce $\Lambda$CDM is calibration, not an independent prediction. Exclusion of one action, prior range and initial-condition class does not exclude every GHRT architecture; a flexible good fit does not uniquely support GHRT.

**Present status:** protocol only. No distinctive GHRT prediction or theme-19 fit has been established; the action and data-level calculations remain prerequisites.

## 7. Reproducibility record

Each released analysis should include action/derivation version; parameter/prior table; data versions, citations, hashes, masks and covariances; solver/sampler versions, settings, seeds, convergence diagnostics and failures; chains/profile grids and derived-observable code; machine-readable run manifest; and scripts recreating every reported figure/table. Label quantities `[INPUT]`, `[CALIBRATED]`, `[DERIVED]`, `[FITTED]`, `[PREDICTED]`, or `[EXCLUDED UNDER ASSUMPTIONS]`.

## References

- Planck Collaboration, *Planck 2018 results. V. CMB power spectra and likelihoods*, [A&A 641, A5 (2020)](https://doi.org/10.1051/0004-6361/201936386); [Planck Legacy Archive](https://pla.esac.esa.int/).
- DESI Collaboration, *DESI 2024 VI: Cosmological constraints from the measurements of baryon acoustic oscillations*, [JCAP 02 (2025) 021](https://doi.org/10.1088/1475-7516/2025/021); official [DR1 BAO cosmology products/likelihood pointers](https://data.desi.lbl.gov/doc/releases/dr1/vac/bao-cosmo-params/).
- DES Collaboration, *Dark Energy Survey Year 3 results: Cosmological constraints from galaxy clustering and weak lensing*, [Phys. Rev. D 105, 023520 (2022)](https://doi.org/10.1103/PhysRevD.105.023520). Use release-specific likelihood and scale cuts rather than a headline constraint as a Gaussian prior.
