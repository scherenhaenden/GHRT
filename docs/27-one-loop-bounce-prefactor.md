# 27 — Flat scalar fluctuation determinant at finite angular cutoff

**[DERIVATION] [BENCHMARK]** [vpt_prefactor.py](../models/vpt_prefactor.py) applies the four-dimensional radial determinant formula of [Dunne & Kirsten, Eq. (1.10)](https://arxiv.org/pdf/hep-th/0607066#page=4) to a single canonical sextic field. [vpt_nucleation.py](../models/vpt_nucleation.py) retains its separate assumed prefactor at $a=0.180$. The two calculations have different parameter points.

## 1. Fluctuations and zero modes

Let $r=E_{\ast}^2 R/f$, $m^2=a$, $V=W''(y_b)-a=-3y_b^2+5y_b^4$ and $n=\ell+1$. Dividing the regular radial solution by its false-vacuum counterpart gives

$$
R_\ell''+\left[\frac{2\ell+3}{r}+2m\frac{I_{\ell+2}(mr)}{I_{\ell+1}(mr)}\right]R_\ell'=V R_\ell,\qquad
R_\ell=1+\frac{V(0)}{4(\ell+2)}r^2+O(r^4).
$$

The regular series fixes the factor of two in the starting coefficient. The solver interpolates the field and its slope with a cubic Hermite polynomial and subdivides the stiff steps near the pole. It counts sign changes of the regular $\ell=0$ solution. A negative endpoint alone would only establish odd parity. Here one radial node is resolved, and none occur in the sampled $\ell\ge2$ channels. For a monotone bounce $y_b'$ is a nodeless $\ell=1$ zero mode and higher angular momenta add positive centrifugal energy.

Omit the four translations by using $D_1=\partial_\lambda R_1(\infty;\lambda)|_0$ with **both** operators shifted by $\lambda$. Numerically replace $m^2$ by $m^2+\lambda$ in the free solution, keep $V$ fixed and use $\lambda=\pm10^{-5}a$. For other channels $D_\ell=|R_\ell(\infty)|$. A Wronskian check follows by writing $\psi=y_b'/y_b''(0)\sim A_K K_2(mr)/r$. Differentiating the radial equation and using $W[K_2(mr)/r,I_2(mr)/r]=1/r^3$ gives

$$
D_1=\frac{m^2}{8 A_K}\int_0^\infty r^3\psi^2 dr,\qquad
\int_0^\infty r^3\psi^2dr=\frac{2 C(a)}{\pi^2[y_b''(0)]^2}.
$$

The second identity uses the flat four-dimensional scaling relation. The [independent test](../tests/test_scientific_bounces.py) evaluates the tail around $mr=9$.

## 2. Renormalized sum

For the cited subtraction prescription at $\mu=m$ write

$$
I_1=\frac12\int rV\,dr,\qquad J(r)=\frac{r^3 V(V+2m^2)}{8},\qquad I_2=\int J(r)\,dr ,
$$

$$
\mathcal L_L=\sum_{\ell=0}^L \left[n^2\ln D_\ell-n I_1+\frac{I_2}{n}\right]
-\int J(r)\left[\ln(\mu r/2)+\gamma_E+1\right]dr .
$$

All radial integrals run from zero to infinity, truncated numerically in the resolved tail. The previous mixed subtraction omitted the finite local integral and treated $\ell=1$ inconsistently. Its values 0.316 and 0.000943 for the prefactor ratio are superseded. The local term implies $\partial_{\ln\mu}\mathcal L_L=-I_2$ at fixed profile. Running couplings and the full set of EFT counterterms are separate matching inputs.

With $q=f/E_{\ast}$, $B=Cq^4$, the collective coordinate factor and four restored inverse lengths give

$$
\frac{\mathcal A_L}{E_{\ast}^4}=\left(\frac B{2\pi}\right)^2 q^{-4}\exp(-\mathcal L_L/2).
$$

The target $\Gamma/H_\infty^4=10^{-3}$ sets $q$ by iteration. This is a calibration with a prescribed Hubble scale.

## 3. Cutoff and grid sensitivity

| $a$ | $h$ | $L$ | $\mathcal L_L$ | $\mathcal A_L/E_{\ast}^4$ | Fitted $f$ in meV |
|---:|---:|---:|---:|---:|---:|
| 0.020 | 0.050 | 24 | 17.914403 | 0.0566121 | 3.283106 |
| 0.020 | 0.025 | 48 | 17.907146 | 0.0568186 | 3.283117 |
| 0.020 | 0.025 | 72 | 17.905713 | 0.0568595 | 3.283119 |
| 0.050 | 0.050 | 24 | 17.843970 | 0.1128783 | 2.790695 |
| 0.050 | 0.025 | 48 | 17.842034 | 0.1129880 | 2.790697 |
| 0.050 | 0.025 | 72 | 17.841657 | 0.1130094 | 2.790697 |

At $L=48$, halving $h$ from 0.025 changes the prefactor ratios by less than one part per million. Increasing $L$ from 48 to 72 changes them by about 0.072% and 0.019%. These are empirical differences. The infinite tail has no certified error bound here. Neither this determinant nor these fitted scales apply to the [heavy singlet](33-heavy-singlet-dynamical-matching.md) or [gravitational](32-compact-cdl-and-continuation.md) problems.

```bash
python3 -B models/vpt_prefactor.py --values 0.02 0.05
python3 -B models/vpt_prefactor.py --h 0.025 --l-max 48
python3 -B models/vpt_prefactor.py --h 0.025 --l-max 72
python3 -B models/vpt_prefactor.py --h 0.0125 --l-max 48
```
