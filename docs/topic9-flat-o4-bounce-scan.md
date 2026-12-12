# Topic 9 — Flat O(4) bounce scan

**Status.** Numerical solution of a single scalar in flat space at zero temperature. The rate comparison uses an assumed prefactor. The gravitational bounce, fluctuation determinant, and thermal history remain pending.

## Problem and quantities

With $W(y;a)=ay^2/2-y^4/4+y^6/6$, $y=\chi/f$, $r=E_{\ast}^2R/f$, the radial Euclidean bounce satisfies

$$y''+\frac3r y'=W'(y)=y(a-y^2+y^4),\qquad y'(0)=0,\quad y(\infty)=0.$$

We scan $0<a<3/16$, where the origin is a false vacuum and the outer minimum lies below it. The subtracted action is

$$B=2\pi^2(f/E_{\ast})^4\int_0^\infty r^3\left[\frac12(y')^2+W(y)-W(0)\right]dr.$$

Because a thick-wall profile has no unique radius, $r_{50}$ is reported via $y(r_{50})=y_t/2$; the physical radius is $R_{50}=fr_{50}/E_{\ast}^2$. The thin-wall comparison uses the degenerate tension $\sigma/(fE_{\ast}^2)=9/(64\sqrt3)$.

## Numerical path and results

The program integrates with RK4 in the variable $x=y_t-y$. It initializes the center using the full force $F(x)=-W'(y_t-x)$ and the series $x(r)=x_0+F(x_0)r^2/8+F'(x_0)F(x_0)r^4/192+O(r^6)$. The search starts from the turning side, between the barrier and the first positive zero of $W$, and approaches the outer minimum in adaptive logarithmic steps until an overshoot is detected. Bisection retains only endpoints with resolved events. When an integration reaches the radial cutoff, it tests points on both sides without assigning a sign to that trajectory. The kinetic and potential actions are integrated by the trapezoidal rule, using the series over the first interval.

| $a$ | $r_{50}$ | $B/(f/E_{\ast})^4$ | $B_{\rm TW}/(f/E_{\ast})^4$ | $B/B_{\rm TW}$ |
|---:|---:|---:|---:|---:|
| 0.020 | 4.486 | 61.3386 | 14.6197 | 4.196 |
| 0.050 | 5.779 | 117.8 | 28.22 | 4.174 |
| 0.100 | 8.989 | 392.5 | 123.8 | 3.172 |
| 0.140 | 15.67 | 1,855 | 867.5 | 2.138 |
| 0.160 | 25.87 | 7,793 | 4,770 | 1.634 |
| 0.170 | 39.52 | 26,711 | 19,171 | 1.393 |
| 0.180 | 89.17 | 294,129 | 252,724 | 1.164 |
| 0.185 | 262.5 | 7.331×10⁶ | 6.957×10⁶ | 1.054 |

## Checks and limits

The program takes the turning side. It requires $0<y_{\min}<10^{-3}\sqrt a$ and an omitted-tail estimate $\pi^2r_{\rm turn}^3\sqrt a\,y_{\min}^2\le10^{-6}B/(f/E_{\ast})^4$. It also checks the four-dimensional scaling identity, $|S_{\rm kin}/(-2S_{\rm pot})-1|\le10^{-5}$. These are resolution and consistency controls. The exit code is nonzero when any point is indeterminate.

The previous grid skipped the interval enclosing the $a=0.02$ bounce. The corrected search recovers $B/(f/E_{\ast})^4=61.338615$ and $r_{50}\simeq4.4857$. All eight points in the table agree to the quoted rounding across step sizes $0.05$, $0.025$, and $0.0125$ and cutoffs $600$ and $2500$ in the executed combinations. Near $3/16$, the initial separation from the outer minimum can fall outside the numerical search interval.

<a id="recalibración-a-densidad-nula"></a>
## Zero-density recalibration

We fix $a=a_0=0.180$, $E_{\ast}=2.240365323\,\mathrm{meV}$, and $H_\infty=1.807817712\times10^{-18}\,\mathrm{s}^{-1}$, with $H$ expressed as $\hbar H$ in the natural-units formula. We adopt the reference prefactor $\mathcal A=E_{\ast}^4$ and the target rate $\varepsilon_{\rm obj}=10^{-3}$. With $C=B/(f/E_{\ast})^4$ we obtain

$$
B_{\rm obj}=\ln(\mathcal A/H^4)-\ln\varepsilon_{\rm obj},\qquad
f=E_{\ast}(B_{\rm obj}/C)^{1/4},\qquad
\ln\varepsilon=\ln(\mathcal A/H^4)-C(f/E_{\ast})^4.
$$

| Calculation | $f$ (meV) | $B$ | $\varepsilon=\Gamma/H^4$ |
|---|---:|---:|---:|
| Calibrated thin-wall | 0.41082171 | 285.748954 | $10^{-3}$ |
| Flat numerical with same $f$ | 0.41082171 | 332.564768 | $4.65747\times10^{-24}$ |
| Flat numerical with recalibrated $f$ | 0.39553096 | 285.748954 | $10^{-3}$ |

The numerical coefficient $294129.160$ exceeds the thin-wall value $252724.004$ by $16.38\%$ relative to the latter. At fixed $f$, $\Delta B=46.8158$ multiplies the rate by $e^{-\Delta B}\simeq4.65747\times10^{-21}$. Recovering the target rate requires reducing $f$ by $3.72\%$. The [de Sitter survival](18-phase-survival.md) curves use these rates as inputs under the same assumptions.

~~~bash
python3 models/vpt_bounce_scan.py --step 0.025 --rmax 2500
python3 models/vpt_nucleation.py --target-epsilon 0.001 --prefactor-ratio 1 --time-years 1e14
~~~
