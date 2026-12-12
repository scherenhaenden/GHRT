# 18 — Global Expansion and Survival of the Original Phase

## Scope and assumptions

This note relates three distinct quantities during the conversion of a metastable phase: the probability that a worldline remains in the original phase, the expected physical fraction remaining in that phase, and the expected physical volume of that phase. The result depends on bubble kinematics and a stochastic nucleation law; it is not a consequence of the rate $\Gamma$ alone.

We take a spatially flat FLRW background,

$$
ds^2=-dt^2+a^2(t)\,d\mathbf{x}^2,\qquad H(t)=\frac{\dot a}{a}>0,
$$

with a homogeneous initial slice at $t_i$ in the original phase. We use natural units $c=1$, homogeneous and isotropic nucleation with rate $\Gamma(t)$ per unit physical volume and proper time, bubbles of negligible initial radius, and a wall speed $0\leq v_w(t)\leq1$ measured by comoving observers. We assume that walls propagate outward and that the background history and $\Gamma(t)$ are specified. The survival section in [07 — Cosmology and Persistent Expansion](07-cosmology.md) is the de Sitter case with constant $H$, $\Gamma$, and $v_w=1$.

The following formulas are exact for Poisson attempts of prescribed intensity $\Gamma(t)$ under the stated kinematics. One may also restrict effective nucleation to the false phase under the same assumptions. If an attempt at $t'$ falls inside an earlier bubble, that bubble already reaches its center. The comoving distance that can be traveled after $t'$ is the same for both walls. Additivity of propagation distance and the triangle inequality guarantee that the earlier bubble reaches in time any point that the discarded attempt would have reached. Thus the pointwise probability is preserved when discarding those attempts. The argument requires zero initial radius, common wall speed, and a prescribed rate per unit still-false volume. See [Mégevand and Membiela, §2.2](https://arxiv.org/pdf/2008.01873#page=5).

## Influence volume of a comoving worldline

A wall born at $t'$ reaches at time $t$ a comoving distance

$$
\chi(t',t)=\int_{t'}^t\frac{v_w(u)}{a(u)}\,du.
$$

By isotropy, a bubble nucleated inside the comoving sphere of radius $\chi(t',t)$, centered on a given comoving worldline, will have reached it at or before $t$. At the nucleation instant, that sphere has physical volume $\frac{4\pi}{3}a^3(t')\chi^3(t',t)$. The spacetime physical volume susceptible to containing an event that affects the worldline up to $t$ is therefore

$$
I(t)=\frac{4\pi}{3}\int_{t_i}^{t}
\Gamma(t')\,a^3(t')\,
\left[\int_{t'}^{t}\frac{v_w(u)}{a(u)}\,du\right]^3dt'.
\tag{1}
$$

Step by step, an interval $dt'$ contributes a physical volume $dV'=4\pi a^3(t')\chi^3(t',t)dt'/3$. By definition of the rate, the mean number of potential nucleations in that interval is $d\bar N=\Gamma(t')dV'$. Summing the intervals yields $I=\bar N$, the mean number of events inside the domain that can reach the worldline. In a Poisson process, the probability of zero events in a region with mean number $I$ is $e^{-I}$. Hence,

$$
P_{\rm surv}(t)=e^{-I(t)}.
\tag{2}
$$

The dimension of $I$ is zero: $[\Gamma]=\mathrm{time}^{-4}$, while $a^3\chi^3$ is a physical volume if $a$ is dimensionless and $\mathbf{x}$ has dimension of length. At $t=t_i$, $\chi=0$, so $I=0$ and $P_{\rm surv}=1$, as required by the initial condition. Over a very short interval where expansion and the rate change little, $\chi\simeq v_w(t_i)(t-t')/a(t_i)$; scale factors cancel and one recovers $I\simeq\pi\Gamma(t_i)v_w^3(t_i)(t-t_i)^4/3$. The fourth power arises because the influence volume grows as the cube of elapsed time and is integrated over nucleation time.

We have not assumed that the total false volume decreases. Equation (2) is local: it asks whether a chosen comoving worldline remains unreached. For a time-varying wall speed, the instantaneous change of the exponent is obtained by differentiating (1):

$$
\dot I(t)=4\pi\,\frac{v_w(t)}{a(t)}
\int_{t_i}^{t}\Gamma(t')a^3(t')\,\chi^2(t',t)\,dt'.
\tag{3}
$$

Thus $\dot I$ is the impact hazard rate of that worldline within the model. Only under conditions that make $\dot I$ approximately constant over the interval considered can survival be summarized by an exponential lifetime $\tau\simeq1/\dot I$. In general, $P_{\rm surv}$ is not a constant-slope exponential.

## Expected physical fraction and volume

Homogeneity implies that the expected physical fraction of an initially comoving region remaining in the original phase equals the survival probability at a point, $f_F(t)=P_{\rm surv}(t)$, under the same Poisson idealization. For a comoving region of volume $V_c$, its reference initial physical volume at $t$ is $a^3(t)V_c$. Linearity of expectation gives

$$
\mathbb E[V_F(t)]=a^3(t)V_c\,P_{\rm surv}(t),
\qquad
\frac{d}{dt}\ln\mathbb E[V_F(t)]
=3H(t)-\dot I(t).
\tag{4}
$$

This expression presupposes that one counts the volume of the chosen comoving region, without boundaries introducing edge effects. Its consequence is precise:

- If $3H>\dot I$ over an interval, the **expected** false physical volume increases over that interval.
- If $3H<\dot I$, it decreases; if both rates coincide, its expectation is instantaneously stationary.
- For asymptotic growth, an inequality at a single instant is not sufficient: one must evaluate $3\ln[a(t)/a(t_i)]-I(t)$ at late times. A growing expected volume does not imply that a specific worldline has positive probability of surviving forever.

In an infinite comoving space, $\mathbb E[V_F]$ can be infinite at all times even when the fraction $f_F$ tends to zero. The useful statement about global growth is therefore the growth of expected volume **per initial comoving volume**, $a^3P_{\rm surv}$, not the absolute volume of an infinite space.

## de Sitter limit and the parameter $\Gamma/H^4$

To check normalization, set $a(t)=a_i e^{H(t-t_i)}$ with constant $H$, constant $\Gamma$, and $v_w=1$. Then

$$
a^3(t')\chi^3(t',t)
=\frac{1}{H^3}\left[1-e^{-H(t-t')}\right]^3,
$$

and integrating over $t'$ gives

$$
I(t)=\frac{4\pi\Gamma}{3H^4}
\left[x-\frac{11}{6}+3e^{-x}-\frac32e^{-2x}+\frac13e^{-3x}\right],
\qquad x=H(t-t_i).
\tag{5}
$$

Defining $\varepsilon=\Gamma/H^4$, the late-time slope is $\dot I\to4\pi\Gamma/(3H^3)=4\pi\varepsilon H/3$. By (4),

$$
\mathbb E[V_F]\propto
\exp\!\left[\left(3-\frac{4\pi\varepsilon}{3}\right)H t\right]
\quad (Ht\gg1),
$$

so it grows asymptotically if $\varepsilon<9/(4\pi)$. In conformal scalar-tensor theories ($\widetilde g_{\mu\nu}=A^2 g_{\mu\nu}$), $\Gamma_J = A^{-4}\Gamma_E$ and $H_J = C H_E/A$, so $\varepsilon_J = C^{-4}\varepsilon_E$; the two frame ratios coincide when $A(\chi)$ is constant ($C=1$), while the frame-invariant quantity is always the four-volume nucleation count $\Gamma_E\sqrt{-g}\,d^4x = \Gamma_J\sqrt{-\widetilde g}\,d^4x$ and $P_{\rm surv}$. Survival of a worldline, by contrast, decays as $P_{\rm surv}\propto e^{-4\pi\varepsilon Ht/3}$ for any $\varepsilon>0$. These are compatible statements: physical expansion can outpace fractional loss even while the fraction of surviving points decreases toward zero. The finite-time formula (5), including its transient correction, matches the derivation in [07 — Cosmology and Persistent Expansion](07-cosmology.md).

For time-varying $H(t)$ and $\Gamma(t)$, there is no universal threshold on the instantaneous value $\varepsilon(t)=\Gamma(t)/H^4(t)$. The exact local criterion for the expected volume is (3) versus $3H(t)$; $I(t)$ accumulates the nucleation and propagation history. In the slow-expansion and slowly varying rate regime, $|\dot H|/H^2\ll1$ and $|\dot\Gamma|/(H\Gamma)\ll1$, one may use the de Sitter scaling as a local estimate

$$
\dot I(t)\simeq\frac{4\pi}{3}\frac{\Gamma(t)}{H^3(t)}
=\frac{4\pi}{3}\varepsilon(t)H(t),
\tag{6}
$$

with relativistic walls. This approximation requires $H$, $\Gamma$, and the wall speed to change little over the memory time $H^{-1}$; near a rapid transition, a bounce of $H$, or when $H\to0$, one must use the integral (1). An isolated small $\varepsilon(t)$ guarantees neither prolonged survival nor cumulative growth of the false volume.

<a id="tasas-recalibradas-y-supervivencia-a-tiempo-finito"></a>
## Recalibrated rates and finite-time survival

For $a=0.180$, the flat bounce from [topic 9](topic9-flat-o4-bounce-scan.md) is used, with $H=H_\infty=1.807817712\times10^{-18}\,\mathrm{s}^{-1}$, walls at speed $c$, and a common prefactor $\mathcal A=E_{\ast}^4$. Survival is integrated from an initially false-vacuum slice over $10^{14}$ years at constant $H$.

| Calculation for $\Gamma$ | $f$ (meV) | $\varepsilon$ | $\Gamma$ in $\mathrm{m^{-3}\,s^{-1}}$ | $P_{\rm surv}$ |
|---|---:|---:|---:|---:|
| Calibrated thin-wall | 0.41082171 | $10^{-3}$ | $3.96421\times10^{-100}$ | $4.21608\times10^{-11}$ |
| Numerical flat bounce, same $f$ | 0.41082171 | $4.65747\times10^{-24}$ | $1.84632\times10^{-120}$ | $1-1.11265\times10^{-19}$ |
| Numerical flat bounce, recalibrated $f$ | 0.39553096 | $10^{-3}$ | $3.96421\times10^{-100}$ | $4.21608\times10^{-11}$ |

In SI units, $\Gamma=\varepsilon H^4/c^3$. In the fixed-$f$ case, the impact probability is evaluated as $-\operatorname{expm1}(-I)$ so that rounding $P_{\rm surv}$ to one does not hide the loss. For the target rate, the finite-time result recovers the $11/6$ transient of (5). All three cases yield growth of the expected physical volume in the late-time regime. For every positive rate, $P_{\rm surv}$ tends to zero in the infinite-time limit of the model.

~~~bash
python3 models/vpt_nucleation.py --time-years 1e14
~~~

## Survival, conversion, and percolation

The three questions must not be conflated:

| Quantity | Definition in the model | What it allows one to conclude |
| --- | --- | --- |
| Local survival | $P_{\rm surv}=e^{-I}$ for a comoving worldline | Whether the fraction of unreached worldlines drops and at what rate under the adopted assumptions. |
| Converted fraction | $f_{\rm conv}=1-f_F=1-e^{-I}$, in homogeneous expectation | The volume fraction converted at a point in time; does not identify the connectivity of the converted region. |
| Expected false volume | $a^3V_c e^{-I}$ | Whether expansion compensates the drop in false fraction within a finite comoving region. |
| Percolation | Connectivity property of the spatial union of bubbles | Whether a connected region spans the studied scale; depends on spatial distribution, expansion, wall speed, and initial conditions. |

The threshold $9/(4\pi)$ in (5) is a criterion for **expected physical volume** growth in the ideal de Sitter model. It is not the geometric percolation threshold, an individual survival probability, or a general condition for all cosmologies. To compute percolation, one must study the random geometry of bubbles (or an equivalent simulation) beyond the first moment of volume. Nor does a drop in the false fraction by itself demonstrate when the transition completes in a finite causal region.

## When to extend the model

Integral (1) accommodates prescribed $H(t)$, $\Gamma(t)$, and $v_w(t)$. Rates depending on local history, finite initial sizes, bubble-dependent wall speeds, collisions with plasma effects, wall gravity, and backreaction on $H(t)$ require extending the model and re-verifying the survival law.

## References

- A. H. Guth and E. J. Weinberg, "Could the Universe Have Recovered from a Slow First-Order Phase Transition?", *Nuclear Physics B* **212** (1983), 321–364. [doi:10.1016/0550-3213(83)90307-3](https://doi.org/10.1016/0550-3213(83)90307-3). Cosmological context for nucleation and metastable-phase volume.
- For the de Sitter specialization with finite-time survival and the reference numerical calculation in this repository, see [07 — Cosmology and Persistent Expansion](07-cosmology.md).
