# 19 — Lorentzian Continuation and Bubble Interior

**Status:** conditional geometric derivation; see [26 — Two-Field Gravitational CDL Bounce and Open-FLRW Interior](26-two-field-cdl-and-lorentzian-interior.md) and [models/two_field_cdl.py](../models/two_field_cdl.py) for the numerical $k=-1$ open-FLRW interior integrator from CDL pole data $(x_0, u_0)$. [32](32-compact-cdl-and-continuation.md) supplies a compact $V_F>0$ branch and finite-time continuation. The coupled physical spectrum, prefactor and hot history remain open. This note explains what is obtained if a regular ($O(4)$) bounce exists, and what additional calculations would be needed to call its interior a "daughter universe" or a "hot Big Bang."

## 1. Starting point and conventions

In natural units $c=\hbar=1$, consider two canonical scalars $\Phi^A=(\chi,\varphi)$, reduced Planck mass $M_{\rm Pl}$, Lorentzian signature $(-+++)$, and total potential $V(\chi,\varphi)$. The Euclidean $O(4)$ geometry used for a CDL candidate is

$$
ds_E^2=d\xi^2+b^2(\xi)d\Omega_3^2,\qquad \Phi^A=\Phi^A(\xi).
$$

The regular center of the profile is at a pole, which we choose as $\xi=0$:

$$
b(0)=0,\quad b'(0)=1,\quad \Phi^{A\prime}(0)=0,
\qquad b(\xi)>0\quad (\xi>0\text{ near the pole}).
$$

These conditions ensure that the origin has no conical tip and that the scalars are smooth. They are regularity data, not numerical field values: $\Phi^A(0)=\Phi^A_0$ must come from solving the Euclidean problem with the false-vacuum condition and appropriate boundary conditions.

## 2. From Euclidean symmetry to Lorentzian symmetry

The Euclidean 3-sphere can be written as

$$
d\Omega_3^2=d\psi^2+\sin^2\!\psi\,d\Omega_2^2.
$$

Analytic continuation of an angular coordinate, together with radial continuation from the pole, replaces spherical slices with hyperbolic slices. In the interior chart, proper time $t$ and the real scale factor $a(t)$ are defined by

$$
\xi=i t,\qquad d\Omega_3^2\longrightarrow- d\mathbb H_3^2,
\qquad a(t)=-i\,b(i t),\qquad \Phi_L^A(t)=\Phi_E^A(i t),
$$

with

$$
d\mathbb H_3^2=d\zeta^2+\sinh^2\!\zeta\,d\Omega_2^2.
$$

Thus the interior metric takes the open Friedmann–Lemaître–Robertson–Walker form (spatial curvature $k=-1$):

$$
ds_L^2=-dt^2+a^2(t)\left[d\zeta^2+\sinh^2\!\zeta\,d\Omega_2^2\right].
$$

The rule $a=-i b(i t)$ fixes the sign: since regularity gives $b(\xi)\sim\xi$, one obtains $a(t)\sim t>0$ for small positive times. If the continuation of a specific profile does not yield real, regular functions in this chart, there is no real interior cosmology described by this prescription without specifying another continuation or coordinates.

## 3. Local check at initial time

The Euclidean equation for each field is

$$
\Phi^{A\prime\prime}+3\frac{b'}b\Phi^{A\prime}=V_{,A}.
$$

Regularity implies $b\sim\xi$ and $\Phi^{A\prime}(0)=0$. To find the first nonconstant term, write $\Phi^A(\xi)=\Phi^A_0+c_A\xi^2+O(\xi^4)$. Then $\Phi^{A\prime}=2c_A\xi+O(\xi^3)$, $\Phi^{A\prime\prime}=2c_A+O(\xi^2)$, and the friction term approaches $6c_A$. The equation gives $8c_A=V_{,A}(\Phi_0)$, that is,

$$
\Phi^A_E(\xi)=\Phi^A_0+\frac{V_{,A}(\Phi_0)}8\xi^2+O(\xi^4),\qquad
\Phi^A_L(t)=\Phi^A_0-\frac{V_{,A}(\Phi_0)}8t^2+O(t^4).
$$

In particular, $\dot\Phi^A(0)=0$. The Euclidean Einstein equation

$$
b''=-\frac{b}{3M_{\rm Pl}^2}\left(\sum_A\Phi^{A\prime 2}+V\right)
$$

gives

$$
b(\xi)=\xi-\frac{V(\Phi_0)}{18M_{\rm Pl}^2}\xi^3+O(\xi^5),\qquad
a(t)=t+\frac{V(\Phi_0)}{18M_{\rm Pl}^2}t^3+O(t^5).
$$

These expansions are two independent checks of the continuation: the origin is regular, $a(0)=0$, $\dot a(0)=1$, and the sign of the cubic term matches the open-curvature cosmological equations.

## 4. Interior equations and initial data

Substituting the open metric into the Einstein and Klein–Gordon equations yields

$$
\left(\frac{\dot a}{a}\right)^2=\frac1{a^2}+\frac{1}{3M_{\rm Pl}^2}
\left[\frac12\sum_A\dot\Phi_A^2+V(\Phi)\right],
\qquad
\ddot\Phi_A+3\frac{\dot a}{a}\dot\Phi_A+V_{,A}=0.
$$

The first is the Friedmann constraint for $k=-1$; the $1/a^2$ term must not be dropped when initializing the evolution. The data at the regular pole are read from the continuation:

$$
a(0)=0,\quad \dot a(0)=1,\quad \Phi_A(0)=\Phi_{A,0},\quad\dot\Phi_A(0)=0,
$$

understood via the regular series above because $H=\dot a/a$ diverges as $1/t$ in open Big Bang coordinates. In a numerical integration, one starts at a small $t>0$ using the series and verifies that the Friedmann constraint is conserved. The values $\Phi_{A,0}$ are not freely chosen after solving the bounce: they are data determined by the bounce.

The canonical case of a constant-energy interior $V_0>0$, with the fields at an extremum, has $H_0^2=V_0/(3M_{\rm Pl}^2)$, $\dot\Phi_A=0$, and

$$
a(t)=H_0^{-1}\sinh(H_0t).
$$

Substituting this gives $(\dot a/a)^2=H_0^2+1/a^2$, which satisfies the open Friedmann equation exactly. At small times $a\simeq t$, curvature dominates; at large times the positive potential gives exponential expansion. If the interior ends in a minimum with $V<0$, that conclusion changes: expansion can halt and give way to collapse. The sign of the interior potential therefore matters as much as the existence of the bounce.

## 5. What is needed for an inflationary and hot history

The geometric continuation only provides initial data for classical evolution. For an inflationary stage, the potential must sustain sufficient expansion while the open curvature $1/a^2$ and kinetic energy become subdominant relative to $V$; furthermore, the slope and curvature of the potential must permit slow roll for the required number of e-folds. This is verified by integrating the equations above for the full potential and computing $N=\ln[a(t_f)/a(t_i)]$, not merely from the existence of a bubble.

A hot phase subsequently requires a matter sector and an explicit energy transfer from the oscillating or transitioning fields into radiation. If $\rho_{\rm rad}$ reaches thermal equilibrium with $g_{\ast}$ relativistic degrees of freedom, the temperature is computed as

$$
T_{\rm RH}=\left(\frac{30\rho_{\rm rad}}{\pi^2g_{\ast}}\right)^{1/4}
$$

in natural units. Total conservation must include the transfer term between fields and radiation; one cannot automatically identify the entire vacuum-energy difference with thermal radiation. Thereafter, nucleosynthesis, neutrino abundances, perturbations, and cosmological constraints of the specified scenario must be checked.

## 6. CDL bubble and "daughter universe" are not synonymous

The standard CDL solution describes, when the bounce and its continuation exist, an interior region with open symmetry inside the downward transition from a parent false vacuum. The FLRW chart is a geometric description of the interior; it does not by itself prove that there is an independent spacetime, sufficient inflation, reheating, a hot Big Bang, information transfer across the wall, or survival of observers.

The problem of creating from a low-energy space a high-energy bubble that inflates as a daughter universe is distinct. The works of Farhi–Guth and Farhi–Guth–Guven study classical obstacles and a quantum tunneling proposal with their own conditions and geometries. That situation is not obtained by simply inverting the continuation of a downward CDL bubble. To support an FGG-type creation claim, one would have to formulate its global data, wall, exterior and interior geometry, and quantum channel separately.

## 7. What remains to be computed for GHRT

The full potential $V(\chi,\varphi)$, its parent false vacuum, and its parameters must be fixed before finding the bounce. Next, one must solve the Euclidean equations, check regularity and the gravitational constraint, subtract the background action with the same boundary conditions, and study physical fluctuations. Only an accepted solution determines $(\chi_0,\varphi_0)$ for the continuation. One must then integrate the interior cosmology with any chosen matter coupling, demonstrate inflation/reheating if claimed, and confront its observables.

Two-field classical examples now exist for both zero and positive parent energy. The positive-energy runs count accelerated intervals after the scalar density exceeds open curvature. The global energy bound in [32, section 5](32-compact-cdl-and-continuation.md) excludes radiation domination for those three interiors as long as their potential and closed energy budget are maintained. The [reheating fluid model](30-coupled-reheating-and-baryogenesis.md) has independent initial data.

## References

- S. Coleman and F. De Luccia, "Gravitational Effects on and of Vacuum Decay," *Phys. Rev. D* **21**, 3305 (1980), [doi:10.1103/PhysRevD.21.3305](https://doi.org/10.1103/PhysRevD.21.3305).
- A. H. Guth and E. J. Weinberg, "Could the Universe Have Recovered from a Slow First-Order Phase Transition?", *Nucl. Phys. B* **212** (1983), [doi:10.1016/0550-3213(83)90307-3](https://doi.org/10.1016/0550-3213(83)90307-3).
- E. Farhi and A. H. Guth, "An obstacle to creating a universe in the laboratory," *Phys. Lett. B* **183** (1987), [doi:10.1016/0370-2693(87)90429-1](https://doi.org/10.1016/0370-2693(87)90429-1).
- E. Farhi, A. H. Guth, and J. Guven, "Is it possible to create a universe in the laboratory by quantum tunneling?", *Nucl. Phys. B* **339** (1990), [doi:10.1016/0550-3213(90)90357-J](https://doi.org/10.1016/0550-3213(90)90357-J).
