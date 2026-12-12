# Topic 8 — GHRT-VPT phase diagram versus density

**Status:** exact algebraic classification of minima of a toy potential and reproducible sweep. Not a nucleation rate or an observational prediction.

We take $U_{\rm eff}=U_0+E_{\ast}^4 W(y;a)$, $W=ay^2/2-y^4/4+y^6/6$, $y=\chi/f$, and $a=a_0+q(f/M)^2$, $q=\rho_{\ast}/E_{\ast}^4\ge0$. $\rho_{\ast}$ is the auxiliary density of non-relativistic matter, not the total Friedmann density; ideal radiation cannot be substituted without computing its thermal trace.

## Derivation and classification

The derivative factors as $W_{,y}=y(a-y^2+y^4)$. Setting $z=y^2$, the nonzero extrema satisfy $z_\pm=(1\pm\sqrt{1-4a})/2$. Near $a=0$ the code uses $z_-=2a/(1+\sqrt{1-4a})$ to avoid catastrophic cancellation in the small root. The second derivative at the extrema is $2z_\pm(2z_\pm-1)$. For $0<a<1/4$, $z_-$ is a barrier and $z_+$ is an outer minimum, while the origin is also a minimum.

Substituting $a=z-z^2$ into the potential at an extremum gives $W(\sqrt z)-W(0)=z^2(3-4z)/12$. Hence degeneracy occurs at $z_+=3/4$, i.e., $a=3/16$. For $0<a<3/16$ the origin is metastable; for $3/16<a<1/4$ it is the lower-energy minimum. At $a=1/4$ the barrier and outer minimum merge with zero curvature; for $a>1/4$ only the origin remains. At $a=0$, the $-y^4/4$ term renders the origin unstable even though its quadratic curvature vanishes.

The canonical squared mass is $m^2=(E_{\ast}^4/f^2)W_{,yy}$. Curvature, energy ordering, and lifetime are distinct quantities: this calculation does not obtain a rate.

## Density mapping and numerical check

A threshold $a_c$ corresponds to $q_c=(a_c-a_0)/(f/M)^2$ and $\rho_{\ast,c}=E_{\ast}^4(M^2/f^2)(a_c-a_0)$, only if $a_c\ge a_0$. For $a_0=0.180$, $f/M=1$: degeneracy occurs at $q=0.0075$, merging at $q=0.0700$, and loss of stability of the origin lies outside the $q\ge0$ range. With the sign of the model, increasing density raises $a$; emptying a cavity only brings it down to $a_0$ and does not cross below.

Reproduce with `python3 models/vpt_phase_diagram_sweep.py --a0 0.18 --f-over-m 1 --q-max 0.1 --steps 21`. The script computes roots of the quadratic, classifies by curvature, compares energies, and converts each $q$ into $a(q)$. Internal assertions check the extrema at $a=0.18$, exact degeneracy, and critical densities. The sweep prints CSV and uses only the standard library.

In the CSV, $\texttt{delta\_W}=W(y_+)-W(0)$ and the energy released in a decay from the origin is $\Delta U=-E_{\ast}^4\,\texttt{delta\_W}$. To preserve the sign on both sides of degeneracy, we evaluate $W(y_+)-W(0)=z_+^2(a-3/16)/[3(z_+-1/4)]$, which vanishes identically at $a=3/16$.

The mapping in $q$ assumes the quadratic matter term, valid as an expansion when $|fy/M|\ll1$. With the full exponential coupling of a field, the term becomes $q[\exp((f/M)^2z/2)-1]$. For $a_0=0.180$ and $f/M=1$, solving stationarity and energy equality jointly gives $q_{\rm deg}\simeq0.006184$. Maximizing $q(z)=(z-z^2-a_0)e^{-z/2}$ gives $q_{\rm merge}\simeq0.054755$. The [flat scan and calibration](topic9-flat-o4-bounce-scan.md) use the sextic potential. If the matter calibration is applied, changing $f$ at fixed $M,q,a_0$ also changes $a=a_0+q(f/M)^2$ and requires recomputing the bounce. In the reference calibration $q=0$, so $a=a_0$ in both fits.
