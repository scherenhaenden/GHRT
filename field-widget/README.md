# GHRT Field Explorer

Self-contained browser widget for exploring how a matter source changes an effective scalar field and its visible field lines.

## Run locally

Open `index.html` in a current desktop or mobile browser. It has no build step, network dependency, or external assets.

## What the controls do

The gravity view solves, on a finite 2D square with zero-value boundary conditions,

```
∇²χ − m²χ = −g ρ
```

using in-place Gauss–Seidel relaxation. The source is two same-sign Gaussian density peaks. The displayed trace weight is the idealized monoenergetic factor `g = 1 − (v/c)²`. Radius sets the Gaussian width, density sets source amplitude, separation sets peak locations, and `m` controls the screening length. Contours show `χ`; streamlines follow `−∇χ`.

This equation is an illustrative, static, linear scalar-response toy model. It is not the full GHRT action or a relativistic gravitational-wave solver. In particular, changing the control called “rapidez” changes the source by the ideal-gas trace factor only. It does not implement Lorentz contraction, anisotropic stress, or retarded field propagation. The boundary conditions and finite box affect the outer field.

The gluon view draws a qualitative flux tube between opposite sources. Separation, size, density and a display-only tube-width control change the drawing. It does not solve Yang–Mills equations, lattice QCD, string breaking, hadronization, or the trace anomaly. Its visual intensity has no calibrated physical units. A physical gluon-field model and a coupling between it and GHRT's `χ` require an explicit action and boundary/initial conditions.

## Next model step

To add actual propagating gravitational waves, select a metric perturbation equation, source stress tensor and boundary/initial data, then solve the retarded wave problem. A gluonic field simulation requires an SU(3) gauge-field formulation and appropriate numerical method. The widget keeps these distinct from the present scalar field-line display.
