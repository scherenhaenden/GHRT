# GHRT · Laboratorio 3D

Abre index.html sin servidor ni dependencias. Arrastra para girar los objetos en proyección ortográfica. Usa Vista frontal para comparar perfiles. Cada escena conserva sus ajustes durante la sesión. Mapa 2D abre mapa.html.

| Escena | Qué explorar |
|---|---|
| Traza | Fracción de la energía que contribuye a la traza de un gas ideal |
| Cavidad | Umbral de la solución estática entre paredes |
| Fuerza | Corrección lineal respecto a Newton |
| Barrera | Extremos del potencial al variar el parámetro a |
| Burbuja | Propagación comóvil de la pared en de Sitter |
| Fondo | Volumen esperado de la fase inicial |
| Materia | Respuesta escalar al desplazar dos gaussianas |
| Ondas | Onda plana prescrita de polarización + |
| Gluones | Tubo de flujo ilustrativo entre dos cargas |

## Experimento reproducible

En Gluones, pulsa Centrar. Con grosor 0,52 y radio 0,25 el marcador cabe dentro del tubo sin tocar su superficie. Aumenta el radio o reduce el grosor. El contador estima cuántas de las 24 líneas longitudinales tocan la esfera muestreando 201 puntos por línea. Puede perder contactos tangenciales. La densidad cambia la opacidad y la masa relativa 4πρR³/3. El conteo es geométrico y no mide transmisión, fuerza ni probabilidad.

En Ondas se aplica h = A cos(2π(x/λ − fase)) a los radios transversales mediante factores 1 ± h/2. La amplitud está exagerada. El marcador comparte el reloj visual y no produce ni dispersa la onda.

En Materia se suman dos soluciones estáticas en espacio tridimensional infinito. Para distancia r a cada centro y β = v/c, la convolución de Yukawa con una gaussiana se escribe mediante el núcleo de calor y el cambio s = σ/√(σ²+2t).

    χ(r) = ρ(1−β²)σ² ∫₀¹ exp[−m²σ²(s⁻²−1)/2 − r²s²/(2σ²)] ds

Se usan 64 puntos medios y una tabla radial interpolada. La altura comprime la respuesta con asinh(15χ). Al llevar β a 1 la fuente desaparece. El desplazamiento recorre equilibrios sucesivos. El mapa 2D tiene otras condiciones de contorno. Estas escenas no prueban la compatibilidad cosmológica ni el apantallamiento no lineal.

## Mapa 2D heredado



The gravity view solves, on a finite 2D square with zero-value boundary conditions,

```
∇²χ − m²χ = −g ρ
```

using in-place Gauss–Seidel relaxation. The source is two same-sign Gaussian density peaks. The displayed trace weight is the idealized monoenergetic factor `g = 1 − (v/c)²`. Radius sets the Gaussian width, density sets source amplitude, separation sets peak locations, and `m` controls the screening length. Contours show `χ`; streamlines follow `−∇χ`.

This equation is an illustrative, static, linear scalar-response toy model. It is not the full GHRT action or a relativistic gravitational-wave solver. In particular, changing the control called “rapidez” changes the source by the ideal-gas trace factor only. It does not implement Lorentz contraction, anisotropic stress, or retarded field propagation. The boundary conditions and finite box affect the outer field.

The gluon view draws a qualitative flux tube between opposite sources. Separation, size, density and a display-only tube-width control change the drawing. It does not solve Yang–Mills equations, lattice QCD, string breaking, hadronization, or the trace anomaly. Its visual intensity has no calibrated physical units. A physical gluon-field model and a coupling between it and GHRT's `χ` require an explicit action and boundary/initial conditions.

## Next model step

To add actual propagating gravitational waves, select a metric perturbation equation, source stress tensor and boundary/initial data, then solve the retarded wave problem. A gluonic field simulation requires an SU(3) gauge-field formulation and appropriate numerical method. The widget keeps these distinct from the present scalar field-line display.
