## English Summary

This package performs a joint exploratory calculation of late-time Jordan-frame cosmological expansion and static spherical overdensity screening in the positive-branch symmetron model (`beta_v = 1`, symmetry breaking at `a_* = 0.25`, `Omega_m = 0.315`, `Omega_Lambda = 0.685`, `H_ref = 67.4 km/s/Mpc`), sharing an immutable `SymmetronParams` configuration across both scales.

- **Solvers & sweep**: `calculo.py` defines `SymmetronParams`, `cosmology(...)` (DOP853 from `a_E = 0.32` to `1` with PCHIP interpolation on `z_J in [0, 2]`), and `sphere(...)` (two-domain `solve_bvp` with exterior Yukawa-tail boundary condition and domain validation). `segundo.py` evaluates the `M/M_Pl = 1e-4` benchmark (`fondo_B.csv`, `esferas_B.csv`, `perfil_B_*.csv`), and `barrido.py` sweeps 10 values of `M/M_Pl` into `conjunto.csv`.
- **Key scaling identity**: For fixed `(beta_v, a_*, Omega_m, Omega_Lambda)`, the interior overdensity weight `K = 6 * Phi / (M/M_Pl)^2` and potential height `Delta U / rho_DE,ref` satisfy `K * (Delta U / rho_DE,ref) = 3 * Omega_m * beta_v^2 * Phi / (2 * Omega_Lambda * a_*^3)`.
- **Report & regression tests**: `informe.py` exposes `extract_report_metrics(base_dir)` (stdlib-only) and `build_pdf(base_dir)` to generate `GHRT-expansion.pdf`. Run `python3 -B -m unittest tests/test_expansion_screening_package.py -v` from the repository root to verify parameter identities, mesh convergence, profile residuals, and report metrics.

---

# GHRT | Expansión y apantallamiento con parámetros compartidos
12 de diciembre de 2026 · Cálculo exploratorio independiente sobre [master 9120625](https://github.com/scherenhaenden/GHRT/tree/9120625e805fdbd9468297efaa3dcbfa0da88749). No modifica el repositorio.

## 1. Reproducir
Desde la carpeta descomprimida, en un entorno Python 3.12 con pip, ejecutar en este orden

    python -m pip install -r requirements.txt
    python calculo.py > registro.txt
    python segundo.py > registro_B.txt
    python barrido.py > registro_barrido.txt
    python informe.py

Las entradas físicas están al comienzo de calculo.py. segundo.py cambia M y recalcula sus cantidades dependientes. barrido.py reutiliza las dos historias de referencia ya escritas y calcula ocho más. Rehacer los tres pasos al modificar entradas. Las versiones están en requirements.txt. Las cifras de consola usan punto decimal. No se descargan datos científicos.

## 2. Qué se fija
Las referencias internas son docs/foundations/01-single-action.md, docs/foundations/04-review-completion.md y docs/ghrt-aspects-4-5-6-derivations.md. Tomo la rama clásica φ=0, φ'=0 (consistente por paridad, estabilidad transversal condicionada a a_eff>0), v_J=0, vacío renormalizado total en la constante de U. Supongo que todo el polvo, incluida la materia oscura, se acopla igual. Es una elección adicional. Universo plano tardío, sin radiación, neutrinos relativistas ni perturbaciones cosmológicas. Masa de Planck reducida, c=ℏ=1. Convención de energía con mínimo del cuártico a cero antes de sumar la constante.

    A = exp(χ²/(2M²)), U = 3 Mpl² Href² L + λ(χ²−v²)²/4
    m = M/Mpl, βv = Mpl v/M² = 1, v/Mpl = βv m², μ² = λv²
    ρ* = 3 Mpl² Href² Ωm a_E⁻³, ρE = Aρ*, Ωm = 0.315
    Ueff''(0) = −μ² + ρ*/M²
    a* = 0.25  ⇒  μ²/Href² = 3Ωm/(a*³ m²), λ = μ²/v²

Href=67.4 km/s/Mpc. L=0.685 para el caso calibrado y L=0 para el control. La normalización de materia se conserva incluso en el control. Ωm es aquí un coeficiente de referencia y no la fracción crítica recalculada de cada solución. Los valores cosmológicos de referencia son los del repositorio, motivados por Planck 2018. El valor de M se elige para explorar la supresión. En cada fila se usa el mismo M, v, μ, λ y A en fondo y esfera. Entre filas se mantiene βv y a* y, por tanto, se modifica la familia de potenciales.

## 3. De la acción al fondo
Las unidades del código son Mpl=Href=1 para las ecuaciones reescaladas. Las densidades numéricas se dividen por Mpl² Href². Defino N=ln a_E, u=χ/v, w=du/dN, p=v/Mpl, b=(βv m)², d=(a*/a_E)³, E=H_E/Href. La ecuación de Klein–Gordon para polvo tiene fuente −αρE con α=χ/M². Friedmann elimina la variable H y Raychaudhuri da h.

    A = exp(bu²/2), D = 3Ωm exp(−3N) A
    E² = [D + 3L + (μ/Href)² p² (1−u²)²/4] / [3−p²w²/2]
    h = d ln E/dN = −(D/E² + p²w²)/2
    w' = −(3+h)w − (μ/Href)² u (u²−1+d A) / E²

Integro con DOP853 de a_E=0.32 a 1. Selecciono la rama positiva después de la ruptura. Para resolver la rigidez trabajo con y=u−g, g=√(1−d), g'=3d/(2g), g''=−3g'−(g')²/g. Inicializo y'=0 e impongo y''=0 inicialmente por búsqueda de raíz. Así no impongo u=g durante la evolución. Cada control usa la misma regla inicial, con el fondo que le corresponde. En semilla.csv perturbo u inicial en +0.0001 para M/Mpl=0.0003. El paso inicial de 10⁻⁵ en N evita que el primer ensayo del integrador se salga del régimen oscilatorio. No se ha simulado la transición ni la selección de dominios.

    C = 1 + b u w, C' = b(w²+u w')
    1+zJ = A(0) exp(−N)/A(N), HJ/Href = E C/A
    qJ = −1 − [h − b u w + C'/C]/C
    Href_LCDM(z)/Href = √[Ωm(1+z)³ + 0.685]

Son identidades de a_J=A a_E y dt_J=A dt_E. La comparación se hace al mismo zJ, con C positivo. 50 001 muestras uniformes en N y salida interpolada mediante PCHIP en 401 puntos de zJ de 0 a 2. Las desviaciones muy pequeñas solo significan casi degeneración de estos dos fondos idealizados.

## 4. Del campo cosmológico al perfil
Cada fondo entrega u_b=u(N=0). Se superpone una esfera uniforme de radio físico de Einstein R=1 kpc y exceso de densidad auxiliar Δρ*. En gravedad débil defino Φ=G ΔM*/(R c²), con ΔM*=4πΔρ* R³/3 en unidades naturales. La fuente de Newton se aproxima con esa masa auxiliar. Correcciones de orden A−1, energía escalar en la métrica y retroacción de la sonda quedan fuera. Se resta la ecuación de fondo para que el campo lejano reproduzca u_b aunque no esté exactamente en el mínimo. Aproximación cuasiestática a z=0. No se linealiza el perfil interior ni el exterior cercano.

    x=r/R, t=ln x, k=μR=(μ/Href) RHref/c,
    f(u)=u[u²−1+a*³ exp(bu²/2)], K=Δρ*R²/M²=6Φ/m²
    u_tt + u_t = x² { k²[f(u)−f(u_b)] + K u A(u) Θ(1−x) }

El término K se obtiene usando G=1/(8π Mpl²). Dos dominios empalmados en x=1 conservan u y u_t. En x=10⁻⁶ uso u_t=0 y en x_max=1+18/(m_b R) impongo u_t=−(1+m_b R x_max)(u−u_b) con m_b R=k√f'(u_b). Es la cola Yukawa linealizada lejos del cuerpo. solve_bvp usa colocación y tolerancia 10⁻⁸. El radio exterior es un truncamiento numérico de la ecuación estática.

La aceleración escalar de una partícula no apantallada es −∇ln A. Su razón a la atracción newtoniana de la sobredensidad es b u u_t x/Φ fuera y b u u_t/(Φ x²) dentro. Se informa el valor a 2R. La referencia puntual lineal es 2(βv u_b)²(1+2m_b R)exp(−2m_b R). La fracción respecto a esa referencia y la fracción respecto a Newton tienen denominadores distintos. Un resultado pequeño para la esfera densa no implica que la fuerza sea pequeña en objetos difusos.

## 5. Relación que restringe la búsqueda
La altura potencial desde u=0 hasta el mínimo a densidad nula es ΔU=μ²v²/4. Para ρDE,ref=3 Mpl² Href² ΩΛ,

    D_U = ΔU/ρDE,ref = Ωm βv² m²/(4 ΩΛ a*³)
    K D_U = 3 Ωm βv² Φ/(2 ΩΛ a*³)

Es una identidad de esta parametrización. Con Φ=10⁻⁶ y βv=1 el producto vale 4.4146×10⁻⁵. Para K≥100 implica D_U≤4.415×10⁻⁷. K mide el término de densidad interior, no es la razón de fuerzas. ΔU cuantifica una escala de energía del potencial y no una cota universal a toda la energía del campo. Al variar βv, a*, el potencial o la rama cambian las conclusiones. No es un teorema sobre toda GHRT.

## 6. Archivos y comprobaciones
- conjunto.csv contiene los 10 cálculos conjuntos, cada uno a dos profundidades. Las columnas Fchi_FN son cocientes, no porcentajes. El máximo de desviación usa 401 puntos.
- fondo.csv, fondo_fino.csv, sin_constante.csv, semilla.csv corresponden a m=0.0003. fondo_B.csv y sin_constante_B.csv a m=0.0001. HJ está en km/s/Mpc.
- esferas.csv contiene 6 profundidades para m=0.0003 y otras 18 soluciones auxiliares con fondo fijado al mínimo estático local para tres valores de m. Estas últimas son diagnósticas y no se usan en conjunto.csv. esferas_B.csv tiene seis casos y repite el de Φ=10⁻⁶ con precisión reforzada en su última fila. esfera_fina.csv repite el de m=0.0003. perfil*.csv contiene cortes radiales.
- Se redujo diez veces la tolerancia relativa del fondo para m=0.0003. Se duplicó la extensión exterior, se redujo a la mitad el radio interno y se endureció diez veces la tolerancia radial para ambas esferas de Φ=10⁻⁶. El residual del solver no es una incertidumbre física.
- No se ha ajustado una verosimilitud ni modelado el entorno del Sistema Solar. Las fuentes de 1 kpc son idealizaciones. El criterio del 1 % sirve únicamente para comparar filas. Permanecen abiertos crecimiento, lentes, carga de la sonda, historia inicial, estabilidad cuántica y VPT.

## Referencias
[Hinterbichler y Khoury, simetrón](https://arxiv.org/abs/1001.4525) · [Hinterbichler et al., cosmología](https://arxiv.org/abs/1107.2112) · [Wang, Hui y Khoury, límites del mecanismo](https://arxiv.org/abs/1208.4612) · [Planck 2018 VI](https://arxiv.org/abs/1807.06209). Los cálculos y el barrido de este paquete son propios.
