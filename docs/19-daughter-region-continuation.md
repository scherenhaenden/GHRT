# 19 — Continuación Lorentziana e interior de burbuja

**Estado:** derivación geométrica condicional. No se ha calculado una solución CDL gravitatoria para el potencial GHRT de dos campos. Este apunte explica qué se obtiene si existe un rebote regular (O(4)), y qué cálculos adicionales harían falta para llamar “universo hijo” o “Big Bang caliente” a su interior.

## 1. Punto de partida y convenciones

En unidades naturales $c=\hbar=1$, consideremos dos escalares canónicos $\Phi^A=(\chi,\varphi)$, masa de Planck reducida $M_{\rm Pl}$, firma Lorentziana $(-+++)$ y potencial total $V(\chi,\varphi)$. La geometría euclidiana $O(4)$ usada para un candidato CDL es

$$
ds_E^2=d\xi^2+b^2(\xi)d\Omega_3^2,\qquad \Phi^A=\Phi^A(\xi).
$$

El centro regular del perfil está en un polo, que elegimos como \(\xi=0\):

$$
b(0)=0,\quad b'(0)=1,\quad \Phi^{A\prime}(0)=0,
\qquad b(\xi)>0\quad (\xi>0\text{ cerca del polo}).
$$

Estas condiciones hacen que el origen no tenga una punta cónica y que los escalares sean suaves. Son datos de regularidad, no valores numéricos de los campos: \(\Phi^A(0)=\Phi^A_0\) debe salir de resolver el problema euclidiano con la condición del falso vacío y las condiciones de borde apropiadas.

## 2. De la simetría euclidiana a la simetría Lorentziana

La 3-esfera euclidiana puede escribirse como

$$
d\Omega_3^2=d\psi^2+\sin^2\!\psi\,d\Omega_2^2.
$$

La continuación analítica de una coordenada angular, junto con la continuación radial desde el polo, cambia las hojas esféricas por hojas hiperbólicas. En la carta interior se define el tiempo propio \(t\) y el factor de escala real \(a(t)\) mediante

$$
\xi=i t,\qquad d\Omega_3^2\longrightarrow- d\mathbb H_3^2,
\qquad a(t)=-i\,b(i t),\qquad \Phi_L^A(t)=\Phi_E^A(i t),
$$

con

$$
d\mathbb H_3^2=d\zeta^2+\sinh^2\!\zeta\,d\Omega_2^2.
$$

Así la métrica interior toma la forma abierta de Friedmann–Lemaître–Robertson–Walker (curvatura espacial \(k=-1\)):

$$
ds_L^2=-dt^2+a^2(t)\left[d\zeta^2+\sinh^2\!\zeta\,d\Omega_2^2\right].
$$

La regla \(a=-i b(i t)\) fija el signo: como la regularidad da \(b(\xi)\sim\xi\), se obtiene \(a(t)\sim t>0\) para tiempos pequeños positivos. Si la continuación de un perfil concreto no produce funciones reales y regulares en esta carta, no hay una cosmología interior real descrita por esta prescripción sin especificar otra continuación o coordenadas.

## 3. Comprobación local en el tiempo inicial

La ecuación euclidiana para cada campo es

$$
\Phi^{A\prime\prime}+3\frac{b'}b\Phi^{A\prime}=V_{,A}.
$$

Regularidad implica \(b\sim\xi\) y \(\Phi^{A\prime}(0)=0\). Para ver el primer término no constante, escribimos \(\Phi^A(\xi)=\Phi^A_0+c_A\xi^2+O(\xi^4)\). Entonces \(\Phi^{A\prime}=2c_A\xi+O(\xi^3)\), \(\Phi^{A\prime\prime}=2c_A+O(\xi^2)\), y el término de fricción tiende a \(6c_A\). La ecuación da \(8c_A=V_{,A}(\Phi_0)\), es decir,

$$
\Phi^A_E(\xi)=\Phi^A_0+\frac{V_{,A}(\Phi_0)}8\xi^2+O(\xi^4),\qquad
\Phi^A_L(t)=\Phi^A_0-\frac{V_{,A}(\Phi_0)}8t^2+O(t^4).
$$

En particular \(\dot\Phi^A(0)=0\). La ecuación euclidiana de Einstein

$$
b''=-\frac{b}{3M_{\rm Pl}^2}\left(\sum_A\Phi^{A\prime 2}+V\right)
$$

da

$$
b(\xi)=\xi-\frac{V(\Phi_0)}{18M_{\rm Pl}^2}\xi^3+O(\xi^5),\qquad
a(t)=t+\frac{V(\Phi_0)}{18M_{\rm Pl}^2}t^3+O(t^5).
$$

Estas expansiones son dos comprobaciones independientes de la continuación: el origen es regular, \(a(0)=0\), \(\dot a(0)=1\), y el signo del término cúbico coincide con las ecuaciones cosmológicas de curvatura abierta.

## 4. Ecuaciones y datos iniciales del interior

Sustituyendo la métrica abierta en las ecuaciones de Einstein y Klein–Gordon se obtiene

$$
\left(\frac{\dot a}{a}\right)^2=\frac1{a^2}+\frac{1}{3M_{\rm Pl}^2}
\left[\frac12\sum_A\dot\Phi_A^2+V(\Phi)\right],
\qquad
\ddot\Phi_A+3\frac{\dot a}{a}\dot\Phi_A+V_{,A}=0.
$$

La primera es la restricción de Friedmann para \(k=-1\); el término \(1/a^2\) no debe borrarse al inicializar la evolución. Los datos del polo regular se leen de la continuación:

$$
a(0)=0,\quad \dot a(0)=1,\quad \Phi_A(0)=\Phi_{A,0},\quad\dot\Phi_A(0)=0,
$$

entendidos mediante las series regulares anteriores porque \(H=\dot a/a\) diverge como \(1/t\) en las coordenadas del Big Bang abierto. En una integración numérica se inicia a un \(t>0\) pequeño con la serie, y se comprueba que la restricción de Friedmann se conserve. Los valores \(\Phi_{A,0}\) no se eligen libremente después de resolver el rebote: son datos que el rebote determina.

El caso canónico de un interior de energía constante \(V_0>0\), con los campos en un extremo, tiene \(H_0^2=V_0/(3M_{\rm Pl}^2)\), \(\dot\Phi_A=0\) y

$$
a(t)=H_0^{-1}\sinh(H_0t).
$$

Al sustituirlo, \((\dot a/a)^2=H_0^2+1/a^2\), que satisface exactamente Friedmann abierta. A tiempos pequeños \(a\simeq t\), domina la curvatura; a tiempos grandes el potencial positivo da expansión exponencial. Si el interior termina en un mínimo con \(V<0\), esa conclusión cambia: la expansión puede detenerse y dar paso a un colapso. El signo del potencial interior, por tanto, importa tanto como la existencia del rebote.

## 5. Qué se necesita para una historia inflacionaria y caliente

La continuación geométrica solo da datos iniciales para evolución clásica. Para una etapa inflacionaria, el potencial debe sostener suficiente expansión mientras se vuelven subdominantes la curvatura abierta \(1/a^2\) y la energía cinética frente a \(V\); además, la pendiente y curvatura del potencial deben permitir rodadura lenta durante el número de e-folds requerido. Esto se verifica integrando las ecuaciones anteriores para el potencial completo y calculando \(N=\ln[a(t_f)/a(t_i)]\), no por el mero hecho de que exista una burbuja.

Una fase caliente requiere después un sector de materia y una transferencia explícita de energía desde los campos oscilantes o en transición hacia radiación. Si \(\rho_{\rm rad}\) alcanza equilibrio térmico con \(g_*\) grados de libertad relativistas, la temperatura se calcula como

$$
T_{\rm RH}=\left(\frac{30\rho_{\rm rad}}{\pi^2g_*}\right)^{1/4}
$$

en unidades naturales. La conservación total debe incluir el término de transferencia entre campos y radiación; no se puede identificar automáticamente toda la diferencia de energía de vacío con radiación térmica. Luego deben comprobarse nucleosíntesis, abundancias de neutrinos, perturbaciones y restricciones cosmológicas del escenario especificado.

## 6. Burbuja CDL y “universo hijo” no son sinónimos

La solución CDL estándar describe, cuando el rebote y su continuación existen, una región interior con simetría abierta dentro de la transición descendente desde un falso vacío padre. La carta FLRW es una descripción geométrica del interior; no prueba por sí sola que haya un espacio-tiempo independiente, una inflación suficiente, recalentamiento, un Big Bang caliente, transferencia de información a través de la pared o supervivencia de observadores.

El problema de crear desde un espacio de baja energía una burbuja de alta energía que se infle como universo hijo es distinto. Los trabajos de Farhi–Guth y Farhi–Guth–Guven estudian obstáculos clásicos y una propuesta de túnel cuántico con condiciones y geometrías propias. No se obtiene esa situación invirtiendo sin más la continuación de una burbuja CDL descendente. Para sostener una afirmación de creación tipo FGG habría que formular sus datos globales, pared, geometría exterior e interior y canal cuántico por separado.

## 7. Qué falta calcular para GHRT

El potencial \(V(\chi,\varphi)\) completo, su falso vacío padre y los parámetros deben fijarse antes de encontrar el rebote. Después hay que resolver las ecuaciones euclidianas, comprobar regularidad y la restricción gravitatoria, restar la acción del fondo con las mismas condiciones de borde y estudiar las fluctuaciones físicas. Solo una solución aceptada determina \((\chi_0,\varphi_0)\) para la continuación. A continuación hace falta integrar la cosmología interior con cualquier acoplamiento a materia elegido, demostrar inflación/recalentamiento si se afirman, y confrontar sus observables.

En este repositorio existen ecuaciones euclidianas candidatas y un benchmark plano de una dimensión, pero no una solución gravitatoria CDL de dos campos para GHRT. Por tanto, las expresiones de este apunte son una receta condicional verificable y no una predicción de tasa, historia térmica ni universo hijo.

## Referencias

- S. Coleman y F. De Luccia, “Gravitational Effects on and of Vacuum Decay,” *Phys. Rev. D* **21**, 3305 (1980), [doi:10.1103/PhysRevD.21.3305](https://doi.org/10.1103/PhysRevD.21.3305).
- A. H. Guth y E. J. Weinberg, “Could the Universe Have Recovered from a Slow First-Order Phase Transition?”, *Nucl. Phys. B* **212** (1983), [doi:10.1016/0550-3213(83)90307-3](https://doi.org/10.1016/0550-3213(83)90307-3).
- E. Farhi y A. H. Guth, “An obstacle to creating a universe in the laboratory,” *Phys. Lett. B* **183** (1987), [doi:10.1016/0370-2693(87)90429-1](https://doi.org/10.1016/0370-2693(87)90429-1).
- E. Farhi, A. H. Guth y J. Guven, “Is it possible to create a universe in the laboratory by quantum tunneling?”, *Nucl. Phys. B* **339** (1990), [doi:10.1016/0550-3213(90)90357-J](https://doi.org/10.1016/0550-3213(90)90357-J).

