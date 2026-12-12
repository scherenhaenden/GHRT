# 19 — CP, bariogénesis y EDM en GHRT: formulaciones condicionales

## Alcance y estado

Esta nota desarrolla el tema 15 de la hoja de ruta mediante dos benchmarks de EFT: una fuente derivativa asociada al campo de transición y un acoplamiento CP impar del Yukawa del top. Ninguno está seleccionado como parte de la acción GHRT. No existe aquí una solución térmica, un perfil de pared, un cálculo de transporte ni una predicción de la asimetría bariónica. La condición de Sakharov exige violación de número bariónico, violación de C y CP, y salida del equilibrio térmico; satisfacer una condición no demuestra las otras.

La referencia observacional para la asimetría es

$$
\eta_B \equiv \frac{n_B-n_{\bar B}}{n_\gamma}\simeq 6.1\times10^{-10}.
$$

Para una historia estándar tras la última entropización, la densidad de entropía es $s=(2\pi^2/45)g_{*s}T^3$. Tras el desacoplamiento de neutrinos, la relación estándar entre entropía y fotones da $s/n_\gamma\simeq7.04$, así que $Y_B\equiv n_B/s\simeq\eta_B/7.04\simeq8.7\times10^{-11}$. El factor depende de la historia de entropía y del desacoplamiento de neutrinos; si hay recalentamiento o decaimientos posteriores, hay que evolucionar $n_B$ y $s$ y no imponer este valor como condición inicial. El análisis combinado de CMB y BBN de [Pitrou et al.](https://doi.org/10.1088/1475-7516/2020/03/010) da $\eta=(6.129\pm0.039)\times10^{-10}$ en el análisis citado; [Planck 2018](https://arxiv.org/abs/1807.06209) determina la densidad bariónica cosmológica dentro del marco estadístico indicado en ese trabajo.

## Benchmark A: campo de transición y sesgo de esfalerones

Sea $\varphi$ un escalar real canónico de dimensión masa, y supóngase para esta parametrización que es impar bajo CP. Un operador gauge-invariante de dimensión cinco es

$$
\mathcal L_{\rm CP}^{(A)}
=\frac{\partial_\mu\varphi}{\Lambda_{B+L}}J_{B+L}^{\mu}
=-\frac{\varphi}{\Lambda_{B+L}}\partial_\mu J_{B+L}^{\mu}
+\text{término de borde}.
$$

La igualdad es integración por partes: se usa $\partial_\mu(\varphi J^\mu)=\partial_\mu\varphi J^\mu+\varphi\partial_\mu J^\mu$, y el término de divergencia total no cambia las ecuaciones locales con condiciones de borde apropiadas. En el Modelo Estándar, la corriente $B+L$ tiene anomalía electrodébil; por tanto, con esfalerones activos el fondo homogéneo produce un sesgo químico de orden $\mu_{B+L}=\dot\varphi/\Lambda_{B+L}$ (el signo depende de la convención del acoplamiento y de cómo se define el potencial químico). Dimensionalmente, $[\dot\varphi]=\text{masa}^2$ y $[\Lambda]=\text{masa}$, de modo que $[\mu]=\text{masa}$. La interacción no es una fuente bariónica si $\dot\varphi=0$. En una pared, la fuente depende del perfil espacio-temporal y de la velocidad de la pared en el plasma. La discusión clásica de generación durante transición electrodébil se encuentra en [Cohen, Kaplan y Nelson (1991)](https://doi.org/10.1016/0370-2693(91)91711-4); una formulación de acoplamiento derivativo como potencial químico se resume en [Cohen y Kaplan (1987)](https://doi.org/10.1016/0370-2693(87)91197-4).

La asignación CP debe declararse. Si $\varphi$ es CP-impar, el operador derivativo puede ser CP-par; entonces la violación necesaria para el sesgo procede del fondo evolutivo que selecciona un signo de $\dot\varphi$ (ruptura espontánea/condiciones de transición), no de que el operador sea automáticamente CP-impar. Si $\varphi$ es CP-par, ese acoplamiento es explícitamente CP-impar. En ambos casos hay que mostrar cómo se genera y mantiene el fondo apropiado, y qué evita que dominios con signos opuestos cancelen la asimetría global.

En una parametrización equivalente del sector anómalo puede escribirse

$$
\mathcal L_{\rm top}=\frac{c_W\varphi}{f_\varphi}\,
\frac{g^2}{32\pi^2}W^a_{\mu\nu}\widetilde W^{a\mu\nu},
\qquad [f_\varphi]=[\Lambda_{B+L}]=\text{masa},
$$

donde $\widetilde W^{a\mu\nu}=\tfrac12\epsilon^{\mu\nu\rho\sigma}W^a_{\rho\sigma}$. La densidad $W\widetilde W$ tiene dimensión cuatro. La relación entre los dos términos debe fijarse mediante la normalización explícita de la anomalía de la corriente y el número de generaciones. No se deben sumar ambos como fuentes independientes si solo representan la misma anomalía: se contaría dos veces el mismo acoplamiento. La base también puede contener corrientes no conservadas por interacciones adicionales; su divergencia y esos procesos deben declararse.

Una advertencia de selección: $J_{B-L}^\mu$ no es la corriente que violan los esfalerones electrodébiles del Modelo Estándar. Un acoplamiento $\partial_\mu\varphi J_{B-L}^\mu$ por sí solo no hace que los esfalerones generen $B-L$; en el límite de conservación exacta, la integración por partes lo reduce a una derivada total. Para usar $B-L$ hay que añadir y cuantificar interacciones que lo violen (por ejemplo, un sector de neutrinos con Majorana), o reformular el mecanismo. Esto concreta y limita el ansatz exploratorio de `docs/16-mathematical-audit-and-unification-architectures.md`.

Para un sesgo pequeño en equilibrio local, la respuesta de una especie relativista es $n_i-\bar n_i\simeq g_i\mu_i T^2/6$ para fermiones (y $g_i\mu_iT^2/3$ para bosones). La densidad bariónica final no se obtiene aplicando esta fórmula a una sola especie: requiere resolver la red de potenciales químicos, las reacciones rápidas que imponen equilibrio, la tasa de esfalerones y su congelación. Esquemáticamente,

$$
\dot n_B+3Hn_B
=S_{\rm CP}(z,t)-\Gamma_{\rm wash}(T)n_B,
\qquad
Y_B^{\rm final}=\left.\frac{n_B}{s}\right|_{\rm después\ de\ la\ última\ entropización}.
$$

$S_{\rm CP}$ no es un parámetro universal: debe derivarse del operador, la solución de burbuja y las ecuaciones de transporte. La salida requiere una transición suficientemente fuera del equilibrio y supresión del borrado bariónico en la fase rota. Para bariogénesis electrodébil convencional esto depende, entre otras cantidades, de $T_n$, $v(T)/T$, $v_w$, el ancho de pared $L_w$, el coeficiente CP y el contenido de partículas. Ninguno está fijado para GHRT.

## Benchmark B: operador CP impar en el Yukawa del top

Como alternativa gauge-invariante de dimensión seis, en una base con Yukawa de top real y positivo, considérese

$$
\mathcal L\supset -y_t\bar Q_3\widetilde H t_R
-\frac{C_{tH}}{\Lambda^2}(H^\dagger H)\bar Q_3\widetilde H t_R
+\text{h.c.},
\qquad \widetilde H=i\sigma_2H^*.
$$

El operador completo tiene dimensión seis. La parte $\operatorname{Im}C_{tH}$ es una fuente CP impar en esta base; una re-fase de campos puede trasladar fases entre operadores, por lo que un modelo completo debe formular invariantes CP y especificar los demás Yukawa. Para un fondo de pared $H=(0,h(z)/\sqrt2)^T$, el perfil de masa local es

$$
m_t(z)=\frac{y_t h(z)}{\sqrt2}
+\frac{C_{tH}h^3(z)}{2\sqrt2\Lambda^2}.
$$

Para hacer explícita la expansión, escribamos $m_t=a+b$, donde $a=y_th/\sqrt2$ y $b=C_{tH}h^3/(2\sqrt2\Lambda^2)$. Al primer orden en $1/\Lambda^2$,

$$
\operatorname{Im}(m_t^*m_t')
=\operatorname{Im}(a b'+b^*a')+O(\Lambda^{-4})
=\frac{y_t\operatorname{Im}C_{tH}}{2\Lambda^2}h^3h'
+O(\Lambda^{-4}).
$$

En efecto, $a b'=3y_tC_{tH}h^3h'/(4\Lambda^2)$ y $b^*a'=y_tC_{tH}^*h^3h'/(4\Lambda^2)$; al combinar sus partes imaginarias queda el factor $1/2$. Si $|C_{tH}|h^2/\Lambda^2\ll y_t$, entonces $|m_t|^2\simeq y_t^2h^2/2$ y

$$
\partial_z\arg m_t(z)\simeq
\frac{\operatorname{Im}C_{tH}}{y_t\Lambda^2}h(z)h'(z).
$$

Estas expresiones identifican una cantidad CP impar que varía en la pared; no son todavía la fuente de transporte ni $Y_B$. La conversión a densidades quiral/bariónica requiere un cálculo de transporte térmico coherente con el contenido de GHRT. La derivación EFT y la conexión cuantitativa entre operadores CP, ancho de pared, asimetría y EDM dependen de las hipótesis de transición y se ilustran en [Balázs, White y Yue (2017)](https://arxiv.org/abs/1612.01270). No se importan de ese trabajo sus parámetros de benchmark como si fueran predicciones GHRT.

## EDM: observable complementario, no límite directo sobre GHRT aún

La interacción de dipolo eléctrico de un fermión se normaliza como

$$
\mathcal L_{\rm EDM}=-\frac{i}{2}d_f\,
\bar f\sigma^{\mu\nu}\gamma^5f F_{\mu\nu}.
$$

Un coeficiente CP impar como $\operatorname{Im}C_{tH}$ puede inducir EDM leptónicos y hadrónicos mediante mezcla de operadores y diagramas de lazos, incluyendo contribuciones de tipo Barr–Zee. El operador de pared $\varphi W\widetilde W$ no proporciona por sí solo un valor numérico de $d_e$: la predicción depende de la masa y mezcla de $\varphi$, sus acoplamientos adicionales, el umbral EFT y la evolución de Wilson entre escalas. Deben calcularse conjuntamente EDM del electrón, neutrón y sistemas atómicos pertinentes.

Como referencia experimental vigente en el [resumen PDG 2025](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-conservation-laws.pdf), no se ha observado EDM permanente y los límites destacados son $|d_e|<4.1\times10^{-30}\,e\,\mathrm{cm}$ al 90% CL (HfF$^+$), $|d_n|<1.8\times10^{-26}\,e\,\mathrm{cm}$ al 90% CL y $|d_{^{199}\mathrm{Hg}}|<7.4\times10^{-30}\,e\,\mathrm{cm}$ al 95% CL. El resultado de HfF$^+$ procede de [Roussy et al. (2023)](https://doi.org/10.1126/science.adg4084). Estos son límites sobre observables de baja energía, no cotas universales sobre $C_{tH}$ o $c_W/f_\varphi$ sin fijar la teoría y su matching.

## Cálculo que falta para convertir el benchmark en resultado GHRT

1. Cerrar la acción de materia y transición sin duplicar el acoplamiento conforme y el portal de Higgs; definir paridades CP, simetrías, anomalías y escalas de corte.
2. Elegir un potencial térmico $V_{\rm eff}(H,\varphi,\chi;T)$ y obtener $T_n$, perfiles de pared, $L_w$, velocidad $v_w$, energía liberada y fracción de energía que pasa al plasma.
3. Calcular el transporte y las tasas de reacciones/esfalerones antes, durante y después de la transición, incluidos los procesos que lavan o violan $B-L$.
4. Evolucionar la densidad bariónica con la expansión y toda producción entrópica posterior; comprobar que el resultado final coincide con $\eta_B$ y es compatible con BBN y $N_{\rm eff}$.
5. Hacer matching y running de los operadores CP hasta escalas de EDM, calcular al menos $d_e$, $d_n$ y el observable atómico más sensible, y contrastar el mismo punto de parámetros con colisionadores.
6. Barrer parámetros y reportar una región simultáneamente viable, con incertidumbres de transporte y de transición. Un punto benchmark que alcance $\eta_B$ no demuestra viabilidad global.

## Conclusión

La arquitectura permite formular fuentes CP concretas y traducirlas, en principio, tanto a una asimetría bariónica como a EDM. El resultado alcanzado aquí es una parametrización y una derivación de los perfiles CP, no un mecanismo bariogénico GHRT. La observación de $\eta_B$ fija el objetivo; la transición térmica, el operador dominante, el contenido de partículas, el transporte y la supervivencia de la asimetría siguen sin estar determinados.
