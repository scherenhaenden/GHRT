# 18 — Expansión global y supervivencia de la fase original

## Alcance y supuestos

Este apunte relaciona tres cantidades distintas durante la conversión de una fase metaestable: la probabilidad de que una línea de universo permanezca en la fase original, la fracción física esperada que sigue en esa fase y el volumen físico esperado de dicha fase. El resultado depende de una cinemática de burbujas y de una ley estocástica de nucleación; no es una consecuencia de la tasa Γ por sí sola.

Tomamos un fondo FLRW espacialmente plano,

\[
ds^2=-dt^2+a^2(t)\,d\mathbf{x}^2,\qquad H(t)=\frac{\dot a}{a}>0,
\]

con una lámina inicial homogénea en \(t_i\) en la fase original. Usamos unidades naturales \(c=1\), nucleación homogénea e isotrópica con tasa \(\Gamma(t)\) por unidad de volumen físico y tiempo propio, burbujas de radio inicial despreciable y una rapidez de pared \(0\leq v_w(t)\leq1\) medida por observadores comóviles. Suponemos que las paredes avanzan hacia fuera y que la historia del fondo y \(\Gamma(t)\) están especificadas. La sección de supervivencia en [07 — Cosmology and Persistent Expansion](07-cosmology.md) es el caso de Sitter con \(H\), \(\Gamma\) y \(v_w=1\) constantes.

Las fórmulas siguientes son exactas para el modelo idealizado de eventos de nucleación Poisson en el espacio-tiempo con intensidad prescrita \(\Gamma(t)\). Interpretar \(\Gamma\) como tasa condicionada a que cada centro siga en la fase falsa añade una dependencia del estado de conversión; en ese caso la integral Poisson homogénea es una aproximación y no sustituye una simulación estocástica de burbujas que se solapan.

## Volumen de influencia de una línea comóvil

Una pared nacida en \(t'\) alcanza en \(t\) una distancia comóvil

\[
\chi(t',t)=\int_{t'}^t\frac{v_w(u)}{a(u)}\,du.
\]

Por isotropía, una burbuja nucleada dentro de la esfera comóvil de radio \(\chi(t',t)\), centrada en una línea comóvil dada, la habrá alcanzado antes o en \(t\). En el instante de nucleación, esa esfera tiene volumen físico \(\frac{4\pi}{3}a^3(t')\chi^3(t',t)\). El volumen físico- temporal susceptible de contener un evento que afecte a la línea hasta \(t\) es, por tanto,

\[
I(t)=\frac{4\pi}{3}\int_{t_i}^{t}
\Gamma(t')\,a^3(t')\,
\left[\int_{t'}^{t}\frac{v_w(u)}{a(u)}\,du\right]^3dt'.
\tag{1}
\]

Paso a paso, un intervalo \(dt'\) aporta un volumen físico \(dV'=4\pi a^3(t')\chi^3(t',t)dt'/3\). Por definición de tasa, el número medio de nucleaciones potenciales en ese intervalo es \(d\bar N=\Gamma(t')dV'\). Sumando los intervalos se obtiene \(I=\bar N\), el número medio de eventos dentro del dominio que puede alcanzar la línea. En un proceso Poisson, la probabilidad de cero eventos en una región con número medio \(I\) es \(e^{-I}\). Por eso,

\[
P_{\rm surv}(t)=e^{-I(t)}.
\tag{2}
\]

La dimensión de \(I\) es cero: \([\Gamma]=\mathrm{tiempo}^{-4}\), mientras que \(a^3\chi^3\) es un volumen físico si \(a\) es adimensional y \(\mathbf{x}\) tiene dimensión de longitud. En \(t=t_i\), \(\chi=0\), así que \(I=0\) y \(P_{\rm surv}=1\), como requiere la condición inicial. En un intervalo muy corto donde la expansión y la tasa cambian poco, \(\chi\simeq v_w(t_i)(t-t')/a(t_i)\); los factores de escala se cancelan y se recupera \(I\simeq\pi\Gamma(t_i)v_w^3(t_i)(t-t_i)^4/3\). La cuarta potencia surge porque el volumen de influencia crece como el cubo del tiempo transcurrido y se integra sobre el tiempo de nucleación.

No se ha supuesto que el falso volumen total decrezca. La ecuación (2) es local: pregunta si una línea comóvil elegida sigue sin ser alcanzada. Para una rapidez de pared variable, el cambio instantáneo del exponente se obtiene derivando (1):

\[
\dot I(t)=4\pi\,\frac{v_w(t)}{a(t)}
\int_{t_i}^{t}\Gamma(t')a^3(t')\,\chi^2(t',t)\,dt'.
\tag{3}
\]

Así, \(\dot I\) es la tasa de riesgo de impacto de esa línea dentro del modelo. Solo bajo condiciones que hagan aproximadamente constante \(\dot I\) durante el intervalo considerado puede resumirse la supervivencia mediante una vida media exponencial \(\tau\simeq1/\dot I\). En general \(P_{\rm surv}\) no es una exponencial de pendiente constante.

## Fracción y volumen físico esperado

La homogeneidad implica que la fracción física esperada de una región inicialmente comóvil en la fase original es igual a la probabilidad de supervivencia en un punto, \(f_F(t)=P_{\rm surv}(t)\), bajo la misma idealización Poisson. Para una región comóvil de volumen \(V_c\), su volumen físico inicial de referencia en \(t\) es \(a^3(t)V_c\). La linealidad de la esperanza da

\[
\mathbb E[V_F(t)]=a^3(t)V_c\,P_{\rm surv}(t),
\qquad
\frac{d}{dt}\ln\mathbb E[V_F(t)]
=3H(t)-\dot I(t).
\tag{4}
\]

La expresión presupone que se cuenta el volumen de la región comóvil elegido, sin fronteras que introduzcan efectos de borde. Su consecuencia es precisa:

- Si \(3H>\dot I\) en un intervalo, el falso volumen físico **esperado** aumenta en ese intervalo.
- Si \(3H<\dot I\), disminuye; si ambas tasas coinciden, su esperanza es estacionaria instantáneamente.
- Para crecimiento asintótico no basta una desigualdad en un instante: hay que evaluar \(3\ln[a(t)/a(t_i)]-I(t)\) a tiempos tardíos. Un volumen esperado creciente no implica que una línea concreta tenga probabilidad positiva de sobrevivir para siempre.

En un espacio comóvil infinito, \(\mathbb E[V_F]\) puede ser infinita en todo tiempo aunque la fracción \(f_F\) tienda a cero. La afirmación útil sobre crecimiento global es entonces el crecimiento de volumen esperado **por volumen comóvil inicial**, \(a^3P_{\rm surv}\), no el volumen absoluto de un espacio infinito.

## Límite de Sitter y el parámetro \(\Gamma/H^4\)

Para verificar la normalización, fijemos \(a(t)=a_i e^{H(t-t_i)}\), \(H\) constante, \(\Gamma\) constante y \(v_w=1\). Entonces

\[
a^3(t')\chi^3(t',t)
=\frac{1}{H^3}\left[1-e^{-H(t-t')}\right]^3,
\]

y al integrar en \(t'\),

\[
I(t)=\frac{4\pi\Gamma}{3H^4}
\left[x-\frac{11}{6}+3e^{-x}-\frac32e^{-2x}+\frac13e^{-3x}\right],
\qquad x=H(t-t_i).
\tag{5}
\]

Definiendo \(\varepsilon=\Gamma/H^4\), la pendiente tardía es \(\dot I\to4\pi\Gamma/(3H^3)=4\pi\varepsilon H/3\). Por (4),

\[
\mathbb E[V_F]\propto
\exp\!\left[\left(3-\frac{4\pi\varepsilon}{3}\right)H t\right]
\quad (Ht\gg1),
\]

de modo que crece asintóticamente si \(\varepsilon<9/(4\pi)\). La supervivencia de una línea, en cambio, decae como \(P_{\rm surv}\propto e^{-4\pi\varepsilon Ht/3}\) para cualquier \(\varepsilon>0\). Son afirmaciones compatibles: la expansión física puede superar la pérdida fraccional aunque la fracción de puntos supervivientes disminuya hacia cero. La fórmula finita de (5), incluida su corrección transitoria, coincide con la derivación de la sección [07 — Cosmology and Persistent Expansion](07-cosmology.md).

Para \(H(t)\) y \(\Gamma(t)\) variables no hay un umbral universal en el valor instantáneo \(\varepsilon(t)=\Gamma(t)/H^4(t)\). El criterio local exacto para el volumen esperado es (3) frente a \(3H(t)\); \(I(t)\) acumula la historia de nucleación y de propagación. En el régimen de expansión lenta y variación lenta de la tasa, \(|\dot H|/H^2\ll1\) y \(|\dot\Gamma|/(H\Gamma)\ll1\), se puede usar como estimación local la escala de Sitter

\[
\dot I(t)\simeq\frac{4\pi}{3}\frac{\Gamma(t)}{H^3(t)}
=\frac{4\pi}{3}\varepsilon(t)H(t),
\tag{6}
\]

con paredes relativistas. Esta aproximación requiere que \(H\), \(\Gamma\) y la rapidez de pared cambien poco a lo largo del tiempo de memoria \(H^{-1}\); cerca de una transición rápida, un rebote de \(H\), o cuando \(H\to0\), hay que usar la integral (1). Un \(\varepsilon(t)\) pequeño aislado no garantiza supervivencia prolongada ni crecimiento acumulado del falso volumen.

## Supervivencia, conversión y percolación

Las tres preguntas no deben intercambiarse:

| Cantidad | Definición en el modelo | Qué permite concluir |
| --- | --- | --- |
| Supervivencia local | \(P_{\rm surv}=e^{-I}\) para una línea comóvil | Si la fracción de líneas no alcanzadas cae y a qué ritmo bajo los supuestos adoptados. |
| Fracción convertida | \(f_{\rm conv}=1-f_F=1-e^{-I}\), en esperanza homogénea | La fracción de volumen convertida en un punto del tiempo; no identifica la conectividad de la región convertida. |
| Falso volumen esperado | \(a^3V_c e^{-I}\) | Si la expansión compensa el descenso de la fracción falsa en una región comóvil finita. |
| Percolación | Propiedad de conectividad de la unión espacial de burbujas | Si existe una región conectada que atraviesa la escala estudiada; depende de la distribución espacial, la expansión, la rapidez de pared y las condiciones iniciales. |

El umbral \(9/(4\pi)\) de (5) es un criterio de crecimiento de **volumen físico esperado** en el modelo de Sitter ideal. No es el umbral geométrico de percolación, una probabilidad de supervivencia individual, ni una condición general para toda cosmología. Para calcular percolación hay que estudiar la geometría aleatoria de burbujas (o una simulación equivalente) además del primer momento de volumen. Tampoco una caída de la fracción falsa demuestra por sí sola cuándo termina la transición en una región causal finita.

## Cuándo ampliar el modelo

La integral (1) permite cambiar \(H(t)\), \(\Gamma(t)\) y \(v_w(t)\) de manera directa, siempre que esos perfiles estén especificados. No cubre por sí sola: tasas que dependan del campo o de la historia local de cada burbuja, nucleación solo en regiones que aún no han decaído, tamaños iniciales finitos, aceleración o frenado de paredes por el plasma, colisiones y reheating, gravedad de la pared, ni retroacción de la transición sobre \(H(t)\). Si cualquiera de esos procesos es importante, se necesita resolver conjuntamente la dinámica y la geometría de nucleación; reemplazar simplemente \(\Gamma/H^4\) por una función del tiempo no captura esos efectos.

## Referencias

- A. H. Guth y E. J. Weinberg, “Could the Universe Have Recovered from a Slow First-Order Phase Transition?”, *Nuclear Physics B* **212** (1983), 321–364. [doi:10.1016/0550-3213(83)90307-3](https://doi.org/10.1016/0550-3213(83)90307-3). Contexto cosmológico para nucleación y volumen de la fase metaestable.
- Para la especialización de Sitter con supervivencia finita y el cálculo numérico de referencia en este repositorio, véase [07 — Cosmology and Persistent Expansion](07-cosmology.md).
