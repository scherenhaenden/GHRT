# GHRT — Tema 13: historia térmica y recalentamiento

## Alcance y estado

Esta nota convierte el tema 13 de la lista de trabajo en un problema calculable. No selecciona un potencial de transición, una tasa de nucleación ni un canal de decaimiento para GHRT. Presenta una condición necesaria de presupuesto energético y el sistema que una arquitectura concreta tendría que resolver. La escala de energía oscura presente no basta para producir una fase caliente compatible con BBN.

Barbieri et al. (2025) obtienen $T_{\rm RH}>5.96\,\mathrm{MeV}$ al 95 % para las clases de modelos, parametrizaciones y datos analizados; no es un límite universal para toda geometría de burbuja. [Artículo y resumen](https://arxiv.org/abs/2501.01369). La auditoría matemática del repositorio calcula el déficit de energía con respecto a $u_\Lambda$; aquí se explicita cómo se conecta ese déficit con un mecanismo físico de transferencia.

## 1. Definiciones y balance local

Se usan unidades naturales $c=\hbar=k_B=1$. Supóngase que la continuación de una burbuja produce una región hija que admite una descripción FRW homogénea, con factor de escala $a(t)$ y $H=\dot a/a$. Sepárese la fuente de transición $\varphi$ de la radiación térmica del Modelo Estándar. Para una fuente efectiva de energía $\rho_\varphi$ y presión $p_\varphi$, y un baño electromagnético térmico $\rho_{\rm em}$, $p_{\rm em}$:

$$
\dot\rho_\varphi+3H(\rho_\varphi+p_\varphi)=-Q,\qquad
\dot\rho_{\rm em}+3H(\rho_{\rm em}+p_{\rm em})=Q_{\rm em}.
$$

En la aproximación relativista, $p_{\rm em}=\rho_{\rm em}/3$ y, si el baño está en equilibrio,

$$
\rho_{\rm em}(T_\gamma)=\frac{\pi^2}{30}g_{*,\rm em}(T_\gamma)T_\gamma^4,
\qquad
\dot\rho_{\rm em}+4H\rho_{\rm em}=Q_{\rm em}.
$$

En general hay fuentes $Q_i$ a otras especies. El balance local requiere que la energía transferida se conserve, $\sum_i Q_i=Q$, incluyendo explícitamente cualquier energía cinética de paredes u otros campos que se hayan separado. La ecuación de Friedmann usa la densidad gravitante total:

$$
H^2=\frac{\rho_{\rm tot}}{3M_{\rm Pl}^2}-\frac{k}{a^2},\qquad
\rho_{\rm tot}=\rho_\varphi+\rho_{\rm em}+\rho_\nu+\rho_\chi+\cdots.
$$

$M_{\rm Pl}$ es la masa de Planck reducida y $k$ la curvatura espacial FRW. Una burbuja CDL no garantiza por sí sola que exista una región interior FRW homogénea ni fija sus condiciones iniciales; esa continuación geométrica debe obtenerse antes de tratar estas ecuaciones como la cosmología interior de GHRT.

Si existe un campo oscilante que decae perturbativamente, un benchmark es

$$
\dot\rho_\varphi+3H(1+w_\varphi)\rho_\varphi=-\Gamma_\varphi\rho_\varphi,\qquad
\dot\rho_R+4H\rho_R=\Gamma_\varphi\rho_\varphi,
$$

junto con Friedmann y las ecuaciones de las especies producidas. $\Gamma_\varphi$ es una anchura y $w_\varphi$ la ecuación de estado efectiva de la fuente. Este benchmark no es una dinámica derivada del GHRT actual. Para una transición de primer orden, $Q$ tendría que derivarse de la evolución de pared, colisiones, excitaciones del campo y acoplamientos de partículas especificados.

## 2. Temperatura asociada a un presupuesto de energía

Si una densidad de energía $\Delta\rho_{\rm src}$ se convierte en un baño relativista en equilibrio, y $\xi$ es la fracción neta que queda en ese baño en el instante considerado, entonces

$$
\rho_R=\xi\Delta\rho_{\rm src}
=\frac{\pi^2}{30}g_*(T)T^4,
\qquad
T_{\rm budget}=\left[\frac{30\,\xi\Delta\rho_{\rm src}}{\pi^2g_*(T_{\rm budget})}\right]^{1/4}.
$$

Es una conversión dimensional, no un cálculo de $\xi$. No describe el trabajo $p\,dV$ durante expansión, no incluye energía gravitatoria de una burbuja y no demuestra equilibrio térmico. $\Delta\rho_{\rm src}$ debe obtenerse de la solución dinámica; no se puede sustituir automáticamente por la diferencia entre dos valores del potencial.

Para un baño estándar en equilibrio cerca de $T\sim\mathrm{MeV}$, $g_*=10.75$ (fotones, $e^\pm$ y tres sabores de neutrinos relativistas). Usando como referencia 5.96 MeV:

$$
\frac{\rho_R(5.96\,\mathrm{MeV})}{u_\Lambda}
=\frac{\pi^2}{30}(10.75)\left(\frac{5.96\,\mathrm{MeV}}{E_*}\right)^4
=1.771318\times10^{38},
\qquad E_*=u_\Lambda^{1/4}=2.240365\,\mathrm{meV}.
$$

El benchmark de transición del repositorio usa $\Delta U=0.002840086\,u_\Lambda$. Incluso con conversión completa y sin pérdidas por expansión, se requeriría una fuente cuya densidad fuese

$$
\frac{\rho_R}{\Delta U}
=\frac{1.771318\times10^{38}}{0.002840086}
\simeq 6.24\times10^{40}
$$

veces mayor que ese salto de potencial. El benchmark de $u_\Lambda$ entero ya queda corto en casi 38 órdenes de magnitud. La cuenta de `docs/12-vpt-model-and-calculations.md` que asigna $g_*=2$ a la conversión ideal de $u_\Lambda$ da $28.866\,\mathrm K$ para fotones; no es una temperatura de recalentamiento del Modelo Estándar completo ni una historia térmica. Las cifras de temperatura de presupuesto son límites ideales, no resultados del modelo.

## 3. Qué significa $T_{\rm RH}$ y cómo calcularlo

En una transferencia gradual, la temperatura máxima transitoria del plasma, la temperatura al final de transferencia y la temperatura convencional al inicio de dominación por radiación no tienen por qué coincidir. Barbieri et al. definen $T_{\rm RH}$ mediante $\Gamma_\varphi=3H(T_{\rm RH})$ y suponen que desde ese punto domina la radiación. Con esa convención,

$$
H(T_{\rm RH})=\sqrt{\frac{\pi^2g_*(T_{\rm RH})}{90}}\frac{T_{\rm RH}^2}{M_{\rm Pl}}.
$$

Por tanto, el límite de 5.96 MeV solo se puede trasladar después de definir una historia y una convención de $T_{\rm RH}$ comparables. No debe identificarse sin más con $T_{\rm budget}$ de una conversión instantánea.

Para una propuesta GHRT habría que integrar simultáneamente: (i) la dinámica del campo o pared que contiene la energía inicial; (ii) las ecuaciones de continuidad con fuentes $Q_i$; (iii) Friedmann para la geometría interior derivada; y (iv) las tasas de interacción que llevan a equilibrio. En el caso de decaimiento, $Q_i=B_i\Gamma_\varphi\rho_\varphi$, con fracciones de ramificación $B_i$ y $\sum_iB_i=1$. En el caso de pared, las fracciones efectivas deben emerger de los operadores del sector de transición y de la cinética de colisiones; no son eficiencias libres que prueben el mecanismo.

Una especificación mínima para iniciar el cálculo incluye la acción y potenciales; el estado inicial y energía disponible; la métrica y condiciones de contorno de la región hija; masas y acoplamientos de $\varphi$ a campos SM; anchuras o dinámica de transferencia; fracciones electromagnética, neutrínica y hadrónica; y una definición operacional de $T_{\rm RH}$. Hay que verificar $\nabla_\mu T^{\mu\nu}_{\rm total}=0$ junto con las ecuaciones de campo.

## 4. Neutrinos, BBN y condición observacional

Una temperatura fotónica de unos pocos MeV no garantiza por sí sola la historia estándar. Cerca de esa escala, los neutrinos pueden no termalizar completamente: cambian su densidad, su distribución de momentos y las tasas débiles que interconvierten neutrones y protones. Las abundancias de helio $Y_p$ y deuterio D/H dependen conjuntamente de la expansión, los espectros neutrínicos, la densidad bariónica y los productos inyectados. No basta con comprobar $\rho_R=(\pi^2/30)g_*T^4$ o igualar un $N_{\rm eff}$ integrado si el espectro está distorsionado.

El análisis combinado de 2025 resuelve funciones de distribución neutrínicas y usa un cálculo de BBN. En un benchmark diferente, de decaimientos de partículas de 10 GeV–100 TeV, Kawasaki et al. encuentran límites aproximados de $1.8\,\mathrm{MeV}$ para decaimiento puramente radiativo y $2$–$5\,\mathrm{MeV}$ al incluir canales hadrónicos, dependiendo de masa y fracción hadrónica. Esta diferencia muestra la dependencia del resultado con el modelo. [Kawasaki, Kohri y Sugiyama](https://arxiv.org/abs/1908.10189).

La comprobación cuantitativa requeriría evolucionar las distribuciones $f_{\nu_\alpha}(p,t)$ con ecuaciones cinéticas (incluidas oscilaciones cuando importen), calcular $N_{\rm eff}$ y las tasas débiles, ejecutar una red de BBN para $Y_p$ y D/H, y confrontar esos observables con CMB y estructura. Deben reportarse la convención de $T_{\rm RH}$, canales y ramificaciones, priors, datos, nivel de confianza y errores nucleares. La cota de Barbieri et al. no valida automáticamente un escenario de burbuja cuyas condiciones iniciales y productos pueden ser distintos.

## 5. Resultado y cuestiones abiertas

**Resultado bajo los benchmarks documentados:** $u_\Lambda$ presente y el salto $\Delta U$ del potencial GHRT-VPT no suministran la densidad de radiación requerida para una historia caliente compatible con BBN. El déficit de referencia es $1.77\times10^{38}$ relativo a $u_\Lambda$ o $6.24\times10^{40}$ relativo a $\Delta U$, antes de ineficiencias y pérdidas dinámicas.

**No establecido:** que GHRT disponga de un estado padre de alta energía; que tal estado nuclee la geometría adecuada; que exista una etapa interior inflacionaria; que $\varphi$ transfiera su energía al Modelo Estándar con suficiente rapidez; que se logre equilibrio térmico y neutrínico; o que el resultado satisfaga BBN/CMB. El sector de alta energía de dos campos de `docs/12-vpt-model-and-calculations.md` es una arquitectura de investigación, no una solución calculada.

El cálculo que desbloquea el resultado es fijar un potencial y acoplamientos de transición explícitos, resolver el rebote gravitatorio y su continuación lorentziana, derivar $Q_i$ desde esos operadores, integrar el sistema de expansión y transferencia, y pasar la salida a un cálculo de neutrinos y BBN. Solo entonces $T_{\rm RH}$ y la compatibilidad con el universo caliente serán predicciones comprobables.

## 6. Recorrido de comprobación

Este recorrido permite reproducir las comprobaciones algebraicas y auditar qué falta. Las magnitudes GHRT de partida se encuentran en `docs/12-vpt-model-and-calculations.md` y `docs/16-mathematical-audit-and-unification-architectures.md`; la definición y los límites de baja temperatura están en las fuentes enlazadas abajo.

1. **Fijar convención y unidades.** Trabajar en unidades naturales; tomar $E_*=u_\Lambda^{1/4}=2.240365323\,\mathrm{meV}$. Convertir 5.96 MeV a meV antes de formar cocientes: $5.96\,\mathrm{MeV}=5.96\times10^9\,\mathrm{meV}$.
2. **Formar la densidad radiativa de referencia.** Usar $g_*=10.75$ para el plasma relativista estándar a escala MeV y calcular $\rho_R/E_*^4=(\pi^2/30)g_*(T/E_*)^4$. El resultado es $1.771318\times10^{38}$; es una razón adimensional entre densidades de energía.
3. **Comparar con cada fuente candidata.** Para la transición documentada, dividir por $\Delta U/u_\Lambda=0.002840086$. El cociente es $6.24\times10^{40}$. Si una eficiencia $\xi<1$ o expansión reduce la fracción convertida, la fuente inicial necesaria aumenta en un factor $1/\xi$ o más. Este paso es un presupuesto, no una solución dinámica.
4. **No mezclar definiciones de temperatura.** $T_{\rm budget}$ se obtiene de densidad convertida suponiendo equilibrio. En el análisis de Barbieri et al., $T_{\rm RH}$ se define por $\Gamma_\varphi=3H$ y dominación de radiación. Para comparar, hay que resolver la evolución temporal de fuente y radiación y usar la misma definición operacional.
5. **Comprobar cierre de energía y geometría.** Una vez fijada una acción, derivar las fuentes $Q_i$, comprobar $\sum_iQ_i=Q$ y la identidad covariante $\nabla_\mu T^{\mu\nu}_{\rm total}=0$. Resolver la métrica y condiciones iniciales interiores antes de asumir una solución FRW hija.
6. **Comprobar la historia observacional.** Con los espectros y ramificaciones calculados, evolucionar neutrinos, $N_{\rm eff}$, tasas débiles y red BBN; comparar D/H, $Y_p$, CMB y estructura con datos y errores especificados. Un valor de temperatura aislado no sustituye este paso.

## Fuentes

- N. Barbieri et al., [“Current constraints on cosmological scenarios with very low reheating temperatures” (2025)](https://arxiv.org/abs/2501.01369): definición de $T_{\rm RH}$, cinética neutrínica, BBN y límite combinado de 5.96 MeV.
- M. Kawasaki, K. Kohri y T. Moroi, [“MeV-scale reheating temperature and thermalization of oscillating neutrinos by radiative and hadronic decays of massive particles”](https://arxiv.org/abs/1908.10189): sensibilidad a canales de decaimiento, oscilaciones, auto-interacciones neutrínicas y BBN.
- Valores GHRT de referencia: `docs/12-vpt-model-and-calculations.md` y `docs/16-mathematical-audit-and-unification-architectures.md`.
