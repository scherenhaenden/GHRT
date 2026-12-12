# Tema 9 — Barrido del rebote plano O(4)

**Estado.** Solución numérica de un escalar en espacio plano a temperatura cero. La comparación de tasas usa un prefactor supuesto. El rebote gravitatorio, el determinante de fluctuaciones y la historia térmica quedan pendientes.

## Problema y magnitudes

Con $W(y;a)=ay^2/2-y^4/4+y^6/6$, $y=\chi/f$, $r=E_*^2R/f$, el rebote euclídeo radial satisface

$$y''+\frac3r y'=W'(y)=y(a-y^2+y^4),\qquad y'(0)=0,\quad y(\infty)=0.$$

Se barre $0<a<3/16$, donde el origen es un falso vacío y el mínimo exterior está por debajo. La acción de sustracción es

$$B=2\pi^2(f/E_*)^4\int_0^\infty r^3\left[\frac12(y')^2+W(y)-W(0)\right]dr.$$

Como un perfil grueso no tiene radio único, se informa $r_{50}$ por $y(r_{50})=y_t/2$; el radio físico es $R_{50}=fr_{50}/E_*^2$. La comparación de pared delgada usa tensión degenerada $\sigma/(fE_*^2)=9/(64\sqrt3)$.

## Camino numérico y resultados

El programa integra con RK4 en la variable $x=y_t-y$. Inicializa el centro con la fuerza completa $F(x)=-W'(y_t-x)$ y la serie $x(r)=x_0+F(x_0)r^2/8+F'(x_0)F(x_0)r^4/192+O(r^6)$. La búsqueda parte del lado de retorno, entre la barrera y el primer cero positivo de $W$, y se acerca al mínimo exterior en pasos logarítmicos adaptativos hasta detectar un sobrepaso. La bisección conserva solo extremos con eventos resueltos. Cuando una integración llega al límite radial, prueba puntos a ambos lados sin asignar a esa trayectoria un signo. La acción cinética y la potencial se integran por trapecios, con la serie en el primer intervalo.

| $a$ | $r_{50}$ | $B/(f/E_*)^4$ | $B_{\rm TW}/(f/E_*)^4$ | $B/B_{\rm TW}$ |
|---:|---:|---:|---:|---:|
| 0.020 | 4.486 | 61.3386 | 14.6197 | 4.196 |
| 0.050 | 5.779 | 117.8 | 28.22 | 4.174 |
| 0.100 | 8.989 | 392.5 | 123.8 | 3.172 |
| 0.140 | 15.67 | 1,855 | 867.5 | 2.138 |
| 0.160 | 25.87 | 7,793 | 4,770 | 1.634 |
| 0.170 | 39.52 | 26,711 | 19,171 | 1.393 |
| 0.180 | 89.17 | 294,129 | 252,724 | 1.164 |
| 0.185 | 262.5 | 7.331×10⁶ | 6.957×10⁶ | 1.054 |

## Comprobaciones y límites

El programa toma el lado de retorno. Exige $0<y_{\min}<10^{-3}\sqrt a$ y una estimación de la cola omitida $\pi^2r_{\rm turn}^3\sqrt a\,y_{\min}^2\le10^{-6}B/(f/E_*)^4$. También comprueba la identidad de escala en cuatro dimensiones, $|S_{\rm kin}/(-2S_{\rm pot})-1|\le10^{-5}$. Son controles de resolución y de consistencia. El código de salida es distinto de cero cuando algún punto resulta indeterminado.

La malla anterior saltaba el intervalo que encierra el rebote de $a=0.02$. La búsqueda corregida recupera $B/(f/E_*)^4=61.338615$ y $r_{50}\simeq4.4857$. Los ocho puntos de la tabla coinciden al redondeo indicado con pasos $0.05$, $0.025$ y $0.0125$ y cortes $600$ y $2500$ en las combinaciones ejecutadas. Cerca de $3/16$ la separación inicial respecto al mínimo exterior puede quedar fuera del intervalo numérico de búsqueda.

## Recalibración a densidad nula

Se fija $a=a_0=0.180$, $E_*=2.240365323\,\mathrm{meV}$ y $H_\infty=1.807817712\times10^{-18}\,\mathrm{s}^{-1}$, con $H$ expresado como $\hbar H$ en la fórmula de unidades naturales. Se adopta el prefactor de referencia $\mathcal A=E_*^4$ y la tasa objetivo $\varepsilon_{\rm obj}=10^{-3}$. Con $C=B/(f/E_*)^4$ se obtiene

$$
B_{\rm obj}=\ln(\mathcal A/H^4)-\ln\varepsilon_{\rm obj},\qquad
f=E_*(B_{\rm obj}/C)^{1/4},\qquad
\ln\varepsilon=\ln(\mathcal A/H^4)-C(f/E_*)^4.
$$

| Cálculo | $f$ (meV) | $B$ | $\varepsilon=\Gamma/H^4$ |
|---|---:|---:|---:|
| Pared delgada calibrada | 0.41082171 | 285.748954 | $10^{-3}$ |
| Plano numérico con la misma $f$ | 0.41082171 | 332.564768 | $4.65747\times10^{-24}$ |
| Plano numérico con $f$ recalibrada | 0.39553096 | 285.748954 | $10^{-3}$ |

El coeficiente numérico $294129.160$ supera al de pared delgada $252724.004$ en $16.38\%$ respecto a este último. Con $f$ fija, $\Delta B=46.8158$ multiplica la tasa por $e^{-\Delta B}\simeq4.65747\times10^{-21}$. Recuperar la tasa objetivo requiere reducir $f$ un $3.72\%$. Las curvas de [supervivencia de Sitter](18-phase-survival.md) usan estas tasas como entradas bajo los mismos supuestos.

~~~bash
python3 models/vpt_bounce_scan.py --step 0.025 --rmax 2500
python3 models/vpt_nucleation.py --target-epsilon 0.001 --prefactor-ratio 1 --time-years 1e14
~~~
