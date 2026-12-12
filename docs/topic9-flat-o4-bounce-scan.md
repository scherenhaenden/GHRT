# Tema 9 — Barrido del rebote plano O(4)

**Estado:** solución numérica de un escalar de juguete en espacio plano. No incluye gravedad, temperatura, determinante de fluctuaciones, prefactor ni historia de recalentamiento.

## Problema y magnitudes

Con $W(y;a)=ay^2/2-y^4/4+y^6/6$, $y=\chi/f$, $r=E_*^2R/f$, el rebote euclídeo radial satisface

$$y''+\frac3r y'=W'(y)=y(a-y^2+y^4),\qquad y'(0)=0,\quad y(\infty)=0.$$

Se barre $0<a<3/16$, donde el origen es un falso vacío y el mínimo exterior está por debajo. La acción de sustracción es

$$B=2\pi^2(f/E_*)^4\int_0^\infty r^3\left[\frac12(y')^2+W(y)-W(0)\right]dr.$$

Como un perfil grueso no tiene radio único, se informa $r_{50}$ por $y(r_{50})=y_t/2$; el radio físico es $R_{50}=fr_{50}/E_*^2$. La comparación de pared delgada usa tensión degenerada $\sigma/(fE_*^2)=9/(64\sqrt3)$.

## Camino numérico y resultados

`models/vpt_bounce_scan.py` integra la ecuación con RK4 desde el centro. Se ajusta el valor central por bisección del logaritmo de $x_0=y_t-y(0)$ entre trayectorias que rebasan el falso vacío y trayectorias que regresan; la anchura final del intervalo es como máximo $5\times10^{-14}$ décadas o se detiene si la precisión de máquina impide reducirla. La variable $x=y_t-y$ y la fuerza factorizada reducen cancelaciones cuando $x_0$ es muy pequeño. Se acumula la acción con trapecios. Para reproducir: `python3 models/vpt_bounce_scan.py --step 0.025 --rmax 2500`.

| $a$ | $r_{50}$ | $B/(f/E_*)^4$ | $B_{\rm TW}/(f/E_*)^4$ | $B/B_{\rm TW}$ |
|---:|---:|---:|---:|---:|
| 0.050 | 5.779 | 117.8 | 28.22 | 4.174 |
| 0.100 | 8.989 | 392.5 | 123.8 | 3.172 |
| 0.140 | 15.67 | 1,855 | 867.5 | 2.138 |
| 0.160 | 25.87 | 7,793 | 4,770 | 1.634 |
| 0.170 | 39.52 | 26,711 | 19,171 | 1.393 |
| 0.180 | 89.17 | 294,129 | 252,724 | 1.164 |
| 0.185 | 262.5 | 7.331×10⁶ | 6.957×10⁶ | 1.054 |

## Comprobaciones y límites

El integrador ahora informa el estado y punto donde termina cada trayectoria. Tras la bisección toma el lado de retorno y solo acepta una acción si el evento es un mínimo positivo de $y$ muy próximo al falso vacío y una estimación asintótica de acción omitida, $B_{\rm tail}\sim\pi^2r_{\rm turn}^3\sqrt a\,y_{\rm min}^2$, es menor que $10^{-6}B$. Si no, informa que ese punto no quedó resuelto. Esta prueba controla una cola lineal aproximada; no es una cota rigurosa del error global.

El caso de referencia $a=0.180$ se contrasta con $B/(f/E_*)^4\simeq2.944\times10^5$ documentado previamente: la diferencia es menor que 0.1%; la pared delgada subestima la acción por el factor 1.164. En una nueva comprobación, $\Delta r=0.05,0.025,0.0125$ y $r_{\max}=600,2500$ dieron los mismos valores reportados al redondeo indicado. Esto muestra estabilidad frente a esos cambios concretos, no demuestra convergencia para todos los parámetros ni sustituye una cota formal del error global.

La acción y radio crecen hacia degeneración y la razón numérica/TW se acerca a uno en esta muestra. A $a=0.02$ la cola larga no se resuelve de modo fiable con $r_{\max}=2500$; muy cerca de $3/16$ el offset central es exponencialmente pequeño. No se extrapola a esos extremos. $B$ sin prefactor no fija una tasa. El siguiente paso diferente sería el rebote Coleman–De Luccia con gravedad; este barrido plano no lo sustituye.
