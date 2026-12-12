# 17 — Fase de Compton y observables de relojes

**Estado:** derivaciones condicionales para acoplamientos de materia especificados. El resultado conforme universal se sigue de la acción en el marco de Jordan. La señal no universal es un ejemplo EFT y no un acoplamiento que GHRT haya seleccionado.

Convenciones de [02 — Minimal Mathematical Framework](02-mathematical-framework.md): firma $(-,+,+,+)$, $c=\hbar=1$ salvo restauración explícita, métrica de Einstein $g_{\mu\nu}$, métrica de Jordan $\widetilde g_{\mu\nu}=A^2(\chi)g_{\mu\nu}$, $A>0$. Escribo $\alpha_A=d\ln A/d\chi$ para distinguirlo de la constante de estructura fina $\alpha_{\rm em}$.

## 1. La acción de materia determina la fase

Para una partícula puntual de masa en reposo constante $m_0$ en Jordan, el acoplamiento métrico universal da

$$S_p=-m_0\int d\widetilde s=-m_0\int A(\chi)\,ds_E.$$

Al restaurar unidades, $S_p=-m_0c^2\int d\widetilde\tau$, así que la fase WKB es

$$d\phi=\frac{dS_p}{\hbar}=-\frac{m_0c^2}{\hbar}d\widetilde\tau=-\frac{m_0c^2}{\hbar}A(\chi)d\tau_E.$$

Por tanto, en variables Einstein $m_E=A m_0$ y $\omega_C^E=m_Ec^2/\hbar$; en tiempo propio Jordan, $\omega_C^J=m_0c^2/\hbar$. El factor $A$ es una transformación de marco de una sola acción, no una nueva observable local ni evidencia de tiempo discreto. Para una transición compuesta, si todos sus constituyentes e interacciones acoplan universalmente y los parámetros adimensionales locales del Modelo Estándar son constantes, su brecha de energía local en Jordan no depende de $\chi$ y la brecha Einstein escala con $A$.

## 2. Corrimiento gravitatorio estático y relojes co-localizados

Sea el espacio-tiempo de Einstein estacionario, con $g_{tt}=-N_E^2$, y supóngase además que $\chi$ es estacionario respecto del mismo vector de Killing. Observadores estáticos tienen $d\tau_E=N_Edt$ y el lapse Jordan es $N_J=A N_E$. En óptica geométrica, el fotón conserva la energía de Killing $-k_t$ a lo largo del rayo. Relojes idénticos con frecuencia propia Jordan fija $\nu_0$ satisfacen

$$\frac{\nu_{\rm rec}}{\nu_0}=\frac{N_{J,e}}{N_{J,r}}=\frac{N_{E,e}}{N_{E,r}}\frac{A(\chi_e)}{A(\chi_r)}.$$

Esta es la fórmula estándar del corrimiento expresada con la métrica física Jordan. No se debe añadir otro “corrimiento de Compton” sin modificar la acción de materia. Una comparación con GR debe usar la métrica física inferida operacionalmente y resolver tanto $N_E$ como $\chi$; $A_e/A_r$ solo no es una desviación de GR. Véase [Lévy y Uzan (2025)](https://arxiv.org/abs/2410.17292) para relojes y corrimiento en teorías escalar-tensoriales.

En un único lugar, $\nu_i^E=A\nu_i^J$ para cada transición, luego $\nu_i^E/\nu_j^E=\nu_i^J/\nu_j^J$: el factor conforme universal se cancela exactamente. Una razón local variable requiere dependencia escalar de la física adimensional u otra interacción explícita no universal.

## 3. Ejemplo: acoplamiento electromagnético dependiente del escalar

Como extensión EFT opcional, se puede incluir una función cinética de gauge dependiente de $\chi$ en Jordan:

$$S_{\rm EM}=-\frac14\int d^4x\sqrt{-\widetilde g}\,B_F(\chi)\widetilde g^{\mu\rho}\widetilde g^{\nu\sigma}F_{\mu\nu}F_{\rho\sigma},\qquad B_F=e^{-d_\gamma\kappa(\chi-\chi_0)}.$$

Aquí $\kappa\chi$ y $d_\gamma$ son adimensionales. La normalización canónica del fotón da $\alpha_{\rm em}\propto B_F^{-1}$ y $\delta\ln\alpha_{\rm em}=d_\gamma\kappa\delta\chi$. Supóngase que el campo varía lentamente durante la interrogación, que la transición permanece adiabática y que la propagación se trata en óptica geométrica. Defínase la sensibilidad de transición

$$K_{i\alpha}=\left.\frac{\partial\ln\nu_i^J}{\partial\ln\alpha_{\rm em}}\right|_{\text{otros parámetros adimensionales}},\qquad \Delta K_\alpha=K_{i\alpha}-K_{j\alpha}.$$

Para relojes co-localizados, la señal diferencial principal es

$$\delta\ln\left(\frac{\nu_i}{\nu_j}\right)=\Delta K_\alpha d_\gamma\kappa\delta\chi+O((\kappa\delta\chi)^2),$$

y para un fondo lentamente variable

$$\frac{d}{d\widetilde\tau}\ln\left(\frac{\nu_i}{\nu_j}\right)=\Delta K_\alpha d_\gamma\kappa\frac{d\chi}{d\widetilde\tau}.$$

Variaciones de razones de masas u otros parámetros nucleares añaden términos con sus propias sensibilidades. Para relojes separados, se combinan las respuestas locales de cada transición con el corrimiento del lapse Jordan, manteniendo separados ambos factores. Los coeficientes provienen de estructura atómica/nuclear. [Damour y Donoghue (2010)](https://arxiv.org/abs/1007.2792) estudian acoplamientos escalares a parámetros adimensionales del Modelo Estándar y dependencia de composición; [Hees et al. (2016)](https://doi.org/10.1103/PhysRevLett.117.061301) muestran una búsqueda con razones de relojes.

La predicción es falsable de forma condicional: dados $B_F$, el perfil del campo y las transiciones, se obtiene un corrimiento o deriva de la razón. Un resultado nulo restringe la combinación $d_\gamma\kappa\Delta\chi$ (o su derivada temporal), no $d_\gamma$ por sí solo salvo que amplitud e historia del campo se conozcan independientemente. Una razón no nula tampoco identificaría GHRT por sí misma: hay que descartar sistemáticas y modelos alternativos de constantes variables.

## 4. Comprobación científica auditable

1. **Pregunta:** ¿Produce un escalar GHRT especificado una señal en la razón de relojes además del corrimiento métrico universal?
2. **Hipótesis:** Declarar acoplamientos universales o no universales; enumerar parámetros dependientes del escalar; especificar $\chi(x)$, transiciones y régimen estático/adiabático. Un benchmark con estos valores fijados no es una predicción independiente del modelo.
3. **Derivación:** Obtener la fase de la acción, el corrimiento del flujo de energía de Killing del fotón y luego derivar la frecuencia local de cada transición respecto de las constantes adimensionales. Combinar al final, manteniendo separada la transferencia métrica de la respuesta local del reloj.
4. **Controles internos:** Para $A=1$ recuperar el corrimiento estático de GR; para $\chi_e=\chi_r$ eliminar diferencias escalares de extremos; para $d_\gamma=0$ o $\Delta K_\alpha=0$ recuperar la cancelación de razones co-localizadas. Verificar que $\kappa\delta\chi$ y los argumentos de logaritmos sean adimensionales. En el modelo completo, resolver independientemente la ecuación escalar y comprobar conservación y transformación Einstein/Jordan.
5. **Comparación empírica:** Usar sensibilidades publicadas para las transiciones reales y mediciones calibradas de razón/deriva. Propagar incertidumbres del perfil, sensibilidades, reloj y corrimiento gravitatorio ordinario; acotar solo combinaciones de acoplamiento y perfil identificables.
6. **Regla de decisión:** Excluir un benchmark solo si la señal queda fuera del intervalo experimental después de incluir incertidumbres declaradas. Un nulo en la razón co-localizada no excluye GHRT con acoplamiento conforme universal; restringe la extensión no universal probada.

## 5. Alcance y límites

La respuesta lineal general de una razón es $\delta\ln(\nu_i/\nu_j)=\Delta K_\alpha\delta\ln\alpha_{\rm em}+\Delta K_\mu\delta\ln(m_e/m_p)+\Delta K_q\delta\ln X_q+\cdots$, para razones adimensionales $X_q$ especificadas. El acoplamiento puramente universal $A^2g_{\mu\nu}$ mantiene constantes estas razones locales. GHRT aún no selecciona $B_F$, su coeficiente o simetría protectora, ni una solución de fondo para $\chi$; por eso aquí no se obtiene una predicción numérica o límite cuantitativo de GHRT. Para calcularlos hacen falta potencial, fuente escalar, condiciones de borde y, en su caso, solución de apantallamiento, más sensibilidades concretas y modelo de sistemáticas experimentales. Una fase de Compton proporcional al tiempo propio no implica una red temporal fundamental ni distingue GHRT por sí misma.
