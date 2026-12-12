# 4. Resolución de los puntos de la revisión

Estas derivaciones completan el benchmark de [01](01-single-action.md), [02](02-variation-conservation.md) y [03](03-trace-source.md) con elecciones explícitas. Mantienen la firma $(-,+,+,+)$ y unidades naturales. El potencial y el plasma elegidos son ejemplos calculables, con parámetros aún libres.

## 1. Convención para la energía de vacío

Escribimos la energía renormalizada del vacío del SM en Jordan como $v_J$, constante en las variables Jordan. Separamos su acción como

$$S_{\rm SM}=S_{\rm SM}^{\rm sub}-\int d^4x\sqrt{-\widetilde g}\,v_J.$$

La presión del sector substraído se define por $P_J^{\rm sub}(T_J)=P_J(T_J)-P_J(0)$, con $P_J(0)=-v_J$. Su traza térmica es $\Theta_J^{\rm sub}=T_J\partial_{T_J}P_J^{\rm sub}-4P_J^{\rm sub}$. La acción Einstein contiene ahora el potencial completo

$$V_{\rm total}=U_{\rm DE}(\chi)+V_{\rm PT}(\chi,\varphi)+A^4(\chi)v_J.$$

La derivada de la última contribución es $4\alpha A^4v_J$. Equivalentemente se puede mantener el vacío dentro de $S_{\rm SM}$, cuya traza de vacío es $T_E=-4A^4v_J$, y la fuente $-\alpha T_E$ vuelve a dar $4\alpha A^4v_J$. Ambas representaciones coinciden cuando la substracción se aplica una sola vez. Una tabla térmica con $P(T)-P(0)$ debe acompañarse de $v_J$ y de la constante Einstein en $U_{\rm DE}$, ambas renormalizadas bajo una convención consistente. La condición experimental sobre la energía de vacío total sigue siendo una condición sobre sus parámetros. La substracción térmica usada aquí es la de [Laine y Meyer](https://arxiv.org/abs/1503.04935).

## 2. Estabilidad conjunta del potencial

Para concretar el benchmark tomamos $V_0,F,\chi_c,\kappa,\lambda_\chi>0$ y

$$U_{\rm DE}=\Lambda_E+\frac{m_\chi^2}{2}\chi^2+\frac{\lambda_\chi}{4}\chi^4,\qquad m_\chi^2\in\mathbb R.$$

Escribimos $z=(\varphi/F)^2\geq0$ y $a=a_{\rm high}-\kappa\chi^2/\chi_c^2$. A $\chi$ fijo los extremos exteriores satisfacen $z^2-z+a=0$. Para $|\chi|\to\infty$ la raíz positiva cumple $z\sim\sqrt\kappa|\chi|/\chi_c$. Sustituyendo $a=z-z^2$ en $V_{\rm PT}/V_0=az/2-z^2/4+z^3/6$ obtenemos $z^2/4-z^3/3$. Por tanto,

$$\min_\varphi V_{\rm PT}\sim-\frac{V_0\kappa^{3/2}}{3\chi_c^3}|\chi|^3.$$

El término positivo $\lambda_\chi\chi^4/4$ domina ese cúbico, mientras que para $\chi$ acotado el término $V_0\varphi^6/(6F^6)$ domina para $|\varphi|\to\infty$. Así el potencial polinómico $U_{\rm DE}+V_{\rm PT}$ es coercivo y está acotado inferiormente. Esta prueba exige los signos especificados y se refiere al truncamiento clásico. Si se incluye explícitamente $A^4v_J$, la misma conclusión global vale para $v_J\geq0$. Para $v_J<0$, el exponencial negativo domina a grandes $|\chi|$ y la elección polinómica no es globalmente estable. En una EFT con corte finito debe comprobarse la estabilidad en su dominio físico y no extrapolar automáticamente el polinomio fuera de él. El mínimo local y su matriz de masas dependen de los parámetros y de la densidad ambiental.

## 3. Ecuaciones completas en Jordan

Definimos $g_{\mu\nu}=A^{-2}\widetilde g_{\mu\nu}$, conservamos los mismos campos escalares y ponemos $V=U_{\rm DE}+V_{\rm PT}$, con el vacío SM dentro de $S_{\rm SM}$. Tras transformar la curvatura e integrar el término de divergencia por partes, la acción es

$$S=\int d^4x\sqrt{-\widetilde g}\left[\frac12\mathcal F\widetilde R-\frac12 K(\widetilde\partial\chi)^2-\frac12 L(\widetilde\partial\varphi)^2-W\right]+S_{\rm SM}[\widetilde g,\Psi],$$

$$\mathcal F=M_{\rm Pl}^2A^{-2},\quad K=A^{-2}(1-6M_{\rm Pl}^2\alpha^2),\quad L=A^{-2},\quad W=A^{-4}V.$$

Aquí $\alpha=d\ln A/d\chi$. El signo de $K$ por sí solo no determina la presencia de un fantasma, pues $\chi$ se mezcla cinéticamente con la métrica. La transformación inversa recupera los cinéticos canónicos Einstein para $A>0$.

Variando la métrica y ambos campos, con derivadas e índices de Jordan, obtenemos

$$\begin{aligned}
\mathcal F\widetilde G_{\mu\nu}={}&\widetilde T^{\rm SM}_{\mu\nu}+K\left(\partial_\mu\chi\partial_\nu\chi-\tfrac12\widetilde g_{\mu\nu}(\widetilde\partial\chi)^2\right)\\
&+L\left(\partial_\mu\varphi\partial_\nu\varphi-\tfrac12\widetilde g_{\mu\nu}(\widetilde\partial\varphi)^2\right)-\widetilde g_{\mu\nu}W
+\widetilde\nabla_\mu\widetilde\nabla_\nu\mathcal F-\widetilde g_{\mu\nu}\widetilde\Box\mathcal F,\\
0={}&K\widetilde\Box\chi+\tfrac12K_{,\chi}(\widetilde\partial\chi)^2-\tfrac12L_{,\chi}(\widetilde\partial\varphi)^2+\tfrac12\mathcal F_{,\chi}\widetilde R-W_{,\chi},\\
0={}&\widetilde\nabla_\mu(L\widetilde\nabla^\mu\varphi)-W_{,\varphi},\qquad
\frac{\delta S_{\rm SM}}{\delta\Psi}=0,\qquad \widetilde\nabla_\mu\widetilde T^{\mu\nu}_{\rm SM}=0.
\end{aligned}$$

La conservación SM sigue de la invariancia por difeomorfismos una vez satisfechas sus ecuaciones de campo. Para comprobar la equivalencia, $\mathcal F_{,\chi}=-2\alpha\mathcal F$ y $W_{,\chi}=A^{-4}(V_{,\chi}-4\alpha V)$. La traza de la ecuación métrica permite eliminar $\widetilde R$ de la ecuación de $\chi$ y recupera la fuente $-\alpha T_E$, con $T_E=A^4\widetilde T$. En el límite $A=1$ constante, $\mathcal F=M_{\rm Pl}^2$, $K=L=1$ y se recuperan las ecuaciones canónicas Einstein. Véase la transformación de marcos en [Catena, Pietroni y Scarabello](https://arxiv.org/abs/astro-ph/0604492).

## 4. Umbral del electrón y anomalía en un plasma elegido

Elegimos QED en equilibrio con fotones y un fermión de Dirac de masa Jordan $m_e$, potencial químico cero y presión de vacío substraída. Es un sector de referencia, no la ecuación de estado completa del SM. A orden libre, con $y=m_e/T_J$ y degeneración cuatro,

$$\Theta_{J,e}^{(0)}=\frac{4m_e^2T_J^2}{2\pi^2}\int_0^\infty dx\,\frac{x^2}{\sqrt{x^2+y^2}}\frac{1}{e^{\sqrt{x^2+y^2}}+1}.$$

El fotón libre aporta traza cero. Si $y\to0$, la integral tiende a $\pi^2/12$, por lo que $\Theta_{J,e}^{(0)}\to m_e^2T_J^2/6$. Para $y\gg1$, el gas en equilibrio químico está suprimido exponencialmente, $\Theta_{J,e}^{(0)}\simeq4m_e(m_eT_J/2\pi)^{3/2}e^{-m_e/T_J}$. La integral describe de forma continua el umbral $T_J\sim m_e$.

Para aislar un término interactuante explícito, tomamos además el límite ultrarrelativista $T_J\gg m_e$, acoplamiento débil y una especie Dirac. La presión QED de dos lazos es

$$P_J/T_J^4=\frac{11\pi^2}{180}-\frac{5e^2(T_J)}{288}+O(e^3),\qquad \beta(e)=\frac{de}{d\ln T_J}=\frac{e^3}{12\pi^2}+O(e^5).$$

Usando $\Theta_J=T_J^5d(P_J/T_J^4)/dT_J$ a parámetros físicos fijos, la primera contribución de anomalía es

$$\Theta_{J,{\rm anom}}=-\frac{5e^4(T_J)}{1728\pi^2}T_J^4+O(e^5T_J^4).$$

El signo negativo corresponde a QED con esta convención de $\Theta=\rho-3p$ y al orden indicado. La presión usada corresponde al gas QED de masa despreciable y una especie, estudiado por [Parwani y Corianò](https://arxiv.org/abs/hep-ph/9409269). La ecuación de estado completa incluye correcciones de masa e interacción y otras especies. El término masivo libre es válido a través del umbral, mientras que el término de anomalía mostrado es asintótico para $T_J\gg m_e$ y no constituye una fórmula uniforme cerca del umbral.

Con esta convención, la fuente Einstein es $\alpha A^4(4v_J+\Theta_J^{\rm sub})$. En la ventana ultrarrelativista del ejemplo se obtiene la aproximación mediante la suma de las contribuciones de masa libre y anomalía mostradas, con correcciones mixtas y de orden superior pendientes. Una presión interactuante completa debe reemplazar esa aproximación y evita contar dos veces sus términos cinéticos. La elección de $v_J$, los parámetros y una ecuación de estado SM completa determina una aplicación cosmológica concreta.
