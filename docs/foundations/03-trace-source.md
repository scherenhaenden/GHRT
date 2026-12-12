# 3. Fuente de traza para mezclas y especies térmicas

**Estado:** derivación condicional al acoplamiento conforme universal de [01](01-single-action.md). Amplía los casos ideales de [02 — marco matemático](../02-mathematical-framework.md) y [04 — traza](../04-trace-coupling.md); no fija una ecuación de estado SM completa.

## Fuente escalar y momentos cinéticos

Con firma $(-,+,+,+)$ y $T_E=-\rho_E+3p_E$, la ecuación variada en [02](02-variation-conservation.md) contiene la fuente de materia $-\alpha T_E=+\alpha\Theta_E$, donde $\Theta_E=\rho_E-3p_E$. Para una especie isotrópica $i$, sea $q$ el momento físico local en el marco Einstein, $E_i=(q^2+m_i^2)^{1/2}$, $f_i(q)$ su ocupación y $g_i$ la degeneración. Del tensor cinético, $T^{00}=\int E_i,dn_i$ y la traza espacial es $\int q^2/E_i,dn_i$; dividir esta última por tres da presión. Con $dn_i=g_i q^2 f_i(q)dq/(2\pi^2)$,

$$
\rho_{E,i}=\frac{g_i}{2\pi^2}\int_0^\infty dq\,q^2E_if_i,\qquad
p_{E,i}=\frac{g_i}{6\pi^2}\int_0^\infty dq\,\frac{q^4}{E_i}f_i,
$$

$$
\Theta_i=\rho_{E,i}-3p_{E,i}
=\frac{g_i}{2\pi^2}\int_0^\infty dq\,q^2\frac{m_i^2}{E_i}f_i.
$$

La última forma se obtiene restando los integrandos, pues $E_i-q^2/E_i=m_i^2/E_i$. Así se comprueba que la contribución cinética de una población masiva es no negativa y su fuente es $+\alpha\Theta_i$. Para una mezcla ideal se suman los momentos por especie, no se sustituye la traza por la densidad total. El cociente por especie

$$\frac{\Theta_i}{\rho_{E,i}}=\frac{\int E_i\gamma_i^{-2}dn_i}{\int E_i dn_i},\qquad \gamma_i=E_i/m_i,$$

es un promedio ponderado por energía.

## Límites, comparación y ejemplo

Si $q\ll m_i$, la expansión $E_i\simeq m_i+q^2/(2m_i)$ muestra $\Theta_i\simeq\rho_{E,i}$ (correcciones según dispersión de velocidades): se recupera polvo. Si $m_i=0$, $\Theta_i=0$ para el gas cinético ideal. Para $q\gg m_i$, el peso de la traza cae como $m_i^2/E_i^2$.

Ejemplo numérico: una mezcla con media densidad $\rho_0/2$ en polvo y media en partículas con $\gamma=10$ tiene $\Theta=\rho_0/2+\rho_0/(2\cdot100)=0.505\rho_0$. Al añadir una radiación sin masa de densidad $\rho_0$, la traza no cambia, pero la densidad total pasa a $2\rho_0$; su fracción de traza es $0.2525$. Es una comprobación transparente de que $\Theta\ne\rho_{\rm total}$ en general.

En el gas ideal relativista en equilibrio, $f=[\exp(E/\mathcal T_E)-s]^{-1}$ con $s=+1$ para bosones y $-1$ para fermiones. La expansión de la integral anterior da $\Theta_B=g m^2\mathcal T_E^2/12+o(m^2\mathcal T_E^2)$ y $\Theta_F=g m^2\mathcal T_E^2/24+o(m^2\mathcal T_E^2)$. Para Maxwell–Boltzmann, $\Theta/\rho=m^2/(6\mathcal T_E^2)+o(m^2/\mathcal T_E^2)$, en acuerdo con [04](../04-trace-coupling.md). Estos coeficientes son ejemplos ideales; masas térmicas, interacciones o potenciales químicos los cambian.

## Umbrales, termodinámica y marcos

La transición de relativista a no relativista aparece como cambio suave de la integral cinética, por ejemplo

$$
\Theta_{i,\rm kin}(\mathcal T_E)=\frac{g_i}{2\pi^2}\int_0^\infty dq\,q^2
\frac{m_i^2}{\sqrt{q^2+m_i^2}}f_i(q),
$$

no como un escalón universal en $\mathcal T_E=m_i$. Hay que especificar masas, contenido de especies y estado de equilibrio. Para el plasma interactuante, es preferible calcular la traza de la presión completa. A potencial químico cero,

$$
\rho_E=\mathcal T_E\frac{dP}{d\mathcal T_E}-P,\qquad
\Theta_{\rm eq}=\mathcal T_E\frac{dP}{d\mathcal T_E}-4P.
$$

Los efectos de interacción que ya estén en $P$ no se suman de nuevo como una contribución cinética. En lenguaje de operadores, la traza cuántica incluye operadores de masa y términos de funciones beta; sus valores necesitan contenido, esquema de renormalización y orden de aproximación fijados. No se presume coeficiente universal ni magnitud del “kick”.

Si la masa Jordan es constante, la acción puntual $-m_J\int d\widetilde\tau=-m_J\int A d\tau_E$ implica $m_E=A m_J$ y $\partial_\chi\ln m_E=\alpha$. A momento Einstein y ocupación fijos, la derivada de $E=(q^2+m_E^2)^{1/2}$ reproduce $\partial_\chi\rho_{E,i}=\alpha\Theta_i$, una segunda verificación de la fuente variacional. Para fluidos, $\rho_E=A^4\widetilde\rho$, $p_E=A^4\widetilde p$ y $T_E=A^4\widetilde T$; la temperatura Einstein es $\mathcal T_E=A\widetilde{\mathcal T}$. Se deben mantener los marcos consistentes.

## Qué comprueba y qué no

La ruta es: derivar la presión desde la traza espacial del tensor; restar $\rho-3p$; verificar el integrando $m^2/E$; sumar especies; insertar el resultado en la ecuación escalar; y recuperar los límites de polvo y radiación sin masa. En equilibrio se contrasta con $\rho=\mathcal T\,dP/d\mathcal T-P$. Los momentos presuponen isotropía y cuasipartículas. Tensiones anisotrópicas, condensados, decaimientos, vacío y evolución fuera del equilibrio exigen el tensor real. No se calcula aquí una ecuación de estado SM, historia térmica, solución cosmológica ni observable. Cambiar a portales explícitos requiere volver a variar la acción.
