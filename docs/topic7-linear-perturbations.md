# Tema 7 — Perturbaciones cosmológicas lineales (base condicional)

**Estado:** derivación para una teoría escalar canónica con acoplamiento conforme universal. No es una predicción de GHRT: aún hay que fijar acción, especies, funciones y fondo cosmológico.

## Hipótesis y convención

Usamos unidades naturales, firma $(-,+,+,+)$, $\widetilde g_{\mu\nu}=A^2(\chi)g_{\mu\nu}$, $\alpha=d\ln A/d\chi$ y $\beta=M_{\rm Pl}\alpha$. Suponemos

$$S=\int\sqrt{-g}\left[\frac{M_{\rm Pl}^2}{2}R-\frac12(\partial\chi)^2-U(\chi)\right]d^4x+S_m[A^2g,\psi_m]+S_u[g,\psi_u].$$

$m$ es una especie acoplada y $u$ una especie desacoplada; esta división evita contar el mismo sector dos veces, pero GHRT aún debe elegirla. El balance homogéneo es

$$\dot\rho_m+3H(\rho_m+p_m)=-\alpha\dot\chi T_m,\qquad \ddot\chi+3H\dot\chi+U_{,\chi}=\alpha T_m,\quad T_m=-\rho_m+3p_m.$$

Los términos de intercambio se cancelan al sumar los sectores. Para polvo, $T_m=-\rho_m$ y $\dot\rho_m+3H\rho_m=\alpha\dot\chi\rho_m$.

## Ecuación lineal

En gauge newtoniano, $ds^2=-(1+2\Psi)dt^2+a^2(1-2\Phi)d\mathbf{x}^2$. La perturbación escalar en Fourier satisface

$$
\delta\ddot\chi+3H\delta\dot\chi+\left[\frac{k^2}{a^2}+U_{,\chi\chi}-\alpha_{,\chi}T_m\right]\delta\chi
=\dot\chi(\dot\Psi+3\dot\Phi)-2(U_{,\chi}-\alpha T_m)\Psi+\alpha\delta T_m.
$$

$\delta T_m$ contiene perturbaciones de densidad, presión y tensiones; solo para polvo ideal $\delta T_m\simeq-\delta\rho_m$. En ese límite la masa local a **densidad física fija** es $m_{\rm loc}^2=U_{,\chi\chi}+\alpha_{,\chi}\rho_m$. A **densidad auxiliar fija** $\rho_* = \rho_m/A$, la curvatura es $U_{,\chi\chi}+\rho_*A_{,\chi\chi}=U_{,\chi\chi}+\rho_m(\alpha_{,\chi}+\alpha^2)$. El término $\alpha^2\rho_m$ aparece porque cambia $\rho_m$ si se mantiene fijo $\rho_*$. Hay que declarar qué variable de densidad se mantiene fija.

La ecuación de materia debe derivarse y perturbarse desde la misma acción: $\nabla_\mu T_m^{\mu\nu}=\alpha T_m\nabla^\nu\chi$. En el límite no relativista, la aceleración incluye $-\nabla\Psi-\alpha\nabla\delta\chi$.

## Límite cuasiestático y comprobaciones

Para $k/a\gg H$, fondo lento, $m_{\rm loc}^2>0$, polvo acoplado, derivadas temporales del escalar pequeñas y tensión escalar despreciable en Poisson:

$$\left(k^2/a^2+m_{\rm loc}^2\right)\delta\chi\simeq-\alpha\delta\rho_m,\qquad -k^2\Psi/a^2\simeq\delta\rho_m/(2M_{\rm Pl}^2),\quad \Phi\simeq\Psi,$$
$$\frac{G_{\rm eff}}{G_N}\simeq1+2\beta^2\frac{k^2}{k^2+a^2m_{\rm loc}^2},\qquad G_N=(8\pi M_{\rm Pl}^2)^{-1}.$$

El camino de comprobación es: (1) variar una acción única para fijar el signo del acoplamiento y conservar energía; (2) linealizar en un gauge declarado sin omitir $\delta T$ ni términos métricos; (3) comprobar la diferencia entre densidad física y auxiliar; (4) imponer explícitamente el límite sub-Hubble para llegar a la respuesta tipo Yukawa; y (5) verificar que $\alpha\to0$ o una masa grande suprime la fuerza adicional. El realce $2\beta^2$ solo es válido en este límite lineal sin apantallamiento.

Para mostrar cómo entra el intercambio en el crecimiento, sea $\delta_n$ el contraste de **número de partículas** de polvo acoplado, con velocidad peculiar física $\mathbf v$ y $\theta=a^{-1}\nabla\cdot\mathbf v$. La conservación del número y la ecuación de movimiento de las partículas, en el límite newtoniano sub-Hubble, son $\dot\delta_n\simeq-\theta$ y $\dot{\mathbf v}+(H+\alpha\dot\chi)\mathbf v=-a^{-1}\nabla(\Psi+\alpha\delta\chi)$. Al combinarlas se obtiene

$$\ddot\delta_n+(2H+\alpha\dot\chi)\dot\delta_n\simeq-\frac{k^2}{a^2}(\Psi+\alpha\delta\chi).$$

El término $\alpha\dot\chi$ es el arrastre por el cambio temporal de la masa de las partículas, $m(\chi)=A(\chi)m_0$. Solo si $|\alpha\dot\chi|\ll H$ y las variaciones locales de masa $|\alpha\delta\chi|$ son despreciables frente a $|\delta_n|$ se puede escribir, además de las hipótesis anteriores,

$$\ddot\delta_n+2H\dot\delta_n\simeq4\pi G_N\rho_m\delta_n\left[1+2\beta^2\frac{k^2}{k^2+a^2m_{\rm loc}^2}\right].$$

En general hay que evolucionar conjuntamente las perturbaciones de densidad de masa, número, campo y métrica; no basta con sustituir $G_N$ por $G_{\rm eff}$ en la ecuación de crecimiento desacoplada. Por tanto, esto no calcula $f\sigma_8$, lentes ni estabilidad completa: se necesita integrar Einstein, campo y todas las especies con condiciones iniciales fijadas. La masa negativa puede causar inestabilidad taquiónica; estabilidad fantasma, gradiente y taquiónica son pruebas distintas. Las anomalías de traza y umbrales térmicos agregan fuentes.

Referencias: [Amendola (2000)](https://arxiv.org/abs/astro-ph/9906073); [Ma & Bertschinger (1995)](https://arxiv.org/abs/astro-ph/9506072).
