# 2. Variación de campos y conservación

**Estado:** derivación condicional para la acción de [01](01-single-action.md). Las conclusiones son ecuaciones de esa elección, no validación del modelo.

## Variación escalar

Con $T^{\rm SM}_{\mu\nu}=-(2/\sqrt{-g})\,\delta S_{\rm SM}/\delta g^{\mu\nu}$ y $T_{\rm SM}=g^{\mu\nu}T^{\rm SM}_{\mu\nu}$, variar $\chi$ a $g_{\mu\nu}$ fijo cambia la métrica materia en $\delta\widetilde g_{\mu\nu}=2\alpha\widetilde g_{\mu\nu}\delta\chi$, donde $\alpha=d\ln A/d\chi=\chi/M^2$. Entonces

$$
\frac{1}{\sqrt{-g}}\frac{\delta S_{\rm SM}}{\delta\chi}=\alpha T_{\rm SM},\qquad
T_{\rm SM}=A^4\widetilde T^\mu{}_{\mu}.
$$

El factor $A^4$ viene del elemento de volumen en cuatro dimensiones, por lo que la traza no es invariante de marco. Al variar los cinéticos e integrar por partes, con variaciones nulas en la frontera, los coeficientes de $\delta\chi$ y $\delta\varphi$ deben anularse punto a punto:

$$
\boxed{\Box\chi=U_{{\rm DE},\chi}+V_{{\rm PT},\chi}-\alpha T_{\rm SM}},\qquad
\boxed{\Box\varphi=V_{{\rm PT},\varphi}}.
$$

Escribiendo $x=\varphi/F$, el potencial elegido da $V_{,\varphi}=V_0(a_{\rm eff}x-x^3+x^5)/F$ y $V_{,\chi}=-V_0\kappa\chi x^2/\chi_c^2$. Con polvo, $T\simeq-\rho$ y la fuente de materia en la ecuación de $\chi$ es $+\alpha\rho$. No aparece fuente directa de $\varphi$ porque no hay operador $\varphi$–SM.

## Variación métrica y comprobación de Bianchi

Variar $g^{\mu\nu}$ da

$$
M_{\rm Pl}^2G_{\mu\nu}=T^{\rm scal}_{\mu\nu}+T^{\rm SM}_{\mu\nu},
$$

$$
T^{\rm scal}_{\mu\nu}=\partial_\mu\chi\partial_\nu\chi+
\partial_\mu\varphi\partial_\nu\varphi-g_{\mu\nu}\left[
\tfrac12(\partial\chi)^2+\tfrac12(\partial\varphi)^2+U_{\rm DE}+V_{\rm PT}\right].
$$

Para verificar los signos, tomamos la divergencia del tensor escalar. La identidad para un escalar canónico es $\nabla_\mu T_X^{\mu\nu}=(\Box X-V_{,X})\nabla^\nu X$. Usando ambas ecuaciones de movimiento se obtiene

$$
\nabla_\mu T_{\rm scal}^{\mu\nu}=-\alpha T_{\rm SM}\nabla^\nu\chi.
$$

Por la identidad geométrica $\nabla_\mu G^{\mu\nu}=0$, la ecuación Einstein requiere y satisface

$$
\boxed{\nabla_\mu T_{\rm SM}^{\mu\nu}=+\alpha T_{\rm SM}\nabla^\nu\chi},\qquad
\nabla_\mu(T_{\rm scal}^{\mu\nu}+T_{\rm SM}^{\mu\nu})=0.
$$

La comprobación es explícita: la pérdida/ganancia del sector escalar es la contraria a la de materia, así que el total se conserva. En Jordan, cuando se satisfacen las ecuaciones microscópicas SM, $\widetilde\nabla_\mu\widetilde T^\mu{}_{\nu}=0$. Los tensores con índices abajo obedecen $T^{\rm SM}_{\mu\nu}=A^2\widetilde T^{\rm SM}_{\mu\nu}$; para fluidos $\rho_E=A^4\widetilde\rho$ y $p_E=A^4\widetilde p$.

## Segunda comprobación: balance FLRW y límites

En $ds^2=-dt^2+a^2d\mathbf x^2$, la componente temporal de la ley de intercambio se vuelve

$$
\dot\rho_E+3H(\rho_E+p_E)=-\alpha T_{\rm SM}\dot\chi
=\alpha(\rho_E-3p_E)\dot\chi.
$$

Multiplicar las ecuaciones escalares homogéneas por $\dot\chi$ y $\dot\varphi$, respectivamente, da el balance contrario

$$
\dot\rho_{\rm scal}+3H(\rho_{\rm scal}+p_{\rm scal})
=+\alpha T_{\rm SM}\dot\chi,
$$

que cancela el intercambio de materia. Radiación clásica ideal ($T=0$) no intercambia energía conformemente; anomalías, interacciones y umbrales de masa pueden cambiar esa traza. En el límite $\alpha=0$, los sectores se conservan separadamente. Esta comprobación de límite y la de Bianchi verifican signos sin resolver condiciones iniciales ni una trayectoria cosmológica.

Las ecuaciones microscópicas del SM son las ecuaciones variacionales de su acción Jordan, no una sola ecuación de fluido. Permanecen abiertos $U_{\rm DE}$, parámetros, tratamiento cuántico de la traza, canal de recalentamiento y adecuación fenomenológica. Ver [03 — fuente de traza](03-trace-source.md), y los esquemas previos en [02](../02-mathematical-framework.md) y [16](../16-mathematical-audit-and-unification-architectures.md).
