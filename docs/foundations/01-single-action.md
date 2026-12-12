# 1. Acción única: benchmark y asignación de sectores

**Estado:** benchmark condicional para derivar; no es una acción única confirmada ni un modelo validado observacionalmente.

## Convenciones y acción

Usamos $c=\hbar=1$, firma $(-,+,+,+)$ y masa de Planck reducida $M_{\rm Pl}=(8\pi G)^{-1/2}$. $g_{\mu\nu}$ es la métrica de Einstein; el Modelo Estándar (SM) entero, incluido el Higgs, ve la métrica de Jordan $\widetilde g_{\mu\nu}=A^2(\chi)g_{\mu\nu}$, donde

$$A(\chi)=\exp\!\left(\frac{\chi^2}{2M^2}\right),\qquad M>0.$$

La acción de referencia es

$$
\boxed{S=\int d^4x\sqrt{-g}\left[\frac{M_{\rm Pl}^2}{2}R-
\frac12(\partial\chi)^2_{\!L}-\frac12(\partial\varphi)^2_{\!L}
-U_{\rm DE}(\chi)-V_{\rm PT}(\varphi,\chi)\right]
+S_{\rm SM}[\widetilde g_{\mu\nu},\Psi_{\rm SM}]}
$$

Aquí $(\partial X)^2_{\!L}\equiv g^{\mu\nu}\partial_\mu X\partial_\nu X$, así el signo de cada término cinético es $-\frac12(\partial X)^2_{\!L}$ para la firma elegida. El benchmark de transición es

$$
V_{\rm PT}=V_0\left[\frac{a_{\rm eff}(\chi)}2\left(\frac{\varphi}{F}\right)^2-
\frac14\left(\frac{\varphi}{F}\right)^4+\frac16\left(\frac{\varphi}{F}\right)^6\right],\qquad
a_{\rm eff}=a_{\rm high}-\kappa\frac{\chi^2}{\chi_c^2}.
$$

## Comprobación dimensional y asignación

En unidades de masa, $[\chi]=[\varphi]=[M]=[F]=[\chi_c]=[M_{\rm Pl}]=1$; $[U_{\rm DE}]=[V_0]=4$; $a_{\rm high}$, $\kappa$, $A$ y $a_{\rm eff}$ son adimensionales. Así $[R]=2$ hace $[M_{\rm Pl}^2R]=4$, $[\partial X]=2$ hace los cinéticos de dimensión cuatro, y $\varphi/F$, $\chi/\chi_c$ y el exponente de $A$ no tienen dimensión. La densidad lagrangiana tiene homogéneamente dimensión cuatro. El coeficiente del operador $\varphi^6$ es $V_0/(6F^6)$, de dimensión $-2$; se trata de un EFT cuyo corte y rango de campo aún hay que fijar.

La asignación evita el doble conteo de manera directa: toda la materia, con sus interacciones, aparece una sola vez en $S_{\rm SM}[\widetilde g,\Psi_{\rm SM}]$. El factor $\sqrt{-\widetilde g}=A^4\sqrt{-g}$ está incluido ahí. No se agrega otro $S_m$ con los mismos campos ni un término portal $\chi$–Higgs encima de ese SM universal. La variación de este único funcional inducirá el acoplamiento a la traza.

La gravedad y los dos escalares canónicos viven en Einstein. $\varphi$ no se acopla directamente al SM; por ello esta acción no deriva un canal de recalentamiento. $U_{\rm DE}(\chi)$ permanece genérico porque no se ha seleccionado una función única. La acción es difeomorfa e invariante bajo gauge SM; el potencial de transición es par en $\varphi$. La simetría $\chi\to-\chi$ del conjunto solo se cumple si $U_{\rm DE}$ es par.

## Operadores omitidos y alcance

Portales adicionales, acoplamientos disformales y acoplamientos no mínimos a curvatura se omiten como parte de esta elección; las simetrías listadas no prohíben en general todos esos operadores. Curvatura y lazos del SM también pueden exigir contraterminos en una EFT curva. La forma par de $A$ no demuestra naturalidad ni protección radiativa de la masa de $\chi$. Si se añaden operadores, cambia la acción y deben repetirse la variación, la fuente de traza y las pruebas de equivalencia.

El camino de auditoría es: inventariar campos y marco una sola vez; revisar las dimensiones término a término; variar la métrica de Jordan respecto a $\chi$ para encontrar su única fuente SM; y declarar cuáles operadores permitidos se han omitido. Siguen abiertos $U_{\rm DE}$, parámetros, corte y dominio EFT, correcciones cuánticas, condiciones iniciales, interacción de recalentamiento y comparación con observaciones. Ver [02 — variación y conservación](02-variation-conservation.md) y [03 — fuente de traza](03-trace-source.md). El esquema está relacionado con [02 — marco matemático](../02-mathematical-framework.md), [03 — sector de Higgs](../03-higgs-vacuum-sector.md), [04 — acoplamiento a la traza](../04-trace-coupling.md) y [16 — auditoría](../16-mathematical-audit-and-unification-architectures.md); los portales discutidos allí quedan fuera de este benchmark.
