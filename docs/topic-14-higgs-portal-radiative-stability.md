# 18 — Portal de Higgs y estabilidad radiativa de χ (tema 14)

**Estado:** benchmarks condicionales; GHRT no ha seleccionado una acción de portal. Esto no resuelve la naturalidad del campo.

## Hipótesis y convenciones

Se usa $c=ℏ=1$, $H^0=(v+h)/√2$, $v=246\,\mathrm{GeV}$, firma métrica del marco GHRT y escala ilustrativa $m_χ=10^{-33}\,\mathrm{eV}=10^{-42}\,\mathrm{GeV}$. Esta es una masa objetivo para mostrar la jerarquía, no una predicción. El repositorio deja pendiente asignar el Higgs a una sola de las acciones de materia conforme o portal explícito. No se deben sumar ambas sin fijar marco y eliminar doble conteo.

## 1. Portal renormalizable par

Elegimos como benchmark el potencial
$$
V=-μ_H^2H^\dagger H+λ_H(H^\dagger H)^2+U(χ)+\frac{λ_{Hχ}}2(H^\dagger H)χ^2,
$$
con $[λ_{Hχ}]=0$ en dimensión de masa (coeficiente adimensional). En la dirección radial $H^\dagger H=r^2/2$, el término portal es $λ_{Hχ}r^2χ^2/4$. En el vacío centrado $(r,χ)=(v,0)$:
$$
m_{χ,\mathrm{tree}}^2=U''(0)+\frac{λ_{Hχ}v^2}{2},\qquad M_{hχ}^2=0.
$$
**Derivación.** Poner $r=v+h$: el potencial portal contiene $λ_{Hχ}(v+h)^2χ^2/4$. El coeficiente de $χ^2$ en $h=0$ es $λ_{Hχ}v^2/4$. Compararlo con el término canónico de masa $m^2χ^2/2$ da $δm_χ^2=λ_{Hχ}v^2/2$. En $χ=0$ no existe término cruzado $hχ$. Si el vacío está desplazado, $χ=w+δχ$, el término cruzado pasa a ser $λ_{Hχ}vw\,hδχ$.

La matriz radial en $(h,δχ)$ es
$$
\mathcal M^2=\begin{pmatrix}2λ_Hv^2&λ_{Hχ}vw\\λ_{Hχ}vw&U''(w)+λ_{Hχ}v^2/2\end{pmatrix}.
$$
Para mezcla pequeña, $|θ|\simeq|λ_{Hχ}vw|/|m_h^2-m_χ^2|$. La estabilidad local exige autovalores positivos. La mezcla y los límites experimentales dependen del vacío $w$ y del espectro todavía no fijados.

Sin cancelar el término del portal contra $U''(0)$, exigir $|δm_χ^2|\le m_χ^2$ implica
$$
|λ_{Hχ}|\le\frac{2m_χ^2}{v^2}.
$$
**Sustitución numérica.** $m_χ=10^{-42}\,\mathrm{GeV}$, así $m_χ^2=10^{-84}\,\mathrm{GeV}^2$. Además $v^2=246^2\,\mathrm{GeV}^2=6.0516\times10^4\,\mathrm{GeV}^2$. Por tanto $2m_χ^2/v^2=2\times10^{-84}/(6.0516\times10^4)=3.30\times10^{-89}$. La jerarquía de masas es $m_h/m_χ\simeq125/10^{-42}=1.25\times10^{44}$. Es una condición de no cancelación para este benchmark, no un límite experimental universal.

**Umbral a un lazo (orden de magnitud).** El portal permite una corrección de escala $|δm_χ^2|\sim|λ_{Hχ}|m_h^2/(16π^2)$, con factor de orden uno dependiente de multiplicidades y convención. Imponiendo $|δm_χ^2|\le10^{-84}\,\mathrm{GeV}^2$ y $m_h=125\,\mathrm{GeV}$:
$$
|λ_{Hχ}|\lesssim16π^2\frac{10^{-84}}{125^2}=1.01\times10^{-86}.
$$
Esto no es un cálculo del potencial cuántico completo. El matching físico requiere el Lagrangiano, regularización, condiciones de renormalización y umbrales especificados. El término cuadrático de corte $∝λ_{Hχ}Λ^2$ expresa sensibilidad Wilsoniana a umbrales y no es, por sí mismo, observable independiente del esquema.

La simetría $χ\mapsto-χ$ elimina operadores impares, pero permite tanto $m_χ^2χ^2$ como el portal par, de modo que no protege la masa ultraligera. El ejemplo de singlete escalar es un benchmark de operador, no prueba de viabilidad GHRT ([Karahan y Korutlu, 2014](https://arxiv.org/abs/1404.0175)).

## 2. Portal periódico

Considérese por separado
$$
V_{Hχ}=ε_H(H^\dagger H)[1-\cos(χ/f)],
$$
con $[ε_H]=\mathrm{masa}^2$ y $[f]=\mathrm{masa}$. Para $|χ/f|\ll1$, usar $1-\cos x=x^2/2+O(x^4)$ y $H^\dagger H=v^2/2$ da
$$
V_{Hχ}\simeq ε_H\frac{v^2}{2}\frac{χ^2}{2f^2}=\frac{ε_Hv^2}{4f^2}χ^2.
$$
Comparando con $δm^2χ^2/2$ se obtiene $δm_χ^2=ε_Hv^2/(2f^2)$. Dimensiones: $[ε_H]=2$, $[v^2/f^2]=0$, luego $[δm^2]=2$. Si otros términos no cancelan la curvatura, $|ε_H|/f^2\lesssim2m_χ^2/v^2=3.30\times10^{-89}$. El signo también importa para estabilidad. La periodicidad discreta no equivale al corrimiento continuo $χ\toχ+c$ y no protege automáticamente la masa. Una propuesta tipo axión debe especificar todos los términos de ruptura (spuriones), anomalías, gravedad y potencial efectivo; este matching no se ha calculado.

## 3. Portal derivativo shift-simétrico

Como alternativa de EFT, considérense
$$
\mathcal L_{\rm der}=\frac{c_H}{Λ^2}(H^\dagger H)∂_μχ∂^μχ.
$$
Es de dimensión seis, respeta $χ\toχ+c$ y no genera una masa de árbol. Con la firma $(-,+,+,+)$ y cinético canónico $-\frac12(\partial χ)^2$, el valor de Higgs da $-\frac12 Z_χ(\partial χ)^2$, con $Z_χ=1-c_Hv^2/Λ^2$. Se debe exigir $Z_χ>0$ y validez de la EFT. Si el corrimiento es exacto para todas las interacciones cuánticas, los diagramas que lo respetan no pueden generar un potencial de $χ$. Si se rompe suavemente, hay que especificar spuriones y calcular las correcciones proporcionales. El operador tipo axión-Higgs se estudia en Bauer, Rostagni y Spinner, [“The Axion-Higgs Portal” (2023)](https://arxiv.org/abs/2207.05762), [Phys. Rev. D](https://doi.org/10.1103/PhysRevD.107.015007). No implica que sea el portal GHRT ni resuelve la masa con $U_{\rm DE}$, $A(χ)$, gravedad u otras rupturas presentes.

## 4. Protecciones candidatas y sus límites

| Candidato | Qué puede proteger | Qué falta comprobar |
|---|---|---|
| $Z_2:χ\to-χ$ | Prohíbe términos impares. | No prohíbe la masa ni el portal $H^\dagger Hχ^2$. |
| Corrimiento continuo aproximado | En el límite exacto elimina potencial y permite derivadas. | Listar rupturas de $U_{\rm DE}$, materia, portal, transición y gravedad; calcular sus umbrales. |
| Pseudo-Nambu–Goldstone / axión | Una ruptura pequeña, identificada y controlada puede producir masa pequeña. | La periodicidad del operador aislado no fija la amplitud total ni incluye los demás sectores. |
| Escala clásica / Higgs–dilatón | Puede crear una dirección plana clásica y relacionar escalas. | La anomalía de traza y generación cuántica de escalas pueden levantarla; no garantiza masa protegida. |

La naturalidad técnica de un parámetro pequeño requiere simetría restaurada al anularlo (['t Hooft, *Naturalness, chiral symmetry, and spontaneous chiral symmetry breaking*](https://doi.org/10.1007/978-1-4684-7571-5_9)). Es una pauta de construcción, no prueba de una protección GHRT completa.

## 5. Camino para verificar una realización

1. Fijar marco (Einstein/Jordan), asignación de los campos SM a una acción, simetrías, dimensiones y dominio EFT; comprobar que no se duplica el Higgs.
2. Expandir alrededor del vacío; derivar condiciones de estacionariedad y la matriz completa de Higgs, $χ$ y, si aplica, $φ$; verificar autovalores y mezcla.
3. Especificar regularización, condiciones de renormalización y partículas/umbrales. Calcular matching y running de masa, mezcla y operadores de potencial; separar las partes finitas del estimador de sensibilidad a corte.
4. Declarar los spuriones de cualquier protección y revisar todos los sectores acoplados, anomalías y supuestos gravitatorios.
5. Solo con parámetros y vacío fijados, comparar mezcla/acoplamientos con colisionadores, quinta fuerza y equivalencia; insertar entonces esos parámetros en cosmología e historia térmica.

El documento aporta derivaciones de benchmark, no una región permitida ni una arquitectura elegida. No se ha calculado un potencial cuántico completo ni se afirma que la naturalidad de GHRT esté resuelta.
