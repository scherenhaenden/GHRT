# Tema 8 — Diagrama de fases GHRT-VPT frente a densidad

**Estado:** clasificación algebraica exacta de mínimos de un potencial de juguete y barrido reproducible. No es una tasa de nucleación ni una predicción observacional.

Tomamos $U_{\rm eff}=U_0+E_*^4 W(y;a)$, $W=ay^2/2-y^4/4+y^6/6$, $y=\chi/f$, y $a=a_0+q(f/M)^2$, $q=\rho_*/E_*^4\ge0$. $\rho_*$ es la densidad auxiliar de materia no relativista, no la densidad total de Friedmann; radiación ideal no se puede sustituir sin calcular su traza térmica.

## Derivación y clasificación

La derivada se factoriza como $W_{,y}=y(a-y^2+y^4)$. Si $z=y^2$, los extremos no nulos satisfacen $z_\pm=(1\pm\sqrt{1-4a})/2$. La segunda derivada en ellos es $2z_\pm(2z_\pm-1)$: para $0<a<1/4$, $z_-$ es una barrera y $z_+$ un mínimo exterior, mientras el origen también es mínimo.

Sustituyendo $a=z-z^2$ en el potencial de un extremo: $W(\sqrt z)-W(0)=z^2(3-4z)/12$. Por eso la degeneración ocurre con $z_+=3/4$, es decir, $a=3/16$. En $0<a<3/16$ el origen es metaestable; en $3/16<a<1/4$ es el mínimo de menor energía. En $a=1/4$ la barrera y mínimo exterior se fusionan con curvatura cero; para $a>1/4$ queda solo el origen. En $a=0$, el término $-y^4/4$ vuelve inestable al origen aunque su curvatura cuadrática sea cero.

La masa cuadrática canónica es $m^2=(E_*^4/f^2)W_{,yy}$. La curvatura, el orden de energías y la vida media son cantidades distintas: este cálculo no obtiene una tasa.

## Mapeo a densidad y control numérico

Un umbral $a_c$ corresponde a $q_c=(a_c-a_0)/(f/M)^2$ y $\rho_{*,c}=E_*^4(M^2/f^2)(a_c-a_0)$, solo si $a_c\ge a_0$. Para $a_0=0.180$, $f/M=1$: la degeneración ocurre en $q=0.0075$, la fusión en $q=0.0700$, y la pérdida de estabilidad del origen está fuera del rango $q\ge0$. Con el signo del modelo, aumentar densidad eleva $a$; vaciar una cavidad solo lleva a $a_0$ y no cruza por debajo.

Reproducir con `python3 models/vpt_phase_diagram_sweep.py --a0 0.18 --f-over-m 1 --q-max 0.1 --steps 21`. El script calcula raíces de la cuadrática, clasifica por curvatura, compara energías y convierte cada $q$ en $a(q)$. Aserciones internas comparan extremos de $a=0.18$, degeneración exacta y densidades críticas. El barrido imprime CSV y usa biblioteca estándar.

Así se puede auditar la cadena: derivada → raíces → clasificación por segunda derivada → comparación de alturas → umbrales en densidad → comparación numérica con casos analíticos. La validación confirma el algebra y la implementación, no que la aproximación efectiva sea física. Gradientes, gravedad, temperatura, fluctuaciones y especies adicionales están omitidos; una metaestabilidad puede decaer por túnel. Véase [Coleman (1977)](https://doi.org/10.1103/PhysRevD.15.2929) y [Coleman–De Luccia (1980)](https://doi.org/10.1103/PhysRevD.21.3305).
