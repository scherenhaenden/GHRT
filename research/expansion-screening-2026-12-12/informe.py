import csv
import math
from pathlib import Path
from textwrap import fill

_SUPERSCRIPTS = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')


def _fmt_es(val: float, fmt: str) -> str:
    return format(val, fmt).replace('.', ',')


def _fmt_sci_es(val: float, decimals: int = 2) -> str:
    if val == 0:
        return f"0,{'0' * decimals}"
    exp = math.floor(math.log10(abs(val)))
    mant = val / (10 ** exp)
    mant_rounded = round(mant, decimals)
    if mant_rounded >= 10.0:
        mant_rounded /= 10.0
        exp += 1
    mant_str = f'{mant_rounded:.{decimals}f}'.replace('.', ',')
    exp_str = str(exp).translate(_SUPERSCRIPTS)
    return f'{mant_str} × 10{exp_str}'


def extract_report_metrics(base_dir: Path) -> dict[str, float]:
    """Extract reference metrics for the PDF report from conjunto.csv and fondo_B.csv."""
    base_dir = Path(base_dir)
    with open(base_dir / 'conjunto.csv', newline='') as f:
        conjunto_rows = list(csv.DictReader(f))
    if not conjunto_rows:
        raise ValueError('conjunto.csv is empty')
    ref = conjunto_rows[0]
    m_ref = float(ref['M_Mpl'])
    f_dense_pct = float(ref['Fchi_FN_deep']) * 100.0
    f_shallow_pct = float(ref['Fchi_FN_shallow']) * 100.0
    k_ref = float(ref['K'])
    du_ref = float(ref['deltaU_rhoDE'])
    k_du_product = k_ref * du_ref

    with open(base_dir / 'fondo_B.csv', newline='') as f:
        fondo_rows = list(csv.DictReader(f))
    z_accel = None
    for r1, r2 in zip(fondo_rows, fondo_rows[1:]):
        q1, q2 = float(r1['qJ']), float(r2['qJ'])
        if (q1 <= 0.0 <= q2) or (q2 <= 0.0 <= q1):
            z1, z2 = float(r1['zJ']), float(r2['zJ'])
            if q2 == q1:
                z_accel = z1
            else:
                z_accel = z1 - q1 * (z2 - z1) / (q2 - q1)
            break
    if z_accel is None:
        raise ValueError('No qJ=0 crossing found in fondo_B.csv')

    return {
        'M_ref': m_ref,
        'f_dense_pct': f_dense_pct,
        'f_shallow_pct': f_shallow_pct,
        'K_ref': k_ref,
        'du_ref': du_ref,
        'k_du_product': k_du_product,
        'z_accel': z_accel,
    }


def build_pdf(base_dir: Path) -> Path:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    import numpy as np

    p = Path(base_dir)
    metrics = extract_report_metrics(p)
    load = lambda f: np.loadtxt(p / (f + '.csv'), delimiter=',', skiprows=1)
    a = load('conjunto')
    b = load('fondo_B')
    n = load('sin_constante_B')
    ink = '#132e46'
    teal = '#007c76'
    red = '#b74928'
    grey = '#516779'
    plt.rcParams.update({
        'text.color': ink,
        'axes.labelcolor': ink,
        'font.size': 10,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'axes.edgecolor': '#8497ab',
        'xtick.color': grey,
        'ytick.color': grey,
        'pdf.fonttype': 42,
    })

    fig = None

    def t(x, y, s, size=11, co=ink, bold=False):
        fig.text(x, y, s, fontsize=size, color=co, weight='bold' if bold else 'normal', va='top', linespacing=1.42)

    def para(y, s):
        t(.085, y, fill(s, 88), 10.4)

    def page(i, title, sub):
        nonlocal fig
        fig = plt.figure(figsize=(8.27, 11.69))
        t(.085, .953, 'GHRT    /    NOTA DE CÁLCULO                                     12 DIC 2026     •     0' + str(i), 10, teal, True)
        t(.085, .908, title, 21, ink, True)
        t(.085, .858, sub, 11, grey)
        t(.085, .044, 'GHRT   /   9120625      •      Rama de simetrón      /      Cálculo exploratorio, sin ajuste observacional', 8.5, grey)

    def plot(box):
        ax = fig.add_axes(box)
        ax.grid(alpha=.21)
        ax.tick_params(labelsize=9)
        return ax

    def end(pdf):
        pdf.savefig(fig)
        plt.close(fig)

    m_ref_str = _fmt_es(metrics['M_ref'], '.4f')
    f_dense_str = _fmt_es(metrics['f_dense_pct'], '.3f') + ' %'
    f_shallow_str = _fmt_es(metrics['f_shallow_pct'], '.2f') + ' %'
    z_accel_str = _fmt_es(metrics['z_accel'], '.3f')
    k_du_str = _fmt_sci_es(metrics['k_du_product'], 2)
    k_ref_str = f"{metrics['K_ref']:.0f}"
    du_ref_str = _fmt_sci_es(metrics['du_ref'], 2)

    out_pdf = p / 'GHRT-expansion.pdf'
    with PdfPages(out_pdf) as pdf:
        page(1, '¿Pueden coexistir los dos efectos?', 'Expansión en el marco de Jordan y atracción adicional alrededor de una esfera.')
        t(.085, .80, 'Sí, con una energía constante calibrada', 15, teal, True)
        para(.76, f'Con M/Mpl = {m_ref_str}, el fondo acelera hoy y la fuerza escalar añade un {f_dense_str} a la de Newton a dos radios de la esfera densa. Al quitar el término constante del potencial, la expansión desacelera. La materia de referencia se mantiene fija.')
        ax = plot([.15, .423, .765, .213])
        ax.plot(b[:, 0], b[:, 4], color=teal, lw=2.4, label='Con constante')
        ax.plot(n[:, 0], n[:, 4], color=red, lw=2, ls='--', label='Sin constante')
        ax.axhline(0, color=grey, lw=.9)
        ax.scatter([metrics['z_accel']], [0], color=teal, zorder=4)
        ax.text(.70, -.12, f'Cambio de signo en z ≈ {z_accel_str}', fontsize=9)
        ax.set(xlabel='Corrimiento al rojo de Jordan', ylabel='Desaceleración q', xlim=(0, 2), ylim=(-.6, .64))
        ax.legend(loc='lower right', frameon=False, fontsize=9)
        t(.085, .345, 'Qué aporta el entorno', 14, ink, True)
        para(.309, f'Con el mismo campo cosmológico y radio de 1 kpc, la esfera difusa da una fuerza adicional del {f_shallow_str} de Newton. El contraste con la esfera densa permite distinguir el apantallamiento ambiental de un acoplamiento débil en todas partes.')
        t(.085, .209, 'Qué se ha supuesto', 14, ink, True)
        para(.174, 'Se fijan el acoplamiento en vacío βᵥ = 1, la ruptura en a = 0,25 y la rama positiva posterior. La materia es polvo universal. El cálculo local usa una partícula de prueba sin apantallamiento propio. El 1 % es una referencia ilustrativa, sin valor de límite experimental.')
        end(pdf)
        page(2, 'Diez elecciones de parámetros', 'Cada fila comparte los parámetros y el campo de fondo entre ambas escalas.')
        cols = [.085, .237, .441, .637, .806]
        for x, s in zip(cols, ['M / Mpl', 'Máx. |ΔH/H|', 'Fuerza densa', 'Fuerza difusa', 'ΔU / ρDE']):
            t(x, .80, s, 9, grey, True)
        for i, r in enumerate(a):
            for j, (x, s) in enumerate(zip(cols, [f'{r[0]:.5f}', f'{r[4]:.3e}', f'{r[7]*100:.3f} %', f'{r[8]*100:.2f} %', f'{r[5]:.3e}'])):
                t(x, .769 - .025 * i, s.replace('.', ','), 9.5, teal if j == 2 and i < 3 else ink, j == 2)
        para(.495, 'La desviación de H se mide frente al fondo plano de referencia en 401 valores de z entre 0 y 2. Ambas fuerzas son adicionales a la newtoniana, a r = 2R. El potencial de superficie vale 10⁻⁶ para la fuente densa y 10⁻¹⁰ para la difusa.')
        ax = plot([.15, .169, .76, .19])
        for phi, col, lab in [('1e-06', teal, 'Densa'), ('1e-10', red, 'Difusa')]:
            f = load('perfil_B_' + phi)
            ax.semilogx(f[:, 0], f[:, 1], lw=2.3, color=col, label=lab)
        ax.set(xlim=(.05, 50), xlabel='Distancia al centro en radios de la fuente', ylabel='Campo χ / v')
        ax.axvline(1, lw=.9, color=grey, ls=':')
        ax.legend(loc='center left', frameon=False)
        t(.085, .092, 'Perfil no lineal de la primera fila. La línea vertical señala la superficie de la esfera.', 9, grey)
        end(pdf)
        page(3, 'Del potencial a la fuerza local', 'La normalización y el código completo están en el paquete reproducible.')
        t(.085, .80, '01    Fijar el potencial y el acoplamiento', 13, teal, True)
        t(.085, .755, r'$U=3M_{\rm Pl}^2 H_{\rm ref}^2 L+\lambda(\chi^2-v^2)^2/4,\qquad A=\exp[\chi^2/(2M^2)]$', 13)
        para(.705, 'Se fija L = 0,685, Ωm = 0,315 y H de referencia = 67,4 km/s/Mpc. La curvatura en el origen cambia de signo cuando la densidad auxiliar iguala μ²M². Así se fija μ, y el acoplamiento en vacío fija v y λ.')
        t(.085, .608, '02    Resolver el fondo y transferir su valor actual', 13, teal, True)
        para(.566, 'Se integran las ecuaciones de Friedmann y Klein–Gordon desde a = 0,32. La conversión a Jordan usa el factor conforme y su derivada. El campo actual obtenido fija el contorno lejano del problema esférico, sin reajustar el acoplamiento.')
        t(.085, .468, '03    Cuantificar el compromiso entre ambas escalas', 13, teal, True)
        t(.085, .423, r'$K=6\Phi(M_{\rm Pl}/M)^2,\qquad K\,\frac{\Delta U}{\rho_{\rm DE,ref}}=\frac{3\Omega_m\beta_v^2\Phi}{2\Omega_\Lambda a_*^3}$', 14)
        para(.357, f'K mide el peso de la sobredensidad en la ecuación radial. Para la fuente densa, el producto vale {k_du_str}. En la primera fila K = {k_ref_str}, por lo que la altura del potencial equivale a solo {du_ref_str} de la energía oscura de referencia. La identidad depende de la familia escogida.')
        t(.085, .238, '04    Límites de la conclusión', 13, teal, True)
        para(.197, 'El barrido muestra coexistencia en una geometría ideal. Queda por comprobar la fuerza en entornos observados y la evolución desde antes de la ruptura de simetría. No incluye una transición de vacío, un ajuste de datos ni una prueba del Sistema Solar.')
        t(.085, .094, 'Referencias: arXiv 1001.4525, 1107.2112, 1208.4612 y 1807.06209. Derivación en README.md.', 8.8, grey)
        end(pdf)
    return out_pdf


if __name__ == '__main__':
    build_pdf(Path(__file__).resolve().parent)
