"""Simulación estocástica del flujo vehicular en Av. Madero (Morelia)
cadena de Markov + Monte Carlo + GCLM propio.

Uso (desde la raíz del repositorio):
    python src/simulacion_trafico.py
"""
from pathlib import Path
import numpy as np

RAIZ = Path(__file__).resolve().parent.parent
ESTADOS = {0: "Fluido", 1: "Lento", 2: "Congestionado"}


class GeneradorPropioGCLM:
    """Generador Congruencial Lineal Mixto: X_{n+1} = (a X_n + c) mod m."""
    def __init__(self, semilla=20250614):
        self.m, self.a, self.c = 2**32, 1664525, 1013904223
        self.estado = semilla

    def siguiente_u(self):
        self.estado = (self.a * self.estado + self.c) % self.m
        return self.estado / self.m


def cargar_matriz():
    return np.loadtxt(RAIZ / "data" / "matriz_transicion.csv", delimiter=",", skiprows=1, usecols=(1, 2, 3))


def muestrear(estado_actual, rng, P):
    """Transformada inversa discreta."""
    u, acum = rng.siguiente_u(), 0.0
    for j, p in enumerate(P[estado_actual]):
        acum += p
        if u < acum:
            return j
    return estado_actual


def simular_trayectoria(P, dias=30, horas=14, semilla=20250614):
    rng = GeneradorPropioGCLM(semilla)
    est, tray = 0, [0]
    for _ in range(dias * horas - 1):
        est = muestrear(est, rng, P)
        tray.append(est)
    return tray


def monte_carlo(P, n_sim=1000, dias=30, horas=14, semilla0=20250614):
    """Devuelve matriz (n_sim x 3) con la proporción de tiempo en cada estado por simulación."""
    prop = np.zeros((n_sim, 3))
    for i in range(n_sim):
        tray = simular_trayectoria(P, dias, horas, semilla0 + i)
        prop[i] = np.bincount(tray, minlength=3) / len(tray)
    return prop


def distribucion_estacionaria(P):
    """Eigenvector izquierdo de P con valor propio 1."""
    w, v = np.linalg.eig(P.T)
    pi = np.real(v[:, np.argmin(np.abs(w - 1))])
    return pi / pi.sum()


def pruebas_gclm(n=10_000, semilla=20250614):
    """Uniformidad chi^2, correlación serial y prueba de rachas."""
    from scipy import stats
    rng = GeneradorPropioGCLM(semilla)
    u = np.array([rng.siguiente_u() for _ in range(n)])
    obs, _ = np.histogram(u, bins=20, range=(0, 1))
    chi2 = ((obs - n / 20) ** 2 / (n / 20)).sum()
    crit = stats.chi2.ppf(0.95, 19)
    r = np.corrcoef(u[:-1], u[1:])[0, 1]
    s = u > np.median(u)
    n1, n2 = s.sum(), (~s).sum()
    rachas = 1 + (s[1:] != s[:-1]).sum()
    mu = 2 * n1 * n2 / (n1 + n2) + 1
    var = 2 * n1 * n2 * (2 * n1 * n2 - n1 - n2) / ((n1 + n2) ** 2 * (n1 + n2 - 1))
    z = (rachas - mu) / np.sqrt(var)
    return {"chi2": chi2, "chi2_critico": crit, "r_serial": r, "Z_rachas": z}


if __name__ == "__main__":
    P = cargar_matriz()
    pi = distribucion_estacionaria(P)
    prop = monte_carlo(P)
    media, sd = prop.mean(0), prop.std(0, ddof=1)
    print("Distribución estacionaria teórica:", dict(zip(ESTADOS.values(), pi.round(3))))
    print("\nMonte Carlo (1,000 simulaciones x 30 días x 14 h):")
    for k, nombre in ESTADOS.items():
        lo, hi = np.percentile(prop[:, k], [2.5, 97.5])
        print(f"  {nombre:13s} media={media[k]:.1%}  sd={sd[k]:.2%}  rango 95%=[{lo:.1%}, {hi:.1%}]")
    print("\nPruebas del GCLM:", {k: round(float(v), 4) for k, v in pruebas_gclm().items()})
    (RAIZ / "results").mkdir(exist_ok=True)
    np.savetxt(RAIZ / "results" / "proporciones_montecarlo.csv", prop, delimiter=",",
               header="fluido,lento,congestionado", comments="")
