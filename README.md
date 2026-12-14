# Simulación estocástica del flujo vehicular en Av. Madero (Morelia)

Proyecto de **Métodos Numéricos Avanzados** (Actuaría y Ciencia de Datos, UMSNH).
Modela el tráfico de la Av. Francisco I. Madero con una **cadena de Markov** de tres estados (Fluido, Lento, Congestionado) y proyecta 30 días con **Monte Carlo**, usando un **Generador Congruencial Lineal Mixto (GCLM) programado desde cero**.

## Resumen
- Matriz de transición 3×3 estimada por máxima verosimilitud a partir de conteos horarios.
- Distribución estacionaria teórica: π = (0.290, 0.383, 0.326).
- 1,000 simulaciones × 30 días × 14 h. Medias simuladas cercanas a π.
- Pruebas del generador: uniformidad χ², correlación serial y rachas.

## Contenido
```
├── README.md
├── requirements.txt
├── docs/informe_teorico.pdf            # porqué, para qué y cómo (marco teórico + resultados)
├── src/simulacion_trafico.py           # GCLM, cadena de Markov, Monte Carlo y pruebas
├── data/
│   ├── matriz_transicion.csv           # matriz calibrada (entrada del modelo)
│   └── observaciones_campo.csv         # conteos horarios de campo (ver nota)
└── results/                            # salidas generadas por el script
```

## Requisitos
Python 3.10+ · `numpy`, `scipy`, `matplotlib` (`pip install -r requirements.txt`).

## Ejecución
```bash
git clone https://github.com/<usuario>/markov-trafico-morelia.git
cd markov-trafico-morelia
pip install -r requirements.txt
python src/simulacion_trafico.py
```
Imprime la distribución estacionaria, el resumen Monte Carlo y las pruebas del GCLM; guarda `results/proporciones_montecarlo.csv`. Todas las rutas son relativas a la raíz del repositorio.

## Resultados de referencia (semilla base 20250614)
| Estado | π teórica | Media Monte Carlo |
|---|---|---|
| Fluido | 29.0 % | 29.1 % |
| Lento | 38.3 % | 38.3 % |
| Congestionado | 32.6 % | 32.5 % |

## Fuentes de datos
Aforos de campo (enero–marzo 2025), historial de Google Maps y estudios de IMPLAN Morelia (2023). Detalles en el informe.

## Limitaciones
Una sola matriz para todo el día (el tráfico es no estacionario) y modelo de primer orden. Extensiones: matrices por franja horaria, Markov de orden 2 o HMM.

## Autoría
Estefanía Zarco García · Profesor: Emmanuel Alfredo Rodríguez Ortiz
