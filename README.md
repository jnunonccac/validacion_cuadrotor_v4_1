# Evaluación comparativa del seguimiento de trayectorias de un cuadrotor con LQR y observador de perturbaciones

Este repositorio contiene el código MATLAB, los datos de simulación y los verificadores en Python de la versión V4.1 del estudio. Incluye las simulaciones de réplica y los ensayos con referencias suaves.

## Contenido del repositorio

| Archivo o carpeta | Qué contiene |
|---|---|
| `Main1_programa_principal.m` | Simulaciones de la trayectoria recta. |
| `Main2_programa_principal.m` | Simulaciones de la trayectoria cilíndrica. |
| `Main3_programa_principal.m` | Simulaciones del cono y ensayos con variaciones de masa e inercias. |
| `Main4_programa_principal.m` | Comparación de los modelos de perturbación lateral armónico e integral en el cono. |
| `resultados_validacion/` | Archivos MAT con configuraciones y series de simulación, y CSV con métricas y trazas. |
| `Comprobacion_python_revisor/` | Verificadores de las matrices del lazo cerrado y de la comparación lineal y no lineal del cono suave. |
| [`LEEME.md`](LEEME.md) | Guía detallada de los ensayos y las configuraciones. |

## Reproducción en MATLAB

Los ensayos se ejecutaron con MATLAB R2025b Update 1, Control System Toolbox 25.2 y Symbolic Math Toolbox 25.2. Abre una copia del repositorio como carpeta actual de MATLAB y ejecuta estos comandos por separado:

```matlab
Main1_programa_principal
Main2_programa_principal
Main3_programa_principal
Main4_programa_principal
validar_cono_no_lineal
```

`validar_cono_no_lineal` utiliza `cono_robustez_suave.mat`, generado por `Main3_programa_principal`. Las salidas se guardan en `resultados_validacion/`.

## Comprobaciones en Python

Desde la raíz del repositorio, con Python 3, NumPy y SciPy instalados:

```bash
python Comprobacion_python_revisor/verificar_observacion_06.py --v41 .
python Comprobacion_python_revisor/verificar_A3_no_lineal.py --v41 .
```

La opción `--v41 .` permite cotejar los resultados recalculados con los archivos MAT y CSV guardados.
