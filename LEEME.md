# Validación del cuadrotor en las cuatro trayectorias

Descomprima el ZIP y use `validacion_cuadrotor_v4_1` como carpeta actual de
MATLAB. Los programas usan Control System Toolbox y Symbolic Math Toolbox.

Ejecute los programas por separado.

| Programa | Comparación | CSV de resumen |
| --- | --- | --- |
| `Main1_programa_principal` | Recta suave con compensación, con compensación desactivada y con LQR de 12 estados | `recta_comparacion_DOB.csv` |
| `Main2_programa_principal` | Cilindro suave con los mismos tres modos | `cilindro_comparacion_DOB.csv` |
| `Main3_programa_principal` | Cono suave con los mismos tres modos | `cono_comparacion_DOB.csv` |
| `Main4_programa_principal` | Cono suave con modelo armónico y con modelo D0 en el observador lateral | `cono_D0_comparacion_DOB.csv` |

Las corridas originales se generan primero con 900 muestras a 50 Hz y
estimación inicial cero. El apartado 8 permite activar la prueba adicional
con `comparar_compensacion_DOB`. Los programas escriben los resultados en
`resultados_validacion`.

## Referencias de las pruebas controladas

Se define `q = t/t_f` y `s = 10*q^3 - 15*q^4 + 6*q^5`.
Para el cilindro y el cono, `theta = 2*pi*s` es la fase de la trayectoria.

Las coordenadas de referencia `(x, y, z)` se expresan en metros.

- **Recta:** `(14*s, 14*s, 14*s)`
- **Cilindro:** `(sin(theta), cos(theta)-1, 3*s)`
- **Cono:** `(s*sin(theta), s*cos(theta), 3*s)`

La guiñada de referencia es cero en las tres trayectorias. El cilindro
y el cono parten del origen, completan una vuelta y ascienden 3 m.
El cilindro tiene un radio de 1 m y el radio del cono crece de 0 a 1 m.
La velocidad y la aceleración de referencia se anulan en ambos extremos.

## Controladores y perturbaciones

En Main1, Main2 y Main3 los modos usan el mismo (K), la misma planta,
las mismas mediciones, el mismo tiempo de muestreo y la misma referencia.

- `con_compensacion_DOB` usa el observador aumentado y resta la perturbación estimada.
- `sin_compensacion_DOB` mantiene el observador aumentado y deshabilita esa resta.
- `LQR_observador_12` usa un observador de los 12 estados físicos con las mismas salidas y los pesos correspondientes a esos estados. La realimentación conserva el mismo (K).

En Main4 se mantiene la compensación en ambos modos. Se cambia el modelo
aumentado lateral y se calcula su ganancia de observador con los mismos
pesos. El modelo vertical D0, el controlador (K), la planta, la referencia
y las perturbaciones se comparten.

Cada modo se simula sin perturbación, con un pulso trapezoidal de 4 a
11 s y con una perturbación armónica a 0.05 rad/muestra. Las amplitudes
por canal son −0.15 N, +0.005 N·m, −0.004 N·m y +0.002 N·m. Son magnitudes
definidas para simulación. Las rampas del pulso duran 0.5 s. El armónico
alcanza su amplitud nominal al segundo 1 y usa fases de 0, pi/3,
2*pi/3 y pi rad.

También se usa ruido coloreado AR(1) con polo 0.97. Se simulan 20 semillas
(1 a 20) con el generador `mt19937ar`. Las desviaciones estándar
nominales por canal son 0.05 N, 0.0015 N·m, 0.0012 N·m y 0.0006 N·m.
Cada semilla produce una realización que se aplica a todos los modos.

## Datos para comparar

El RMSE espacial de seguimiento se calcula a partir de las tres posiciones.
El RMSE debido a una perturbación se obtiene restando las posiciones de la
corrida sin perturbación del mismo modo. Por superposición, este desvío es
igual entre trayectorias que comparten el lazo lineal y la perturbación.
El error total y la actitud sí dependen de la trayectoria. El IAE espacial
integra la norma del error con el paso de muestreo. El resumen incluye
error, actitud, empuje, torques, media y desviación estándar muestral
de las 20 corridas.

El MAT del mismo nombre guarda los modelos y ganancias, el entorno de
MATLAB, las referencias, las secuencias de perturbación, las series de
los ensayos deterministas y la tabla por semilla. Para compartir la
comparación se usa el CSV de la tabla anterior.

Main3 también genera `cono_robustez_resumen.csv` y una figura de la
sensibilidad a masa e inercia con la referencia original. Se grafica el
error en x, y y z, el máximo entre roll y pitch, el empuje y el torque.
Las variantes reducen la masa al 70 % o las tres inercias al 85 % y
emplean las ganancias de la planta nominal. Se incluye el desajuste
de empuje de equilibrio en la variante de masa.

Main3 también repite las variaciones de masa e inercia con la referencia
suave, el DOB nominal y el mismo pulso externo en las tres plantas.
El archivo `cono_robustez_suave.csv` incluye el RMSE total con pulso, el
RMSE de la corrida sin pulso y el desvío atribuible al pulso. Cada par
de corridas comparte el desajuste de empuje de equilibrio de su planta.
El MAT correspondiente contiene las seis respuestas y el pulso externo.

Las gráficas y los ángulos son resultados de simulación del modelo
linealizado alrededor de vuelo estacionario. Los ensayos originales
registran también los picos que se alejan de ese punto de operación.

## Verificación

Las comprobaciones de la segunda revisión se ejecutaron en MATLAB.
Los seis auxiliares permiten comprobar las métricas, las matrices
del lazo, las comparaciones, las veinte semillas, el cono original
y el contraste lineal y no lineal. Sus listados completos, resultados
e instrucciones están incluidos en el informe de levantamiento
de observaciones.

El archivo `am4obs.m` procede del suplemento original. La función
`simu4disc.m` permite configurar la estimación inicial del observador
y activar o desactivar la compensación de perturbaciones.

Los ensayos reportados emplean realimentación LQR y las
configuraciones del observador descritas en el manuscrito.

### Verificación no lineal del cono suave

En MATLAB, seleccione `validacion_cuadrotor_v4_1` como carpeta actual.
Ejecute estos comandos en orden, esperando a que termine el primero:

```matlab
Main3_programa_principal
validar_cono_no_lineal
```

`Main3_programa_principal` genera `resultados_validacion/cono_robustez_suave.mat`.
`validar_cono_no_lineal` lee ese archivo y guarda la comparación en
`resultados_validacion/cono_lineal_vs_no_lineal.csv`.