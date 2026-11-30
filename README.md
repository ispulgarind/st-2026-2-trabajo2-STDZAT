Repositorio: https://github.com/ispulgarind/st-2026-2-trabajo2-STDZAT — Equipo **STDZAT**

# Trabajo 2 — Series de tiempo univariadas (equipo STDZAT)

Universidad Nacional de Colombia, sede Medellín. Pregrado en Estadística, Series de tiempo univariadas, semestre 2026-II. Profesor: Juan Pablo Valencia Arango.

Tres series de Conecta Andina S.A.S. (kilómetros de fibra óptica, usuarios simultáneos en hora pico e ingresos por datos móviles): escala, orden de integración, identificación, estimación y validación de modelos ARIMA.

## 1. Integrantes y aporte de cada una

| Integrante | Aporte |
|---|---|
| Isabela Pulgarín Durango | Análisis completo de la **Serie 1** (fibra óptica) y de la **Serie 2** (usuarios simultáneos). |
| Manuela Ramírez Restrepo | Análisis completo de la **Serie 2** y de la **Serie 3** (ingresos de datos móviles). Integró los códigos de las tres series en el repositorio (`R/`, `analisis/correr-todo.R`, `informe/informe.qmd`). |

La Serie 2 se trabajó entre las dos. Todos los archivos de `R/` los revisaron las dos integrantes y las dos pueden explicar cualquier línea del repositorio.

## 2. Qué contiene el repositorio

| Archivo | Contenido | Autor |
|---|---|---|
| `README.md` | Este documento. | Isabela y Manuela |
| `.gitignore` | Excluye `.Rhistory`, `.RData` y `.Rproj.user`. | Manuela |
| `datos/STDZAT-serie-{1,2,3}.csv` | Los tres csv tal como se entregaron, sin modificar. | Entregados por el profesor |
| `R/00-lectura.R` | `leer_serie()`: lectura y validación de las series. **Reutilizada del Trabajo 1, modificada** (ver sección 7). | Trabajo 1 (equipo), modificada por Isabela |
| `R/01-transformacion.R` | `boxcox_tr()`, `boxcox_inv()`, `perfil_lambda()`, `diagnostico_varianza()`, `graficos_serie()`, `graficar_perfil()`. | Isabela |
| `R/02-integracion.R` | Diferencias, `resumen_diferencias()`, `adf_tabla()` (Dickey y Fuller aumentada), `prueba_media()` (prueba t de la media con error estándar ajustado por autocorrelación). | Isabela (pruebas_media) y Manuela (resumen_diferencias, adf_tabla) |
| `R/03-identificacion.R` | `graficar_acf()`, `acf_pacf_w()`, `panel_diagnostico()`. **Correlograma reutilizado del Trabajo 1, modificado** (ver sección 7). | Trabajo 1 (equipo), modificado por Manuela |
| `R/04-modelos.R` | `ajustar_modelo()` (contrato fijo del enunciado) y `criterios()` (AIC y SBC sobre muestra común de N residuos). | Isabela (ajustar_modelo) y Manuela (criterios) |
| `R/05-validacion.R` | `raices_modelo()`, `ljung_box()`, `sobreajuste()`. | Manuela |
| `analisis/correr-todo.R` | Carga `R/` y corre las tres series en orden, con rutas relativas. | Manuela |
| `informe/informe.qmd` | Informe del trabajo (Series 1, 2 y 3). | Isabela (Serie 1), Isabela y Manuela (Serie 2), Manuela (Serie 3) |
| `informe/informe.html` | El `.qmd` renderizado. | Manuela |
| `exposicion/STDZAT.pdf` | Diapositivas de la sección 8 del enunciado (portada y dos por serie). | Isabela y Manuela |
| `figs/` | Figuras; se llena al correr `correr-todo.R` y al renderizar el informe. | Generado por el código |
| `sesion-info.txt` | Salida de `sessionInfo()` de la máquina en la que se cerró la entrega. | Manuela |

## 3. Cómo se corre

Requiere R 4.3 o posterior y Quarto.

**Paquetes** (versiones tomadas de `sesion-info.txt`):

| Paquete | Versión |
|---|---|
| ggplot2 | 4.0.2 |
| patchwork | 1.3.2 |
| dplyr | 1.2.0 |
| tibble | 3.3.1 |
| knitr | 1.51 |
| urca | 1.3.4 |
| forecast | 9.0.1 |
| tseries | 0.10.63 |
| TSA | 1.3.1 |
| moments | 0.14.1 |

**Instalación y ejecución**, desde la raíz del repositorio:

```r
install.packages(c("ggplot2", "patchwork", "dplyr", "tibble", "knitr",
                   "urca", "forecast", "tseries", "TSA", "moments"))
source("analisis/correr-todo.R")
```

```bash
quarto render informe/informe.qmd
```

**Tiempo de ejecución observado:** `correr-todo.R`: 3 minutos. Render del informe: 4 minutos. (Máquina: ver `sesion-info.txt`.)

## 4. Resumen de resultados

| Serie | λ | Nº de diferencias | Constante | Modelo elegido | σ̂²ₐ | AIC | SBC | Valor p de Ljung–Box |
|---|---|---|---|---|---|---|---|---|
| 1. Fibra óptica (km, trimestral) | 1 (escala original) | 2 | No | ARIMA(2,2,0) | 3.3803 (N = 79) | 100.2188 | 104.9577 | 0.604 (m = 12), 0.454 (m = 24), 0.286 (m = 36) |
| 2. Usuarios simultáneos (semanal) | 2.36 | 1 | No | ARIMA(1,1,1) | 5.4699 × 10¹⁰ (N = 206) | 5097.373 | 5104.029 | 0.624 (m = 12), 0.539 (m = 24), 0.763 (m = 36) |
| 3. Ingresos datos móviles (mensual) | 0 (logaritmo) | 1 | Sí | ARIMA(0,1,1) con constante | ≈ 0.001 (N = 142) | −977.0710 | −971.1593 | 0.911 (m = 12), 0.665 (m = 24), 0.651 (m = 36) |

Notas:

- σ̂²ₐ, AIC y SBC salen de `criterios()` con la regla del curso: mismo número de diferencias, misma especificación determinista y misma muestra común de N residuos (σ̂²ₐ = S\*/N, AIC = N ln σ̂²ₐ + 2M, SBC = N ln σ̂²ₐ + M ln N). Por eso σ̂²ₐ difiere un poco del que devuelve `ajustar_modelo()` por máxima verosimilitud exacta sobre toda la serie (Serie 1: 3.3509).
- En la Serie 2 el SBC prefiere el ARIMA(1,1,0) (5103.259) y el AIC el ARIMA(1,1,1); se eligió el ARIMA(1,1,1) porque en el ARIMA(1,1,0) los coeficientes de sobreajuste (AR y MA) fueron significativos y en el ARIMA(1,1,1) no.
- En la Serie 3 el SBC prefiere el ARIMA(0,1,0) con constante (−971.9102) por menos de un punto; se eligió el ARIMA(0,1,1) con constante porque lo prefieren el AIC y `auto.arima()`, y su coeficiente es significativo (t = 2.099, p = 0.0376).
- Valores p de Ljung–Box con m − p − q grados de libertad.

## 5. Tabla de herramientas


| Función | Qué calcula | Argumentos que fijamos | Valores por defecto que afectan el resultado | Alternativa descartada | Cómo verificamos la salida |
|---|---|---|---|---|---|
| `stats::arima()` (dentro de `ajustar_modelo()` y `perfil_lambda()`) | Estimación por máxima verosimilitud exacta (`method = "ML"`) o condicional (`"CSS"`) de un ARIMA, con coeficientes, errores estándar y σ̂². | `order = c(p, d, q)`; `method = "ML"` para estimar y comparar, `"CSS"` para el contraste condicional frente a exacta; `include.mean`/`xreg` según la constante o tendencia de cada serie (Serie 3: con constante; Series 1 y 2: sin constante) | Con `d > 0`, `arima()` no incluye media: la constante hay que pedirla con `xreg`. El valor por defecto de `transform.pars` y de `optim.control` puede cambiar el óptimo.  | `forecast::Arima()` y `auto.arima()` como estimador principal: ocultan la decisión de la constante y del orden. | Se comparó ML contra CSS en cada candidato (coeficientes cercanos); σ̂² y la verosimilitud se contrastaron con `auto.arima()` en el modelo elegido de cada serie, que coincide (mismos coeficientes en la Serie 1: 0.9650 y −0.7708). |
| `urca::ur.df()` (dentro de `adf_tabla()`) | Estadístico τ de Dickey y Fuller aumentada con sus valores críticos. | `type = "trend"` sobre g(Zₜ), `"drift"` sobre ∇g(Zₜ) y `"none"` sobre ∇²g(Zₜ) según el gráfico y la estrategia secuencial; `selectlags = "BIC"`; rezago máximo ⌊12(n/100)^¼⌋. | Los valores críticos salen de las tablas de Dickey y Fuller (no de la normal ni de la t); `lags` máximo por defecto es 1 si no se fija. | Selección de rezagos por AIC, y una sola especificación determinista para los tres niveles. | Se revisó que cada prueba use la tabla de valores críticos de su especificación (por ejemplo τ₃ con −3.4677 en la Serie 1) y que el rezago elegido sea el mismo que muestra el resumen de `ur.df`. |
| `stats::acf()` y `stats::pacf()` (dentro de `graficar_acf()` y `acf_pacf_w()`) | ACF y PACF muestrales. | `lag.max = m` justificado por serie (Serie 1: m = 20 con 81 observaciones); bandas de Bartlett y de ±1.96/√n según la pregunta. | `plot = FALSE` para dibujar con ggplot2; `demean = TRUE`. | Cálculo manual de la autocorrelación (Trabajo 1), reemplazado por estas funciones. | Se comparó contra el cálculo manual del Trabajo 1 y coincide. |
| `TSA::eacf()` | Tabla de autocorrelación extendida. | `ar.max` y `ma.max` por defecto (7 y 13) sobre Wₜ. | Al cargar TSA se enmascaran métodos S3 de `forecast` (`fitted.Arima`, `plot.Arima`); por eso se llama con `TSA::eacf()`. Los rangos por defecto limitan la tabla; la lectura de la esquina del triángulo de ceros depende de ellos. | `forecast::auto.arima()` para identificar (no permitido como identificación propia). | La esquina de la tabla se contrastó con la PACF y la ACF; en la Serie 1 el patrón (2,0) coincide con la PACF. |
| `forecast::auto.arima()` | Selección automática de orden como **contraste declarado** después de la identificación propia. | `seasonal = FALSE`, `stepwise = FALSE`, `approximation = FALSE`, `ic = "aicc"`, `allowmean = TRUE`, `allowdrift = FALSE`; `d` fijo en la Serie 2 y `d = NA` en la Serie 3. | Con `d = NA` decide las diferencias con la prueba KPSS; compara órdenes con AICc, que penaliza menos que el SBC. | Usarla para identificar: queda solo como contraste. | Se comparó el orden propuesto con el elegido: coincide en las tres series y la diferencia entre AIC y SBC se explica por el criterio (AICc). |
| `tseries::jarque.bera.test()` | Prueba de Jarque–Bera de normalidad de los residuos. | Residuos del modelo elegido, sin los primeros valores de arranque.  | — | Shapiro–Wilk. | Se recalculó el estadístico con asimetría y curtosis de `moments` (JB = n[S²/6 + (K−3)²/24]). |
| `moments::skewness()` y `moments::kurtosis()` | Asimetría y curtosis muestrales de los residuos. | — | `kurtosis()` devuelve la curtosis, no el exceso: la referencia normal es 3. | `e1071::skewness()` y `kurtosis()` (reportan exceso de curtosis con otra convención). | Se comprobó que con residuos normales simulados la curtosis queda cerca de 3. |
| `stats::Box.test()` (dentro de `ljung_box()`) | Estadístico Q de Ljung y Box. | `type = "Ljung-Box"`, `fitdf = p + q`, `lag = m` en {12, 24, 36}. | Si no se fija `fitdf`, los grados de libertad son m y la prueba queda sesgada hacia no rechazar. | Box–Pierce; grados de libertad igual a m. | Los grados de libertad impresos son m − p − q (Serie 1: 10, 22 y 34). |
| `ggplot2`, `patchwork`, `knitr::kable()`, `dplyr`, `tibble` | Gráficos, tablas y manejo de datos. No intervienen en una decisión estadística. | — | — | — | Las figuras se guardan en `figs/` con el nombre de la serie. |

## 6. Implementación propia

Piezas del bono (instrucción 4) que el equipo presenta, escritas en R base. Cada una tiene, justo debajo de la función, su bloque de verificación contra la función de paquete:

| Pieza | Archivo | Bloque de verificación | Contraste |
|---|---|---|---|
| Regresión de Dickey y Fuller aumentada con selección de rezagos | `R/02-integracion.R` | Debajo de la función, en el mismo archivo | `urca::ur.df()` con la misma especificación y los mismos rezagos |
| Tabla EACF a partir de regresiones iteradas | `R/03-identificacion.R` | Debajo de la función, en el mismo archivo | `TSA::eacf()` |

Son dos piezas (4 puntos de bono).

## 7. Funciones reutilizadas del Trabajo 1

Se reutilizaron funciones del Trabajo 1 del equipo, con estos cambios:

| Función | Archivo | Cambio |
|---|---|---|
| `leer_serie()` | `R/00-lectura.R` | Se ajustó la identificación de la frecuencia para aceptar series semanales, mensuales y trimestrales. La versión inicial verificaba que el número de días entre fechas fuera constante, lo cual generaba un error en las series mensuales y trimestrales porque los meses y los trimestres no tienen la misma cantidad de días. La nueva versión identifica la frecuencia a partir de las fechas del calendario y mantiene las demás validaciones y funcionalidades originales. |
| Función de correlograma | `R/03-identificacion.R` | Ahora usa directamente `acf()` y `pacf()` de R, en lugar de calcular a mano la autocorrelación y la autocorrelación parcial. Conserva las bandas de confianza y la representación gráfica en color morado. |
| Función del panel de diagnóstico (`panel_diagnostico()`) | `R/03-identificacion.R` | Integra el gráfico de la serie, la ACF y la PACF: la serie a la izquierda y las funciones de autocorrelación a la derecha. |

## 8. Declaración de uso de IA

Se usó un asistente de inteligencia artificial (Claude, de Anthropic) como apoyo en:

- La redacción de este README.
- La elaboración de las diapositivas.
- La búsqueda de errores en el código y la corrección de algunas funciones.
- La comprensión del error de enmascaramiento que provoca el paquete TSA al cargarse (sobrescribe métodos S3 de `forecast`, como `fitted.Arima` y `plot.Arima`).
- La organización de los resultados.
- La mejora de la estética de las gráficas.

| Qué se pidió | Qué se recibió | Qué verificamos por cuenta propia |
|---|---|---|
| Redactar el README y las diapositivas a partir del informe y del enunciado | Borradores de ambos documentos | Ciifras contra la salida de `correr-todo.R` y del informe |
| Encontrar errores en el código y corregir algunas funciones | Diagnóstico de los errores y versiones corregidas | `correr-todo.R` corre limpio y las salidas no cambian] |
| Explicar el enmascaramiento de TSA | Explicación del conflicto con `forecast` | Verificación propia del conflicto y de su solución mediante pruebas en R |
| Organizar resultados y mejorar las gráficas | Sugerencias de orden y de formato | Organización y ajustes realizados por cuenta propia a partir de los resultados obtenidos |
