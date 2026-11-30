# Trabajo 2 - STDZAT
# Corre el análisis completo de las tres series. Se ejecuta desde la raíz
# del repositorio con source("analisis/correr-todo.R").

inicio <- Sys.time()

paquetes <- c("ggplot2", "patchwork", "scales", "tibble", "dplyr", "knitr",
              "forecast", "urca", "tseries", "TSA", "moments")

faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan) > 0) {
  install.packages(faltan, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(forecast)
  library(urca)
  library(tseries)
})

for (archivo in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) {
  source(archivo, encoding = "UTF-8")
}

dir.create("figs", showWarnings = FALSE)

guardar <- function(grafico, nombre, ancho = 10, alto = 6) {
  ggsave(file.path("figs", nombre), grafico, width = ancho, height = alto, dpi = 200)
}

asimetria <- function(e) {
  e <- e - mean(e)
  mean(e^3) / mean(e^2)^1.5
}

curtosis <- function(e) {
  e <- e - mean(e)
  mean(e^4) / mean(e^2)^2
}


# Decisiones de cada serie. Si cambia lambda, d, la constante o los
# candidatos en el informe, se cambia aquí y el resto se ajusta solo.
series <- list(
  list(
    id = 1,
    archivo = "datos/STDZAT-serie-1.csv",
    unidad = "km",
    nombre_eje = "Fibra en operación (km)",
    titulo = "Serie 1. Kilómetros de fibra óptica en operación",
    orden_perfil = c(0, 1, 0), tendencia_perfil = TRUE,
    lambda = 1,
    adf = list(c(d = 0, tipo = "trend"), c(d = 1, tipo = "drift"), c(d = 2, tipo = "none")),
    d = 2,
    constante = FALSE,
    m_acf = 20,
    candidatos = list(c(1, 2, 0), c(2, 2, 0), c(2, 2, 1)),
    elegido = 2,
    m_lb = c(12, 20)
  ),
  list(
    id = 2,
    archivo = "datos/STDZAT-serie-2.csv",
    unidad = "usuarios",
    nombre_eje = "Usuarios simultáneos",
    titulo = "Serie 2. Usuarios simultáneos en hora pico, promedio semanal",
    orden_perfil = c(0, 1, 0), tendencia_perfil = TRUE,
    lambda = 2.36,
    adf = list(c(d = 0, tipo = "trend"), c(d = 1, tipo = "drift")),
    d = 1,
    constante = FALSE,
    m_acf = 20,
    candidatos = list(c(1, 1, 0), c(1, 1, 1), c(1, 1, 2)),
    elegido = 2,
    m_lb = c(12, 24, 36)
  ),
  list(
    id = 3,
    archivo = "datos/STDZAT-serie-3.csv",
    unidad = "millones de pesos",
    nombre_eje = "Ingresos (millones de pesos corrientes)",
    titulo = "Serie 3. Ingresos mensuales por servicios de datos móviles",
    orden_perfil = c(0, 1, 0), tendencia_perfil = TRUE,
    lambda = 0,
    adf = list(c(d = 0, tipo = "trend"), c(d = 1, tipo = "drift")),
    d = 1,
    constante = TRUE,
    m_acf = 36,
    candidatos = list(c(0, 1, 0), c(0, 1, 1), c(1, 1, 0)),
    elegido = 2,
    m_lb = c(12, 24, 36)
  )
)


rotulo <- function(o) paste0("ARIMA(", paste(o, collapse = ","), ")")

resultados <- list()

for (cfg in series) {

  k <- cfg$id
  pref <- paste0("serie-", k, "-")
  cat("\n================ Serie", k, "================\n")

  # Lectura y ficha
  serie <- leer_serie(cfg$archivo, fuente = basename(cfg$archivo), unidad = cfg$unidad)
  ficha <- data.frame(
    serie = k, unidad = attr(serie, "unidad"), frecuencia = attr(serie, "frecuencia"),
    inicio = min(serie$fecha), fin = max(serie$fecha), T = nrow(serie),
    minimo = min(serie$y), maximo = max(serie$y), media = mean(serie$y)
  )
  print(ficha)

  # Escala
  diag <- diagnostico_varianza(serie$y)
  guardar(graficos_serie(serie, diag, cfg$titulo, cfg$nombre_eje, cfg$unidad),
          paste0(pref, "escala.png"), ancho = 12)
  cat("Pendiente dispersión-nivel:", round(diag$pendiente, 3),
      " lambda aprox:", round(diag$lambda, 3), "\n")

  perfil <- perfil_lambda(serie$y, orden = cfg$orden_perfil,
                          tendencia = cfg$tendencia_perfil,
                          lambdas = seq(-2, 4, by = 0.01))
  guardar(graficar_perfil(perfil, paste0("Serie ", k, ". Perfil de Box y Cox")),
          paste0(pref, "perfil-boxcox.png"))
  cat("lambda perfil:", perfil$lambda_hat, " IC 95%:", perfil$ic,
      " lambda elegido:", cfg$lambda, "\n")

  g <- boxcox_tr(serie$y, cfg$lambda)

  # Orden de integración
  print(resumen_diferencias(g))
  guardar(graficar_acf(g, paste0("Serie ", k, ". ACF de g(Z), su primera y su segunda diferencia")),
          paste0(pref, "acf-diferencias.png"), alto = 8)

  tabla_adf <- do.call(rbind, lapply(cfg$adf, function(a)
    adf_tabla(g, paste("Serie", k), d = as.numeric(a["d"]), tipo = a["tipo"])))
  print(tabla_adf)

  W <- if (cfg$d > 0) diff(g, differences = cfg$d) else g
  if (cfg$d > 0) print(prueba_media(W, paste("Serie", k)))

  # Identificación
  guardar(acf_pacf_w(W, m = cfg$m_acf, titulo = "W_t"),
          paste0(pref, "acf-pacf-w.png"), alto = 7)
  eacf <- simbolos_eacf(eacf_reg(W, ar_max = 5, ma_max = 8), length(W))
  dimnames(eacf) <- list(paste0("AR", 0:5), paste0("MA", 0:8))
  print(noquote(eacf))

  # Estimación por ML exacta y por CSS
  ajustes <- lapply(cfg$candidatos, function(o)
    ajustar_modelo(serie$y, orden = o, lambda = cfg$lambda,
                   constante = cfg$constante, metodo = "ML"))
  names(ajustes) <- sapply(cfg$candidatos, rotulo)

  for (nm in names(ajustes)) {
    cat("\n", nm, "\n")
    print(ajustes[[nm]]$coeficientes, row.names = FALSE)
    cat("sigma2:", ajustes[[nm]]$sigma2, "\n")
  }

  orden_el <- cfg$candidatos[[cfg$elegido]]
  elegido <- ajustes[[cfg$elegido]]
  css <- ajustar_modelo(serie$y, orden = orden_el, lambda = cfg$lambda,
                        constante = cfg$constante, metodo = "CSS")
  print(data.frame(parametro = elegido$coeficientes$parametro,
                   ML = elegido$coeficientes$estimacion,
                   CSS = css$coeficientes$estimacion))

  tabla_crit <- criterios(lapply(ajustes, `[[`, "modelo"))
  print(tabla_crit)

  auto <- auto.arima(g, d = NA, seasonal = FALSE, stepwise = FALSE,
                     approximation = FALSE, allowdrift = TRUE, allowmean = TRUE,
                     ic = "aicc")
  cat("auto.arima propone:", forecast::arimaorder(auto), "\n")

  # Validación del modelo elegido
  mod <- elegido$modelo
  print(raices_modelo(mod, rotulo(orden_el)))
  if (length(coef(mod)) > 1) print(round(cov2cor(mod$var.coef), 3))

  e <- as.numeric(residuals(mod))
  res_df <- data.frame(fecha = tail(serie$fecha, length(e)), y = e)
  guardar(panel_diagnostico(res_df, nombre = paste("Residuos", rotulo(orden_el)),
                            nombre_y = "Residuo"),
          paste0(pref, "residuos.png"), alto = 7)

  lb <- ljung_box(mod, rotulo(orden_el), m = cfg$m_lb)
  print(lb)

  jb <- jarque.bera.test(e)
  cat("Asimetría:", round(asimetria(e), 4), " Curtosis:", round(curtosis(e), 4),
      " JB:", round(jb$statistic, 3), " p:", round(jb$p.value, 4), "\n")

  qq <- ggplot(data.frame(e = e), aes(sample = e)) +
    stat_qq(color = "purple") +
    stat_qq_line(color = "red", linetype = "dashed") +
    labs(title = paste("Gráfico Q-Q de los residuos,", rotulo(orden_el)),
         x = "Cuantiles teóricos", y = "Cuantiles de los residuos") +
    theme_minimal()
  guardar(qq, paste0(pref, "qq-residuos.png"), ancho = 8)

  sob <- sobreajuste(W, mod, d = cfg$d, nombre = rotulo(orden_el),
                     incluir_constante = cfg$constante)
  print(sob$tabla[, c("Modelo_ampliado", "Parametro_nuevo", "Estimacion_curso",
                      "Error_estandar", "Estadistico_t", "Grados_libertad",
                      "Valor_critico", "Valor_p", "Decision")])

  fila <- tabla_crit[cfg$elegido, ]
  resultados[[k]] <- data.frame(
    serie = k, lambda = cfg$lambda, d = cfg$d,
    constante = ifelse(cfg$constante, "sí", "no"),
    modelo = rotulo(orden_el), sigma2 = elegido$sigma2,
    AIC = fila$AIC, SBC = fila$SBC,
    p_ljung_box = lb$Valor_p[1], m = lb$Rezago[1]
  )
}

cat("\n================ Resumen ================\n")
resumen <- do.call(rbind, resultados)
print(resumen, row.names = FALSE)


cat("\n================ Verificación de las piezas propias ================\n")
print(verificar_adf())
print(verificar_eacf())


writeLines(capture.output(sessionInfo()), "sesion-info.txt")

cat("\nTiempo de ejecución:",
    round(as.numeric(difftime(Sys.time(), inicio, units = "secs")), 1), "segundos\n")
