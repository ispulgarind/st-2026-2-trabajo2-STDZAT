#DIFERENCIAS
resumen_diferencias <- function(y) {
  
  # Diferencias
  d1 <- diff(y)
  d2 <- diff(y, differences = 2)
  
  # Tabla
  data.frame(
    Transformacion = c("g(Zt)", "∇g(Zt)", "∇²g(Zt)"),
    N = c(length(y), length(d1), length(d2)),
    Varianza = c(var(y), var(d1), var(d2)),
    r1 = c(
      acf(y, plot = FALSE)$acf[2],
      acf(d1, plot = FALSE)$acf[2],
      acf(d2, plot = FALSE)$acf[2]
    )
  )
}


#GRAFICAR LAS ACF MUESTRALES
graficar_acf <- function(y, titulo = "ACF muestral") {
  
  y  <- as.numeric(y)
  
  # Diferencias
  d1 <- diff(y)
  d2 <- diff(y, differences = 2)
  
  # Calcular las ACF
  acfs <- list(
    acf(y, plot = FALSE, lag.max = 20),
    acf(d1, plot = FALSE, lag.max = 20),
    acf(d2, plot = FALSE, lag.max = 20)
  )
  
  # Se quita el rezago 0 (siempre vale 1 y aplasta el resto de las barras)
  rezagos <- lapply(acfs, function(x) as.numeric(x$lag)[-1])
  valores <- lapply(acfs, function(x) as.numeric(x$acf)[-1])
  tam     <- sapply(valores, length)
  
  etiquetas <- c("g(Zt)", "∇g(Zt)", "∇²g(Zt)")
  
  # Organizar los resultados
  datos_acf <- data.frame(
    rezago = unlist(rezagos),
    acf = unlist(valores),
    serie = rep(etiquetas, times = tam),
    N = rep(c(length(y), length(d1), length(d2)), times = tam)
  )
  
  # Fijar el orden de los paneles
  datos_acf$serie <- factor(datos_acf$serie, levels = etiquetas)
  
  # Bandas de confianza del 95 %
  datos_acf$limite <- 1.96 / sqrt(datos_acf$N)
  
  # Gráfico
  ggplot2::ggplot(datos_acf, ggplot2::aes(x = rezago, y = acf)) +
    ggplot2::geom_hline(yintercept = 0, color = "gray50") +
    ggplot2::geom_hline(ggplot2::aes(yintercept = limite),
                        color = "red", linetype = "dashed") +
    ggplot2::geom_hline(ggplot2::aes(yintercept = -limite),
                        color = "red", linetype = "dashed") +
    ggplot2::geom_segment(ggplot2::aes(xend = rezago, y = 0, yend = acf),
                          color = "purple", linewidth = 0.7) +
    ggplot2::facet_grid(serie ~ .) +
    ggplot2::labs(
      title = titulo,
      x = "Rezago",
      y = "Autocorrelación"
    ) +
    ggplot2::theme_minimal()
}


# PRUEBA ADF: selección de rezagos por BIC en muestra común
adf_tabla <- function(y, nombre, d, tipo, p_max = NULL,
                      criterio = "BIC") {
  
  # Preparar la serie según el orden de diferenciación
  x <- if (d == 0) y else diff(y, differences = d)
  x <- as.numeric(x)
  
  # Especificación determinista
  tipo <- match.arg(tipo, choices = c("none", "drift", "trend"))
  criterio <- match.arg(criterio, choices = c("BIC", "AIC"))
  
  # Máximo de rezagos: regla de Schwert
  if (is.null(p_max)) {
    p_max <- floor(12 * (length(x) / 100)^(1/4))
  }
  
  # Construir la regresión ADF para un P dado
  ajustar_adf <- function(z, tipo, P, desde = P) {
    
    dz <- diff(z)
    
    datos <- data.frame(
      dz = dz,
      zl = head(z, -1),
      tt = seq_along(dz) + 1
    )
    
    if (P > 0) {
      for (j in 1:P) {
        datos[[paste0("dl", j)]] <-
          c(rep(NA_real_, j), head(dz, -j))
      }
    }
    
    datos <- datos[(desde + 1):nrow(datos), ]
    
    rezagos <- if (P > 0) paste0("dl", 1:P) else character(0)
    
    rhs <- paste(c("zl", rezagos), collapse = " + ")
    
    formula <- switch(
      tipo,
      none  = as.formula(paste("dz ~ 0 +", rhs)),
      drift = as.formula(paste("dz ~ 1 +", rhs)),
      trend = as.formula(paste("dz ~ 1 + tt +", rhs))
    )
    
    ajuste <- lm(formula, data = datos)
    
    list(
      fit = ajuste,
      tau = summary(ajuste)$coefficients["zl", "t value"],
      N = nrow(datos)
    )
  }
  
  # Comparar P = 0, ..., p_max en la misma muestra
  if (p_max >= length(x) - 2) {
    stop("p_max es demasiado grande para el tamaño de la serie.")
  }
  
  criterios <- sapply(0:p_max, function(P) {
    ajuste <- ajustar_adf(x, tipo, P, desde = p_max)
    if (criterio == "BIC") BIC(ajuste$fit) else AIC(ajuste$fit)
  })
  
  P_elegido <- which.min(criterios) - 1
  
  # Con el P elegido se reestima usando todas las observaciones disponibles
  resultado <- ajustar_adf(x, tipo, P_elegido)
  
  # Valores críticos y p-valor de Dickey-Fuller (MacKinnon, 1996)
  tendencia <- c(
    none = "nc",
    drift = "c",
    trend = "ct"
  )[[tipo]]
  
  valor_critico <- urca::qunitroot(
    0.05, N = resultado$N, trend = tendencia
  )
  
  p_valor <- urca::punitroot(
    resultado$tau, N = resultado$N, trend = tendencia
  )
  
  data.frame(
    Serie = nombre,
    d = d,
    Especificacion = tipo,
    n_serie = length(x),
    Rezagos = P_elegido,
    p_max = p_max,
    Criterio = criterio,
    Estadistico = round(resultado$tau, 4),
    Valor_critico = round(valor_critico, 4),
    p_valor = round(p_valor, 4),
    Decision = ifelse(
      resultado$tau < valor_critico,
      "Rechaza H0",
      "No rechaza H0"
    )
  )
}


# Verificación de adf_tabla() contra urca::ur.df() con series simuladas.
# Ya no se ejecuta al cargar el archivo: se llama con verificar_adf() cuando
# se quiera mostrar la verificación. No deja objetos en el entorno global y
# restaura el generador de números aleatorios al terminar.
verificar_adf <- function(semilla = 2026, n = 150, tol = 1e-3) {
  
  if (exists(".Random.seed", envir = globalenv())) {
    semilla_previa <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", semilla_previa, envir = globalenv()),
            add = TRUE)
  }
  set.seed(semilla)
  
  sim <- list(
    paseo        = cumsum(rnorm(n)),                                   # raíz unitaria
    paseo_deriva = cumsum(rnorm(n, mean = 0.5)),                       # raíz unitaria con deriva
    ar1          = as.numeric(arima.sim(list(ar = 0.5), n)),           # estacionaria
    tendencia    = 0.3 * seq_len(n) + as.numeric(arima.sim(list(ar = 0.6), n))  # estacionaria alrededor de recta
  )
  
  casos <- expand.grid(serie = names(sim),
                       tipo  = c("none", "drift", "trend"),
                       stringsAsFactors = FALSE)
  
  tau_ur <- c(none = "tau1", drift = "tau2", trend = "tau3")
  
  verif <- do.call(rbind, lapply(seq_len(nrow(casos)), function(i) {
    x  <- sim[[casos$serie[i]]]
    tp <- casos$tipo[i]
    
    # propia: BIC en muestra común, p_max fijo
    prop <- adf_tabla(x, casos$serie[i], d = 0, tipo = tp, p_max = 4,
                      criterio = "BIC")
    
    # paquete: mismos rezagos que eligió la propia, rezagos fijos
    ref <- urca::ur.df(x, type = tp, lags = prop$Rezagos, selectlags = "Fixed")
    tau_ref <- unname(ref@teststat[1, tau_ur[[tp]]])
    
    data.frame(serie = casos$serie[i], tipo = tp, rezagos = prop$Rezagos,
               tau_propia = prop$Estadistico, tau_urdf = round(tau_ref, 4),
               dif = abs(prop$Estadistico - tau_ref))
  }))
  
  stopifnot(all(verif$dif < tol))
  verif
}


# PRUEBA DE LA MEDIA
# h: número de rezagos para el factor SW (por defecto, la raíz cuadrada de n).
# valor_critico: se mantiene en 2 (aproximación de 1.96); puede cambiarse.
# modelo: objeto arima (o la lista de ajustar_modelo) para usar si el factor
# SW no es positivo.
prueba_media <- function(x, nombre, h = floor(sqrt(length(x))),
                         modelo = NULL, valor_critico = 2) {
  
  n <- length(x)
  media <- mean(x)
  varianza <- var(x)
  
  # Autocorrelaciones hasta el rezago h
  ac <- acf(x, plot = FALSE, lag.max = h)$acf[-1]
  
  # Factor de la regla SW
  factor_SW <- 1 + 2 * sum(ac)
  
  if (factor_SW > 0) {
    
    # Error estándar ajustado según las diapositivas
    ee <- sqrt(varianza * factor_SW / n)
    
    # Estadístico de prueba
    t_obs <- media / ee
    
    metodo <- "Regla SW"
    
  } else {
    
    # Si el factor no es positivo, se utiliza
    # el estadístico t de la constante del modelo
    if (is.null(modelo)) {
      stop("Debe proporcionar el modelo estimado cuando el factor SW no sea positivo.")
    }
    
    # Acepta tanto un objeto arima como la lista que devuelve ajustar_modelo()
    if (!is.null(modelo$modelo)) modelo <- modelo$modelo
    
    coeficientes <- coef(modelo)
    errores <- sqrt(diag(modelo$var.coef))
    
    t_obs <- coeficientes["intercept"] / errores["intercept"]
    ee <- errores["intercept"]
    metodo <- "Estadístico t de la constante del modelo"
  }
  
  data.frame(
    Serie = nombre,
    n = n,
    h = h,
    Media = media,
    Factor_SW = factor_SW,
    EE_ajustado = ee,
    Estadistico = t_obs,
    Valor_critico = valor_critico,
    Valor_p = 2 * pnorm(-abs(t_obs)),
    Metodo = metodo,
    Decision = ifelse(abs(t_obs) > valor_critico,
                      "Incluir constante",
                      "No incluir constante")
  )
}
