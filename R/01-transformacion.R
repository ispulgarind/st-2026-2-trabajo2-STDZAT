# DIAGNOSTICO DE VARIANZA
# Se usan n_bloques bloques consecutivos de igual tamaño; las observaciones
# sobrantes al final de la serie no entran (queda guardado en obs_usadas).
diagnostico_varianza <- function(y, n_bloques = 8, tam = floor((length(y) - 1) / n_bloques)) {
  stopifnot(all(y > 0))
  d <- diff(y)                       
  usadas <- tam * n_bloques          
  res <- data.frame(bloque = 1:n_bloques, media = NA_real_, sd_diff = NA_real_)
  for (i in 1:n_bloques) {
    idx <- ((i - 1) * tam + 1):(i * tam)
    res$media[i]   <- mean(y[idx + 1])   
    res$sd_diff[i] <- sd(d[idx])        
  }
  modelo <- lm(log(sd_diff) ~ log(media), data = res)
  list(datos = res, modelo = modelo,
       pendiente = unname(coef(modelo)[2]),
       ic_pendiente = confint(modelo)[2, ],
       lambda = 1 - unname(coef(modelo)[2]),
       obs_usadas = usadas)
}


# FUNCION PARA GRAFICAR LA SERIE Y EL GRAFICO LOG -LOG
graficos_serie <- function(serie, diagnostico, titulo, nombre_eje, unidad) {
  
  # Gráfico original
  p1 <- ggplot2::ggplot(serie, ggplot2::aes(x = fecha, y = y)) +
    ggplot2::geom_line(color = "purple", linewidth = 0.7) +
    ggplot2::scale_x_date(breaks = scales::pretty_breaks(n = 8)) +
    ggplot2::labs(
      title = "Serie en el tiempo",
      x = "Fecha",
      y = nombre_eje,
      caption = paste("Número de observaciones:", nrow(serie))
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )
  
  # Gráfico log-log
  p2 <- ggplot2::ggplot(diagnostico$datos,
                        ggplot2::aes(x = media, y = sd_diff)) +
    ggplot2::geom_point(color = "purple", size = 2) +
    ggplot2::geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = FALSE,
      color = "purple",
      linewidth = 0.8
    ) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_log10() +
    ggplot2::labs(
      title = "Diagnóstico de varianza",
      x = paste0("Nivel medio (", unidad, ")"),
      y = paste0("Desv. estándar de ∇y (", unidad, ")"),
      caption = paste0(
        "Pendiente = ", round(diagnostico$pendiente, 3),
        " | λ = ", round(diagnostico$lambda, 3)
      )
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5)
    )
  
  # Unir los gráficos
  patchwork::wrap_plots(p1, p2, ncol = 2) +
    patchwork::plot_annotation(title = titulo)
}


# FUNCION PARA TRANSFORMAR LA SERIE 
boxcox_tr <- function(y, lambda) {
  if (any(y <= 0)) {
    stop("La serie debe tener valores positivos.")
  }
  if (abs(lambda) < 1e-8) {
    log(y)
  } else {(y^lambda - 1) / lambda
  }
}


# FUNCIÓN PARA INVERTIR LA TRANSFORMACIÓN BOX-COX
boxcox_inv <- function(z, lambda) {
  
  if (abs(lambda) < 1e-8) {
    exp(z)
  } else {
    (lambda * z + 1)^(1 / lambda)
  }
}


# PERFIL DE LOG-VEROSIMILITUD DE BOX-COX
# El intervalo de confianza usa los puntos de la malla, así que su precisión
# es el paso de la malla (por defecto 0.05).
perfil_lambda <- function(y, orden = c(0, 1, 0), tendencia = TRUE,
                          lambdas = seq(-2, 4, by = 0.05)) {
  if (any(y <= 0)) stop("La serie debe tener valores positivos.")
  n <- length(y)
  d <- orden[2]
  y_esc <- y / mean(y)                      # escala interna, solo para el perfil
  xr <- if (tendencia) matrix(seq_len(n), ncol = 1) else NULL
  ll <- sapply(lambdas, function(l) {
    fit <- tryCatch(
      arima(boxcox_tr(y_esc, l), order = orden, xreg = xr, method = "ML"),
      error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    as.numeric(logLik(fit)) + (l - 1) * sum(log(y_esc[(d + 1):n]))
  })
  if (anyNA(ll)) warning(sum(is.na(ll)), " valores de lambda no convergieron.")
  i <- which.max(ll)
  if (i %in% c(1, length(lambdas))) warning("El máximo está en el borde de la malla.")
  
  corte <- qchisq(0.95, 1) / 2
  ok <- !is.na(ll) & ll >= ll[i] - corte
  
  list(perfil = data.frame(lambda = lambdas,
                           loglik = ll,
                           relativa = ll - ll[i],         # respecto al máximo
                           perdida = 2 * (ll[i] - ll)),   # 2 x (máximo - valor)
       lambda_hat = lambdas[i],
       ic = range(lambdas[ok]),
       orden = orden, tendencia = tendencia,
       loglik_max = ll[i],
       corte = corte)
}


# FUNCIÓN PARA GRAFICAR EL PERFIL DE BOX-COX
# Con centrar = TRUE el eje queda "respecto al máximo", y se dibujan el corte
# de la chi-cuadrado (punteada) y los límites del intervalo (verdes).
graficar_perfil <- function(resultado, titulo, centrar = TRUE) {
  
  datos <- resultado$perfil[, c("lambda", "loglik")]
  
  if (centrar) {
    datos$loglik <- datos$loglik - max(datos$loglik, na.rm = TRUE)
  }
  
  g <- ggplot2::ggplot(datos, ggplot2::aes(x = lambda, y = loglik)) +
    ggplot2::geom_line(color = "purple") +
    ggplot2::geom_vline(
      xintercept = resultado$lambda_hat,
      linetype = "dashed",
      color = "purple"
    ) +
    ggplot2::labs(
      title = titulo,
      x = expression(lambda),
      y = if (centrar) "Log-verosimilitud (respecto al máximo)" else "Log-verosimilitud"
    ) +
    ggplot2::theme_minimal()
  
  if (!is.null(resultado$ic)) {
    g <- g + ggplot2::geom_vline(
      xintercept = resultado$ic,
      linetype = "dashed",
      color = "turquoise3"
    )
  }
  
  if (centrar) {
    g <- g + ggplot2::geom_hline(
      yintercept = -qchisq(0.95, 1) / 2,
      linetype = "dotted"
    )
  }
  
  g
}
