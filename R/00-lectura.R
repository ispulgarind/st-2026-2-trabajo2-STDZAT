leer_serie <- function(x, fuente, unidad) {
  
  datos <- read.csv(x)
  
  if (!all(c("fecha", "valor") %in% names(datos))) {
    stop("El CSV debe tener las columnas 'fecha' y 'valor'.")
  }
  
  fecha <- as.Date(datos$fecha)
  y <- as.numeric(datos$valor)
  
  # Verificaciones
  if (any(is.na(fecha))) {
    stop("Hay fechas inválidas en el CSV.")
  }
  
  if (any(is.na(y))) {
    stop("La serie contiene valores faltantes o no numéricos.")
  }
  
  if (length(y) < 2) {
    stop("Se necesitan al menos dos observaciones.")
  }
  
  if (any(diff(fecha) <= 0)) {
    stop("Las fechas deben estar en orden creciente y sin repetir.")
  }
  
  # Identificar frecuencia
  dias <- as.integer(diff(fecha))
  
  if (all(dias == 7)) {
    frecuencia <- "semanal"
    
  } else if (
    all(as.integer(format(fecha, "%m")) %in% c(1, 4, 7, 10)) &&
    all(as.integer(format(fecha, "%d")) == 1)
  ) {
    frecuencia <- "trimestral"
    
  } else if (
    all(as.integer(format(fecha, "%d")) == 1)
  ) {
    frecuencia <- "mensual"
    
  } else {
    frecuencia <- "otra"
  }
  
  # Verificar que la serie sea regular (sin períodos faltantes)
  paso <- switch(frecuencia,
                 mensual    = "month",
                 trimestral = "3 months",
                 NULL)
  
  if (!is.null(paso)) {
    esperadas <- seq(from = fecha[1], by = paso, length.out = length(fecha))
    if (!all(fecha == esperadas)) {
      stop("La serie ", frecuencia,
           " tiene períodos faltantes o fechas irregulares.")
    }
  }
  
  resultado <- tibble::tibble(
    t = seq_along(y),
    fecha = fecha,
    y = y
  )
  
  attr(resultado, "frecuencia") <- frecuencia
  attr(resultado, "fuente") <- fuente
  attr(resultado, "unidad") <- unidad
  
  return(resultado)
}


#GRAFICAR LA SERIE, LA ACF Y LA PACF

# ACF Y PACF
correlograma <- function(datos, m = NULL) {
  
  n <- length(datos)
  
  if (is.null(m)) {
    m <- min(floor(n / 4), 24)
  }
  
  # ACF y PACF directamente de R
  acf_r <- acf(datos, lag.max = m, plot = FALSE)
  pacf_r <- pacf(datos, lag.max = m, plot = FALSE)
  
  banda <- 1.96 / sqrt(n)
  
  # Datos ACF
  datos_acf <- data.frame(
    rezago = 1:length(acf_r$acf[-1]),
    valor = as.numeric(acf_r$acf[-1])
  )
  
  # Datos PACF
  datos_pacf <- data.frame(
    rezago = 1:length(pacf_r$acf),
    valor = as.numeric(pacf_r$acf)
  )
  
  # ACF
  grafico_acf <- ggplot2::ggplot(
    datos_acf,
    ggplot2::aes(x = rezago, y = valor)
  ) +
    ggplot2::geom_hline(yintercept = 0) +
    ggplot2::geom_hline(
      yintercept = c(-banda, banda),
      linetype = "dashed",
      color = "red"
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(
        xend = rezago,
        y = 0,
        yend = valor
      ),
      color = "purple"
    ) +
    ggplot2::labs(
      title = "ACF",
      x = "Rezago",
      y = "Autocorrelación"
    ) +
    ggplot2::theme_minimal()
  
  # PACF
  grafico_pacf <- ggplot2::ggplot(
    datos_pacf,
    ggplot2::aes(x = rezago, y = valor)
  ) +
    ggplot2::geom_hline(yintercept = 0) +
    ggplot2::geom_hline(
      yintercept = c(-banda, banda),
      linetype = "dashed",
      color = "red"
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(
        xend = rezago,
        y = 0,
        yend = valor
      ),
      color = "purple"
    ) +
    ggplot2::labs(
      title = "PACF",
      x = "Rezago",
      y = "Autocorrelación parcial"
    ) +
    ggplot2::theme_minimal()
  
  panel <- patchwork::wrap_plots(
    grafico_acf,
    grafico_pacf,
    ncol = 1
  )
  
  return(
    list(
      acf = as.numeric(acf_r$acf[-1]),
      pacf = as.numeric(pacf_r$acf),
      banda = banda,
      grafico = panel
    )
  )
}

#PANEL DIAGNOSTICO
panel_diagnostico <- function(
    datos,
    nombre = "Serie",
    nombre_x = "Fecha",
    nombre_y = "Valor") {
  
  # Gráfico de la serie
  grafico_serie <- ggplot2::ggplot(
    datos,
    ggplot2::aes(x = fecha, y = y)
  ) +
    ggplot2::geom_line(color = "purple") +
    ggplot2::labs(
      title = nombre,
      x = nombre_x,
      y = nombre_y
    ) +
    ggplot2::theme_minimal() +
    # Título más pequeño para que no se corte cuando el nombre es largo
    ggplot2::theme(plot.title = ggplot2::element_text(size = 11))
  
  # ACF y PACF
  resultado_cor <- correlograma(datos$y)
  
  grafico_acf <- resultado_cor$grafico[[1]]
  grafico_pacf <- resultado_cor$grafico[[2]]
  
  # Unir gráficos: la serie a la izquierda, ACF y PACF a la derecha
  panel <- patchwork::wrap_plots(
    grafico_serie,
    patchwork::wrap_plots(grafico_acf, grafico_pacf, ncol = 1),
    ncol = 2
  )
  
  return(panel)
}
