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
  
  # Diferencias
  d1 <- diff(y)
  d2 <- diff(y, differences = 2)
  
  # Calcular las ACF
  acfs <- list(
    acf(y, plot = FALSE, lag.max = 20),
    acf(d1, plot = FALSE, lag.max = 20),
    acf(d2, plot = FALSE, lag.max = 20)
  )
  
  # Organizar los resultados
  datos_acf <- data.frame(
    rezago = unlist(lapply(acfs, function(x) as.numeric(x$lag))),
    acf = unlist(lapply(acfs, function(x) as.numeric(x$acf))),
    serie = rep(
      c("g(Zt)", "∇g(Zt)", "∇²g(Zt)"),
      times = sapply(acfs, function(x) length(x$acf))
    ),
    N = rep(
      c(length(y), length(d1), length(d2)),
      times = sapply(acfs, function(x) length(x$acf))
    )
  )
  
  # Fijar el orden de los paneles
  datos_acf$serie <- factor(
    datos_acf$serie,
    levels = c("g(Zt)", "∇g(Zt)", "∇²g(Zt)")
  )
  
  # Bandas de confianza del 95 %
  datos_acf$limite <- 1.96 / sqrt(datos_acf$N)
  
  # Gráfico
  ggplot(datos_acf, aes(x = rezago, y = acf)) +
    geom_hline(yintercept = 0, color = "gray50") +
    geom_hline(aes(yintercept = limite),
               color = "red", linetype = "dashed") +
    geom_hline(aes(yintercept = -limite),
               color = "red", linetype = "dashed") +
    geom_segment(aes(xend = rezago, y = 0, yend = acf),
                 color = "purple", linewidth = 0.7) +
    facet_grid(serie ~ .) +
    labs(
      title = titulo,
      x = "Rezago",
      y = "Autocorrelación"
    ) +
    theme_minimal()
}