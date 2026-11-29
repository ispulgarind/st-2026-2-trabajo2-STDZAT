# ACF y PACF MUESTRALES
acf_pacf_w <- function(w, m = 20, titulo = "") {
  
  n <- length(w)
  r <- acf(w, plot = FALSE, lag.max = m)$acf[-1]
  p <- pacf(w, plot = FALSE, lag.max = m)$acf
  
  ruido <- 1.96 / sqrt(n)
  bart <- 1.96 * sqrt((1 + 2 * c(0, cumsum(r^2)[-m])) / n)
  
  acf_df <- data.frame(
    k = seq_len(min(length(r), length(bart))),
    v = head(r, min(length(r), length(bart))),
    bart = head(bart, min(length(r), length(bart)))
  )
  
  pacf_df <- data.frame(
    k =  seq_len(min(length(r), length(bart))),
    v = p
  )
  
  p1 <- ggplot(acf_df, aes(k, v)) +
    geom_hline(yintercept = 0) +
    geom_segment(aes(xend = k, yend = 0), color = "purple") +
    geom_hline(yintercept = c(-ruido, ruido),
               color = "red", linetype = "dashed") +
    geom_line(aes(y = bart), color = "blue", linetype = "dotted") +
    geom_line(aes(y = -bart), color = "blue", linetype = "dotted") +
    labs(
      title = paste("ACF de", titulo),
      x = "Rezago",
      y = "Autocorrelación",
      caption = "Rojo: ±1,96/√N. Azul: bandas de Bartlett."
    ) +
    theme_minimal()
  
  p2 <- ggplot(pacf_df, aes(k, v)) +
    geom_hline(yintercept = 0) +
    geom_segment(aes(xend = k, yend = 0), color = "purple") +
    geom_hline(yintercept = c(-ruido, ruido),
               color = "red", linetype = "dashed") +
    labs(
      title = paste("PACF de", titulo),
      x = "Rezago",
      y = "Autocorrelación parcial",
      caption = "Rojo: ±1,96/√N."
    ) +
    theme_minimal()
  
  p1 / p2
}
