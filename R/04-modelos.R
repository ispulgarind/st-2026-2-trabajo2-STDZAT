#AJUSTAR MODELOS
ajustar_modelo <- function(z, orden, lambda, constante = FALSE,
                           tendencia = FALSE, metodo = "ML") {
  
  g <- boxcox_tr(z, lambda)
  d <- orden[2]
  
  if (d > 0) {
    g <- diff(g, differences = d)
    orden[2] <- 0
  }
  
  fit <- arima(g, order = orden,
               include.mean = constante,
               method = metodo)
  
  cf <- coef(fit)
  ee <- sqrt(diag(fit$var.coef))
  
  list(
    modelo = fit,
    coeficientes = data.frame(
      parametro = names(cf),
      estimacion = cf,
      EE = ee,
      LI = cf - 1.96 * ee,
      LS = cf + 1.96 * ee
    ),
    sigma2 = fit$sigma2,
    residuos = residuals(fit),
    N = length(residuals(fit))
  )
}
