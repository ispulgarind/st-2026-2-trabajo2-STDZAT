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


# CRITERIOS DE INFROMACION
criterios <- function(modelos, M = NULL, n_cond = NULL) {
  
  if (is.null(names(modelos))) names(modelos) <- paste0("M", seq_along(modelos))
  
  # M por defecto
  if (is.null(M)) M <- sapply(modelos, function(m) length(coef(m)))
  
  # n_cond por defecto
  if (is.null(n_cond)) {
    n_cond <- max(sapply(modelos, function(m) {
      a <- m$arma   # p, q, P, Q, s, d, D
      a[1] + a[5] * a[3]
    }))
  }
  
  # Mismo d y D en todos
  dD <- t(sapply(modelos, function(m) m$arma[6:7]))
  if (nrow(unique(dD)) > 1)
    warning("Los candidatos tienen distinto d o D: los criterios no son comparables.")
  
  resultados <- lapply(seq_along(modelos), function(i) {
    e <- as.numeric(residuals(modelos[[i]]))
    if (n_cond > 0) e <- e[-seq_len(n_cond)]
    N <- length(e)
    sigma2 <- sum(e^2) / N
    data.frame(
      Modelo = names(modelos)[i], N = N, M = M[i], Varianza = sigma2,
      AIC = N * log(sigma2) + 2 * M[i],
      SBC = N * log(sigma2) + M[i] * log(N)
    )
  })
  
  tabla <- do.call(rbind, resultados)
  if (length(unique(tabla$N)) > 1) warning("N distinto entre candidatos.")
  tabla$dAIC <- tabla$AIC - min(tabla$AIC)
  tabla$dSBC <- tabla$SBC - min(tabla$SBC)
  rownames(tabla) <- NULL
  tabla
}
