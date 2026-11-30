#AJUSTAR MODELOS
# z: serie en su escala original.
# orden: c(p, d, q).
# constante: incluye la media de la serie diferenciada (constante del modelo).
# tendencia: TRUE cuando el modelo es una recta más un proceso ARMA,
#            g(Z_t) = beta0 + beta1 t + W_t (en ese caso no se diferencia, d = 0).
# metodo: "ML" (verosimilitud exacta) o "CSS" (verosimilitud condicional).
#
# Devuelve: modelo ajustado, coeficientes con su error estándar e intervalo,
# sigma2, residuos, N, la matriz de covarianzas de los estimadores y theta0
# (la constante del curso: theta0 = mu * (1 - suma de los phi); si el modelo
# no tiene parte AR, theta0 es igual a la media que reporta arima()).
ajustar_modelo <- function(z, orden, lambda, constante = FALSE,
                           tendencia = FALSE, metodo = "ML") {
  
  g <- boxcox_tr(z, lambda)
  d <- orden[2]
  
  if (tendencia) {
    
    if (d > 0) {
      stop("Con tendencia = TRUE el modelo es una recta más un ARMA: use d = 0.")
    }
    
    fit <- arima(g, order = orden,
                 xreg = cbind(tiempo = seq_along(g)),
                 include.mean = TRUE,
                 method = metodo)
    
  } else {
    
    if (d > 0) {
      g <- diff(g, differences = d)
      orden[2] <- 0
    }
    
    fit <- arima(g, order = orden,
                 include.mean = constante,
                 method = metodo)
  }
  
  cf <- coef(fit)
  ee <- sqrt(diag(fit$var.coef))
  
  # Con tendencia, los parámetros de la recta se rotulan beta0 y beta1
  nombres <- names(cf)
  if (tendencia) {
    nombres[nombres == "intercept"] <- "beta0"
    nombres[nombres == "tiempo"] <- "beta1"
  }
  
  # Constante del curso (theta0 = mu * (1 - suma de los phi))
  theta0 <- NA_real_
  if (!tendencia && "intercept" %in% names(cf)) {
    ar <- cf[grepl("^ar", names(cf))]
    theta0 <- unname(cf["intercept"] * (1 - sum(ar)))
  }
  
  list(
    modelo = fit,
    coeficientes = data.frame(
      parametro = nombres,
      estimacion = cf,
      EE = ee,
      LI = cf - 1.96 * ee,
      LS = cf + 1.96 * ee
    ),
    sigma2 = fit$sigma2,
    residuos = residuals(fit),
    N = length(residuals(fit)),
    covarianza = fit$var.coef,
    theta0 = theta0
  )
}


# CRITERIOS DE INFORMACION
# d_modelos (opcional): número de diferencias con que se trabajó cada candidato.
# Como ajustar_modelo() diferencia por fuera de arima(), la comprobación
# interna de d no puede detectar diferencias distintas; con este argumento sí.
criterios <- function(modelos, M = NULL, n_cond = NULL, d_modelos = NULL) {
  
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
  
  if (!is.null(d_modelos) && length(unique(d_modelos)) > 1)
    warning("Los candidatos tienen distinto número de diferencias: los criterios no son comparables.")
  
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
