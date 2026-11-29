# RAICES DEL MODELO
raices_modelo <- function(modelo, nombre = NULL) {
  
  if (is.null(nombre)) {
    nombre <- "Modelo"
  }
  
  coeficientes <- coef(modelo)
  orden <- modelo$arma
  
  p <- orden[1]
  q <- orden[2]
  
  resultados <- list()
  
  # Raíces del polinomio autorregresivo
  if (p > 0) {
    
    ar <- coeficientes[paste0("ar", seq_len(p))]
    
    raices_ar <- polyroot(c(1, -ar))
    
    resultados[["AR"]] <- data.frame(
      Modelo = nombre,
      Parte = "AR",
      Raiz = raices_ar,
      Modulo = Mod(raices_ar),
      Condicion = ifelse(
        Mod(raices_ar) > 1,
        "Fuera del círculo unitario",
        "Dentro o sobre el círculo unitario"
      )
    )
    
  } else {
    
    resultados[["AR"]] <- data.frame(
      Modelo = nombre,
      Parte = "AR",
      Raiz = NA,
      Modulo = NA,
      Condicion = "No tiene raíces AR"
    )
  }
  
  # Raíces del polinomio de promedio móvil
  if (q > 0) {
    
    ma <- coeficientes[paste0("ma", seq_len(q))]
    
    # Convención de signos de R
    raices_ma <- polyroot(c(1, ma))
    
    resultados[["MA"]] <- data.frame(
      Modelo = nombre,
      Parte = "MA",
      Raiz = raices_ma,
      Modulo = Mod(raices_ma),
      Condicion = ifelse(
        Mod(raices_ma) > 1,
        "Fuera del círculo unitario",
        "Dentro o sobre el círculo unitario"
      )
    )
    
  } else {
    
    resultados[["MA"]] <- data.frame(
      Modelo = nombre,
      Parte = "MA",
      Raiz = NA,
      Modulo = NA,
      Condicion = "No tiene raíces MA"
    )
  }
  
  tabla <- do.call(rbind, resultados)
  
  rownames(tabla) <- NULL
  
  return(tabla)
}


# LJUNG-BOX
ljung_box <- function(modelo, nombre = NULL, m = c(12, 24, 36)) {
  
  if (is.null(nombre)) nombre <- "Modelo"
  
  residuos <- na.omit(as.numeric(residuals(modelo)))
  
  orden <- modelo$arma
  p <- orden[1]
  q <- orden[2]
  
  if (any(m <= p + q)) {
    stop("Cada m debe ser mayor que p + q.")
  }
  
  if (any(m >= length(residuos))) {
    stop("Cada m debe ser menor que el número de residuos.")
  }
  
  resultados <- lapply(m, function(K) {
    
    prueba <- stats::Box.test(
      residuos,
      lag = K,
      type = "Ljung-Box",
      fitdf = p + q
    )
    
    Q <- unname(prueba$statistic)
    gl <- unname(prueba$parameter)
    
    data.frame(
      Modelo = nombre,
      Rezago = K,
      Estadistico_Q = Q,
      Grados_libertad = gl,
      Valor_critico = qchisq(0.95, df = gl),
      Valor_p = prueba$p.value
    )
  })
  
  tabla <- do.call(rbind, resultados)
  rownames(tabla) <- NULL
  
  return(tabla)
}
