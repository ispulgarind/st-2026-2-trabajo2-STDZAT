# RAICES DEL MODELO
# tol_cerca: un módulo se marca "cerca de 1" si |módulo - 1| < tol_cerca.
# Si el modelo tiene parte AR y MA, la distancia mínima entre una raíz AR y una
# raíz MA queda como atributo "distancia_minima_AR_MA" (valores muy pequeños
# indican posibles factores comunes).
raices_modelo <- function(modelo, nombre = NULL, tol_cerca = 0.1) {
  
  if (is.null(nombre)) {
    nombre <- "Modelo"
  }
  
  coeficientes <- coef(modelo)
  orden <- modelo$arma
  
  p <- orden[1]
  q <- orden[2]
  
  resultados <- list()
  raices_ar <- NULL
  raices_ma <- NULL
  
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
      ),
      Lectura = ifelse(Mod(raices_ar) > 1, "Estacionario", "No estacionario"),
      Cerca_de_1 = ifelse(abs(Mod(raices_ar) - 1) < tol_cerca, "Sí", "No")
    )
    
  } else {
    
    resultados[["AR"]] <- data.frame(
      Modelo = nombre,
      Parte = "AR",
      Raiz = NA,
      Modulo = NA,
      Condicion = "No tiene raíces AR",
      Lectura = "No aplica",
      Cerca_de_1 = "No aplica"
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
      ),
      Lectura = ifelse(Mod(raices_ma) > 1, "Invertible", "No invertible"),
      Cerca_de_1 = ifelse(abs(Mod(raices_ma) - 1) < tol_cerca, "Sí", "No")
    )
    
  } else {
    
    resultados[["MA"]] <- data.frame(
      Modelo = nombre,
      Parte = "MA",
      Raiz = NA,
      Modulo = NA,
      Condicion = "No tiene raíces MA",
      Lectura = "No aplica",
      Cerca_de_1 = "No aplica"
    )
  }
  
  tabla <- do.call(rbind, resultados)
  
  rownames(tabla) <- NULL
  
  # Posibles factores comunes entre la parte AR y la parte MA
  if (!is.null(raices_ar) && !is.null(raices_ma)) {
    distancias <- outer(raices_ar, raices_ma, function(a, b) Mod(a - b))
    attr(tabla, "distancia_minima_AR_MA") <- min(distancias)
  }
  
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


# SOBREAJUSTE
# W: serie estacionaria (por ejemplo, la serie diferenciada).
# modelo: objeto arima del modelo elegido.
# d: número de diferencias, solo para rotular el modelo ampliado
#    (si no se da, el rótulo es ARMA(p,q)).
# incluir_constante: TRUE si el modelo elegido lleva constante.
# Las columnas Estimacion_curso y Estadistico_t_curso traducen el signo del
# coeficiente MA a la convención del curso (theta = -ma).
sobreajuste <- function(W, modelo, d = NULL, nombre = NULL,
                        incluir_constante = TRUE) {
  
  if (is.null(nombre)) nombre <- "Modelo"
  
  W <- as.numeric(W)
  
  orden <- modelo$arma
  p <- orden[1]
  q <- orden[2]
  
  # Función interna para estimar y probar cada modelo ampliado
  evaluar_modelo <- function(p_nuevo, q_nuevo, parte) {
    
    ajuste <- tryCatch(
      stats::arima(
        W,
        order = c(p_nuevo, 0, q_nuevo),
        include.mean = incluir_constante,
        method = "ML"
      ),
      error = function(e) NULL
    )
    
    if (is.null(ajuste)) {
      warning("No se pudo estimar el modelo ampliado con ",
              p_nuevo, " AR y ", q_nuevo, " MA.")
      return(NULL)
    }
    
    # Identificar el coeficiente que se acaba de agregar
    if (parte == "AR") {
      parametro <- paste0("ar", p_nuevo)
    } else {
      parametro <- paste0("ma", q_nuevo)
    }
    
    estimacion <- coef(ajuste)[parametro]
    error_estandar <- sqrt(diag(ajuste$var.coef))[parametro]
    
    n <- length(na.omit(residuals(ajuste)))
    k <- length(coef(ajuste))
    gl <- n - k
    
    t_obs <- as.numeric(estimacion / error_estandar)
    t_critico <- qt(0.975, df = gl)
    valor_p <- 2 * pt(-abs(t_obs), df = gl)
    
    decision <- if (valor_p < 0.05) {
      "Rechazar H0"
    } else {
      "No rechazar H0"
    }
    
    lectura <- if (valor_p < 0.05) {
      "El coeficiente nuevo es significativo; hay evidencia a favor de ampliar el modelo en esta dirección."
    } else {
      "El coeficiente nuevo no es significativo; no hay evidencia suficiente para ampliar el modelo en esta dirección."
    }
    
    etiqueta <- if (is.null(d)) {
      paste0("ARMA(", p_nuevo, ",", q_nuevo, ")")
    } else {
      paste0("ARIMA(", p_nuevo, ",", d, ",", q_nuevo, ")")
    }
    
    # Signo del curso: el promedio móvil se escribe 1 - theta B
    signo <- if (parte == "MA") -1 else 1
    
    tabla <- data.frame(
      Modelo_original = nombre,
      Ampliacion = parte,
      Modelo_ampliado = etiqueta,
      Parametro_nuevo = parametro,
      H0 = "Coeficiente nuevo = 0",
      H1 = "Coeficiente nuevo distinto de 0",
      Estimacion = as.numeric(estimacion),
      Error_estandar = as.numeric(error_estandar),
      Estadistico_t = t_obs,
      Grados_libertad = gl,
      Valor_critico = t_critico,
      Valor_p = valor_p,
      Decision = decision,
      Lectura = lectura,
      Estimacion_curso = signo * as.numeric(estimacion),
      Estadistico_t_curso = signo * t_obs
    )
    
    list(
      modelo = ajuste,
      tabla = tabla
    )
  }
  
  # Un coeficiente AR adicional
  ajuste_ar <- evaluar_modelo(p + 1, q, "AR")
  
  # Un coeficiente MA adicional
  ajuste_ma <- evaluar_modelo(p, q + 1, "MA")
  
  tabla <- do.call(rbind, list(ajuste_ar$tabla, ajuste_ma$tabla))
  if (!is.null(tabla)) rownames(tabla) <- NULL
  
  return(list(
    tabla = tabla,
    modelo_AR = ajuste_ar$modelo,
    modelo_MA = ajuste_ma$modelo
  ))
}
