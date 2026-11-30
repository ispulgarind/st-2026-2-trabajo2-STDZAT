# ACF y PACF MUESTRALES
# Devuelve el gráfico; las autocorrelaciones y las bandas quedan como atributos
# ("acf", "pacf", "ruido", "bartlett") por si se quieren citar en el informe.
acf_pacf_w <- function(w, m = 20, titulo = "") {
  
  n <- length(w)
  r <- acf(w, plot = FALSE, lag.max = m)$acf[-1]
  p <- pacf(w, plot = FALSE, lag.max = m)$acf
  m_ef <- length(r)
  
  ruido <- 1.96 / sqrt(n)
  bart <- 1.96 * sqrt((1 + 2 * c(0, cumsum(r^2)[-m_ef])) / n)
  
  acf_df <- data.frame(
    k = seq_len(m_ef),
    v = as.numeric(r),
    bart = bart
  )
  
  pacf_df <- data.frame(
    k = seq_len(length(p)),
    v = as.numeric(p)
  )
  
  p1 <- ggplot2::ggplot(acf_df, ggplot2::aes(k, v)) +
    ggplot2::geom_hline(yintercept = 0) +
    ggplot2::geom_segment(ggplot2::aes(xend = k, yend = 0), color = "purple") +
    ggplot2::geom_hline(yintercept = c(-ruido, ruido),
                        color = "red", linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(y = bart), color = "blue", linetype = "dotted") +
    ggplot2::geom_line(ggplot2::aes(y = -bart), color = "blue", linetype = "dotted") +
    ggplot2::labs(
      title = paste("ACF de", titulo),
      x = "Rezago",
      y = "Autocorrelación",
      caption = "Rojo: ±1,96/√N. Azul: bandas de Bartlett."
    ) +
    ggplot2::theme_minimal()
  
  p2 <- ggplot2::ggplot(pacf_df, ggplot2::aes(k, v)) +
    ggplot2::geom_hline(yintercept = 0) +
    ggplot2::geom_segment(ggplot2::aes(xend = k, yend = 0), color = "purple") +
    ggplot2::geom_hline(yintercept = c(-ruido, ruido),
                        color = "red", linetype = "dashed") +
    ggplot2::labs(
      title = paste("PACF de", titulo),
      x = "Rezago",
      y = "Autocorrelación parcial",
      caption = "Rojo: ±1,96/√N."
    ) +
    ggplot2::theme_minimal()
  
  g <- patchwork::wrap_plots(p1, p2, ncol = 1)
  
  attr(g, "acf") <- as.numeric(r)
  attr(g, "pacf") <- as.numeric(p)
  attr(g, "ruido") <- ruido
  attr(g, "bartlett") <- bart
  
  g
}


#ESACF
eacf_reg <- function(z, ar_max = 5, ma_max = 8) {
  z <- z - mean(z)
  n <- length(z)
  rezago <- function(x, k) c(rep(NA, k), head(x, n - k))
  
  tab <- matrix(NA, ar_max + 1, ma_max + 1)
  tab[1, ] <- acf(z, ma_max + 1, plot = FALSE)$acf[2:(ma_max + 2)]
  
  for (m in 1:ar_max) {
    Zr <- sapply(1:m, \(i) rezago(z, i))
    res <- list()
    phi <- list()
    
    for (k in 0:(ma_max + 1)) {
      X <- Zr
      if (k > 0) {
        for (i in 1:k) {
          X <- cbind(X, rezago(res[[k - i + 1]], i))
        }
      }
      
      ok <- complete.cases(X)
      f <- lm.fit(X[ok, , drop = FALSE], z[ok])
      e <- rep(NA, n)
      e[ok] <- f$residuals
      res[[k + 1]] <- e
      phi[[k + 1]] <- f$coefficients[1:m]
    }
    
    for (j in 0:ma_max) {
      w <- z
      for (i in 1:m) {
        w <- w - phi[[j + 2]][i] * rezago(z, i)
      }
      tab[m + 1, j + 1] <-
        acf(na.omit(w), j + 1, plot = FALSE)$acf[j + 2]
    }
  }
  
  tab
}

simbolos_eacf <- function(tab, n) {
  m <- row(tab) - 1
  j <- col(tab) - 1
  ifelse(abs(tab) > 2 / sqrt(n - m - j - 1), "X", "O")
}


# Vértices candidatos de la tabla de símbolos.
# Regla usada (propia, no es la lectura clásica del triángulo): una celda (p, q)
# con "O" es candidata si, en una ventana triangular de `filas` x `columnas`
# que parte de esa celda, hay como máximo `max_x` símbolos "X".
# Debe declararse en el informe, porque puede listar órdenes como (2,1) o (1,2).
vertices_eacf <- function(tabla, filas = 4, columnas = 6, max_x = 1) {
  if (is.list(tabla)) tabla <- tabla$simbolos
  
  nf <- nrow(tabla)
  nc <- ncol(tabla)
  
  x_en_ventana <- function(m, j) {
    celdas <- expand.grid(
      k = 0:(filas - 1),
      col = j:(j + columnas - 1)
    )
    
    celdas <- celdas[
      celdas$col >= j + celdas$k &
        m + celdas$k < nf &
        celdas$col < nc, ]
    
    sum(tabla[cbind(m + celdas$k + 1, celdas$col + 1)] == "X")
  }
  
  cand <- expand.grid(p = 0:(nf - 1), q = 0:(nc - 1))
  cand <- cand[tabla[cbind(cand$p + 1, cand$q + 1)] == "O", ]
  
  cand$x_ventana <- mapply(x_en_ventana, cand$p, cand$q)
  cand <- cand[cand$x_ventana <= max_x, ]
  cand <- cand[order(cand$p + cand$q, cand$p), ]
  rownames(cand) <- NULL
  
  tibble::as_tibble(cand)
}


# VERIFICACIÓN de eacf_reg() contra TSA::eacf() con series simuladas.
# Ya no se ejecuta al cargar el archivo: se llama con verificar_eacf() cuando
# se quiera mostrar la verificación. No deja objetos en el entorno global y
# restaura el generador de números aleatorios al terminar.
verificar_eacf <- function(semilla = 2026, n = 200, ar_max = 5, ma_max = 8,
                           tol = 1e-6) {
  
  if (exists(".Random.seed", envir = globalenv())) {
    semilla_previa <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", semilla_previa, envir = globalenv()),
            add = TRUE)
  }
  set.seed(semilla)
  
  sim <- list(
    ar2    = as.numeric(arima.sim(list(ar = c(0.5, -0.4)), n)),
    arma11 = as.numeric(arima.sim(list(ar = 0.6, ma = 0.4), n)),
    ma1    = as.numeric(arima.sim(list(ma = 0.7), n))
  )
  
  verif_eacf <- do.call(rbind, lapply(names(sim), function(s) {
    propia <- eacf_reg(sim[[s]], ar_max = ar_max, ma_max = ma_max)
    
    ref <- NULL
    invisible(capture.output(
      ref <- TSA::eacf(sim[[s]], ar.max = ar_max, ma.max = ma_max)$eacf
    ))
    
    dim_ok <- isTRUE(all(dim(propia) == dim(ref)))
    data.frame(
      serie   = s,
      dim_ok  = dim_ok,
      dif_max = if (dim_ok) max(abs(propia - ref), na.rm = TRUE) else NA_real_
    )
  }))
  
  stopifnot(all(verif_eacf$dim_ok), all(verif_eacf$dif_max < tol))
  verif_eacf
}
