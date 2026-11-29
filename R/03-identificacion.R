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


# VERIFICACIÓN de eacf_reg() contra TSA::eacf() con series simuladas
set.seed(2026)
n <- 200
sim <- list(
  ar2    = as.numeric(arima.sim(list(ar = c(0.5, -0.4)), n)),
  arma11 = as.numeric(arima.sim(list(ar = 0.6, ma = 0.4), n)),
  ma1    = as.numeric(arima.sim(list(ma = 0.7), n))
)

ar_max <- 5
ma_max <- 8

r_prueba <- NULL
invisible(capture.output(
  r_prueba <- TSA::eacf(sim[[1]], ar.max = ar_max, ma.max = ma_max)
))
print(names(r_prueba))
print(dim(r_prueba$eacf))      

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

print(verif_eacf)

stopifnot(all(verif_eacf$dim_ok), all(verif_eacf$dif_max < 1e-6))