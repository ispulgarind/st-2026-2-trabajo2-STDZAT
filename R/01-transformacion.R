# DIAGNOSTICO DE VARIANZA
diagnostico_varianza <- function(y, n_bloques = 8, tam = floor((length(y) - 1) / n_bloques)) {
  stopifnot(all(y > 0))
  d <- diff(y)                       
  usadas <- tam * n_bloques          
  res <- data.frame(bloque = 1:n_bloques, media = NA_real_, sd_diff = NA_real_)
  for (i in 1:n_bloques) {
    idx <- ((i - 1) * tam + 1):(i * tam)
    res$media[i]   <- mean(y[idx + 1])   
    res$sd_diff[i] <- sd(d[idx])        
  }
  modelo <- lm(log(sd_diff) ~ log(media), data = res)
  list(datos = res, modelo = modelo,
       pendiente = unname(coef(modelo)[2]),
       ic_pendiente = confint(modelo)[2, ],
       lambda = 1 - unname(coef(modelo)[2]),
       obs_usadas = usadas)
}
