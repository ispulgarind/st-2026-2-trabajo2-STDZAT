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