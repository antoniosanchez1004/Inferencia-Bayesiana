# Fijamos una semilla para reproducibilidad
set.seed(135)
# Simular una normal estandar mediante el algoritmo metropolis
# Parámetros
N <- 100000 # N simulaciones, entre más grande mejor
delta_values <- c(0.1, 0.5, 1, 2, 5, 10)  # distintos valores de δ
# Para generar un candidato uniforme y ~ U(xt - delta_values, xt + delta_values)

# Definimos la densidad objetivo N(0,1) 
f <- function(x) exp(-x^2 / 2)

# Definimos la siguiente lista para guardar valores 
cadenas <- list()
# Definimos un vector de 0´s del tamaño de los valores de delta_values
tasas_aceptacion <- numeric(length(delta_values))
# Hacemos lo mismo pero para guardar la autocorrelación de rezago
autocor_lag1 <- numeric(length(delta_values))
# Otro para guardar las medias de las simulaciones
medias <- numeric(length(delta_values))
# Lo mismo pero ahora para las varianzas
varianzas <- numeric(length(delta_values))

# Implementamos el algoritmo para cada delta
# La función seq_along genera una secuencia de enteros 
# Del 1 al tamaño del objeto delta_values 
for (i in seq_along(delta_values)) {
  # Para cada delta, vamos a correr el ciclo
  delta <- delta_values[i]
  # Generamos un vector de 0's de tamaño N
  x <- numeric(N)
  # Para la primera posición del vector anterior le asignamos el valor inicial
  x[1] <- 0
  # Definimos la aceptación en 0
  aceptaciones <- 0
  # para cada t desde 2 a N vamos a simular una distribución uniforme
  # y ~ U(xt - delta_values, xt + delta_values)
  for (t in 2:N) {
    # Generamos un número aleatorio de la distribución uniforme
    # x[t-1] es la posición de la cadena en el paso anterior
    prop <- runif(1, x[t-1] - delta, x[t-1] + delta)
    # Calculamos el coeficiente R o razón de aceptación de Hastings 
    r <- f(prop) / f(x[t-1])
    # Agregamos la condición de aceptación
    # Si el valor simulado de la uniforme (se simula 1 vez)
    # Es menor que el mínimo entre 1 y r, entonces el nuevo paso x[t]
    # Será la simulación prop
    if (runif(1) < min(1, r)) {
      x[t] <- prop
      # Y aumentamos la aceptación en 1
      aceptaciones <- aceptaciones + 1
    } else {
      # Sino se cumple lo anterior entonces se mantiene con el valor x[t-1]
      x[t] <- x[t-1]
    }
  }
  # Guardamos la simualación para cada i
  cadenas[[i]] <- x
  # Se guarda la tasa de aceptación
  tasas_aceptacion[i] <- aceptaciones / (N - 1)
  # Extraemos el rezago 1
  autocor_lag1[i] <- acf(x, plot = FALSE)$acf[2]
  # Se guarda la media empirica 
  medias[i] <- mean(x)
  # Se guarda la varianza empirica
  varianzas[i] <- var(x)
}

# Resultados
resultados <- data.frame(
  delta = delta_values,
  media = medias,
  varianza = varianzas,
  autocor_lag1 = autocor_lag1,
  tasa_aceptacion = tasas_aceptacion
)
print(estadisticas)

# Graficamos las autocorrelaciones (Los 5 a la vez)
par(mfrow = c(2, 3))
for (i in seq_along(delta_values)) {
  acf(cadenas[[i]], main = paste("ACF - δ =", delta_values[i]),
      lag.max = 30, ylim = c(-1, 1))
}

# Graficamos los histogramas con la densidad teórica en rojo
par(mfrow = c(2, 3))
for (i in seq_along(delta_values)) {
  hist(cadenas[[i]], probability = TRUE, breaks = 40,
       main = paste("δ =", delta_values[i]), xlim = c(-4, 4),
       xlab = "x", col = "lightgray", border = "white")
  curve(dnorm(x, 0, 1), add = TRUE, col = "red", lwd = 2)
}

# Graficamos el resumen de autocorrelación y la tasa de aceptación 
par(mfrow = c(1, 2))
plot(resultados$delta, resultados$autocor_lag1, type = "b", pch = 19,
     ylab = "Autocorrelación (lag 1)", xlab = expression(delta))
plot(resultados$delta, resultados$tasa_aceptacion, type = "b", pch = 19,
     ylab = "Tasa de aceptación", xlab = expression(delta))

# Usted puede hacer un análisis de los histogramas y del dataframe 
# De los resultados
# Las medias y las varianzas convergen muy bien, sin embargo
# La velocidad en la que los deltas convergen varia
# La autocorrelación mide la depedencia de los datos entre sí
