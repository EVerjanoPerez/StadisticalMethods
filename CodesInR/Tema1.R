# ==============================================================================
# ÍNDICE DEL SCRIPT - TEMA 1
# ==============================================================================
# 1. UTILIDADES BÁSICAS
#    - tabla_frecuencias: Calcula n, f, N_acum, F_acum
# 2. MEDIDAS DE POSICIÓN (DATOS DISCRETOS / EXACTOS)
#    - media_aritmetica, media_ponderada, media_cuadratica (RMS)
#    - moda, mediana, cuantil_discreto (Descomposición cN = E + D)
#    - cuantil_discretoF Cálculo de Cuantiles (discreto) según la regla de la Frecuencia Acumulada (N_i >= c*N)
#    - Calcular frecuencias relativas (Área = a * h)/100, límites inferiores (L), amplitudes (a) y alturas (h) del gráfico
# 3. MEDIDAS DE POSICIÓN (DATOS CONTINUOS / INTERVALOS)
#    - cuantil_continuo (Interpolación lineal), mediana_continua
#    - cuartil1_continuo, cuartil3_continuo, moda_continua
# 4. MEDIDAS DE DISPERSIÓN (¡OJO CON LA VARIANZA!)
#    - rango, desviacion_media (Respecto a p), error_cuadratico_medio (MSE)
#    - varianza_poblacional (Divide entre N), desviacion_tipica_poblacional (standard deviation)
#    - cuasivarianza_muestral (Divide entre N-1), desviacion_tipica_muestral (sample standard deviation)
#    - rango_intercuartilico (IQR discreto), rango_intercuartilico_continuo (IQR = Q3(0.75)-Q1(0.25) nativo IQR(datos))
# 5. MEDIDAS DE COMPARACIÓN
#    - variable_estandarizada (Tipificación: Z) 
#    - coeficiente_variacion_pearson (CV) ( coefficient of variation)
# 6. MOMENTOS
#    - momento_punto (Respecto a c), momento_ordinario, momento_central
# 7. MEDIDAS DE FORMA
#    - asimetria_pearson (Ap), asimetria_fisher (g1), curtosis_fisher (g2)
# 8. GENERACIÓN DE GRÁFICOS DESCRIPTIVOS
#    - generar_grafico: Soporta barras, histograma, polígono, acumulado y boxplot

# La transformación afín Y = a + bX -> Para el z momento central (mu_z): mu_z(Y) = b^z * mu_z(X) (mu = momento central (xoy,z))
# Comparación de Dispersión Absoluta (Standard Deviation)
# Comparación de Dispersión Relativa (Coefficient of Variation)
# Dispersión Absoluta = sigma
# Dispersión Relativa (CV %) = sigma/media *100
# ==============================================================================


# ==============================================================================
# 1. UTILIDADES BÁSICAS
# ==============================================================================

# Construye la tabla de frecuencias clásica
tabla_frecuencias <- function(x, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  N_total <- sum(n)
  f <- n / N_total
  N_acum <- cumsum(n)
  F_acum <- N_acum / N_total
  
  data.frame(x = x, n = n, f = f, N_acum = N_acum, F_acum = F_acum)
}


# ==============================================================================
# 2. MEDIDAS DE POSICIÓN (DATOS DISCRETOS / EXACTOS)
# ==============================================================================

# Media Aritmética Simple
media_aritmetica <- function(x, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  sum(x * n) / sum(n)
}

# Media Ponderada
media_ponderada <- function(x, w) {
  sum(x * w) / sum(w)
}

# Media Cuadrática (Root Mean Square - RMS)
media_cuadratica <- function(x, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  sqrt(sum(n * (x^2)) / sum(n))
}

# Moda (Devuelve todos los valores si hay múltiples modas)
moda <- function(x, n = NULL) {
  if (is.null(n)) {
    frecuencias <- table(x)
    valores <- as.numeric(names(frecuencias))
    conteos <- as.numeric(frecuencias)
  } else {
    valores <- x
    conteos <- n
  }
  max_frec <- max(conteos)
  valores[conteos == max_frec]
}

# Cálculo de Cuantiles (discreto) según la descomposición cN = E + D de las diapositivas
# Úsalo para percentiles (c = k/100), deciles (c = k/10), cuartiles (c=0.25, 0.5, 0.75) o mediana (c=0.5)
cuantil_discreto <- function(x, n = NULL, c) {
  if (is.null(n)) {
    x <- sort(x)
    n <- rep(1, length(x))
  }
  
  N_total <- sum(n)
  cN <- c * N_total
  E <- floor(cN)
  D <- cN - E
  
  # Expandimos los datos ordenados para buscar posiciones fácilmente
  datos_expandidos <- rep(x, times = n)
  datos_ordenados <- sort(datos_expandidos)
  
  if (D != 0) {
    return(datos_ordenados[E + 1])
  } else {
    return((datos_ordenados[E] + datos_ordenados[E + 1]) / 2)
  }
}

# Cálculo de Cuantiles (discreto) según la regla de la Frecuencia Acumulada (N_i >= c*N)
cuantil_discretoF <- function(x, n = NULL, c) {
  if (is.null(n)) {
    tabla <- table(x)
    x_val <- as.numeric(names(tabla))
    n_val <- as.numeric(tabla)
  } else {
    x_val <- x
    n_val <- n
  }
  
  N_total <- sum(n_val)
  N_acum <- cumsum(n_val)
  posicion <- c * N_total
  
  # Selecciona el primer x_i cuya frecuencia acumulada N_i sea >= c*N
  indice <- which(N_acum >= posicion)[1]
  return(x_val[indice])
}

# Mediana (Caso discreto)
# Es exactamente el valor que divide la población en dos partes iguales (cuantil 0.5)
mediana <- function(x, n = NULL) {
  cuantil_discreto(x, n, c = 0.5)
}


# ==============================================================================
# 3. MEDIDAS DE POSICIÓN (DATOS CONTINUOS / INTERVALOS)
# ==============================================================================

# Fórmula de interpolación lineal para intervalos:
# Q = L_i + ( (c * N - N_{i-1}) / n_i ) * a_i
cuantil_continuo <- function(L, a, n, c) {
  N <- sum(n)
  N_acumuladas <- cumsum(n)
  posicion <- c * N
  indice <- which(N_acumuladas >= posicion)[1]
  
  L_i <- L[indice]
  n_i <- n[indice]
  a_i <- a[indice]
  N_i_menos_1 <- ifelse(indice == 1, 0, N_acumuladas[indice - 1])
  
  return(L_i + ((posicion - N_i_menos_1) / n_i) * a_i)
}

mediana_continua <- function(L, a, n) cuantil_continuo(L, a, n, c = 0.5)
cuartil1_continuo <- function(L, a, n) cuantil_continuo(L, a, n, c = 0.25)
cuartil3_continuo <- function(L, a, n) cuantil_continuo(L, a, n, c = 0.75)

# Moda para intervalos continuos
# OJO: Asume que todos los intervalos tienen la MISMA amplitud (a_i constante).
# Mo = L_i + ( D1 / (D1 + D2) ) * a_i
# (PARCHE: Ahora soporta múltiples modas bimodal/multimodal)
moda_continua <- function(L, a, n) {
  indices <- which(n == max(n))
  modas <- numeric(length(indices))
  
  for (k in seq_along(indices)) {
    indice <- indices[k]
    L_i <- L[indice]
    a_i <- a[indice]
    n_i <- n[indice]
    
    n_i_menos_1 <- ifelse(indice == 1, 0, n[indice - 1])
    n_i_mas_1 <- ifelse(indice == length(n), 0, n[indice + 1])
    
    D1 <- n_i - n_i_menos_1
    D2 <- n_i - n_i_mas_1
    
    modas[k] <- L_i + (D1 / (D1 + D2)) * a_i
  }
  
  return(modas)
}


# ==============================================================================
# 4. MEDIDAS DE DISPERSIÓN
# ==============================================================================

# Rango
rango <- function(x) {
  max(x) - min(x)
}

# Desviación Media (respecto a la media u otro parámetro p)
desviacion_media <- function(x, n = NULL, p = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  if (is.null(p)) p <- media_aritmetica(x, n)
  
  sum(n * abs(x - p)) / sum(n)
}

# Error Cuadrático Medio (MSE) respecto a un parámetro p
error_cuadratico_medio <- function(x, n = NULL, p) {
  if (is.null(n)) n <- rep(1, length(x))
  sum(n * (x - p)^2) / sum(n)
}

# VARIANZA POBLACIONAL (sigma^2). ¡Usa esta para la población total dividiendo entre N!
varianza_poblacional <- function(x, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  mu <- media_aritmetica(x, n)
  sum(n * (x - mu)^2) / sum(n)
}

# Desviación Típica Poblacional (sigma)
desviacion_tipica_poblacional <- function(x, n = NULL) {
  sqrt(varianza_poblacional(x, n))
}

# CUASIVARIANZA MUESTRAL (s^2). ¡Divide entre N-1!
cuasivarianza_muestral <- function(x, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  mu <- media_aritmetica(x, n)
  N_total <- sum(n)
  
  if (N_total <= 1) stop("Se necesita un tamaño de muestra mayor que 1 para la cuasivarianza.")
  sum(n * (x - mu)^2) / (N_total - 1)
}

# Desviación Típica Muestral (s)
desviacion_tipica_muestral <- function(x, n = NULL) {
  sqrt(cuasivarianza_muestral(x, n))
}

# Rango Intercuartílico (ICQ o RIC) para datos exactos (Discreto)
rango_intercuartilico <- function(x, n = NULL) {
  cuantil_discreto(x, n, c = 0.75) - cuantil_discreto(x, n, c = 0.25)
}

# Rango Intercuartílico (ICQ o RIC) para intervalos (Continuo)
rango_intercuartilico_continuo <- function(L, a, n) {
  cuartil3_continuo(L, a, n) - cuartil1_continuo(L, a, n)
}


# ==============================================================================
# 5. MEDIDAS DE COMPARACIÓN
# ==============================================================================

# Variable Estandarizada (Tipificación: Z)
variable_estandarizada <- function(x, mean_val, sd_val) {
  (x - mean_val) / sd_val
}

# Coeficiente de Variación de Pearson (CV)
coeficiente_variacion_pearson <- function(x, n = NULL, en_porcentaje = FALSE) {
  sigma <- desviacion_tipica_poblacional(x, n)
  mu <- media_aritmetica(x, n)
  
  if (mu == 0) stop("La media es 0, el CV no está definido.")
  
  cv <- sigma / abs(mu)
  if(en_porcentaje) return(cv * 100) else return(cv)
}


# ==============================================================================
# 6. MOMENTOS
# ==============================================================================

# Momento de orden r respecto a un punto c
momento_punto <- function(x, n = NULL, r, c) {
  if (is.null(n)) n <- rep(1, length(x))
  sum(n * (x - c)^r) / sum(n)
}

# Momento Ordinario (respecto al origen c=0)
momento_ordinario <- function(x, n = NULL, r) {
  momento_punto(x, n, r, c = 0)
}

# Momento Central (respecto a la media c=mu)
momento_central <- function(x, n = NULL, r) {
  mu <- media_aritmetica(x, n)
  momento_punto(x, n, r, c = mu)
}


# ==============================================================================
# 7. MEDIDAS DE FORMA
# ==============================================================================

# Coeficiente de Asimetría de Pearson (A_P)
asimetria_pearson <- function(x, n = NULL) {
  mu <- media_aritmetica(x, n)
  modas <- moda(x, n)
  sigma <- desviacion_tipica_poblacional(x, n)
  
  if(length(modas) > 1) {
    warning("Múltiples modas detectadas. Usando la primera para la Asimetría de Pearson.")
  }
  
  (mu - modas[1]) / sigma
}

# Coeficiente de Asimetría de Fisher (g1) con interpretación de sesgo
asimetria_fisher <- function(x, n = NULL) {
  mu_3 <- momento_central(x, n, r = 3)
  sigma <- desviacion_tipica_poblacional(x, n)
  
  g1 <- mu_3 / (sigma^3)
  
  if (g1 > 0) {
    cat(sprintf("g1 = %.4f -> Asimétrica a la DERECHA (Sesgo positivo)\n", g1))
  } else if (g1 < 0) {
    cat(sprintf("g1 = %.4f -> Asimétrica a la IZQUIERDA (Sesgo negativo)\n", g1))
  } else {
    cat(sprintf("g1 = %.4f -> SIMÉTRICA\n", g1))
  }
  
  return(g1)
}
# Coeficiente de Curtosis de Fisher (g2)
curtosis_fisher <- function(x, n = NULL) {
  mu_4 <- momento_central(x, n, r = 4)
  sigma <- desviacion_tipica_poblacional(x, n)
  
  (mu_4 / (sigma^4)) - 3
}

# ==============================================================================
# 8. GENERACIÓN DE GRÁFICOS DESCRIPTIVOS
# ==============================================================================

# tipo: "barras", "histograma", "poligono", "escalera", "boxplot"
# frecuencia: "relativa" (f), "absoluta" (n), "acumulada_abs" (N), "acumulada_rel" (F)
# límites inferiores (L), amplitudes (a) y alturas (h)
generar_grafico <- function(x = NULL, n = NULL, L = NULL, a = NULL, 
                            tipo = "barras", frecuencia = "relativa", 
                            titulo = NULL, col = "steelblue") {
  
  # A. CASO CONTINUO (Intervalos L, a, n)
  if (!is.null(L) && !is.null(a) && !is.null(n)) {
    marcas <- L + (a / 2)
    limites <- c(L, L[length(L)] + a[length(a)])
    N_tot <- sum(n)
    
    if (frecuencia == "absoluta") y_vals <- n
    else if (frecuencia == "relativa") y_vals <- n / N_tot
    else if (frecuencia == "acumulada_abs") y_vals <- cumsum(n)
    else if (frecuencia == "acumulada_rel") y_vals <- cumsum(n) / N_tot
    
    if (tipo == "histograma") {
      if (is.null(titulo)) titulo <- paste("Histograma - Frecuencia", frecuencia)
      bp <- barplot(y_vals, space = 0, col = col, main = titulo, 
                    xlab = "Intervalos", ylab = frecuencia)
      axis(1, at = c(0, bp[,1] + (bp[2,1] - bp[1,1])/2), labels = round(limites, 2))
      grid(nx = NA, ny = NULL)
      
    } else if (tipo == "poligono") {
      if (is.null(titulo)) titulo <- paste("Polígono de Frecuencias -", frecuencia)
      plot(marcas, y_vals, type = "b", pch = 19, col = col, lwd = 2,
           main = titulo, xlab = "Marca de clase (x)", ylab = frecuencia)
      grid()
    }
    
    # B. CASO DISCRETO O DATOS BRUTOS
  } else if (!is.null(x)) {
    
    if (is.null(n) && length(x) > 1 && tipo != "boxplot") {
      tab <- tabla_frecuencias(x)
      x_val <- tab$x
      n_val <- tab$n
    } else if (!is.null(n)) {
      x_val <- x
      n_val <- n
    } else {
      x_val <- x
      n_val <- rep(1, length(x))
    }
    
    N_tot <- sum(n_val)
    
    if (frecuencia == "absoluta") y_vals <- n_val
    else if (frecuencia == "relativa") y_vals <- n_val / N_tot
    else if (frecuencia == "acumulada_abs") y_vals <- cumsum(n_val)
    else if (frecuencia == "acumulada_rel") y_vals <- cumsum(n_val) / N_tot
    
    if (tipo == "barras") {
      if (is.null(titulo)) titulo <- paste("Diagrama de Barras - Frecuencia", frecuencia)
      barplot(y_vals, names.arg = x_val, col = col, main = titulo,
              xlab = "Variable (x)", ylab = frecuencia)
      grid(nx = NA, ny = NULL)
      
    } else if (tipo == "escalera" || tipo == "acumulado") {
      if (is.null(titulo)) titulo <- paste("Diagrama Acumulado -", frecuencia)
      plot(x_val, y_vals, type = "s", col = col, lwd = 2, main = titulo,
           xlab = "Variable (x)", ylab = frecuencia)
      points(x_val, y_vals, pch = 19, col = col)
      grid()
      
    } else if (tipo == "boxplot") {
      if (is.null(titulo)) titulo <- "Diagrama de Caja y Bigotes (Boxplot)"
      boxplot(x, col = col, main = titulo, ylab = "Valores")
      grid(nx = NA, ny = NULL)
    }
  }
}
# ==============================================================================
# EJEMPLO RÁPIDO DE USO PARA EL EXAMEN:
# Si el ejercicio te da datos brutos:
# datos <- c(2, 5, 3, 4, 7, 0, 11, 2, 3, 8)
# media_aritmetica(datos)
# varianza_poblacional(datos)
#
# Si el ejercicio te da una tabla con marcas de clase (x) y frecuencias (n):
# x_clase <- c(1.5, 4.5, 7.5, 10.5, 13.5)
# n_frec <- c(40, 30, 10, 5, 5)
# media_aritmetica(x = x_clase, n = n_frec)
# asimetria_fisher(x = x_clase, n = n_frec)
# ==============================================================================