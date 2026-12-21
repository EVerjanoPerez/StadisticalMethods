# ==============================================================================
# ÍNDICE DEL SCRIPT - TEMA 2: ESTADÍSTICA BIDIMENSIONAL Y REGRESIÓN
# ==============================================================================
# 0. FUNCIONES AUXILIARES UNIVARIANTES (Autocontención)
#    - media_aritmetica (\mu_x, \mu_y) [Soporta vectores y data.frames tipo YdadaX]
#    - varianza_poblacional (\sigma_x^2, \sigma_y^2)
#    - mediana_univariante (Me) [Soporta vectores y data.frames]
#    - moda_univariante (Mo) [Soporta vectores y data.frames]
#    - medidas_posicion (Calcula Media, Mediana y Moda juntas)
# 1. UTILIDADES Y TABLAS BIDIMENSIONALES
#    - tabla_frecuencias_bidimensional (Matriz de doble entrada y tabla de pares)
#    - matriz_a_vectores (Convierte matrices de examen a x_vec, y_vec, n_vec)
#    - distribucion_marginal (Calcula la marginal de X o Y limpiando 'Sum')
#    - distribucion_condicionada (Calcula Y|X = x0 o X|Y = y0 limpiando 'Sum' de forma automática)
#    - comprobar_independencia (Analiza independencia, veredicto, celdas que fallan y justificación)
# 2. ESTADÍSTICA BIDIMENSIONAL BÁSICA
#    - centro_de_gravedad (Medias marginales \mu_x, \mu_y)
#    - covarianza (Fórmula exacta dividiendo entre N)
#    - momento_bidimensional_ordinario (m_{r,s})
#    - momento_bidimensional_central (\mu_{r,s})
#    - correlacion_pearson (r)
# 3. REGRESIÓN LINEAL Y BONDAD DE AJUSTE
#    - regresion_Y_sobre_X (Calcula a y b para y = a + bx)
#    - regresion_X_sobre_Y (Calcula a' y b' para x = a' + b'y)
#    - metricas_ajuste (SSE, MSE, Varianza Explicada y R_cuadrado)
#    - graficar_regresion (Dispersión, ambas rectas de regresión y centro de gravedad)
#    - validar_rectas_regresion (Comprueba si dos rectas dadas son teóricamente válidas)
#    - recalcular_sin_punto (Recalcula estadísticas y rectas tras quitar un outlier)
# 4. REGRESIÓN MÚLTIPLE Y NO LINEAL (Transformaciones)
#    - regresion_exponencial (Ajuste y = a * e^(bx))
#    - regresion_hiperbolica (Ajuste y = 1 / (a + bx))
#    - regresion_logaritmica (Ajuste y = a + b * ln(x))
#    - regresion_plano (Ajuste directo z = a + bx + cy pasándole x, y, z)
#    - regresion_parabolica (Ajuste directo y = a + bx + cx^2 pasándole x, y)
#    - regresion_multiple_matricial (Plantilla general A = (M^t M)^-1 M^t Y)
# ==============================================================================

# Nota: Para usar estas funciones con tablas de doble entrada, 
# se asume que has converted los datos en tres vectores: 
# x_vec, y_vec y n_vec (frecuencias conjuntas n_ij) o usas 'matriz_a_vectores()'
# ejemplo de matriz:
# tabla_matriz <- matrix(
#   c( 2,  7, 12, 10,  4,
#      5, 14, 23, 15,  7,
#     12, 31, 23,  8,  3,
#     20, 18,  8,  2,  1),
#   nrow = 4, byrow = TRUE,
#   dimnames = list(X = c(0, 1, 2, 3), Y = c(-2, -1, 0, 1, 2))
# )

#datos <- matriz_a_vectores(tabla_matriz)
#media_X <- media_aritmetica(x = datos$x_vec, n = datos$n_vec)


# ==============================================================================
# 0. FUNCIONES AUXILIARES UNIVARIANTES (Autocontención)
# ==============================================================================

# Media Aritmética Univariante (compatible con números, vectores y data.frames)
media_aritmetica <- function(x, n = NULL) {
  # Si se le pasa directamente el data.frame devuelto por distribucion_condicionada() o distribucion_marginal()
  if (is.data.frame(x)) {
    if ("y" %in% names(x)) x_val <- as.numeric(x$y)
    else if ("x" %in% names(x)) x_val <- as.numeric(x$x)
    else if ("val" %in% names(x)) x_val <- as.numeric(x$val)
    else x_val <- as.numeric(x[[1]])
    
    if ("n_abs" %in% names(x)) n_val <- x$n_abs
    else if ("n" %in% names(x)) n_val <- x$n
    else if ("n_ij" %in% names(x)) n_val <- x$n_ij
    else n_val <- rep(1, length(x_val))
    
    return(sum(x_val * n_val) / sum(n_val))
  }
  
  # Si se le pasan vectores de valores y frecuencias
  if (is.null(n)) n <- rep(1, length(x))
  sum(as.numeric(x) * n) / sum(n)
}

# Varianza Poblacional Univariante (\sigma^2, dividiendo entre N)
varianza_poblacional <- function(x, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  mu <- media_aritmetica(x, n)
  sum(n * (x - mu)^2) / sum(n)
}

# Mediana Univariante (compatible con vectores y data.frames)
mediana_univariante <- function(x, n = NULL) {
  if (is.data.frame(x)) {
    if ("y" %in% names(x)) x_val <- as.numeric(x$y)
    else if ("x" %in% names(x)) x_val <- as.numeric(x$x)
    else if ("val" %in% names(x)) x_val <- as.numeric(x$val)
    else x_val <- as.numeric(x[[1]])
    
    if ("n_abs" %in% names(x)) n_val <- x$n_abs
    else if ("n" %in% names(x)) n_val <- x$n
    else if ("n_ij" %in% names(x)) n_val <- x$n_ij
    else n_val <- rep(1, length(x_val))
  } else {
    x_val <- as.numeric(x)
    if (is.null(n)) n_val <- rep(1, length(x_val)) else n_val <- n
  }
  
  df <- data.frame(val = x_val, n = n_val)
  df <- df[order(df$val), ]
  f_rel <- df$n / sum(df$n)
  F_cum <- cumsum(f_rel)
  
  df$val[which(F_cum >= 0.5)[1]]
}

# Moda Univariante (compatible con vectores y data.frames)
moda_univariante <- function(x, n = NULL) {
  if (is.data.frame(x)) {
    if ("y" %in% names(x)) x_val <- as.numeric(x$y)
    else if ("x" %in% names(x)) x_val <- as.numeric(x$x)
    else if ("val" %in% names(x)) x_val <- as.numeric(x$val)
    else x_val <- as.numeric(x[[1]])
    
    if ("n_abs" %in% names(x)) n_val <- x$n_abs
    else if ("n" %in% names(x)) n_val <- x$n
    else if ("n_ij" %in% names(x)) n_val <- x$n_ij
    else n_val <- rep(1, length(x_val))
  } else {
    x_val <- as.numeric(x)
    if (is.null(n)) n_val <- rep(1, length(x_val)) else n_val <- n
  }
  
  df <- aggregate(n ~ val, data = data.frame(val = x_val, n = n_val), FUN = sum)
  df$val[which.max(df$n)]
}

# Medidas de Posición Juntas (Media, Mediana y Moda)
medidas_posicion <- function(x, n = NULL) {
  c(
    media   = media_aritmetica(x, n),
    mediana = mediana_univariante(x, n),
    moda    = moda_univariante(x, n)
  )
}


# ==============================================================================
# 1. UTILIDADES Y TABLAS BIDIMENSIONALES
# ==============================================================================

# Representación de la Distribución de Frecuencias Bidimensional
# Genera la matriz de doble entrada con totales marginales y la tabla de pares
tabla_frecuencias_bidimensional <- function(x, y, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  
  # A. Matriz de Doble Entrada con Totales Marginales
  x_exp <- rep(x, times = n)
  y_exp <- rep(y, times = n)
  matriz_conti <- table(X = x_exp, Y = y_exp)
  matriz_con_totales <- addmargins(matriz_conti)
  
  # B. Tabla por Pares de Observaciones (x_i, y_j, n_ij, f_ij)
  N_total <- sum(n)
  datos_df <- aggregate(n ~ x + y, FUN = sum)
  colnames(datos_df) <- c("x", "y", "n_ij")
  datos_df$f_ij <- datos_df$n_ij / N_total
  
  cat("=== TABLA DE DOBLE ENTRADA (Matriz de Frecuencias) ===\n")
  print(matriz_con_totales)
  cat("\n=== TABLA DE PARES DE OBSERVACIONES ===\n")
  print(datos_df)
  
  invisible(list(
    matriz = matriz_con_totales,
    pares = datos_df,
    x_vec = datos_df$x,
    y_vec = datos_df$y,
    n_vec = datos_df$n_ij
  ))
}

# Utilidad: Convierte una matriz/tabla de doble entrada dada directamente en vectores x, y, n
matriz_a_vectores <- function(matriz_tabla) {
  df <- as.data.frame(as.table(matriz_tabla))
  colnames(df) <- c("x", "y", "n")
  df$x <- as.numeric(as.character(df$x))
  df$y <- as.numeric(as.character(df$y))
  df$n <- as.numeric(df$n)
  
  # Filtramos combinaciones con frecuencia 0
  df <- df[df$n > 0, ]
  
  list(x_vec = df$x, y_vec = df$y, n_vec = df$n)
}

# Cálculo de Distribuciones Marginales: X o Y
distribucion_marginal <- function(matriz = NULL, x = NULL, y = NULL, n = NULL, variable = "X") {
  if (is.list(matriz) && "matriz" %in% names(matriz)) {
    matriz <- matriz$matriz
  }
  
  if (is.null(matriz)) {
    if (is.null(x) || is.null(y)) stop("Debes proporcionar una matriz o los vectores x e y.")
    if (is.null(n)) n <- rep(1, length(x))
    x_exp <- rep(x, times = n)
    y_exp <- rep(y, times = n)
    matriz <- table(X = x_exp, Y = y_exp)
  }
  
  if ("Sum" %in% rownames(matriz)) matriz <- matriz[rownames(matriz) != "Sum", , drop = FALSE]
  if ("Sum" %in% colnames(matriz)) matriz <- matriz[, colnames(matriz) != "Sum", drop = FALSE]
  
  var_upper <- toupper(variable)
  if (var_upper == "X") {
    n_abs <- rowSums(matriz)
    val_names <- rownames(matriz)
  } else if (var_upper == "Y") {
    n_abs <- colSums(matriz)
    val_names <- colnames(matriz)
  } else {
    stop("La variable debe ser 'X' o 'Y'.")
  }
  
  N_total <- sum(n_abs)
  f_rel <- n_abs / N_total
  
  res <- data.frame(
    val = as.numeric(val_names),
    n_abs = as.numeric(n_abs),
    f_rel = as.numeric(f_rel),
    F_cum = cumsum(as.numeric(f_rel))
  )
  if (var_upper == "X") colnames(res)[1] <- "x" else colnames(res)[1] <- "y"
  
  cat(sprintf("=== DISTRIBUCIÓN MARGINAL DE %s (Total N = %g) ===\n", var_upper, N_total))
  print(res)
  
  invisible(res)
}

# Cálculo de Distribuciones Condicionadas: Y|X = x0  o  X|Y = y0
# 'matriz': Tabla de contingencia/doble entrada (opcional)
# 'x', 'y', 'n': Vectores de datos (opcional si no se da matriz)
# 'variable': "Y|X" (para Y dado X) o "X|Y" (para X dado Y)
# 'valor_condicion': El valor específico fijado (ej. 2 o -1)
distribucion_condicionada <- function(matriz = NULL, x = NULL, y = NULL, n = NULL, 
                                      variable = "Y|X", valor_condicion) {
  
  # A. Si se le pasa el objeto devuelto por tabla_frecuencias_bidimensional()
  if (is.list(matriz) && "matriz" %in% names(matriz)) {
    matriz <- matriz$matriz
  }
  
  # B. Si no se da matriz pero sí los vectores x e y
  if (is.null(matriz)) {
    if (is.null(x) || is.null(y)) stop("Debes proporcionar una matriz o los vectores x e y.")
    if (is.null(n)) n <- rep(1, length(x))
    x_exp <- rep(x, times = n)
    y_exp <- rep(y, times = n)
    matriz <- table(X = x_exp, Y = y_exp)
  }
  
  # C. Elimina 'Sum' si la matriz proviene de addmargins()
  if ("Sum" %in% rownames(matriz)) {
    matriz <- matriz[rownames(matriz) != "Sum", , drop = FALSE]
  }
  if ("Sum" %in% colnames(matriz)) {
    matriz <- matriz[, colnames(matriz) != "Sum", drop = FALSE]
  }
  
  val_str <- as.character(valor_condicion)
  
  # 2. Caso Y | X = x0 (Condicionada en la fila)
  if (variable == "Y|X") {
    if (!val_str %in% rownames(matriz)) stop("El valor especificado para X no existe en los datos.")
    
    n_abs <- matriz[val_str, ]
    N_cond <- sum(n_abs)
    f_rel <- n_abs / N_cond
    
    res <- data.frame(
      y = names(n_abs),
      n_abs = as.numeric(n_abs),
      f_rel = as.numeric(f_rel)
    )
    
    cat(sprintf("=== DISTRIBUCIÓN DE Y | X = %s (Total N = %g) ===\n", val_str, N_cond))
    print(res)
    
    # 3. Caso X | Y = y0 (Condicionada en la columna)
  } else if (variable == "X|Y") {
    if (!val_str %in% colnames(matriz)) stop("El valor especificado para Y no existe en los datos.")
    
    n_abs <- matriz[, val_str]
    N_cond <- sum(n_abs)
    f_rel <- n_abs / N_cond
    
    res <- data.frame(
      x = names(n_abs),
      n_abs = as.numeric(n_abs),
      f_rel = as.numeric(f_rel)
    )
    
    cat(sprintf("=== DISTRIBUCIÓN DE X | Y = %s (Total N = %g) ===\n", val_str, N_cond))
    print(res)
    
  } else {
    stop("El parámetro 'variable' debe ser 'Y|X' o 'X|Y'.")
  }
  
  invisible(res)
}

# Comprueba la independencia estadística entre X e Y
# 'matriz': Objeto de tabla/matriz de contingencia o lista devuelta por tabla_frecuencias_bidimensional()
# 'x', 'y', 'n': Vectores opcionales si no se proporciona matriz
# 'tol': Tolerancia para comparaciones numéricas de redondeo (por defecto 1e-5)
comprobar_independencia <- function(matriz = NULL, x = NULL, y = NULL, n = NULL, tol = 1e-5) {
  
  # A. Si se le pasa la lista devuelta por tabla_frecuencias_bidimensional()
  if (is.list(matriz) && "matriz" %in% names(matriz)) {
    matriz <- matriz$matriz
  }
  
  # B. Si no se da matriz pero sí los vectores x e y
  if (is.null(matriz)) {
    if (is.null(x) || is.null(y)) stop("Debes proporcionar una matriz o los vectores x e y.")
    if (is.null(n)) n <- rep(1, length(x))
    x_exp <- rep(x, times = n)
    y_exp <- rep(y, times = n)
    matriz <- table(X = x_exp, Y = y_exp)
  }
  
  # C. Eliminar fila/columna 'Sum' si proviene de addmargins()
  if ("Sum" %in% rownames(matriz)) {
    matriz <- matriz[rownames(matriz) != "Sum", , drop = FALSE]
  }
  if ("Sum" %in% colnames(matriz)) {
    matriz <- matriz[, colnames(matriz) != "Sum", drop = FALSE]
  }
  
  # D. Cálculo de frecuencias marginales y esperadas e_ij = (n_i. * n_.j) / N
  N_total <- sum(matriz)
  totales_filas <- rowSums(matriz)
  totales_cols <- colSums(matriz)
  
  matriz_esperada <- outer(totales_filas, totales_cols) / N_total
  
  # E. Comprobación de la condición n_ij == e_ij
  diferencias <- abs(matriz - matriz_esperada) > tol
  son_independientes <- !any(diferencias)
  
  cat("======================================================================\n")
  cat("             ANÁLISIS DE INDEPENDENCIA ESTADÍSTICA (X, Y)             \n")
  cat("======================================================================\n\n")
  
  # 1. VEREDICTO
  if (son_independientes) {
    cat("VEREDICTO: LAS VARIABLES X e Y SON INDEPENDIENTES.\n\n")
  } else {
    cat("VEREDICTO: LAS VARIABLES X e Y NO SON INDEPENDIENTES.\n\n")
  }
  
  # 2. JUSTIFICACIÓN TEÓRICA
  cat("JUSTIFICACIÓN TEÓRICA:\n")
  cat("  Dos variables son independientes si y solo si para TODAS las celdas (i,j)\n")
  cat("  la frecuencia observada n_ij es igual a la frecuencia esperada bajo independencia:\n")
  cat("  e_ij = (n_i. * n_.j) / N.\n")
  cat("  (O equivalentemente, todas las distribuciones condicionadas f(Y|X=x_i)\n")
  cat("  coinciden con la distribución marginal f(Y)).\n\n")
  
  # 3. DETALLE DE CASOS DONDE FALLA O COINCIDE
  if (son_independientes) {
    cat("ANÁLISIS DE CELDAS:\n")
    cat("  Se cumple n_ij = e_ij en TODAS las celdas de la tabla de contingencia.\n\n")
    fallos <- NULL
  } else {
    fallos <- data.frame(
      X = character(),
      Y = character(),
      Observada_nij = numeric(),
      Esperada_eij = numeric(),
      Diferencia = numeric(),
      stringsAsFactors = FALSE
    )
    
    filas <- rownames(matriz)
    columnas <- colnames(matriz)
    
    for (i in seq_along(filas)) {
      for (j in seq_along(columnas)) {
        obs <- matriz[i, j]
        esp <- matriz_esperada[i, j]
        if (abs(obs - esp) > tol) {
          fallos <- rbind(fallos, data.frame(
            X = filas[i],
            Y = columnas[j],
            Observada_nij = obs,
            Esperada_eij = round(esp, 4),
            Diferencia = round(obs - esp, 4),
            stringsAsFactors = FALSE
          ))
        }
      }
    }
    
    cat(sprintf("DÓNDE FALLA (Total de %d celda(s) con discrepancia):\n\n", nrow(fallos)))
    print(fallos, row.names = FALSE)
    cat("\n")
  }
  
  invisible(list(
    independientes = son_independientes,
    observada = matriz,
    esperada = matriz_esperada,
    fallos = fallos
  ))
}


# ==============================================================================
# 2. ESTADÍSTICA BIDIMENSIONAL BÁSICA
# ==============================================================================

# Centro de gravedad (Medias marginales de X e Y)
centro_de_gravedad <- function(x, y, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  N_total <- sum(n)
  
  media_x <- sum(x * n) / N_total
  media_y <- sum(y * n) / N_total
  
  c(media_x = media_x, media_y = media_y)
}

# Covarianza (poblacional, dividiendo entre N)
covarianza <- function(x, y, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  N_total <- sum(n)
  
  cg <- centro_de_gravedad(x, y, n)
  media_x <- cg["media_x"]
  media_y <- cg["media_y"]
  
  # sum( n_ij * (x_i - mean_x) * (y_j - mean_y) ) / N
  sum(n * (x - media_x) * (y - media_y)) / N_total
}

# Momento Ordinario bidimensional m_{r,s}
momento_bidimensional_ordinario <- function(x, y, n = NULL, r, s) {
  if (is.null(n)) n <- rep(1, length(x))
  N_total <- sum(n)
  
  sum(n * (x^r) * (y^s)) / N_total
}

# Momento Central bidimensional mu_{r,s}
momento_bidimensional_central <- function(x, y, n = NULL, r, s) {
  if (is.null(n)) n <- rep(1, length(x))
  N_total <- sum(n)
  
  cg <- centro_de_gravedad(x, y, n)
  media_x <- cg["media_x"]
  media_y <- cg["media_y"]
  
  sum(n * ((x - media_x)^r) * ((y - media_y)^s)) / N_total
}

# Coeficiente de Correlación Lineal de Pearson (r)
correlacion_pearson <- function(x, y, n = NULL) {
  cov_xy <- covarianza(x, y, n)
  
  sd_x <- sqrt(varianza_poblacional(x, n))
  sd_y <- sqrt(varianza_poblacional(y, n))
  
  if (sd_x == 0 || sd_y == 0) stop("Desviación típica cero, correlación no definida.")
  
  cov_xy / (sd_x * sd_y)
}


# ==============================================================================
# 3. REGRESIÓN LINEAL Y BONDAD DE AJUSTE
# ==============================================================================

# Regresión de Y sobre X (Recta Y/X): y = a + bx
# Devuelve la pendiente (b) y la ordenada en el origen (a)
regresion_Y_sobre_X <- function(x, y, n = NULL) {
  cov_xy <- covarianza(x, y, n)
  var_x <- varianza_poblacional(x, n)
  
  cg <- centro_de_gravedad(x, y, n)
  
  # as.numeric() evita la herencia del nombre "media_y" en el objeto resultante
  b <- as.numeric(cov_xy / var_x)
  a <- as.numeric(cg["media_y"] - b * cg["media_x"])
  
  c(a = a, b = b)
}

# Regresión de X sobre Y (Recta X/Y): x = a' + b'y
# Ojo: x es la variable dependiente aquí. Devuelve a' y b'
regresion_X_sobre_Y <- function(x, y, n = NULL) {
  cov_xy <- covarianza(x, y, n)
  var_y <- varianza_poblacional(y, n)
  
  cg <- centro_de_gravedad(x, y, n)
  
  # as.numeric() evita herencias de nombres
  b_prima <- as.numeric(cov_xy / var_y)
  a_prima <- as.numeric(cg["media_x"] - b_prima * cg["media_y"])
  
  c(a_prima = a_prima, b_prima = b_prima)
}

# Bondad de ajuste general (SSE, MSE, R^2, Varianza Explicada)
# Recibe los valores reales 'y', los predichos 'y_est' y las frecuencias
metricas_ajuste <- function(y, y_est, n = NULL) {
  if (is.null(n)) n <- rep(1, length(y))
  N_total <- sum(n)
  
  errores <- y - y_est
  
  # Sum of Squared Errors (SSE) / Suma de Errores al Cuadrado
  SSE <- as.numeric(sum(n * errores^2))
  
  # Mean Squared Error (MSE) / Error Cuadrático Medio / Varianza Residual
  MSE <- as.numeric(SSE / N_total)
  
  var_y <- as.numeric(varianza_poblacional(y, n))
  
  # Coeficiente de Determinación R^2
  # Ojo: la diapositiva permite R^2 negativo si el ajuste es peor que la media
  R_cuadrado <- as.numeric(1 - (MSE / var_y))
  
  # Varianza Explicada
  var_explicada <- as.numeric(R_cuadrado * var_y)
  
  c(SSE = SSE, MSE = MSE, R_cuadrado = R_cuadrado, Var_Explicada = var_explicada)
}

# Dibuja el Diagrama de Dispersión, ambas Rectas de Regresión y el Centro de Gravedad
graficar_regresion <- function(x, y, n = NULL, titulo = "Diagrama de Dispersión y Regresión") {
  if (is.null(n)) n <- rep(1, length(x))
  
  # 1. Obtención de parámetros y centro de gravedad
  recta_YX <- regresion_Y_sobre_X(x, y, n)
  recta_XY <- regresion_X_sobre_Y(x, y, n)
  cg <- centro_de_gravedad(x, y, n)
  
  # 2. Diagrama de dispersión (puntos proporcionales a la frecuencia)
  plot(x, y, main = titulo,
       xlab = "Variable X", ylab = "Variable Y",
       pch = 19, col = "royalblue", cex = sqrt(n),
       las = 1)
  
  # 3. Recta Y sobre X: y = a + bx
  abline(a = recta_YX["a"], b = recta_YX["b"], col = "red", lwd = 2)
  
  # 4. Recta X sobre Y: x = a' + b'y  =>  y = (x - a') / b'
  abline(a = -recta_XY["a_prima"] / recta_XY["b_prima"],
         b = 1 / recta_XY["b_prima"], col = "darkgreen", lwd = 2, lty = 2)
  
  # 5. Centro de gravedad (media_x, media_y)
  points(cg["media_x"], cg["media_y"], col = "black", pch = 4, cex = 2, lwd = 3)
  
  # 6. Leyenda informativa
  legend("topleft", 
         legend = c(
           sprintf("Y/X: y = %.2f + %.2fx", recta_YX["a"], recta_YX["b"]),
           sprintf("X/Y: x = %.2f + %.2fy", recta_XY["a_prima"], recta_XY["b_prima"]),
           sprintf("Centro Gravedad (%.2f, %.2f)", cg["media_x"], cg["media_y"])
         ),
         col = c("red", "darkgreen", "black"), 
         lty = c(1, 2, NA), 
         pch = c(NA, NA, 4), 
         lwd = c(2, 2, 3), 
         bg = "white", 
         cex = 0.6,
         y.intersp = 0.8)
}

# Valida si dos pendientes b (Y/X) y b' (X/Y) son teóricamente posibles
validar_rectas_regresion <- function(b, b_prima) {
  r_cuadrado <- b * b_prima
  
  cat("======================================================================\n")
  cat("          VALIDACIÓN TEÓRICA DE RECTAS DE REGRESIÓN                   \n")
  cat("======================================================================\n\n")
  
  es_valido <- TRUE
  
  # Condición 1: Signos de las pendientes
  if (sign(b) != sign(b_prima)) {
    cat(sprintf("❌ FALLO 1: Pendientes con signos opuestos (b = %.2f, b' = %.2f).\n", b, b_prima))
    cat("   Ambas pendientes deben tener el mismo signo que Cov(X,Y).\n\n")
    es_valido <- FALSE
  }
  
  # Condición 2: Coeficiente R^2 dentro de [0, 1]
  if (r_cuadrado < 0 || r_cuadrado > 1) {
    cat(sprintf("❌ FALLO 2: R^2 = b * b' = %.2f está fuera del intervalo [0, 1].\n\n", r_cuadrado))
    es_valido <- FALSE
  }
  
  if (es_valido) {
    cat("VEREDICTO: LAS RECTAS SON TEÓRICAMENTE VÁLIDAS.\n")
    cat("r =", sqrt(r_cuadrado) * sign(b), "\n")
  } else {
    cat("VEREDICTO: RESPUESTA NO VÁLIDA.\n")
  }
  
  invisible(es_valido)
}

# Recalcula estadísticas marginales, covarianza y rectas tras eliminar un punto outlier
recalcular_sin_punto <- function(N, media_x, media_y, var_x, var_y, cov_xy, x_out, y_out) {
  sum_x  <- N * media_x
  sum_y  <- N * media_y
  sum_x2 <- N * (var_x + media_x^2)
  sum_y2 <- N * (var_y + media_y^2)
  sum_xy <- N * (cov_xy + media_x * media_y)
  
  N_new <- N - 1
  sum_x_new  <- sum_x - x_out
  sum_y_new  <- sum_y - y_out
  sum_x2_new <- sum_x2 - x_out^2
  sum_y2_new <- sum_y2 - y_out^2
  sum_xy_new <- sum_xy - (x_out * y_out)
  
  mx_new  <- sum_x_new / N_new
  my_new  <- sum_y_new / N_new
  vx_new  <- (sum_x2_new / N_new) - mx_new^2
  vy_new  <- (sum_y2_new / N_new) - my_new^2
  cov_new <- (sum_xy_new / N_new) - (mx_new * my_new)
  
  b_YX <- cov_new / vx_new
  a_YX <- my_new - b_YX * mx_new
  
  b_XY <- cov_new / vy_new
  a_XY <- mx_new - b_XY * my_new
  
  cat("=== NUEVAS ESTADÍSTICAS TRAS ELIMINAR EL PUNTO ===\n")
  cat(sprintf("N nuevo: %d\n", N_new))
  cat(sprintf("Medias : x_bar = %.4f, y_bar = %.4f\n", mx_new, my_new))
  cat(sprintf("Var    : Var(X) = %.4f, Var(Y) = %.4f\n", vx_new, vy_new))
  cat(sprintf("Cov    : Cov(X,Y) = %.4f\n\n", cov_new))
  cat(sprintf("Nueva Recta Y/X: y = %.4f + %.4fx\n", a_YX, b_YX))
  cat(sprintf("Nueva Recta X/Y: x = %.4f + %.4fy\n", a_XY, b_XY))
  
  invisible(list(
    N = N_new, media_x = mx_new, media_y = my_new,
    var_x = vx_new, var_y = vy_new, cov_xy = cov_new,
    recta_YX = c(a = a_YX, b = b_YX),
    recta_XY = c(a_prima = a_XY, b_prima = b_XY)
  ))
}


# ==============================================================================
# 4. REGRESIÓN MÚLTIPLE Y NO LINEAL (Transformaciones)
# ==============================================================================

# Ajuste Exponencial: y = a * e^(bx)
# Transforma a ln(y) = ln(a) + bx -> Y = A + bx
regresion_exponencial <- function(x, y, n = NULL) {
  if(any(y <= 0)) stop("Los valores de Y deben ser > 0 para el ajuste exponencial.")
  
  Y_transf <- log(y)
  
  # Calculamos la regresión lineal sobre los datos transformados
  params_lin <- regresion_Y_sobre_X(x, Y_transf, n)
  
  # Deshacemos la transformación para 'a' (A = ln(a) -> a = e^A)
  a_exp <- exp(params_lin["a"])
  b_exp <- params_lin["b"]
  
  # Para calcular las métricas correctas, predecimos sobre la escala original y
  y_est_original <- a_exp * exp(b_exp * x)
  metricas <- metricas_ajuste(y, y_est_original, n)
  
  list(a = as.numeric(a_exp), b = as.numeric(b_exp), metricas = metricas)
}

# Ajuste Hiperbólico: y = 1 / (a + bx)
# Transforma a 1/y = a + bx -> Y = a + bx
regresion_hiperbolica <- function(x, y, n = NULL) {
  if(any(y == 0)) stop("Los valores de Y no pueden ser 0 para el ajuste hiperbólico.")
  
  Y_transf <- 1 / y
  
  # Calculamos la regresión lineal sobre los datos transformados
  params_lin <- regresion_Y_sobre_X(x, Y_transf, n)
  
  a_hip <- params_lin["a"]
  b_hip <- params_lin["b"]
  
  # Para calcular las métricas correctas, predecimos sobre la escala original y
  y_est_original <- 1 / (a_hip + b_hip * x)
  metricas <- metricas_ajuste(y, y_est_original, n)
  
  list(a = as.numeric(a_hip), b = as.numeric(b_hip), metricas = metricas)
}

# Ajuste Logarítmico: y = a + b * ln(x)
# Transforma X_transf = ln(x) -> y = a + b * X_transf
regresion_logaritmica <- function(x, y, n = NULL) {
  if (any(x <= 0)) stop("Los valores de X deben ser > 0 para el ajuste logarítmico.")
  
  X_transf <- log(x)
  params_lin <- regresion_Y_sobre_X(X_transf, y, n)
  
  a_log <- params_lin["a"]
  b_log <- params_lin["b"]
  
  y_est <- a_log + b_log * log(x)
  metricas <- metricas_ajuste(y, y_est, n)
  
  list(a = as.numeric(a_log), b = as.numeric(b_log), metricas = metricas)
}

# Regresión Múltiple Genérica en formato matricial: A = (M^t M)^-1 M^t Y
# Útil para regresión múltiple lineal o regresión parabólica (y = a + bx + cx^2)
# 'M' debe ser la matriz de diseño (la primera columna deben ser todo 1s para el término independiente 'a')
regresion_multiple_matricial <- function(M_matriz, Y_vector) {
  # M^t * M
  Mt_M <- t(M_matriz) %*% M_matriz
  
  # M^t * Y
  Mt_Y <- t(M_matriz) %*% as.matrix(Y_vector)
  
  # Resolvemos A = (Mt_M)^-1 * Mt_Y mediante solve()
  A_coeficientes <- solve(Mt_M, Mt_Y)
  
  # Valores predichos
  Y_est <- M_matriz %*% A_coeficientes
  
  # Métricas de ajuste (SSE, MSE, R^2, Var_Explicada)
  metricas <- metricas_ajuste(Y_vector, Y_est, n = rep(1, length(Y_vector)))
  
  list(coeficientes = A_coeficientes, metricas = metricas)
}

# Regresión de Plano (z = a + bx + cy)
# Construye automáticamente la matriz de diseño M y calcula todas las métricas
regresion_plano <- function(x, y, z) {
  M <- cbind(1, x, y)
  res <- regresion_multiple_matricial(M, z)
  
  a <- as.numeric(res$coeficientes[1])
  b <- as.numeric(res$coeficientes[2])
  c <- as.numeric(res$coeficientes[3])
  
  cat("======================================================================\n")
  cat("               REGRESIÓN DE PLANO: z = a + bx + cy                    \n")
  cat("======================================================================\n\n")
  cat(sprintf("Ecuación ajustada                 : z = %.4f + (%.4f)*x + (%.4f)*y\n", a, b, c))
  cat(sprintf("Suma Errores Cuadrado (SSE)       : %.4f\n", res$metricas["SSE"]))
  cat(sprintf("Varianza Residual / MSE           : %.4f\n", res$metricas["MSE"]))
  cat(sprintf("Coeficiente Determinación (R^2)   : %.4f (%.2f%%)\n\n", 
              res$metricas["R_cuadrado"], res$metricas["R_cuadrado"] * 100))
  
  invisible(list(a = a, b = b, c = c, metricas = res$metricas))
}

# Regresión Parabólica / Cuadrática (y = a + bx + cx^2)
# Construye automáticamente la matriz de diseño M y calcula todas las métricas
regresion_parabolica <- function(x, y) {
  M <- cbind(1, x, x^2)
  res <- regresion_multiple_matricial(M, y)
  
  a <- as.numeric(res$coeficientes[1])
  b <- as.numeric(res$coeficientes[2])
  c <- as.numeric(res$coeficientes[3])
  
  cat("======================================================================\n")
  cat("          REGRESIÓN PARABÓLICA: y = a + bx + cx^2                     \n")
  cat("======================================================================\n\n")
  cat(sprintf("Ecuación ajustada                 : y = %.4f + (%.4f)*x + (%.4f)*x^2\n", a, b, c))
  cat(sprintf("Suma Errores Cuadrado (SSE)       : %.4f\n", res$metricas["SSE"]))
  cat(sprintf("Varianza Residual / MSE           : %.4f\n", res$metricas["MSE"]))
  cat(sprintf("Coeficiente Determinación (R^2)   : %.4f (%.2f%%)\n\n", 
              res$metricas["R_cuadrado"], res$metricas["R_cuadrado"] * 100))
  
  invisible(list(a = a, b = b, c = c, metricas = res$metricas))
}


# ==============================================================================
# EJEMPLO RÁPIDO DE USO: AJUSTE DE LA DIAPOSITIVA DEL TEMA 2
# xi = c(0, 1, 2, 3, 6)
# yi = c(7, 5, 4, 3.5, 3)
#
# Lineal: regresion_Y_sobre_X(xi, yi)
# Exponencial: regresion_exponencial(xi, yi)
# Hiperbólico: regresion_hiperbolica(xi, yi)
# Logarítmico: regresion_logaritmica(xi, yi)
# ==============================================================================

# ==============================================================================
# ¿Cómo usar las funciones de Regresión Múltiple, Parabólica y Planos?
#
# Para un plano z = a + bx + cy directamente pasándole vectores:
#   xi <- c(0, 1, 0, 1, 0, 1, 1, 2)
#   yi <- c(3, 2, 2, 0, 1, 0, 1, 1)
#   zi <- c(2, 3, 4, 5, 7, 4, 5, 0)
#   resultado_plano <- regresion_plano(x = xi, y = yi, z = zi)
#
# Para una parábola y = a + bx + cx^2 directamente pasándole vectores:
#   xi <- c(0, 1, 0, -1, 0, 1, 1, 2)
#   yi <- c(0, 1, 1, 1, 3, 2, 2, 0)
#   resultado_parabola <- regresion_parabolica(x = xi, y = yi)
# ==============================================================================