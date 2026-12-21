# ==============================================================================
# ÍNDICE DEL SCRIPT - TEMA 3 (SERIES TEMPORALES Y NÚMEROS ÍNDICE)
# ==============================================================================
# 10. MEDIAS MÓVILES (TENDENCIA-CICLO)
#     - media_movil (Detecta si es par o impar y ajusta automáticamente)
# 11. DESCOMPOSICIÓN MULTIPLICATIVA (X = T * E * C * A)
#     - indices_estacionales (Brutos y Normalizados)
#     - desestacionalizar_serie
#     - componente_aleatorio
# 12. TENDENCIA PURA Y PREDICCIÓN
#     - tendencia_verdadera_regresion (Ajuste lineal sobre serie desestacionalizada)
# 13. AUTOCORRELACIÓN Y CICLOS
#     - autocorrelacion (r para un desfase n)
# 14. NÚMEROS ÍNDICE Y DEFLACTACIÓN
#     - indice_simple
#     - deflactar_valor (Valor real a partir del valor nominal y el IPC)
# ==============================================================================

# ==============================================================================
# 10. MEDIAS MÓVILES (TENDENCIA-CICLO)
# ==============================================================================

# Calcula la media móvil de orden k. 
# Si k es par, aplica automáticamente pesos de 0.5 en los extremos y 1 en el centro,
# dividiendo por k. Si k es impar, aplica pesos de 1 dividiendo por k.
media_movil <- function(x, k) {
  if (k %% 2 == 0) {
    # Orden PAR: [0.5, 1, 1, ..., 1, 0.5] / k
    pesos <- c(0.5, rep(1, k - 1), 0.5) / k
  } else {
    # Orden IMPAR: [1, 1, ..., 1] / k
    pesos <- rep(1, k) / k
  }
  
  # Usamos stats::filter como indican los apuntes
  resultado <- stats::filter(x, pesos)
  return(as.numeric(resultado))
}

# ==============================================================================
# 11. DESCOMPOSICIÓN MULTIPLICATIVA (X = T * E * C * A)
# ==============================================================================

# Calcula los Índices Estacionales (E)
# x: serie original
# tc: tendencia-ciclo calculada (generalmente con media_movil)
# periodos: número de estaciones/periodos (ej: 4 para trimestral, 12 para mensual)
indices_estacionales <- function(x, tc, periodos) {
  # 1. Eliminar Tendencia-Ciclo: E * A = X / (T * C)
  ea <- x / tc
  
  # 2. Convertir a matriz (por filas) para promediar las columnas (estaciones)
  matriz_ea <- matrix(ea, ncol = periodos, byrow = TRUE)
  
  # 3. Índices Brutos (medias por columna ignorando NAs)
  indices_brutos <- colMeans(matriz_ea, na.rm = TRUE)
  
  # 4. Índices Normalizados (Corregidos)
  # La media de los índices debe ser 1 (o 100%)
  indices_normalizados <- indices_brutos / mean(indices_brutos)
  
  list(
    E_A = ea,
    Brutos_porcentaje = indices_brutos * 100,
    Normalizados_porcentaje = indices_normalizados * 100,
    vector_estacional = rep(indices_normalizados, length.out = length(x))
  )
}

# Desestacionalizar la serie (X / E)
desestacionalizar_serie <- function(x, vector_estacional) {
  x / vector_estacional
}

# Aislar el Componente Aleatorio (A)
componente_aleatorio <- function(ea, vector_estacional) {
  # A = (E * A) / E
  ea / vector_estacional
}

# ==============================================================================
# 12. TENDENCIA PURA Y PREDICCIÓN
# ==============================================================================

# Calcula la tendencia verdadera ajustando una recta de regresión a la serie desestacionalizada
tendencia_verdadera_regresion <- function(serie_desestacionalizada) {
  # Asignar variable de tiempo t = 1, 2, ..., n
  t <- seq_along(serie_desestacionalizada)
  
  # Ajuste lineal X/E = a + b*t (Asumimos que regresion_Y_sobre_X ya está cargada del Tema 2)
  # Aquí 'y' es la serie desestacionalizada y 'x' es el tiempo 't'
  modelo <- regresion_Y_sobre_X(x = t, y = serie_desestacionalizada)
  
  a <- modelo["a"]
  b <- modelo["b"]
  
  # Predicción de la tendencia para todos los periodos
  tendencia_predicha <- a + b * t
  
  list(
    a = a,
    b = b,
    ecuacion = paste0("X = ", round(a, 4), " + ", round(b, 4), " * t"),
    tendencia_predicha = tendencia_predicha
  )
}

# ==============================================================================
# 13. AUTOCORRELACIÓN Y CICLOS
# ==============================================================================

# Autocorrelación para un desfase (lag) 'n'
# Si r está cerca de 1, hay un ciclo de periodo n.
autocorrelacion <- function(x, n) {
  # Quitamos los últimos 'n' datos para la primera serie
  x1 <- head(x, -n)
  # Quitamos los primeros 'n' datos para la segunda serie (desplazada)
  x2 <- tail(x, -n)
  
  # Usamos la correlación de Pearson del Tema 2
  correlacion_pearson(x1, x2)
}

# ==============================================================================
# 14. NÚMEROS ÍNDICE Y DEFLACTACIÓN
# ==============================================================================

# Índice Simple
# Devuelve el porcentaje de variación respecto al año base (en tanto por uno)
indice_simple <- function(valor_actual, valor_base) {
  valor_actual / valor_base
}

# Deflactar (Convertir Valor Nominal a Valor Real)
# OJO: ipc_base debe estar en TANTO POR UNO (ej. si es 135%, pon 1.35)
deflactar_valor <- function(valor_nominal, ipc_base_tanto_por_uno) {
  valor_nominal / ipc_base_tanto_por_uno
}

# ==============================================================================
# EJEMPLO RÁPIDO DE USO: EMPRESA MUJA (Apuntes)
# x_muja <- c(178.2, 153.2, 185.9, 163.6, 196.3, 156.9, 197.9, 166.4, 
#             197.3, 159.7, 202.6, 175.6, 209.5, 169.5, 202.4, 179.8, 
#             200.0, 168.6, 216.1, 178.5)
# 
# # 1. Media móvil par (k=4)
# TC <- media_movil(x_muja, k = 4)
# 
# # 2. Descomposición (4 trimestres)
# descomp <- indices_estacionales(x_muja, TC, periodos = 4)
# E_norm <- descomp$Normalizados_porcentaje
# 
# # 3. Desestacionalizar
# X_desest <- desestacionalizar_serie(x_muja, descomp$vector_estacional)
# 
# # 4. Tendencia Pura Lineal
# T_pura <- tendencia_verdadera_regresion(X_desest)
# ==============================================================================