# ==============================================================================
# EVALUADOR DEL MEJOR MODELO DE AJUSTE (TEMA 2)
# Compara Lineal, Exponencial, Hiperbólico y Potencial basado en R^2 original
# Incluye módulo de predicción interpolada/extrapolada
# ==============================================================================

evaluar_mejor_ajuste <- function(x, y) {
  
  # Validaciones previas para evitar errores matemáticos en las transformaciones
  if (any(x <= 0) || any(y <= 0)) {
    warning("Los modelos potencial y exponencial requieren que todos los datos X e Y sean estrictamente positivos.")
  }
  
  n <- length(x)
  media_y <- mean(y)
  sst <- sum((y - media_y)^2) # Suma total de cuadrados (sin dividir para evitar cuasivarianza)
  
  resultados <- data.frame(
    Modelo = character(),
    Ecuacion = character(),
    SSE = numeric(),
    R2 = numeric(),
    stringsAsFactors = FALSE
  )
  
  # --------------------------------------------------------------------------
  # 1. MODELO LINEAL: y = a + b*x
  # --------------------------------------------------------------------------
  mod_lin <- lm(y ~ x)
  a_lin <- coef(mod_lin)[1]
  b_lin <- coef(mod_lin)[2]
  y_pred_lin <- a_lin + b_lin * x
  sse_lin <- sum((y - y_pred_lin)^2)
  r2_lin <- 1 - (sse_lin / sst)
  
  resultados <- rbind(resultados, data.frame(
    Modelo = "Lineal",
    Ecuacion = sprintf("y = %.4f + %.4f * x", a_lin, b_lin),
    SSE = sse_lin,
    R2 = r2_lin
  ))
  
  # --------------------------------------------------------------------------
  # 2. MODELO EXPONENCIAL: y = a * exp(b*x)  -> ln(y) = ln(a) + b*x
  # --------------------------------------------------------------------------
  mod_exp <- lm(log(y) ~ x)
  a_exp <- exp(coef(mod_exp)[1]) # Deshacer el logaritmo para obtener 'a' original
  b_exp <- coef(mod_exp)[2]
  y_pred_exp <- a_exp * exp(b_exp * x)
  sse_exp <- sum((y - y_pred_exp)^2)
  r2_exp <- 1 - (sse_exp / sst)
  
  resultados <- rbind(resultados, data.frame(
    Modelo = "Exponencial",
    Ecuacion = sprintf("y = %.4f * exp(%.4f * x)", a_exp, b_exp),
    SSE = sse_exp,
    R2 = r2_exp
  ))
  
  # --------------------------------------------------------------------------
  # 3. MODELO HIPERBÓLICO: y = 1 / (a + b*x) -> 1/y = a + b*x
  # --------------------------------------------------------------------------
  mod_hip <- lm((1/y) ~ x)
  a_hip <- coef(mod_hip)[1]
  b_hip <- coef(mod_hip)[2]
  y_pred_hip <- 1 / (a_hip + b_hip * x)
  sse_hip <- sum((y - y_pred_hip)^2)
  r2_hip <- 1 - (sse_hip / sst)
  
  resultados <- rbind(resultados, data.frame(
    Modelo = "Hiperbolico",
    Ecuacion = sprintf("y = 1 / (%.4f + %.4f * x)", a_hip, b_hip),
    SSE = sse_hip,
    R2 = r2_hip
  ))
  
  # --------------------------------------------------------------------------
  # 4. MODELO POTENCIAL: y = a * x^b -> ln(y) = ln(a) + b*ln(x)
  # --------------------------------------------------------------------------
  mod_pot <- lm(log(y) ~ log(x))
  a_pot <- exp(coef(mod_pot)[1])
  b_pot <- coef(mod_pot)[2]
  y_pred_pot <- a_pot * (x^b_pot)
  sse_pot <- sum((y - y_pred_pot)^2)
  r2_pot <- 1 - (sse_pot / sst)
  
  resultados <- rbind(resultados, data.frame(
    Modelo = "Potencial",
    Ecuacion = sprintf("y = %.4f * x^(%.4f)", a_pot, b_pot),
    SSE = sse_pot,
    R2 = r2_pot
  ))
  
  # --------------------------------------------------------------------------
  # DETERMINAR EL MEJOR MODELO Y MOSTRAR RESULTADOS
  # --------------------------------------------------------------------------
  # Ordenar de mayor a menor R^2
  resultados <- resultados[order(-resultados$R2), ]
  
  cat("========================================================\n")
  cat(" COMPARATIVA DE MODELOS (TEMA 2)\n")
  cat("========================================================\n")
  print(resultados, row.names = FALSE)
  
  mejor_modelo <- resultados$Modelo[1]
  mejor_r2 <- resultados$R2[1]
  
  cat("\n-> EL MEJOR AJUSTE ES EL MODELO:", toupper(mejor_modelo), "\n")
  cat("-> R^2 Explicado:", round(mejor_r2 * 100, 2), "%\n")
  
  # --------------------------------------------------------------------------
  # GENERAR GRÁFICO DEL MEJOR MODELO
  # --------------------------------------------------------------------------
  x_curva <- seq(min(x), max(x), length.out = 100)
  
  if (mejor_modelo == "Lineal") {
    y_curva <- a_lin + b_lin * x_curva
  } else if (mejor_modelo == "Exponencial") {
    y_curva <- a_exp * exp(b_exp * x_curva)
  } else if (mejor_modelo == "Hiperbolico") {
    y_curva <- 1 / (a_hip + b_hip * x_curva)
  } else if (mejor_modelo == "Potencial") {
    y_curva <- a_pot * (x_curva^b_pot)
  }
  
  plot(x, y, 
       main = paste("Mejor Ajuste:", mejor_modelo),
       xlab = "Variable X", ylab = "Variable Y",
       pch = 21, bg = "lightblue", col = "navy", cex = 1.5, las = 1)
  
  grid(col = "gray85", lty = "solid")
  lines(x_curva, y_curva, col = "red3", lwd = 2.5)
  
  legend("topright", 
         legend = c("Datos observados", paste("Curva", mejor_modelo)),
         col = c("navy", "red3"), 
         pt.bg = c("lightblue", NA),
         pch = c(21, NA), lty = c(NA, 1), lwd = c(NA, 2.5), bty = "n")
  
  # --------------------------------------------------------------------------
  # MÓDULO DE PREDICCIÓN DE Y
  # --------------------------------------------------------------------------
  cat("\n========================================================\n")
  resp <- tolower(trimws(readline(prompt = "¿Quieres predecir un valor de Y para una X concreta? (s/n): ")))
  
  if (resp == "s") {
    x_nuevo <- as.numeric(readline(prompt = "Introduce el valor numérico de X: "))
    
    if (mejor_modelo == "Lineal") {
      y_pred <- a_lin + b_lin * x_nuevo
    } else if (mejor_modelo == "Exponencial") {
      y_pred <- a_exp * exp(b_exp * x_nuevo)
    } else if (mejor_modelo == "Hiperbolico") {
      y_pred <- 1 / (a_hip + b_hip * x_nuevo)
    } else if (mejor_modelo == "Potencial") {
      y_pred <- a_pot * (x_nuevo^b_pot)
    }
    
    cat("-> Para X =", x_nuevo, "el modelo", mejor_modelo, "predice Y =", y_pred, "\n")
  }
}

# ==============================================================================
# EJECUCIÓN (Ejemplo con datos del ejercicio hiperbólico)
# ==============================================================================
datos_x <- c(1, 2, 3, 4, 5)
datos_y <- c(1,1,2,4,8)

# Para usarlo en la consola de RStudio, simplemente llama a la función:
evaluar_mejor_ajuste(datos_x, datos_y)
