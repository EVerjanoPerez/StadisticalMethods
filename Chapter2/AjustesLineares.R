# ==============================================================================
# EVALUADOR INTEGRAL DE MODELOS (TEMA 2)
# Incluye cálculo exacto de varianzas (n), Covarianza, MSE y comparación R^2
# ==============================================================================

evaluar_mejor_ajuste_completo <- function(x, y) {
  
  n <- length(x)
  
  # --------------------------------------------------------------------------
  # 1. ESTADÍSTICOS DESCRIPTIVOS EXACTOS (Fórmulas poblacionales divididas por n)
  # --------------------------------------------------------------------------
  media_x <- sum(x) / n
  media_y <- sum(y) / n
  
  # Varianzas s_n^2(X) y V_y
  v_x <- (sum(x^2) / n) - (media_x^2)
  v_y <- (sum(y^2) / n) - (media_y^2)
  
  # Covarianza (COV)
  cov_xy <- (sum(x * y) / n) - (media_x * media_y)
  
  # Coeficiente de correlación (r) y r^2 (lineal)
  r_xy <- cov_xy / sqrt(v_x * v_y)
  r2_lineal_basico <- r_xy^2
  
  cat("========================================================\n")
  cat(" 1. ESTADÍSTICOS DESCRIPTIVOS BÁSICOS\n")
  cat("========================================================\n")
  cat(sprintf("Varianza de X (s_n^2(X)) : %.4f\n", v_x))
  cat(sprintf("Varianza de Y (V_y)      : %.4f\n", v_y))
  cat(sprintf("Covarianza (COV)         : %.4f\n", cov_xy))
  cat(sprintf("Correlación (r)          : %.4f\n", r_xy))
  cat(sprintf("r^2 lineal               : %.4f\n\n", r2_lineal_basico))
  
  # Dataframe para almacenar resultados
  resultados <- data.frame(
    Modelo = character(), Ecuacion = character(),
    MSE = numeric(), R2 = numeric(), stringsAsFactors = FALSE
  )
  
  # --------------------------------------------------------------------------
  # 2. EVALUACIÓN DE MODELOS
  # --------------------------------------------------------------------------
  
  # A. MODELO LINEAL: y = a + b*x
  mod_lin <- lm(y ~ x)
  a_lin <- coef(mod_lin)[1]
  b_lin <- coef(mod_lin)[2]
  y_est_lin <- a_lin + b_lin * x
  mse_lin <- sum((y - y_est_lin)^2) / n
  r2_lin <- 1 - (mse_lin / v_y)
  
  resultados <- rbind(resultados, data.frame(
    Modelo = "Lineal", Ecuacion = sprintf("y = %.4f + %.4f*x", a_lin, b_lin),
    MSE = mse_lin, R2 = r2_lin
  ))
  
  # B. MODELO HIPERBÓLICO: y = 1 / (a + b*x)
  mod_hip <- lm((1/y) ~ x)
  a_hip <- coef(mod_hip)[1]
  b_hip <- coef(mod_hip)[2]
  y_est_hip <- 1 / (a_hip + b_hip * x)
  mse_hip <- sum((y - y_est_hip)^2) / n
  r2_hip <- 1 - (mse_hip / v_y)
  
  resultados <- rbind(resultados, data.frame(
    Modelo = "Hiperbolico", Ecuacion = sprintf("y = 1 / (%.4f + %.4f*x)", a_hip, b_hip),
    MSE = mse_hip, R2 = r2_hip
  ))
  
  # C. MODELO EXPONENCIAL: y = a * exp(b*x)
  # Requiere y > 0
  if (all(y > 0)) {
    mod_exp <- lm(log(y) ~ x)
    a_exp <- exp(coef(mod_exp)[1])
    b_exp <- coef(mod_exp)[2]
    y_est_exp <- a_exp * exp(b_exp * x)
    mse_exp <- sum((y - y_est_exp)^2) / n
    r2_exp <- 1 - (mse_exp / v_y)
    
    resultados <- rbind(resultados, data.frame(
      Modelo = "Exponencial", Ecuacion = sprintf("y = %.4f * exp(%.4f*x)", a_exp, b_exp),
      MSE = mse_exp, R2 = r2_exp
    ))
  }
  
  # D. MODELO POTENCIAL: y = a * x^b
  # Requiere x > 0 e y > 0 (si hay x=0 como en el ejemplo, omitimos para evitar error de log(0))
  if (all(x > 0) && all(y > 0)) {
    mod_pot <- lm(log(y) ~ log(x))
    a_pot <- exp(coef(mod_pot)[1])
    b_pot <- coef(mod_pot)[2]
    y_est_pot <- a_pot * (x^b_pot)
    mse_pot <- sum((y - y_est_pot)^2) / n
    r2_pot <- 1 - (mse_pot / v_y)
    
    resultados <- rbind(resultados, data.frame(
      Modelo = "Potencial", Ecuacion = sprintf("y = %.4f * x^(%.4f)", a_pot, b_pot),
      MSE = mse_pot, R2 = r2_pot
    ))
  }
  
  # --------------------------------------------------------------------------
  # 3. DETERMINACIÓN DEL MEJOR AJUSTE
  # --------------------------------------------------------------------------
  resultados <- resultados[order(-resultados$R2), ]
  
  cat("========================================================\n")
  cat(" 2. COMPARATIVA DE MODELOS (MSE y R^2)\n")
  cat("========================================================\n")
  print(resultados, row.names = FALSE)
  
  mejor_modelo <- resultados$Modelo[1]
  cat("\n-> EL MEJOR AJUSTE ES EL MODELO:", toupper(mejor_modelo), "\n")
  
  # --------------------------------------------------------------------------
  # 4. MÓDULO DE PREDICCIÓN (Interactivo)
  # --------------------------------------------------------------------------
  cat("\n========================================================\n")
  resp <- tolower(trimws(readline(prompt = "¿Quieres predecir un valor de Y para una X concreta? (s/n): ")))
  
  if (resp == "s") {
    x_nuevo <- as.numeric(readline(prompt = "Introduce el valor numérico de X: "))
    
    if (mejor_modelo == "Lineal") {
      y_pred <- a_lin + b_lin * x_nuevo
    } else if (mejor_modelo == "Hiperbolico") {
      y_pred <- 1 / (a_hip + b_hip * x_nuevo)
    } else if (mejor_modelo == "Exponencial") {
      y_pred <- a_exp * exp(b_exp * x_nuevo)
    } else if (mejor_modelo == "Potencial") {
      y_pred <- a_pot * (x_nuevo^b_pot)
    }
    
    cat("-> Para X =", x_nuevo, "el modelo", mejor_modelo, "predice Y =", y_pred, "\n")
  }
}

# ==============================================================================
# EJECUCIÓN DEL SCRIPT CON LOS DATOS DE LA IMAGEN
# ==============================================================================
# Variables extraídas de la tabla proporcionada
datos_x <- c(1,2,3,4,5)
datos_y <- c(1,1,2,4,8)

evaluar_mejor_ajuste_completo(datos_x, datos_y)
