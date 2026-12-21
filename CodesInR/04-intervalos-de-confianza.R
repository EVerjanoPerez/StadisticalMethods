# ==============================================================================
# FORMULARIO BLOQUE 4: INTERVALOS DE CONFIANZA
# ==============================================================================
# Conceptos previos:
# - Nivel de confianza = 1 - alpha (ej. 95% -> 1 - alpha = 0.95 -> alpha = 0.05).
# - Si tienes un vector de datos brutos x:
#     n     <- length(x)
#     x_bar <- mean(x)
#     s2    <- var(x)      # En R, var(x) YA es la cuasivarianza muestral (divide por n-1)
#     s     <- sd(x)       # Desviación típica muestral = sqrt(var(x))

# ------------------------------------------------------------------------------
# 1. INTERVALO PARA LA MEDIA (mu) DE UNA POBLACIÓN NORMAL
# ------------------------------------------------------------------------------
# CASO 1A: Varianza poblacional (sigma^2) CONOCIDA (o sigma conocida)
error_1A    <- qnorm(1 - alpha / 2) * (sigma / sqrt(n))
ic_media_1A <- c(x_bar - error_1A, x_bar + error_1A)

# CASO 1B: Varianza desconocida y MUESTRA GRANDE (n > 30)
error_1B    <- qnorm(1 - alpha / 2) * (s / sqrt(n))
ic_media_1B <- c(x_bar - error_1B, x_bar + error_1B)

# CASO 1C: Varianza desconocida y MUESTRA PEQUEÑA (n <= 30) -> Usa t-Student
error_1C    <- qt(1 - alpha / 2, df = n - 1) * (s / sqrt(n))
ic_media_1C <- c(x_bar - error_1C, x_bar + error_1C)

# Atajo en R si tienes el vector de datos x (usa t-Student):
ic_media_auto <- t.test(x, conf.level = 1 - alpha)$conf.int

# ------------------------------------------------------------------------------
# 2. TAMAÑO MUESTRAL NECESARIO PARA UN ERROR MÁXIMO E (Para la media)
# Cuándo usar: "¿Cuántas observaciones hacen falta para que el error sea menor
#              que E con confianza 1 - alpha?"
# ------------------------------------------------------------------------------
z_crit      <- qnorm(1 - alpha / 2)
n_necesario <- ceiling((z_crit * sigma / E)^2) # Redondea siempre hacia arriba
# Si ya tenías n_actual observaciones y preguntan cuántas ADICIONALES tomar:
n_adicionales <- n_necesario - n_actual

# ------------------------------------------------------------------------------
# 3. INTERVALO PARA LA PROPORCIÓN (p) DE UNA BINOMIAL
# Cuándo usar: "De n individuos, x_exitos cumplen la condición..."
# ------------------------------------------------------------------------------
p_hat   <- x_exitos / n
error_p <- qnorm(1 - alpha / 2) * sqrt((p_hat * (1 - p_hat)) / n)
ic_prop <- c(p_hat - error_p, p_hat + error_p)

# ------------------------------------------------------------------------------
# 4. INTERVALO PARA LA VARIANZA (sigma^2) DE UNA POBLACIÓN NORMAL
# ¡OJO AL ORDEN!: La Chi-cuadrado grande (1 - alpha/2) va en el límite INFERIOR.
# ------------------------------------------------------------------------------
ic_var <- c((n - 1) * s2 / qchisq(1 - alpha / 2, df = n - 1),
            (n - 1) * s2 / qchisq(alpha / 2,     df = n - 1))
# Si te piden el intervalo para la DESVIACIÓN TÍPICA (sigma), haz sqrt(ic_var).

# ------------------------------------------------------------------------------
# 5. INTERVALO PARA LA DIFERENCIA DE MEDIAS (mu1 - mu2) DE DOS NORMALES
# Nota: Si los datos son PAREADOS (antes y después en los mismos sujetos),
#       calcula d <- x_antes - x_despues y aplica el Caso 1 (de una sola muestra).
# ------------------------------------------------------------------------------
# CASO 5A: Varianzas poblacionales (sigma1^2, sigma2^2) CONOCIDAS
error_5A   <- qnorm(1 - alpha / 2) * sqrt(sigma1^2 / n1 + sigma2^2 / n2)
ic_diff_5A <- c((x_bar1 - x_bar2) - error_5A, (x_bar1 - x_bar2) + error_5A)

# CASO 5B: Varianzas desconocidas, MUESTRAS GRANDES (n1 + n2 > 30, n1 ~ n2)
error_5B   <- qnorm(1 - alpha / 2) * sqrt(s1^2 / n1 + s2^2 / n2)
ic_diff_5B <- c((x_bar1 - x_bar2) - error_5B, (x_bar1 - x_bar2) + error_5B)

# CASO 5C: Varianzas desconocidas pero IGUALES, MUESTRAS PEQUEÑAS (n1 + n2 <= 30)
sp2        <- ((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2)
error_5C   <- qt(1 - alpha / 2, df = n1 + n2 - 2) * sqrt(sp2 * (1 / n1 + 1 / n2))
ic_diff_5C <- c((x_bar1 - x_bar2) - error_5C, (x_bar1 - x_bar2) + error_5C)
# Atajo en R con vectores x1, x2: t.test(x1, x2, var.equal = TRUE, conf.level = 1 - alpha)$conf.int

# CASO 5D: Varianzas desconocidas y DISTINTAS, MUESTRAS PEQUEÑAS (Welch)
f_welch    <- (s1^2 / n1 + s2^2 / n2)^2 / (((s1^2 / n1)^2 / (n1 + 1)) + ((s2^2 / n2)^2 / (n2 + 1))) - 2
error_5D   <- qt(1 - alpha / 2, df = f_welch) * sqrt(s1^2 / n1 + s2^2 / n2)
ic_diff_5D <- c((x_bar1 - x_bar2) - error_5D, (x_bar1 - x_bar2) + error_5D)
# Atajo en R con vectores x1, x2: t.test(x1, x2, var.equal = FALSE, conf.level = 1 - alpha)$conf.int

# ------------------------------------------------------------------------------
# 6. INTERVALO PARA EL COCIENTE DE VARIANZAS (sigma1^2 / sigma2^2)
# ------------------------------------------------------------------------------
ic_razon_var <- c((s1^2 / s2^2) / qf(1 - alpha / 2, df1 = n1 - 1, df2 = n2 - 1),
                  (s1^2 / s2^2) / qf(alpha / 2,     df1 = n1 - 1, df2 = n2 - 1))
# Atajo en R con vectores x1, x2: var.test(x1, x2, conf.level = 1 - alpha)$conf.int

# ------------------------------------------------------------------------------
# 7. INTERVALO PARA DIFERENCIA DE PROPORCIONES (p1 - p2) (Muestras grandes)
# ------------------------------------------------------------------------------
p_hat1       <- x1_exitos / n1
p_hat2       <- x2_exitos / n2
error_dp     <- qnorm(1 - alpha / 2) * sqrt(p_hat1 * (1 - p_hat1) / n1 + p_hat2 * (1 - p_hat2) / n2)
ic_diff_prop <- c((p_hat1 - p_hat2) - error_dp, (p_hat1 - p_hat2) + error_dp)
