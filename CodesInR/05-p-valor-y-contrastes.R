# ==============================================================================
# FORMULARIO BLOQUE 5: P-VALOR, VALORES CRÍTICOS Y CONTRASTES DE HIPÓTESIS
# ==============================================================================
# CÓMO PLANTEAR LAS HIPÓTESIS ANTES DE CALCULAR NADA:
#   - H1 (Alternativa): Lo que sospechas o quieres demostrar ("es distinto",
#     "ha aumentado", "es menor", "está sesgada"...).
#     * "Distinto de" (!=) -> alternative = "two.sided" (Bilateral)
#     * "Menor que"   (<)  -> alternative = "less"      (Cola izquierda)
#     * "Mayor que"   (>)  -> alternative = "greater"   (Cola derecha)
#   - H0 (Nula): La hipótesis por defecto o de igualdad (=, >=, <=).
#
# REGLAS DE DECISIÓN (dado el nivel de significación alpha, ej. 0.05):
#   1) Por p-valor:
#      - Definición: Probabilidad de obtener unos datos tan o más extremos que los
#        observados, ASUMIENDO QUE H0 ES CIERTA. (NO es la prob. de que H0 sea cierta).
#      - Si p_valor <= alpha -> SE RECHAZA H0 (hay evidencia a favor de H1).
#      - Si p_valor >  alpha -> NO SE RECHAZA H0 (no hay evidencia suficiente contra H0).
#   2) Por valor crítico (Región de Rechazo):
#      - Bilateral (H1: !=): Rechazar H0 si |estadístico| >= valor_crit_bilat
#      - Cola izq. (H1: < ): Rechazar H0 si estadístico   <= valor_crit_izq
#      - Cola der. (H1: > ): Rechazar H0 si estadístico   >= valor_crit_der

# ------------------------------------------------------------------------------
# 1. CONTRASTE PARA LA MEDIA (mu = mu0) DE UNA NORMAL
# ------------------------------------------------------------------------------
# Si tienes el vector de datos x (varianza desconocida):
res_t <- t.test(x, mu = mu0, alternative = "two.sided") # Cambiar a "less" o "greater"
t_obs <- res_t$statistic
p_val <- res_t$p.value
# (El valor crítico de este t.test se calcula igual que en el apartado B de abajo)

# Si NO tienes el vector, solo los resúmenes (x_bar, s o sigma, n):
# A) Varianza conocida (o desconocida con n > 30, poniendo s en lugar de sigma):
z_obs        <- (x_bar - mu0) / (sigma / sqrt(n))
p_val_bilat  <- 2 * pnorm(-abs(z_obs))                    # H1: mu != mu0
p_val_izq    <- pnorm(z_obs)                              # H1: mu <  mu0
p_val_der    <- pnorm(z_obs, lower.tail = FALSE)          # H1: mu >  mu0
# Valores críticos Normal N(0,1):
z_crit_bilat <- qnorm(1 - alpha / 2)                      # Bilateral z_{alpha/2}
z_crit_izq   <- qnorm(alpha)                              # Cola izq. -z_{alpha}
z_crit_der   <- qnorm(1 - alpha)                          # Cola der.  z_{alpha}

# B) Varianza desconocida y n <= 30:
t_obs        <- (x_bar - mu0) / (s / sqrt(n))
p_val_bilat  <- 2 * pt(-abs(t_obs), df = n - 1)           # H1: mu != mu0
p_val_izq    <- pt(t_obs, df = n - 1)                     # H1: mu <  mu0
p_val_der    <- pt(t_obs, df = n - 1, lower.tail = FALSE) # H1: mu >  mu0
# Valores críticos t-Student T(n - 1):
t_crit_bilat <- qt(1 - alpha / 2, df = n - 1)             # Bilateral t_{alpha/2; n-1}
t_crit_izq   <- qt(alpha, df = n - 1)                     # Cola izq. -t_{alpha; n-1}
t_crit_der   <- qt(1 - alpha, df = n - 1)                 # Cola der.  t_{alpha; n-1}

# ------------------------------------------------------------------------------
# 2. CONTRASTE PARA LA VARIANZA (sigma^2 = sigma0^2) DE UNA NORMAL
# ------------------------------------------------------------------------------
chi_obs <- (n - 1) * s2 / sigma0^2
# H1: sigma^2 < sigma0^2  -> p_val <- pchisq(chi_obs, df = n - 1)
# H1: sigma^2 > sigma0^2  -> p_val <- pchisq(chi_obs, df = n - 1, lower.tail = FALSE)
# H1: sigma^2 != sigma0^2 -> p_val <- 2 * min(pchisq(chi_obs, n - 1),
#                                             pchisq(chi_obs, n - 1, lower.tail = FALSE))
# Valores críticos Chi-cuadrado (df = n - 1):
chi_crit_izq   <- qchisq(alpha, df = n - 1)
chi_crit_der   <- qchisq(1 - alpha, df = n - 1)
chi_crit_bilat <- c(qchisq(alpha / 2, df = n - 1), qchisq(1 - alpha / 2, df = n - 1))

# ------------------------------------------------------------------------------
# 3. CONTRASTE PARA LA PROPORCIÓN (p = p0) DE UNA BINOMIAL
# ------------------------------------------------------------------------------
# Exacto en R (recomendado):
res_prop <- binom.test(x = x_exitos, n = n, p = p0, alternative = "two.sided")
p_val    <- res_prop$p.value

# Con aproximación normal (para muestras grandes):
p_hat <- x_exitos / n
z_p   <- (p_hat - p0) / sqrt(p_hat * (1 - p_hat) / n)
# (Luego usa pnorm y z_crit igual que en el Apartado 1A)

# ------------------------------------------------------------------------------
# 4. CONTRASTES DE DOS POBLACIONES (Igualdad de varianzas y medias)
# ------------------------------------------------------------------------------
# A) Igualdad de varianzas (sigma1^2 = sigma2^2):
# Con vectores x1, x2:
res_var <- var.test(x1, x2, alternative = "two.sided")
# (Si p_val > alpha, puedes asumir varianzas iguales var.equal = TRUE en el t.test)

# B) Igualdad de medias (mu1 = mu2) con vectores x1, x2:
res_2t <- t.test(x1, x2, var.equal = TRUE, alternative = "two.sided") # O FALSE (Welch)
p_val  <- res_2t$p.value

# C) Igualdad de proporciones (p1 = p2) para muestras grandes:
p_hat1 <- x1_exitos / n1
p_hat2 <- x2_exitos / n2
z_2p   <- (p_hat1 - p_hat2) / sqrt(p_hat1 * (1 - p_hat1) / n1 + p_hat2 * (1 - p_hat2) / n2)

# ------------------------------------------------------------------------------
# 5. CONTRASTES NO PARAMÉTRICOS CHI-CUADRADO (Bondad de ajuste e Independencia)
# ------------------------------------------------------------------------------
# A) BONDAD DE AJUSTE ("¿Siguen los datos esta distribución teórica?")
# H0: Los datos siguen la distribución teórica. | H1: No la siguen.
# Requisitos: todas las frecuencias esperadas ei = n * pi deben ser >= 5.
# Comprobación en R antes de fijar k y calcular el estadístico:
any(esperados < 5)   # Si da TRUE, agrupa esa clase con una adyacente antes de seguir
all(esperados >= 5)  # Debe dar TRUE
esperados            # Imprime las frecuencias esperadas para revisarlas

# Grados de libertad: df = k - m - 1 (k = nº clases finales, m = nº parámetros estimados)
chi2_ajuste  <- sum((observados - esperados)^2 / esperados)
chi2_critico <- qchisq(1 - alpha, df = k - m - 1)
p_val_ajuste <- pchisq(chi2_ajuste, df = k - m - 1, lower.tail = FALSE)
# Atajo en R si NO estimaste parámetros (m = 0) y das las probs p_teoricas:
# chisq.test(x = observados, p = p_teoricas)$p.value

# B) INDEPENDENCIA EN TABLA DE CONTINGENCIA ("¿Son independientes X e Y?")
# H0: Las variables son independientes. | H1: Son dependientes.
# Introduce los datos observados como una matriz (tabla de filas x columnas):
tabla           <- matrix(datos_observados, nrow = num_filas, byrow = TRUE)
res_indep       <- chisq.test(tabla)
chi2_indep      <- res_indep$statistic
chi2_crit_indep <- qchisq(1 - alpha, df = res_indep$parameter) # df = (filas-1)*(cols-1)
p_val_indep     <- res_indep$p.value
# Para ver las frecuencias esperadas eij y comprobar que todas son >= 5:
res_indep$expected
all(res_indep$expected >= 5) # Debe dar TRUE
