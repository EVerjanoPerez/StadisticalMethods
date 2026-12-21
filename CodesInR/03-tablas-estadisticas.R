# ==============================================================================
# FORMULARIO BLOQUE 3: EQUIVALENCIA DE TABLAS ESTADÍSTICAS EN R
# ==============================================================================
# ¡MUY IMPORTANTE!
# En los apuntes (Tables.pdf), las tablas de Normal N(0,1), t-Student, Chi^2 y F
# muestran el área de la COLA DERECHA (alpha): P(X > valor_critico) = alpha.
# En R, las funciones p...() y q...() trabajan por defecto con la COLA IZQUIERDA:
# P(X <= valor_critico) = 1 - alpha.
# Por eso, para obtener el valor de la tabla en R usa (1 - alpha) o lower.tail = FALSE.

# ------------------------------------------------------------------------------
# 1. TABLA NORMAL ESTÁNDAR N(0, 1)
# ------------------------------------------------------------------------------
# Buscar probabilidad cola derecha P(Z > z) (lo que da la tabla de los apuntes):
prob_cola_der_Z <- pnorm(q = z, mean = 0, sd = 1, lower.tail = FALSE)

# Buscar probabilidad cola izquierda P(Z <= z):
prob_cola_izq_Z <- pnorm(q = z, mean = 0, sd = 1)

# Buscar valor crítico z_alpha (tal que P(Z > z_alpha) = alpha):
z_alpha       <- qnorm(p = 1 - alpha, mean = 0, sd = 1)
# Para intervalos bilaterales (dos colas), se usa alpha/2:
z_alpha_medio <- qnorm(p = 1 - alpha / 2, mean = 0, sd = 1)

# ------------------------------------------------------------------------------
# 2. TABLA t-STUDENT T(df)  [df = grados de libertad, ej. n - 1]
# ------------------------------------------------------------------------------
# Probabilidad cola derecha P(T > t_val):
prob_cola_der_T <- pt(q = t_val, df = df, lower.tail = FALSE)

# Valor crítico t_{alpha; df} (una cola) y t_{alpha/2; df} (dos colas):
t_alpha       <- qt(p = 1 - alpha, df = df)
t_alpha_medio <- qt(p = 1 - alpha / 2, df = df)

# ------------------------------------------------------------------------------
# 3. TABLA CHI-CUADRADO Chi^2(df)  [No es simétrica, siempre >= 0]
# ------------------------------------------------------------------------------
# Probabilidad cola derecha P(Chi^2 > chi_val):
prob_cola_der_Chi <- pchisq(q = chi_val, df = df, lower.tail = FALSE)

# Valores críticos para dos colas (ej. Intervalo de Confianza de la varianza):
# chi^2_{alpha/2; df} (cola derecha, valor grande):
chi_sup <- qchisq(p = 1 - alpha / 2, df = df)
# chi^2_{1 - alpha/2; df} (cola izquierda, valor pequeño):
chi_inf <- qchisq(p = alpha / 2, df = df)

# ------------------------------------------------------------------------------
# 4. TABLA F DE FISHER-SNEDECOR F(df1, df2)  [df1 = numerador, df2 = denominador]
# ------------------------------------------------------------------------------
# Probabilidad cola derecha P(F > f_val):
prob_cola_der_F <- pf(q = f_val, df1 = df1, df2 = df2, lower.tail = FALSE)

# Valores críticos F_{alpha/2; df1, df2} y F_{1 - alpha/2; df1, df2}:
F_sup <- qf(p = 1 - alpha / 2, df1 = df1, df2 = df2)
F_inf <- qf(p = alpha / 2, df1 = df1, df2 = df2)
# Nota teórica de tabla: F_{1-p}(m, n) = 1 / F_p(n, m)
