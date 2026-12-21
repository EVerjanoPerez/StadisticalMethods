# ==============================================================================
# FORMULARIO BLOQUE 1: PROBABILIDAD (TEMA 4)
# ==============================================================================
# options(OutDec = ",") en la consola para que imprima con, en lugar de con .
# Reglas básicas:
# - Todas las probabilidades están entre 0 y 1.
# - El suceso contrario (no A) es: 1 - P(A)
# - Truco para TRUNCAR a 4 decimales (no redondear):
#   trunc4 <- function(x) trunc(x * 10000) / 10000
# - Un **sistema completo de sucesos** es una colección de sucesos que 
#   **no se solapan entre sí** (incompatibles dos a dos) y cuya **unión forma 
#   todo el espacio muestral** (sus probabilidades suman 1)

# ------------------------------------------------------------------------------
# 1. REGLA DE LAPLACE (Casos equiprobables: dados, cartas, urnas...)
# Cuándo usar: Todos los resultados posibles tienen la misma probabilidad.
# ------------------------------------------------------------------------------
P_A <- casos_favorables / casos_posibles

# ------------------------------------------------------------------------------
# 1B. COMBINATORIA Y MUESTREO SIN REPOSICIÓN (Para contar casos en Laplace)
# Cuándo usar: Eliges k elementos de un total de N SIN devolverlos y sin importar
#              el orden (ej. elegir 2 servidores de 10, 4 piezas de 20...).
# ------------------------------------------------------------------------------
# Combinaciones sin orden ni reposición (n sobre k):
#   choose(n, k)
# Permutaciones (formas de ordenar n elementos distintos):
#   factorial(n)

# Patrón típico: De N elementos totales hay M "especiales" (ej. defectuosos) y
#                (N - M) "normales". Sacas una muestra de tamaño n sin reposición:
casos_totales <- choose(N, n)

# Prob. de sacar TODOS especiales (n de los M):
P_todos <- choose(M, n) / casos_totales

# Prob. de sacar AL MENOS UNO especial (1 - prob. de que todos sean normales):
P_almenos_uno <- 1 - (choose(N - M, n) / casos_totales)

# Prob. de sacar exactamente k especiales y (n - k) normales:
P_exacto_k <- (choose(M, k) * choose(N - M, n - k)) / casos_totales

# Nota si HAY REPOSICIÓN (con devolución):
# Los ensayos son independientes y la probabilidad p = M/N es constante:
# usa la regla del producto (p^n) o la Binomial B(n, p) del Bloque 2 (dbinom/pbinom).

# ------------------------------------------------------------------------------
# 2. UNIÓN E INTERSECCIÓN DE SUCESOS
# Cuándo usar: "Que ocurra A O B" -> Unión (A U B).
#              "Que ocurran A Y B a la vez" -> Intersección (A n B).
# ------------------------------------------------------------------------------
# Suceso contrario:
P_no_A <- 1 - P_A

# Si A y B son INCOMPATIBLES (no pueden ocurrir a la vez, P(A n B) = 0):
P_A_o_B_incomp <- P_A + P_B

# Si A y B son COMPATIBLES (pueden ocurrir a la vez):
P_A_o_B_comp <- P_A + P_B - P_A_inter_B

# ------------------------------------------------------------------------------
# 3. PROBABILIDAD CONDICIONAL E INDEPENDENCIA
# Cuándo usar: El enunciado dice "SABIENDO QUE ha ocurrido B", "SI ocurre B",
#              "DADO B", o "ENTRE los que cumplen B, ¿cuál es la prob. de A?".
# ------------------------------------------------------------------------------
# Fórmula: P(A | B) = P(A y B) / P(B)
P_A_dado_B <- P_A_inter_B / P_B

# Fórmula de la intersección (regla del producto): P(A y B) = P(B) * P(A | B)
P_A_inter_B <- P_B * P_A_dado_B

# ¿Son INDEPENDIENTES A y B?
# Se cumple si P(A | B) == P(A), o equivalentemente si P(A y B) == P(A) * P(B)
son_independientes <- isTRUE(all.equal(P_A_inter_B, P_A * P_B))

# ------------------------------------------------------------------------------
# 4. TEOREMA DE LA PROBABILIDAD TOTAL
# Cuándo usar: El problema se divide en varios grupos/caminos/máquinas (A1, A2...)
#              que forman un sistema completo (suman 1 y no se solapan), y te
#              piden la probabilidad GLOBAL de un suceso B (ej. "ser defectuoso").
# Datos necesarios:
#   priori <- vector con las probabilidades de cada grupo: c(P(A1), P(A2), ...)
#   cond_B <- vector con la prob. de B dentro de cada grupo: c(P(B|A1), P(B|A2), ...)
# ------------------------------------------------------------------------------
priori <- c(P_A1, P_A2, P_A3)
cond_B <- c(P_B_dado_A1, P_B_dado_A2, P_B_dado_A3)

# Probabilidad total de B: P(B) = sum( P(Ai) * P(B | Ai) )
P_B_total <- sum(priori * cond_B)

# CASO TRAMPA DE EXAMEN: Si te dan P_B_total y te falta UNA condicional (ej. P_B_dado_A3):
# Despeja la que falta así:
# P_B_dado_A3 <- (P_B_total - (P_A1 * P_B_dado_A1 + P_A2 * P_B_dado_A2)) / P_A3

# ------------------------------------------------------------------------------
# 5. TEOREMA DE BAYES
# Cuándo usar: Ocurre lo contrario que en Prob. Total. YA SABES que ocurrió el
#              resultado final B (ej. "la pieza salió defectuosa", "dio positivo")
#              y te preguntan la probabilidad de que venga del grupo Ai.
# ------------------------------------------------------------------------------
# Calcula a la vez P(A1|B), P(A2|B), P(A3|B)...
posteriori <- (priori * cond_B) / P_B_total

# Si te preguntan por el suceso contrario (no B, ej. "está en perfecto estado"):
P_noB_total    <- 1 - P_B_total
cond_noB       <- 1 - cond_B
posteriori_noB <- (priori * cond_noB) / P_noB_total
