# ==============================================================================
# FORMULARIO BLOQUE 2: VARIABLES ALEATORIAS (DISCRETAS Y CONTINUAS)
# ==============================================================================
# REGLA DE ORO EN R (prefijos para cualquier distribución):
#   d... -> Probabilidad EXACTA P(X = k) en discretas (o densidad en continuas).
#   p... -> Probabilidad ACUMULADA hacia la izquierda: P(X <= x).
#   q... -> CUANTIL: le das una probabilidad p y te devuelve el valor x.
#   r... -> Simula números aleatorios.
#
# TRUCOS PARA TRADUCIR EL ENUNCIADO EN DISCRETAS (Binomial, Poisson...):
#   - "Exactamente k"             -> P(X = k)   -> d...(k, ...)
#   - "Como máximo k" / "k o menos" -> P(X <= k) -> p...(k, ...)
#   - "Menos de k"                -> P(X < k) = P(X <= k-1) -> p...(k - 1, ...)
#   - "Más de k"                  -> P(X > k)   -> 1 - p...(k, ...) [o lower.tail = FALSE]
#   - "Al menos k" / "k o más"    -> P(X >= k) = 1 - P(X <= k-1) -> 1 - p...(k - 1, ...)
#   - "Entre a y b (ambos incl.)" -> P(a <= X <= b) -> p...(b, ...) - p...(a - 1, ...)
#
# TRUNCADO A N DECIMALES (Si el examen pide truncar en lugar de redondear):
#   trunc(valor * 10000) / 10000   # Trunca a 4 decimales

# ------------------------------------------------------------------------------
# 1. VARIABLE DISCRETA GENÉRICA (Cuando te dan una tabla con valores x y prob fx)
# ------------------------------------------------------------------------------
x  <- c(x1, x2, x3)      # Valores que toma la variable
fx <- c(p1, p2, p3)      # Probabilidades P(X = xi) (deben sumar 1)

mu_discreta  <- sum(x * fx)                    # Esperanza / Media E(X)
var_discreta <- sum((x^2) * fx) - mu_discreta^2 # Varianza Var(X)
sd_discreta  <- sqrt(var_discreta)             # Desviación típica

# ------------------------------------------------------------------------------
# 2. MODELOS DISCRETOS (Valores aislados: 0, 1, 2, 3...)
# ------------------------------------------------------------------------------

# A) UNIFORME DISCRETA U(a, b) (ej. lanzar un dado de k caras)
# Todos los k valores tienen la misma probabilidad: f(x) = 1 / k
prob_unif_disc <- 1 / k

# B) BINOMIAL B(n, p)
# Cuándo usar: Repites un experimento n veces independientes, cada vez solo
#              hay Éxito (prob p) o Fracaso (prob q = 1-p), y cuentas nº de éxitos.
# Parámetros: n = nº intentos, p = prob. éxito. (Media = n*p, Var = n*p*(1-p))
P_exacta_binom  <- dbinom(x = k, size = n, prob = p)            # P(X = k)
P_acum_binom    <- pbinom(q = k, size = n, prob = p)            # P(X <= k)
P_almenos_binom <- 1 - pbinom(q = k - 1, size = n, prob = p)    # P(X >= k)

# C) GEOMÉTRICA
# Cuándo usar: Repites ensayos independientes hasta conseguir el PRIMER éxito.
# ¡ATENCIÓN R!: dgeom(x, prob) cuenta los FRACASOS antes del 1er éxito.
# Si k es la POSICIÓN del 1er éxito (k = 1, 2, 3...), pon x = k - 1:
P_primer_exito_en_k <- dgeom(x = k - 1, prob = p) # Media = 1/p, Var = (1-p)/p^2

# D) POISSON P(lambda)
# Cuándo usar: Cuentas nº de eventos en un intervalo de TIEMPO o ESPACIO
#              (llamadas/minuto, fallos/hora, partículas/cm2...) con media lambda.
# Parámetros: lambda = media de ocurrencias en ese intervalo. (Media = Var = lambda)
P_exacta_pois  <- dpois(x = k, lambda = lambda)                 # P(X = k)
P_acum_pois    <- ppois(q = k, lambda = lambda)                 # P(X <= k)
P_almenos_pois <- 1 - ppois(q = k - 1, lambda = lambda)         # P(X >= k)

# ------------------------------------------------------------------------------
# 3. APROXIMACIONES (Si te piden aproximar cuando n es grande: n > 30)
# ------------------------------------------------------------------------------
# A) Binomial B(n, p) -> Poisson: cuando n > 30 y n*p < 5
lambda_aprox <- n * p
# (Si n*q < 5, usa lambda = n*q contando fracasos)

# B) Binomial B(n, p) -> Normal: cuando n > 30, n*p >= 5 Y n*(1-p) >= 5
mu_aprox <- n * p
sd_aprox <- sqrt(n * p * (1 - p))

# C) Poisson P(lambda) -> Normal: cuando lambda > 10
mu_pois_aprox <- lambda
sd_pois_aprox <- sqrt(lambda)

# CORRECCIÓN POR CONTINUIDAD (Obligatoria al aproximar discreta X con Normal Y):
# P(X = a)       -> pnorm(a + 0.5, mu, sd) - pnorm(a - 0.5, mu, sd)
# P(X <= b)      -> pnorm(b + 0.5, mu, sd)
# P(X < b)       -> pnorm(b - 0.5, mu, sd)
# P(X >= a)      -> 1 - pnorm(a - 0.5, mu, sd)
# P(X > a)       -> 1 - pnorm(a + 0.5, mu, sd)
# P(a <= X <= b) -> pnorm(b + 0.5, mu, sd) - pnorm(a - 0.5, mu, sd)

# ------------------------------------------------------------------------------
# 4. MODELOS CONTINUOS (Cualquier valor real: altura, peso, tiempo...)
# Nota: En continuas, P(X = x) = 0 siempre, así que "<" y "<=" dan lo mismo.
# ------------------------------------------------------------------------------

# 4.0 VARIABLE CONTINUA GENÉRICA (Cuando te dan una función de densidad f(x))
# Soporte: intervalo [lim_inf, lim_sup] donde f(x) > 0
# ------------------------------------------------------------------------------
# 1. Hallar la constante k (si f(x) = k * g(x), el área total debe ser 1):
#    Define g(x) sin la k, integra en todo el soporte y despeja k = 1 / integral
g <- function(x) { ... } # Ej: function(x) x^2
k <- 1 / integrate(g, lower = lim_inf, upper = lim_sup)$value

# Define ya la función de densidad completa f(x):
f <- function(x) { k * g(x) }

# 2. Probabilidad en un intervalo P(a <= X <= b) = integral de f(x) entre a y b:
P_intervalo <- integrate(f, lower = a, upper = b)$value

# 3. Esperanza (Media) y Varianza:
#    mu = integral(x * f(x))  |  Var(X) = integral(x^2 * f(x)) - mu^2
mu_cont  <- integrate(function(x) x * f(x), lower = lim_inf, upper = lim_sup)$value
E_X2     <- integrate(function(x) (x^2) * f(x), lower = lim_inf, upper = lim_sup)$value
var_cont <- E_X2 - mu_cont^2
sd_cont  <- sqrt(var_cont)

# 4. Mediana (Me): valor m donde el área acumulada desde lim_inf hasta m es 0.5
Me <- uniroot(function(m) integrate(f, lower = lim_inf, upper = m)$value - 0.5,
              interval = c(lim_inf, lim_sup))$root

# 5. Probabilidad condicionada P(A | B) = P(A n B) / P(B):
#    Integra f(x) en la intersección de ambos intervalos y divide entre P(B)
P_cond_cont <- integrate(f, lower = inter_a, upper = inter_b)$value /
               integrate(f, lower = B_a, upper = B_b)$value

# 6. Transformación lineal Y = a*X + b:
E_Y   <- a * mu_cont + b
Var_Y <- (a^2) * var_cont

# A) UNIFORME CONTINUA U(a, b)
# Cuándo usar: Todos los valores dentro del intervalo [a, b] son igual de probables
#              (ej. tiempo de espera entre 0 y 15 minutos).
# Media = (a+b)/2, Varianza = (b-a)^2 / 12
P_unif_entre <- punif(q = b_lim, min = a, max = b) - punif(q = a_lim, min = a, max = b)

# B) NORMAL N(mu, sigma)
# ¡CUIDADO!: R pide sd = sigma (DESVIACIÓN TÍPICA). Si te dan varianza (sigma^2), haz sqrt().
P_menor_norm <- pnorm(q = x, mean = mu, sd = sigma)                    # P(X <= x)
P_mayor_norm <- pnorm(q = x, mean = mu, sd = sigma, lower.tail = FALSE) # P(X > x)
P_entre_norm <- pnorm(b, mean = mu, sd = sigma) - pnorm(a, mean = mu, sd = sigma) #$P(a <=X <= b)

# Cálculo inverso (te dan el porcentaje/probabilidad p y te piden el valor x):
valor_x <- qnorm(p = prob_izquierda, mean = mu, sd = sigma)

# Estandarización (pasar a Normal estándar N(0, 1)):
z <- (x - mu) / sigma
