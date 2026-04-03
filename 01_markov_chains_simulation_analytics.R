# =============================================================================
# # STOCHASTIC RISK MODELLING: MARKOV CHAIN SIMULATION & TRANSITION ANALYSIS
# Author: Saishan Naick
# Description: Implementation of discrete-time Markov chains for state transition
#              modelling, combining analytical solutions with Monte Carlo simulation.
# Objective: Quantify transition probabilities, steady-state behaviour, and long-term
#            risk dynamics for applications in insurance, credit risk, and portfolio modelling.
# =============================================================================
# Covers:
#   1. – Monte Carlo simulation of gambler's ruin (absorbing Markov chains)
#            with state space {0,...,4}, p = 0.5 and p = 9/20
#   2. – Analytical n-step transition probabilities via Chapman-Kolmogorov
#            state space {0,...,10}, p = 18/37; expected wealth, ruin prob
#   3. – MLE of transition probabilities from observed Markov chain paths
#            (weather model); sampling distribution via simulation
# =============================================================================

library(moments)   # for skewness

# =============================================================================
# UTILITY FUNCTIONS
# =============================================================================

# Simulate a single Markov chain path to time `to.time`
MC.path.sim <- function(to.time, states, p.init, tpm) {
  ns     <- length(states)
  if (!(ns == length(p.init)))
    stop("Number of states must match length of initial probability vector.")
  if (!is.matrix(tpm))
    stop("Transition probability matrix must be of type matrix.")
  p.init <- as.matrix(p.init, nrow = 1)
  path   <- sample.int(n = ns, size = 1, prob = p.init)
  for (i in 1:to.time) {
    path <- append(path, sample.int(n = ns, size = 1, prob = tpm[path[i], ]))
  }
  return(states[path])
}

# Compute P^n via recursive Chapman-Kolmogorov
nstep.tpm <- function(n, tpm) {
  if (n < 1 | as.integer(n) != n) stop("'n' must be an integer >= 1")
  if (n == 1) return(tpm) else return(tpm %*% nstep.tpm(n - 1, tpm))
}

# =============================================================================
# 1: GAMBLER'S RUIN – MONTE CARLO SIMULATION
# =============================================================================
# State space S = {0, 1, 2, 3, 4}; initial wealth = 2
# States 0 and 4 are absorbing (ruin and doubling respectively)

ruin.states <- 0:4
ruin.init   <- matrix(c(0, 0, 1, 0, 0), 1, 5, byrow = TRUE)  # start at state 2

# Transition probability matrix constructor
ruin.tpm <- function(p, n.states = 5) {
  P <- matrix(0, nrow = n.states, ncol = n.states)
  P[1, 1] <- 1                                      # absorbing: ruin
  P[n.states, n.states] <- 1                        # absorbing: win
  for (i in 2:(n.states - 1)) {
    P[i, i + 1] <- p
    P[i, i - 1] <- 1 - p
  }
  rownames(P) <- colnames(P) <- 0:(n.states - 1)
  return(P)
}

# --- Fair game: p = 0.5 -------------------------------------------------------
cat("=== Lab 1, Question 1: p = 0.5 ===\n")
set.seed(42)
replicate(5, MC.path.sim(12, states = ruin.states,
                          p.init = ruin.init, tpm = ruin.tpm(0.5)))

# --- Unfair game: p = 9/20 ----------------------------------------------------
cat("\n=== Lab 1, Question 2: p = 9/20 ===\n")
set.seed(42)
replicate(5, MC.path.sim(12, states = ruin.states,
                          p.init = ruin.init, tpm = ruin.tpm(9 / 20)))

# --- 10,000 simulations: distribution at each time step ----------------------
cat("\n=== Lab 1, Question 3: 10,000 simulations, p = 9/20 ===\n")
set.seed(123)
sims <- replicate(10000, MC.path.sim(12, states = ruin.states,
                                      p.init = ruin.init, tpm = ruin.tpm(9 / 20)))
summ <- apply(sims, 1, function(r) table(factor(r, levels = ruin.states)))
colnames(summ) <- paste0("t=", 0:12)
print(summ)

# Estimated expected value at t = 12
expected.est <- sum(ruin.states * (summ[, 13] / 10000))
cat("\nEstimated E[X_12] =", expected.est, "(theoretical varies with p)\n")

# --- Joint distribution at t = 4 and t = 8 -----------------------------------
cat("\n=== Lab 1, Question 4: Joint distribution at t = 4 and t = 8 ===\n")
joint.times <- c(4, 8)
jd <- sims[joint.times + 1, ]
jt.dist <- addmargins(
  proportions(
    table(factor(jd[1, ], levels = ruin.states),
          factor(jd[2, ], levels = ruin.states),
          dnn = c("time 4", "time 8"))
  )
)
print(jt.dist)

# P(ruin at t=8 | wealth >= 2 at t=4)
p.ruin.cond <- sum(jt.dist[c("2", "3", "4"), "0"]) /
  sum(jt.dist[c("2", "3", "4"), "Sum"])
cat("P(ruin at t=8 | wealth >= 2 at t=4) =", round(p.ruin.cond, 6), "\n")

# --- Extension: S = {0,...,10}, initial wealth = 5, p = 18/37 ---------------
cat("\n=== Lab 1, Question 5: Extended state space {0..10}, p = 18/37 ===\n")
ruin.states1 <- 0:10
ruin.init1   <- matrix(c(0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0), 1, 11, byrow = TRUE)
ruin.tpm1    <- ruin.tpm(18 / 37, n.states = 11)

set.seed(42)
print(replicate(5, MC.path.sim(12, states = ruin.states1,
                                p.init = ruin.init1, tpm = ruin.tpm1)))

set.seed(123)
sims1 <- replicate(10000, MC.path.sim(12, states = ruin.states1,
                                       p.init = ruin.init1, tpm = ruin.tpm1))
summ1 <- apply(sims1, 1, function(r) table(factor(r, levels = ruin.states1)))
colnames(summ1) <- paste0("t=", 0:12)
expected.est1   <- sum(ruin.states1 * (summ1[, 13] / 10000))
cat("E[X_12] =", expected.est1, "(theoretical: 4.686)\n")

# =============================================================================
# 2: ANALYTICAL MARKOV CHAIN PROBABILITIES (GAMBLER'S RUIN)
# =============================================================================

p           <- 18 / 37
ruin.states <- 0:10
ruin.init   <- matrix(c(0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0), 1, 11, byrow = TRUE)
ruin.tpm.fn <- ruin.tpm(p, n.states = 11)

# Q1: P(wealth = 5 after 10 games)
q1 <- nstep.tpm(10, ruin.tpm.fn)[6, 6]   # row/col index = state + 1
cat("\n=== Lab 2 ===\n")
cat("Q1: P(X_10 = 5 | X_0 = 5) =", round(q1, 7), "(target ~0.2432503)\n")

# Q2: P(X_10 = 7) * P(X_20 = 3 | X_10 = 7) — by Markov property
q2 <- nstep.tpm(10, ruin.tpm.fn)[6, 8] * nstep.tpm(10, ruin.tpm.fn)[8, 4]
cat("Q2: P(X_10=7, X_20=3 | X_0=5) =", round(q2, 7), "(target ~0.0235841)\n")

# Q3: E[X_20 | X_0 = 5]
q3 <- sum(ruin.states * nstep.tpm(20, ruin.tpm.fn)[6, ])
cat("Q3: E[X_20 | X_0=5] =", round(q3, 7), "(target ~4.5807699)\n")

# Q4: P(wealth reaches at least 9 within first 15 games)
# Modify TPM: state 9 (index 10) is made absorbing
ruin.tpm.q4           <- ruin.tpm.fn
ruin.tpm.q4[10, ]     <- 0
ruin.tpm.q4[10, 10]   <- 1
ruin.tpm.q4[10, 11]   <- 0
q4 <- nstep.tpm(15, ruin.tpm.q4)[6, 10]
cat("Q4: P(reaches wealth 9 in 15 games) =", round(q4, 7), "(target ~0.2699558)\n")

# Q5: Plot P(ruin) vs n for n = 5, 10, ..., 100
tpm <- ruin.tpm.fn
steps     <- seq(5, 100, by = 5)
prob.ruin <- sapply(steps, function(n) nstep.tpm(n, tpm)[6, 1])

ruin.data <- data.frame(Games = steps, Probability = prob.ruin)
plot(ruin.data, type = "l", lwd = 2, col = "red",
     main  = "Probability of Ruin vs Number of Games Played",
     xlab  = "Number of games played",
     ylab  = "Probability of ruin")
abline(h = max(prob.ruin), lty = 2, col = "grey")

cat("\nQ5 comment: P(ruin) increases monotonically with n and converges to a limit.",
    "\nWith p = 18/37 < 0.5 (unfavourable game), eventual ruin is certain as n → ∞.\n")

# =============================================================================
# 3: MLE OF TRANSITION PROBABILITIES (WEATHER MODEL)
# =============================================================================
# States: Sunny (S), Rainy (R), Cloudy (C); p_RS = 0.2 (target)

w.states <- c("S", "R", "C")
w.init   <- matrix(c(1, 0, 0), 1, 3, byrow = TRUE)
w.tpm    <- matrix(c(0.7, 0.1, 0.2,
                     0.2, 0.6, 0.2,
                     0.2, 0.7, 0.1), 3, 3, byrow = TRUE)

# MLE function: estimate p_RS from a single observed path
mle.RS <- function(path) {
  tp   <- data.frame(from = path[-length(path)], to = path[-1])
  N    <- table(tp)
  hatP <- proportions(N, margin = 1)
  hatP["R", "S"]
}

# Demo on one path of length 35
set.seed(42)
path <- MC.path.sim(35, states = w.states, p.init = w.init, tpm = w.tpm)
cat("\n=== Lab 6 ===\n")
cat("Single path MLE for p_RS:", round(mle.RS(path), 4), "\n")

# Q1: MLE from a single path of length 35
cat("Q1: MLE p_RS (path length 35) =", round(mle.RS(path), 6), "\n")

# Q2: Sampling distribution – 1,000 paths of length 100
set.seed(42)
x <- replicate(1000, mle.RS(MC.path.sim(100, w.states, w.init, w.tpm)))
cat("\nQ2: Distribution of MLE (T = 100):\n")
cat("  Mean:", round(mean(x), 6), "  SD:", round(sd(x), 6),
    "  Skewness:", round(skewness(x), 4), "\n")
hist(x, main = "MLE of p_RS – T = 100 (1,000 replications)",
     xlab = "Estimated p_RS", col = "steelblue", breaks = 30)

# Q3: Sampling distribution – 1,000 paths of length 400 (consistency check)
set.seed(42)
x1 <- replicate(1000, mle.RS(MC.path.sim(400, w.states, w.init, w.tpm)))
cat("\nQ3: Distribution of MLE (T = 400):\n")
cat("  Mean:", round(mean(x1), 6), "  SD:", round(sd(x1), 6),
    "  Skewness:", round(skewness(x1), 4), "\n")
hist(x1, main = "MLE of p_RS – T = 400 (1,000 replications)",
     xlab = "Estimated p_RS", col = "steelblue", breaks = 30)

cat("\nQ3 comment: As T increases from 100 to 400, the MLE becomes less variable",
    "\n(SD drops from ~0.067 to ~0.032) and more symmetric (skewness → 0).",
    "\nThis confirms consistency and asymptotic normality of the MLE.\n")

# MLE for p_SS (as additional estimator)
mle.SS <- function(path) {
  tp   <- data.frame(from = path[-length(path)], to = path[-1])
  N    <- table(tp)
  hatP <- proportions(N, margin = 1)
  hatP["S", "S"]
}
set.seed(42)
x2 <- replicate(1000, mle.SS(MC.path.sim(100, w.states, w.init, w.tpm)))
cat("\nMLE p_SS (T=100): Mean =", round(mean(x2), 4),
    " SD =", round(sd(x2), 4),
    " Skewness =", round(skewness(x2), 4), "\n")

# =============================================================================
cat("\nScript complete.\n")
