# Methodology Notes: Markov Chains, Simulation & MLE

## Overview

This document outlines the mathematical and statistical methodology underlying discrete-time Markov chain models implemented for risk modelling applications, including simulation, analytical transition probabilities, and parameter estimation.

---

## 1. Markov Chains: Core Framework

A **discrete-time Markov chain (DTMC)** is a stochastic process {X_n} with state space S = {s₁, ..., sₖ} satisfying the **Markov property**:

$$P(X_{n+1} = j \mid X_n = i, X_{n-1}, \ldots, X_0) = P(X_{n+1} = j \mid X_n = i) = p_{ij}$$

The one-step transition probabilities p_{ij} form the **transition probability matrix (TPM)** P.

### Chapman-Kolmogorov Equation

The n-step transition matrix is computed by repeated matrix multiplication:

$$P^{(n)} = P^n \quad \text{(n-th matrix power)}$$

Implemented recursively in R:
```r
nstep.tpm <- function(n, tpm) {
  if (n == 1) return(tpm) else return(tpm %*% nstep.tpm(n-1, tpm))
}
```

---

## 2. Gambler's Ruin: Absorbing Markov Chain

### State Space & Structure

State space S = {0, 1, ..., N} where:
- State 0: absorbing (ruin)
- State N: absorbing (goal reached — "doubling")
- States 1,...,N-1: transient (active play)

Transition probabilities:
$$p_{i,i+1} = p, \quad p_{i,i-1} = 1-p, \quad i = 1, \ldots, N-1$$

### Theoretical Ruin Probability

For the unfair game (p ≠ 0.5), starting from wealth i:

$$\psi_i = \frac{(q/p)^i - (q/p)^N}{1 - (q/p)^N}$$

where q = 1 - p. As n → ∞, the simulated ruin probability converges to ψᵢ — confirming simulation validity.

### Monte Carlo Simulation Strategy

1. Fix starting state and TPM
2. Simulate path using `sample.int()` at each step
3. Replicate 10,000 times
4. Estimate probabilities as proportions from the ensemble

**10,000 replications** is sufficient for 3-decimal precision in probability estimation (SE ≈ √(p(1-p)/10000) ≤ 0.005).

### Joint Distribution at Two Time Points

The joint probability P(X_t₁ = a, X_t₂ = b) from simulation:

$$\hat{P}(X_{t_1} = a, X_{t_2} = b) = \frac{\text{number of paths with } X_{t_1} = a \text{ and } X_{t_2} = b}{10{,}000}$$

**Conditional probability** (ruin at t₂ given non-absorbed at t₁):

$$P(X_{t_2} = 0 \mid X_{t_1} \geq 2) = \frac{P(X_{t_2} = 0, X_{t_1} \geq 2)}{P(X_{t_1} \geq 2)}$$

---

## 3. Analytical Probabilities: Key Results

For p = 18/37, starting wealth 5, state space {0,...,10}:

| Quantity | Formula | Result |
|---|---|---|
| P(X₁₀ = 5) | P^10[6,6] | 0.2432503 |
| P(X₁₀=7, X₂₀=3) | P^10[6,8] × P^10[8,4] | 0.0235841 |
| E[X₂₀] | Σⱼ j · P^20[6,j+1] | 4.5807699 |
| P(reach ≥9 in 15) | Modified P^15[6,10] | 0.2699558 |

The **Markov property** justifies the factorisation:
P(X₁₀=7, X₂₀=3) = P(X₁₀=7 | X₀=5) × P(X₂₀=3 | X₁₀=7)

P(X₂₀=3 | X₁₀=7) = P^10[8,4] — the same 10-step matrix, because the chain is time-homogeneous.

---

## 4. MLE of Transition Probabilities

### Estimator

Given an observed path x₀, x₁, ..., x_T from a Markov chain, the MLE of p_{ij} is:

$$\hat{p}_{ij} = \frac{N_{ij}}{\sum_k N_{ik}} = \frac{N_{ij}}{N_{i \cdot}}$$

where N_{ij} = number of one-step transitions from state i to state j. This is simply the observed **transition frequency** — the empirical proportion.

### Asymptotic Properties

As T → ∞, the MLE satisfies:
1. **Consistency**: $\hat{p}_{ij} \xrightarrow{p} p_{ij}$
2. **Asymptotic normality**: $\sqrt{N_{i\cdot}}(\hat{p}_{ij} - p_{ij}) \xrightarrow{d} N(0, p_{ij}(1-p_{ij}))$

**Empirical verification**: For p_RS (weather model, true value = 0.2):

| Path Length T | Mean(p̂) | SD(p̂) | Skewness |
|---|---|---|---|
| 100 | 0.207 | 0.066 | 0.598 |
| 400 | 0.202 | 0.032 | 0.346 |

SD drops by approximately 1/√4 = 0.5 as T quadruples (√T convergence rate). Skewness → 0 as T → ∞ (normality). Both confirmed in simulation.

### Actuarial & Risk Modelling Relevance

The MLE of transition probabilities is how actuaries **graduate mortality and morbidity rates** from experience data:
- Exposed-to-risk = N_{i·} (time spent in state i)
- Observed transitions = N_{ij} (number of deaths/disabilities from state i)
- Estimated rate = N_{ij}/N_{i·}

This is the foundation of **experience investigations** at every life insurer, reinsurer, and pension fund.

---

## 5. Ruin Probability vs Number of Games: Interpretation

The plot of P(ruin by game n) vs n shows:
- **Monotone increasing**: More games = more opportunities for ruin
- **Asymptotic convergence**: The curve levels off as n → ∞
- **Limiting value < 1** when p > 0.5 (favourable game); **limiting value = 1** when p ≤ 0.5

For p = 18/37 < 0.5 (unfavourable to the player):
$$\psi_5 = \frac{(q/p)^5 - (q/p)^{10}}{1 - (q/p)^{10}} \quad \text{(theoretical finite-horizon)} \to 1 \text{ as } n \to \infty$$

This mirrors the **infinite-horizon ruin problem in the Cramér-Lundberg model** — the probability of eventual ruin approaches 1 if the safety loading θ ≤ 0.
