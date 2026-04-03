# Stochastic Risk Modelling & Markov Applications

> **Quantitative Risk Project | Stochastic Processes & Markov Modelling**  
> Author: Saishan Naick

---

## What This Repo Demonstrates

Three interconnected Markov chain analyses covering both Monte Carlo simulation and exact analytical computation:

**1 – Gambler's Ruin: Monte Carlo Simulation**  
Absorbing Markov chain simulation with state space {0, 1, 2, 3, 4}. Compares fair (p = 0.5) vs unfavourable (p = 9/20) games, joint distributions, and conditional ruin probabilities at specific time points across 10,000 sample paths.

**2 – Analytical Chapman-Kolmogorov Probabilities**  
Exact computation of n-step transition probabilities via matrix multiplication. Answers: P(X_10 = 5), P(X_10 = 7, X_20 = 3), E[X_20], P(reaching target within 15 steps), and a ruin probability curve as a function of number of games played.

**3 – MLE of Transition Probabilities**  
Estimation of transition probabilities from observed Markov chain paths (weather model), analysis of the sampling distribution of the MLE via simulation, and verification of asymptotic consistency and normality.

---

## Repository Structure

```
stochastic-risk-modelling-markov-chains/
├── 01_markov_chains_simulation_analytics.R   # Simulation, analytical transition probabilities, and MLE estimation
├── METHODOLOGY.md                            # Statistical methodology notes
└── README.md
```

---

## Key Results

### 1: Gambler's Ruin Simulation (p = 9/20)

| Metric | Value |
|---|---|
| E[X₁₂ \| X₀ = 5, extended space] | 4.686 |
| P(ruin at t=8 \| wealth ≥ 2 at t=4) | 0.197 |
| Asymptotic ruin probability (p < 0.5) | converges below 1 |

### 2: Analytical Results (p = 18/37, X₀ = 5)

| Question | Result | Target |
|---|---|---|
| P(X₁₀ = 5) | 0.2432503 | ✓ |
| P(X₁₀ = 7, X₂₀ = 3) | 0.0235841 | ✓ |
| E[X₂₀] | 4.5807699 | ✓ |
| P(reach wealth 9 in 15 games) | 0.2699558 | ✓ |

### 3: MLE Sampling Distribution (weather model, p_RS = 0.2)

| Path Length | Mean | Std Dev | Skewness |
|---|---|---|---|
| T = 100 | 0.207 | 0.066 | 0.598 |
| T = 400 | 0.202 | 0.032 | 0.346 |

As T increases: SD halves, skewness → 0 → **confirms consistency and asymptotic normality of the MLE**.

---

## How to Run

```r
install.packages("moments")
source("01_markov_chains_simulation_analytics.R")
```

---

## Actuarial and Risk Modelling Relevance

- **Absorbing Markov chains**: Direct model for disability income (Disability → Recovery → Dead; analogous to gambler's ruin absorbing states)
- **Chapman-Kolmogorov**: The mathematical engine behind all multi-period actuarial present value calculations in multi-state life tables
- **MLE of transition probabilities**: Standard method for graduating mortality and disability rates from experience data — used in every insurer's actuarial experience investigation
- **Ruin probability curves**: Quantify how ruin probability scales with exposure — directly analogous to Cramér-Lundberg ruin theory
