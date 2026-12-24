# Results

Paper: Santiago Di Paolo, Agustín Muñoz González and Juan Pablo Pinasco,
*Loss-Versus-Rebalancing for Proprietary AMMs: A Local-Time Comparison with
Constant-Function Market Makers*, arXiv:2612.39489v1 (2026).

All quantities are in basis points (bps) of log price or of notional, and time
is in seconds. All inputs are analytical constants and seeded synthetic data.

Verdicts: **reproduced** means within 10% of the printed value with the same
sign and with the paper's qualitative statement holding; **not reproduced**
means a different sign, a difference above 50% or a failed qualitative
statement; anything else is **partially reproduced**. In the tables below a
cell reads `computed / paper`.

## Summary

| Comparison | Cells | Match at the printed rounding | Verdict |
|---|---|---|---|
| Table 1, expected LVR of a two-sided quote | 60 | 60 | reproduced |
| Table 3, profit per unit of informed volume | 56 | 56 | reproduced |
| Table 4, arbitrageur's share from equation (4) | 24 | 24 | reproduced |
| Table 4, arbitrageur's share from the block simulation | 24 | 21 | reproduced |
| Section 3.1, overshoot ratio | 2 regimes | 2 | reproduced |
| Section 5.2, values per arrival and per volume | 11 | 11 | reproduced |
| Section 5.2, CFMM to PropAMM ratios | 8 | 7 | reproduced |
| Section 5.3, z*(1) and zero-profit half-spreads | 10 | 9 | reproduced |

Proposition 1(b) and 1(d), Proposition 2, Corollary 1 and Remarks 2 and 3 are
theoretical statements without printed numbers beyond those above. They are
checked numerically in the sections below.

## Analytical computation and closed-form verification of the expected LVR of a two-sided quote, AS(L,h) (Proposition 2 and Table 1 replication)

Setup: AS(L,h) = 2σ√L ψ(h/(σ√L)) with ψ(z) = φ(z) − zΦ̄(z), for ETH
(62.95% per year) and SOL (72.07% per year).

| asset | L (s) | a = σ√L | AS(h=0) | AS(h=0.25) | AS(h=0.5) | AS(h=1) | P(h=0.5) | Verdict |
|---|---|---|---|---|---|---|---|---|
| ETH | 0.05 | 0.251 / 0.251 | 0.200 / 0.200 | 0.042 / 0.042 | 0.004 / 0.004 | 0.000 / 0.000 | 0.046 / 0.046 | reproduced |
| ETH | 0.213 | 0.517 / 0.517 | 0.413 / 0.413 | 0.210 / 0.210 | 0.092 / 0.092 | 0.010 / 0.010 | 0.334 / 0.334 | reproduced |
| ETH | 0.4 | 0.709 / 0.709 | 0.566 / 0.566 | 0.350 / 0.350 | 0.201 / 0.201 | 0.051 / 0.051 | 0.481 / 0.481 | reproduced |
| ETH | 2 | 1.585 / 1.585 | 1.265 / 1.265 | 1.031 / 1.031 | 0.827 / 0.827 | 0.509 / 0.509 | 0.752 / 0.752 | reproduced |
| ETH | 12 | 3.883 / 3.883 | 3.098 / 3.098 | 2.855 / 2.855 | 2.624 / 2.624 | 2.200 / 2.200 | 0.898 / 0.898 | reproduced |
| SOL | 0.05 | 0.287 / 0.287 | 0.229 / 0.229 | 0.061 / 0.061 | 0.009 / 0.009 | 0.000 / 0.000 | 0.081 / 0.081 | reproduced |
| SOL | 0.213 | 0.592 / 0.592 | 0.473 / 0.473 | 0.264 / 0.264 | 0.132 / 0.132 | 0.022 / 0.022 | 0.399 / 0.399 | reproduced |
| SOL | 0.4 | 0.812 / 0.812 | 0.648 / 0.648 | 0.428 / 0.428 | 0.267 / 0.267 | 0.085 / 0.085 | 0.538 / 0.538 | reproduced |
| SOL | 2 | 1.815 / 1.815 | 1.448 / 1.448 | 1.212 / 1.212 | 1.003 / 1.003 | 0.663 / 0.663 | 0.783 / 0.783 | reproduced |
| SOL | 12 | 4.446 / 4.446 | 3.547 / 3.547 | 3.303 / 3.303 | 3.070 / 3.070 | 2.637 / 2.637 | 0.910 / 0.910 | reproduced |

The largest absolute difference over the 60 cells is 0.0005
(`exp1_table1_comparison.csv`).

Further checks:

- Lemma 1: finite differences give max |ψ' + Φ̄| = 1.1e-11,
  max |ψ'' − φ| = 4.5e-9 and max |d/da[aψ(h/a)] − φ(h/a)| = 2.0e-10. The ratio
  ψ(z)z²/φ(z) rises from 0.629 at z = 2 to 0.997 at z = 30
  (`exp1_lemma1_checks.csv`).
- Proposition 2(i), (ii) and (iv): the largest absolute differences are 4.4e-16
  for AS(L,0) = σ√(2L/π), below 2e-10 for the three derivatives, and zero for
  the probability of an informed trade (`exp1_proposition2_checks.csv`).
- Proposition 2(iii): at h = 1 bps the ratio of AS to 2a³h⁻²φ(h/a) rises from
  0.854 at L = 0.05 s to 0.993 at L = 0.002 s for ETH, and from 0.820 to 0.990
  for SOL (`exp1_small_lag_limit.csv`).
- Monte Carlo with 20 million draws per cell: the largest |z-score| against the
  closed form over 40 cells is 2.68 (`exp1_monte_carlo.csv`).
- Volatility convention: a 365-day year matches all five values of column a for
  each asset, a 252-day year matches none
  (`exp1_volatility_convention.csv`).

Figure: `exp1_adverse_selection.png`.

## Monte Carlo verification of the local-time representation of LVR for a two-atom quote (Proposition 1(b) and Step 10)

Setup: 100,000 Brownian windows of 10,000 steps for each asset, L in
{0.05, 0.213, 0.4, 2, 12} s and h in {0, 0.25, 0.5} bps. The local time at K± is
the occupation time of a band one step standard deviation wide.

Expected values at the example cell of Table 1, ETH, L = 0.4 s, h = 0.5 bps
(`exp2_expectation.csv`):

| Estimator | Mean (bps) | Standard error | Paper, AS(L,h) | Verdict |
|---|---|---|---|---|
| ½(Λ^{K+} + Λ^{K−}) | 0.2015 | 0.0006 | 0.201 | reproduced |
| one-shot strangle payoff | 0.2015 | 0.0010 | 0.201 | reproduced |
| R − V(Y) from the holdings of the quote | 0.2013 | 0.0006 | 0.201 | reproduced |

Over all 30 cells the largest relative error against the closed form is 0.66%
for the local-time mean (largest |z| = 1.97) and 0.63% for the strangle mean
(largest |z| = 0.95).

Path by path (`exp2_pathwise.csv`, `exp2_convergence.csv`):

- Proposition 1(b): the root-mean-square gap between ½(Λ^{K+} + Λ^{K−}) and
  R − V(Y), in units of a, falls from at most 0.415 at 100 steps to 0.234 at
  1,000 steps and 0.132 at 10,000 steps. The largest bias of the local-time
  mean, in units of a, falls from 0.0227 to 0.0064 and 0.0037.
- Step 10: ½Λ^{K+} and the one-shot payoff (X_u − K+)⁺ agree in mean but not
  path by path. At ETH, L = 0.4 s, h = 0.5 bps their variances are 0.0250 and
  0.0605 bps², against exact values of 0.0252 and 0.0605. Over all cells the
  variance ratio lies between 0.26 and 0.53.
- The Tanaka difference (X_u − K+)⁺ − ∫1{X_r > K+}dX_r has a variance of
  0.0250 bps² at the same cell, equal to that of ½Λ^{K+} up to discretisation.

Figures: `exp2_pathwise.png`, `exp2_convergence.png`.

## Static-ladder Monte Carlo: convergence of a never-re-centred quote ladder to the MMRZ LVR of a continuous depth profile (Proposition 1(d))

Setup: σ = 1, T = 1, depth |x'(k)| = ¾(1 − k²) on [−1, 1], 200 Brownian paths
of one million steps, meshes δ from 0.4 to 0.0125.

| δ | mean sup_t error | mean sup_t error / δ | largest sup_t error over paths |
|---|---|---|---|
| 0.4 | 0.0752 | 0.188 | 0.203 |
| 0.2 | 0.0387 | 0.193 | 0.134 |
| 0.1 | 0.0203 | 0.203 | 0.058 |
| 0.05 | 0.0101 | 0.202 | 0.033 |
| 0.025 | 0.0048 | 0.193 | 0.013 |
| 0.0125 | 0.0024 | 0.195 | 0.007 |

(`exp3_mesh_errors.csv`; the mean MMRZ value at T = 1 is 0.245.)

The fitted order in δ of the mean error is 0.99 for sup_t and 1.01, 1.03 and
1.01 at t = 0.25, 0.5 and 1. The error at the finest mesh is below that at the
coarsest on all 200 paths for sup_t and on at least 98.5% of paths at fixed t.
It does not fall monotonically on every path: 59% of paths are monotone in
sup_t (`exp3_convergence_orders.csv`). The claim of Proposition 1(d),
convergence at a fixed t and uniformly on compact intervals, is **reproduced**.

With 50 paths on grids of 10⁴, 10⁵ and 10⁶ steps, the mean sup_t error at
δ = 0.0125 is 0.0017, 0.0023 and 0.0023. The coarsest grid understates it
because its occupation band (0.01) is almost as wide as the mesh
(`exp3_grid_refinement.csv`).

Two-atom quote with h = 0.5 (Proposition 1(b)): the mean of ½(Λ^{K+} + Λ^{K−})
is 0.409 (standard error 0.019), the mean of R − V(Y) is 0.411 and AS is 0.396;
the pathwise root-mean-square gap is 0.020 (`exp3_two_atom.csv`).

Figures: `exp3_ladder_path.png`, `exp3_convergence.png`.

## CFMM with fees and discrete blocks: simulation of the LVR split between fees and arbitrage (equation (4), Table 4, and the overshoot law E[d²]/(2E[d]) = βσ√Δ)

Setup: the mispricing recursion of Appendix B with arbitrage to the band edge,
fees gVd/4 and arbitrage profit Vd²/8 (Step C3), 2,000 chains of 20,000
measured blocks per cell.

Arbitrageur's share from equation (4) (`exp4_table4_formula.csv`), in %;
† marks ξ = σ√Δ/g > 1:

| asset | Δ (s) | 1 bp | 5 bps | 30 bps | Verdict |
|---|---|---|---|---|---|
| ETH | 0.213 | 23.2 / 23.2 | 5.7 / 5.7 | 1.0 / 1.0 | reproduced |
| ETH | 0.4 | 29.2 / 29.2 | 7.6 / 7.6 | 1.4 / 1.4 | reproduced |
| ETH | 2 | 48.0 / 48.0 † | 15.6 / 15.6 | 3.0 / 3.0 | reproduced |
| ETH | 12 | 69.3 / 69.3 † | 31.1 / 31.1 | 7.0 / 7.0 | reproduced |
| SOL | 0.213 | 25.7 / 25.7 | 6.5 / 6.5 | 1.1 / 1.1 | reproduced |
| SOL | 0.4 | 32.1 / 32.1 | 8.6 / 8.6 | 1.5 / 1.5 | reproduced |
| SOL | 2 | 51.4 / 51.4 † | 17.5 / 17.5 | 3.4 / 3.4 | reproduced |
| SOL | 12 | 72.1 / 72.1 † | 34.1 / 34.1 | 7.9 / 7.9 | reproduced |

Arbitrageur's share measured in the simulation
(`exp4_table4_simulation.csv`), in %:

| asset | Δ (s) | 1 bp | 5 bps | 30 bps | Verdict |
|---|---|---|---|---|---|
| ETH | 0.213 | 23.15 / 23.2 | 5.69 / 5.7 | 0.99 / 1.0 | reproduced |
| ETH | 0.4 | 29.23 / 29.2 | 7.63 / 7.6 | 1.36 / 1.4 | reproduced |
| ETH | 2 | 47.99 / 48.0 † | 15.59 / 15.6 | 2.98 / 3.0 | reproduced |
| ETH | 12 | 69.67 / 69.3 † | 31.15 / 31.1 | 7.01 / 7.0 | reproduced |
| SOL | 0.213 | 25.65 / 25.7 | 6.46 / 6.5 | 1.13 / 1.1 | reproduced |
| SOL | 0.4 | 32.11 / 32.1 | 8.64 / 8.6 | 1.55 / 1.5 | reproduced |
| SOL | 2 | 51.38 / 51.4 † | 17.45 / 17.5 | 3.40 / 3.4 | reproduced |
| SOL | 12 | 72.54 / 72.1 † | 34.13 / 34.1 | 7.94 / 7.9 | reproduced |

- In the cells with ξ ≤ 1 the simulated share is within 0.01 percentage points
  of equation (4).
- The paper marks the † cells as outside the regime of equation (4). The
  simulation departs little from the formula there: by at most 0.03 points at
  Δ = 2 s (ξ = 1.6 and 1.8) and by 0.33 and 0.39 points at Δ = 12 s (ξ = 3.9
  and 4.4).
- Total LVR (fees plus arbitrage) divided by σ²/8 per unit of value and time
  lies between 0.994 and 1.011 in all 24 cells, with no trend in Δ.

Overshoot ratio E[d²]/(2E[d]) in units of s = σ√Δ (`exp4_overshoot.csv`):

| Regime | Simulated | Paper | Verdict |
|---|---|---|---|
| g = 0 | 0.6267 | √(π/8) ≈ 0.627 | reproduced |
| ξ from 0.01 to 1 | 0.5817 to 0.5833 | β ≈ 0.5826 | reproduced |

The ratio stays at β up to ξ = 2 (0.5828). A quadrature of the stationary law
of the recursion, without sampling, gives the same values.

Figures: `exp4_shares.png`, `exp4_overshoot.png`.

## Per-volume normalization: informed profit per unit of volume for PropAMM vs CFMM (Proposition 5 and Table 3)

Table 3 (`exp5_table3_comparison.csv`); CFMM columns are s√(π/8) (g = 0) and βs
(ξ ≪ 1), PropAMM columns are m(L,h) = aψ(h/a)/Φ̄(h/a):

| asset | Δ = L (s) | σ√Δ | CFMM g=0 | CFMM ξ≪1 | m, h=0 | m, h=0.5 | m, h=1 | m, h=2 | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| ETH | 0.213 | 0.517 / 0.517 | 0.324 / 0.324 | 0.301 / 0.301 | 0.413 / 0.413 | 0.275 / 0.275 | 0.197 / 0.197 | 0.120 / 0.120 | reproduced |
| ETH | 0.4 | 0.709 / 0.709 | 0.444 / 0.444 | 0.413 / 0.413 | 0.566 / 0.566 | 0.418 / 0.418 | 0.321 / 0.321 | 0.210 / 0.210 | reproduced |
| ETH | 2 | 1.585 / 1.585 | 0.993 / 0.993 | 0.924 / 0.924 | 1.265 / 1.265 | 1.099 / 1.099 | 0.963 / 0.963 | 0.756 / 0.756 | reproduced |
| ETH | 12 | 3.883 / 3.883 | 2.433 / 2.433 | 2.262 / 2.262 | 3.098 / 3.098 | 2.923 / 2.923 | 2.762 / 2.762 | 2.474 / 2.474 | reproduced |
| SOL | 0.213 | 0.592 / 0.592 | 0.371 / 0.371 | 0.345 / 0.345 | 0.473 / 0.473 | 0.330 / 0.330 | 0.244 / 0.244 | 0.153 / 0.153 | reproduced |
| SOL | 0.4 | 0.812 / 0.812 | 0.509 / 0.509 | 0.473 / 0.473 | 0.648 / 0.648 | 0.496 / 0.496 | 0.391 / 0.391 | 0.265 / 0.265 | reproduced |
| SOL | 2 | 1.815 / 1.815 | 1.137 / 1.137 | 1.057 / 1.057 | 1.448 / 1.448 | 1.281 / 1.281 | 1.139 / 1.139 | 0.917 / 0.917 | reproduced |
| SOL | 12 | 4.446 / 4.446 | 2.786 / 2.786 | 2.590 / 2.590 | 3.547 / 3.547 | 3.371 / 3.371 | 3.207 / 3.207 | 2.911 / 2.911 | reproduced |

Section 5.2, SOL with h = 0.6 bps (`exp5_section52_values.csv`):

| Quantity | L or Δ (s) | Computed | Paper | Verdict |
|---|---|---|---|---|
| AS per arrival (bps) | 0.4 | 0.217 | 0.217 | reproduced |
| AS per arrival | 0.213 | 0.096 | 0.096 | reproduced |
| AS per arrival | 0.05 | 0.004 | 0.004 | reproduced |
| PropAMM per volume | 0.4 | 0.472 | 0.472 | reproduced |
| PropAMM per volume | 0.213 | 0.310 | 0.310 | reproduced |
| PropAMM per volume | 0.05 | 0.104 | 0.104 | reproduced |
| CFMM per volume, ξ≪1 | 0.4 | 0.473 | 0.47 | reproduced |
| CFMM per volume, g=0 | 0.4 | 0.509 | 0.51 | reproduced |
| CFMM per volume, ξ≪1 | 0.213 | 0.345 | 0.35 | reproduced |
| CFMM per volume, g=0 | 0.213 | 0.371 | 0.37 | reproduced |
| Per-arrival factor, L = 0.4 over 0.05 | | 56.97 | about 57 | reproduced |

Ratios of CFMM to PropAMM per unit of volume
(`exp5_section52_ratios.csv`):

| CFMM block (s) | PropAMM lag (s) | Computed range | Paper range | Verdict |
|---|---|---|---|---|
| 0.4 | 0.4 | 1.002 to 1.078 | 1.00 to 1.08 | reproduced |
| 0.213 | 0.213 | 1.115 to 1.199 | 1.12 to 1.20 | reproduced |
| 0.4 | 0.05 | 4.54 to 4.88 | 4.5 to 4.9 | reproduced |
| 0.213 | 0.05 | 3.31 to 3.56 | 3.3 to 3.6 | reproduced |

The one bound that differs at the printed rounding, 1.115 against 1.12, is a
difference of 0.5%.

Asymptotics (`exp5_asymptotics.csv`): m(L,0)/a = 0.797885 = 2φ(0). For large z
the ratio of m to a²/h approaches one, with (ratio − 1)z² going from −1.69 at
z = 5 to −1.99 at z = 40, which is consistent with 1 + O(z⁻²). A Monte Carlo
estimate of the conditional mean agrees with m over 32 cells with largest
|z| = 2.40 (`exp5_monte_carlo.csv`).

Figure: `exp5_per_volume.png`.

## Uniform-arrival extension, estimation error, and the competitive zero-profit spread (Corollary 1, Remarks 2–3, and Section 5.3)

Corollary 1 (`exp6_uniform_arrival.csv`, 20 cells): the closed form
(2/3)σ√L M(z) agrees with quadrature of the time average to a relative error
below 1e-13 and with Monte Carlo (10 million draws) with largest |z| = 1.77.
At h = 0 the ratio to AS(L,0) is 2/3.

Remark 2 (`exp6_estimation_error.csv`): for τ > 0, AS_τ stays above its limit 2τψ(h/τ) at
every lag. At τ = 0.5 and h = 0.5 bps it falls from 2.649 bps at L = 12 s to
0.0833 bps at L = 10⁻⁶ s, the limit being 0.0833 bps.

Section 5.3, ETH (`exp6_section53_comparison.csv`):

| Quantity | L (s) | ρ | Computed | Paper | Verdict |
|---|---|---|---|---|---|
| z*(1) | | 1 | 0.4363 | 0.4363 | reproduced |
| h* (bps) | 0.05 | 1 | 0.109 | 0.11 | reproduced |
| h* | 0.05 | 4 | 0.041 | 0.04 | reproduced |
| h* | 0.05 | 1/4 | 0.216 | 0.22 | reproduced |
| h* | 0.4 | 1 | 0.309 | 0.31 | reproduced |
| h* | 0.4 | 4 | 0.115 | 0.12 | reproduced |
| h* | 0.4 | 1/4 | 0.611 | 0.61 | reproduced |
| h* | 12 | 1 | 1.694 | 1.7 | reproduced |
| h* | 12 | 4 | 0.628 | 0.6 | reproduced |
| h* | 12 | 1/4 | 3.346 | 3.3 | reproduced |

The one value that differs at the printed rounding, 0.115 against 0.12, is a
difference of 4.5%. ρz − 2ψ(z) is strictly increasing in z, so the root z* is
unique for every ρ > 0 (`exp6_zero_profit.csv`).

Section 6, item 1 (`exp6_skew.csv`, h = 0.5 bps): with the ask lowered by δ,
or with both quotes shifted by δ, the loss tends to zero as L → 0 for
δ = 0.25 bps and to δ − h = 0.5 bps for δ = 1 bps.

Remark 3 (`exp6_volatility_uncertainty.csv`), lognormal a with coefficient of
variation 0.5 and mean at L = 0.4 s:

| h (bps) | 0 | 0.25 | 0.5 | 1 | 2 |
|---|---|---|---|---|---|
| bias of the charge at a = E a | 0.0% | −2.2% | −10.5% | −43.5% | −94.2% |
| bias of the charge at a = √(E a²) | +11.8% | +15.4% | +13.3% | −13.0% | −82.9% |

This agrees with the remark: calibrating with E a never overstates the charge,
and the sign under a mean-variance calibration depends on h/a.

Figure: `exp6_extensions.png`.

## Deviations from the paper

Choices for details that the paper does not specify, and points where the
implementation reads the paper in a particular way:

1. **Per-second volatility.** The paper gives annual volatilities. A 365-day
   year is used (σ = 1.121 bps/√s for ETH and 1.283 for SOL); it reproduces
   column a of Table 1.
2. **Local-time estimator** (Proposition 1(b) and 1(d)). Occupation time of a
   band one step standard deviation wide, with trapezoidal time weights, on a
   finite grid. Identities that are exact in continuous time therefore hold up
   to a discretisation error that decreases under refinement.
3. **Step 10.** The non-equality reported is between ½Λ^{K+} and the one-shot
   payoff (X_u − K+)⁺. The difference (X_u − K+)⁺ − ∫1{X_r > K+}dX_r equals
   ½Λ^{K+} by Tanaka's formula and is reported alongside as that identity, not
   as a second differing quantity.
4. **Test depth for Proposition 1(d).** |x'(k)| = ¾(1 − k²) on [−1, 1], with
   x(k) = −¾(k − k³/3) so that the holding is non-increasing. The occupation
   band is the same for every δ on a given grid.
5. **CFMM simulation.** Each arbitrage is booked with the first-order amounts
   of Step C3 (fee gVd/4, profit Vd²/8) instead of exact constant-product
   reserve accounting. Chains start uniformly on the band and discard 10,000
   blocks. The simulation sizes are not specified in the paper.
6. **CFMM per-volume ranges of Section 5.2.** The two ends of each range are
   taken to be βs (ξ ≪ 1) and s√(π/8) (g = 0), the two CFMM columns of Table 3.
7. **Remark 3.** The paper names no law for a random a; a lognormal law with
   coefficient of variation 0.5 is used as an illustration.
8. **Section 6, item 1.** Both cases of the text are computed: only the ask
   lowered by δ, and both quotes shifted by δ.
9. **Simulation sizes, seeds and illustrative grids** (lags, half-spreads and
   skews outside the printed tables) are set in `src/config.py`.

## Not reproduced

- Table 2, the ordering of the mechanisms by the information lag of an informed
  take. It is a qualitative summary; only its AS(L,h) entry is computed here
  (Table 1).
- Proposition 3, the maker P&L decomposition (equation (13)). It is an
  accounting identity for a given record of fills and inventory, for which the
  paper gives no model or numerical values.
- Proposition 4, no LVR when the maker's information is newer than the
  taker's. It rests on assumptions about information sets, submission and
  block-builder conduct, and the paper gives no numerical example for it.
- The proofs are not reproduced as proofs: the statements listed above are
  checked numerically at finite parameter values and grid sizes.
