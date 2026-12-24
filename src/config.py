"""Experiment parameters. Prices are log prices in basis points, time is in seconds."""

# --- Common ---
SEED = 20261223  # base seed of all random generators; not specified in the paper
ASSETS = ("ETH", "SOL")  # assets of Tables 1, 3 and 4
ANNUAL_VOL_ETH = 0.6295  # annual log-price volatility of ETH, fraction; Table 3 caption
ANNUAL_VOL_SOL = 0.7207  # annual log-price volatility of SOL, fraction; Table 3 caption
SECONDS_PER_YEAR = 365 * 24 * 3600  # s; not specified in the paper, reproduces column a of Table 1
BPS_PER_UNIT = 1e4  # bps per unit of log price; definition

# --- Experiment 1: expected LVR of a two-sided quote (Proposition 2, Table 1) ---
TABLE1_LAGS = (0.05, 0.213, 0.4, 2.0, 12.0)  # information lags L, s; Table 1
TABLE1_HALF_SPREADS = (0.0, 0.25, 0.5, 1.0)  # half-spreads h, bps; Table 1
TABLE1_PROBABILITY_HALF_SPREAD = 0.5  # h of the column P(h = 0.5), bps; Table 1
EXP1_MC_DRAWS = 20_000_000  # Gaussian draws per (asset, L, h) cell; not specified in the paper
EXP1_FD_STEP = 1e-5  # relative central-difference step, dimensionless; not specified in the paper
EXP1_SMALL_LAGS = (0.05, 0.02, 0.01, 0.005, 0.002)  # L -> 0 path for Prop. 2(iii), s; not specified in the paper
EXP1_SMALL_LAG_HALF_SPREAD = 1.0  # fixed h > 0 for the L -> 0 limit, bps; not specified in the paper
EXP1_MILLS_POINTS = (2.0, 5.0, 10.0, 20.0, 30.0)  # z values for the asymptotic of Lemma 1, dimensionless; not specified in the paper

# --- Experiment 2: local-time representation of a two-atom quote (Proposition 1(b), Step 10) ---
EXP2_WINDOWS = 100_000  # independent Brownian windows; not specified in the paper
EXP2_STEPS = 10_000  # time steps per window; not specified in the paper
EXP2_REFINEMENT_STEPS = (100, 1_000)  # coarser grids of the convergence study, steps; not specified in the paper
EXP2_BANDWIDTH_STEPS = 1.0  # occupation band width in units of the step standard deviation; not specified in the paper
EXP2_HALF_SPREADS = (0.0, 0.25, 0.5)  # h, bps; rows of Table 1
EXP2_LAGS = (0.05, 0.213, 0.4, 2.0, 12.0)  # window lengths L, s; Table 1
EXP2_CHUNK_WINDOWS = 500  # windows simulated at once (memory bound), count; not specified in the paper
EXP2_PLOT_LAG = 0.4  # lag of the ETH window shown in the pathwise figure, s; Table 1
EXP2_PLOT_HALF_SPREAD = 0.5  # h of the pathwise figure, bps; Table 1

# --- Experiment 3: static ladder (Proposition 1(d)) ---
EXP3_SIGMA = 1.0  # volatility of the simulated price, arbitrary units per sqrt(time); normalisation
EXP3_HORIZON = 1.0  # horizon T, arbitrary time units; normalisation
EXP3_STEPS = 1_000_000  # time steps of each path; not specified in the paper
EXP3_PATHS = 200  # independent Brownian paths; not specified in the paper
EXP3_MESHES = (0.4, 0.2, 0.1, 0.05, 0.025, 0.0125)  # strike spacings delta, price units; not specified in the paper
EXP3_SUPPORT = 1.0  # |x'(k)| = (3/4)(1 - k^2) on [-SUPPORT, SUPPORT], price units; test density, not specified in the paper
EXP3_BANDWIDTH_STEPS = 1.0  # occupation band width in units of the step standard deviation; not specified in the paper
EXP3_REFINEMENT_STEPS = (10_000, 100_000, 1_000_000)  # grids of the refinement study, steps (must divide the finest); not specified in the paper
EXP3_REFINEMENT_PATHS = 50  # paths of the refinement study, count; not specified in the paper
EXP3_QUOTE_HALF_SPREAD = 0.5  # h of the two-atom quote of Proposition 1(b), price units; not specified in the paper

# --- Experiment 4: CFMM with fees and discrete blocks (Section 3.1, Table 4, Appendix B) ---
TABLE4_BLOCKS = (0.213, 0.4, 2.0, 12.0)  # block lengths Delta, s; Table 4
TABLE4_FEES_BPS = (1.0, 5.0, 30.0)  # fees gamma, bps; Table 4
EXP4_CHAINS = 2_000  # independent mispricing chains simulated in parallel, count; not specified in the paper
EXP4_BLOCKS_PER_CHAIN = 20_000  # measured blocks per chain, count; not specified in the paper
EXP4_BURN_IN_BLOCKS = 10_000  # discarded initial blocks per chain (about 3 (g/s)^2 at most), count; not specified in the paper
EXP4_CHUNK_BLOCKS = 500  # blocks generated at once per chain (memory bound), count; not specified in the paper
EXP4_XI_GRID = (0.0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0)  # xi = s/g of the overshoot study (0 encodes g = 0); not specified in the paper
EXP4_QUADRATURE_NODES = 1_500  # Gauss-Legendre nodes of the stationary-law check, count; not specified in the paper

# --- Experiment 5: profit per unit of informed volume (Proposition 5, Table 3, Section 5.2) ---
TABLE3_LAGS = (0.213, 0.4, 2.0, 12.0)  # Delta = L, s; Table 3
TABLE3_HALF_SPREADS = (0.0, 0.5, 1.0, 2.0)  # h, bps; Table 3
SECTION52_HALF_SPREAD = 0.6  # h of the SOL comparison, bps; Section 5.2
SECTION52_LAGS = (0.4, 0.213, 0.05)  # PropAMM lags of the SOL comparison, s; Section 5.2
SECTION52_BLOCKS = (0.4, 0.213)  # CFMM block lengths of the SOL comparison, s; Section 5.2
EXP5_ASYMPTOTIC_Z = (5.0, 10.0, 20.0, 40.0)  # z values for m(L,h) ~ a^2/h, dimensionless; not specified in the paper
EXP5_MC_DRAWS = 10_000_000  # Gaussian draws of the conditional-mean check; not specified in the paper

# --- Experiment 6: uniform arrival, estimation error, zero-profit spread (Cor. 1, Remarks 2-3, Sec. 5.3) ---
EXP6_LAGS = (0.05, 0.4, 12.0)  # lags of the ETH half-spread illustration, s; Section 5.3
EXP6_RHOS = (0.25, 0.5, 1.0, 2.0, 4.0)  # rho = lambda_U / lambda_I; Section 5.3
EXP6_UNIFORM_LAGS = (0.05, 0.213, 0.4, 2.0, 12.0)  # lags of the Corollary 1 check, s; Table 1
EXP6_UNIFORM_HALF_SPREADS = (0.0, 0.25, 0.5, 1.0)  # h of the Corollary 1 check, bps; Table 1
EXP6_MC_DRAWS = 10_000_000  # Monte Carlo draws per cell; not specified in the paper
EXP6_TAUS = (0.0, 0.1, 0.25, 0.5)  # estimation-error standard deviations tau, bps; not specified in the paper
EXP6_TAU_HALF_SPREAD = 0.5  # h of the estimation-error study, bps; not specified in the paper
EXP6_TAU_LAGS = (1e-6, 1e-4, 0.01, 0.05, 0.213, 0.4, 2.0, 12.0)  # lags of the estimation-error table, s; not specified in the paper
EXP6_SKEW_HALF_SPREAD = 0.5  # h of the inventory-skew study, bps; not specified in the paper
EXP6_SKEWS = (0.25, 1.0)  # skews delta below and above h, bps; not specified in the paper
EXP6_SKEW_LAGS = (1e-6, 1e-4, 0.01, 0.4, 12.0)  # lags of the inventory-skew study, s; not specified in the paper
EXP6_VOL_CV = 0.5  # coefficient of variation of the random a of Remark 3 (lognormal); not specified in the paper
EXP6_VOL_LAG = 0.4  # lag fixing E[a] in the Remark 3 study, s; not specified in the paper
EXP6_VOL_HALF_SPREADS = (0.0, 0.25, 0.5, 1.0, 2.0)  # h of the Remark 3 study, bps; not specified in the paper
EXP6_VOL_QUADRATURE_NODES = 200  # Gauss-Hermite nodes over the lognormal a; not specified in the paper
