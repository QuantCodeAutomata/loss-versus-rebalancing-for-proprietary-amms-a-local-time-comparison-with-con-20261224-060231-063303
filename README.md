# Loss-Versus-Rebalancing for Proprietary AMMs: A Local-Time Comparison with Constant-Function Market Makers

Santiago Di Paolo, Agustín Muñoz González and Juan Pablo Pinasco,
arXiv:2612.39489v1 (2026).

This repository replicates the numerical results of the paper and checks its
closed forms by quadrature and Monte Carlo. All inputs are analytical constants
and seeded synthetic data; no market data or API keys are needed.

## What is replicated

| Script | Content | Paper reference |
|---|---|---|
| `exp.exp1_quote_lvr` | Expected LVR of a two-sided quote, AS(L,h) | Lemma 1, Proposition 2, Table 1 |
| `exp.exp2_local_time` | Local-time representation of a two-atom quote | Proposition 1(b), Step 10 |
| `exp.exp3_ladder` | Never re-centred quote ladder against the continuous depth profile | Proposition 1(d) |
| `exp.exp4_cfmm_blocks` | Constant-product pool with fees and blocks | Equation (4), Table 4, Appendix B |
| `exp.exp5_per_volume` | Informed profit per unit of volume | Proposition 5, Table 3, Section 5.2 |
| `exp.exp6_extensions` | Uniform arrival, estimation error, competitive spread | Corollary 1, Remarks 2 and 3, Sections 5.3 and 6 |

Findings, verdicts and deviations are in [`results/RESULTS.md`](results/RESULTS.md).

## Setup

Python 3.10 or later.

```bash
python -m pip install -r requirements.txt
```

## Usage

Run everything (installs the dependencies, runs the tests, then the six
experiments):

```bash
bash reproduce.sh
```

Or run the parts separately from the repository root:

```bash
python -m pytest
python -m exp.exp1_quote_lvr
python -m exp.exp2_local_time
python -m exp.exp3_ladder
python -m exp.exp4_cfmm_blocks
python -m exp.exp5_per_volume
python -m exp.exp6_extensions
```

The experiments write CSV tables and PNG figures to `results/`, overwriting the
committed files. The numbers and verdicts in `results/RESULTS.md` are not
generated and have to be checked against the new files. Random generators are
seeded in `src/config.py`.

## Layout

```
src/       model code and parameters (config.py, paper_values.py)
exp/       one script per experiment
data/      synthetic data generator
tests/     unit and integration tests
results/   metrics, figures and RESULTS.md
```
