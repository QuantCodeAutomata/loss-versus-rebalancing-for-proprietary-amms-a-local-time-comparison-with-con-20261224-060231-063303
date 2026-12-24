# Guide for coding agents and contributors

Replication of Di Paolo, Muñoz González and Pinasco, *Loss-Versus-Rebalancing
for Proprietary AMMs: A Local-Time Comparison with Constant-Function Market
Makers*, arXiv:2612.39489v1 (2026).

## Layout

- `src/gaussian.py`: φ, Φ̄, ψ, the Gaussian call of Lemma 1 and M(z).
- `src/quote.py`: AS(L,h), its derivatives and extensions, profit per volume,
  zero-profit spread.
- `src/local_time.py`: occupation and Tanaka estimators, two-atom windows.
- `src/ladder.py`: quote ladder and continuous-depth LVR (Proposition 1(d)).
- `src/cfmm.py`: block dynamics of the constant-product pool (Appendix B).
- `src/report.py`: verdicts, tables and figures.
- `src/config.py`: all experiment parameters.
- `src/paper_values.py`: values printed in the paper, used for comparison.
- `exp/`: one script per experiment; `data/generate_synthetic.py`: all random
  input; `tests/`: pytest; `results/`: CSV, PNG and `RESULTS.md`.

## Commands

```bash
python -m pip install -r requirements.txt
python -m pytest
python -m exp.exp1_quote_lvr
python -m exp.exp2_local_time
python -m exp.exp3_ladder
python -m exp.exp4_cfmm_blocks
python -m exp.exp5_per_volume
python -m exp.exp6_extensions
bash reproduce.sh
```

The experiment commands run the full configuration; there are no reduced modes.
`python -m pytest -m "not market_data"` selects the whole suite, since no test
uses market data.

## Conventions

- Parameters only in `src/config.py`, each with meaning, unit and source.
- Synthetic data only through `data/generate_synthetic.py`, with seeded
  generators.
- Units: bps of log price or notional, seconds, 365-day year.
- Tests live in `tests/` and use small synthetic inputs.
- No market data is used, so no API keys are needed. Any key would belong in an
  uncommitted `.env`.
- A rerun overwrites the files in `results/`. The numbers and verdicts in
  `results/RESULTS.md` must then be checked against the new files and updated by
  hand.
