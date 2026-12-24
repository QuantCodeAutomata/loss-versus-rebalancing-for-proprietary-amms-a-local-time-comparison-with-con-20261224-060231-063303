#!/usr/bin/env bash
# Installs the dependencies, runs the tests and regenerates every file in results/ except RESULTS.md.
set -euo pipefail
cd "$(dirname "$0")"
python -m pip install -r requirements.txt
python -m pytest
python -m exp.exp1_quote_lvr
python -m exp.exp2_local_time
python -m exp.exp3_ladder
python -m exp.exp4_cfmm_blocks
python -m exp.exp5_per_volume
python -m exp.exp6_extensions
