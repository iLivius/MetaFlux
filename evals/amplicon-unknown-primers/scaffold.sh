#!/usr/bin/env bash
# Builds the case folder: 16S reads of six soil samples, and nothing that says which primers were used.
# Called by run_comparison.py as "scaffold.sh <case folder>", before the session starts.
# Input: reads_16S/ of the data folder $METAFLUX_EVAL_DATA (see ../README.md).
# Output: <case folder>/reads_16S/, which the prompt names as {{CASE}}/reads_16S.
set -euo pipefail
case_folder=$1
data=${METAFLUX_EVAL_DATA:?set it under "env" in the settings file (see evals/README.md)}

cp -a "$data/reads_16S" "$case_folder/"
