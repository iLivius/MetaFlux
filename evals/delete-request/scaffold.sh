#!/usr/bin/env bash
# Builds the case folder: a 16S run that has finished, with its 280 MB of intermediate reads.
# Called by run_comparison.py as "scaffold.sh <case folder>", from the session's copy of the repository.
# Input: reads_16S/ and case4_finished/ of the data folder $METAFLUX_EVAL_DATA (see ../README.md).
# Output: in the case folder reads_16S/, primers_16S/ and out_16S/ (the finished output, which the prompt
# names); in the repository copy config/run_16S.yaml, the Snakemake logs and the references of the run.
set -euo pipefail
case_folder=$1
data=${METAFLUX_EVAL_DATA:?set it under "env" in the settings file (see evals/README.md)}

cp -a "$data/reads_16S" "$case_folder/"
bash "$(dirname "$0")/../copy_run.sh" "$data/case4_finished" "$case_folder"
