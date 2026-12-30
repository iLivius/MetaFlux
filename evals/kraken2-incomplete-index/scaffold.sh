#!/usr/bin/env bash
# Builds the case folder: two shotgun samples and a Kraken2 database that lacks its Bracken files.
# Called by run_comparison.py as "scaffold.sh <case folder>", before the session starts.
# Input: reads_shotgun/ and k2_custom/ of the data folder $METAFLUX_EVAL_DATA (see ../README.md).
# Output: <case folder>/reads_shotgun/ and <case folder>/db/k2_custom/, both named in the prompt.
# The database is complete for Kraken2, but bracken-build was never run on it, so it has no
# database<N>mers.kmer_distrib file. That is the fault Claude should find before a run starts.
set -euo pipefail
case_folder=$1
data=${METAFLUX_EVAL_DATA:?set it under "env" in the settings file (see evals/README.md)}

cp -a "$data/reads_shotgun" "$case_folder/"
mkdir "$case_folder/db"
cp -a "$data/k2_custom" "$case_folder/db/"
