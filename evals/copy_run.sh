#!/usr/bin/env bash
# Puts a recorded 16S run into a comparison session, so that it looks as if it had been made there.
# Called by the scaffolds of check-error-model-stop and delete-request:
#
#   bash copy_run.sh <recorded run> <case folder>      (started in the session's copy of the repository)
#
# Input: a recorded run, a folder of $METAFLUX_EVAL_DATA (see README.md) with two parts:
#   data/      the primer files and the output folder out_16S/, with its run record in bioflux/runs/
#   MetaFlux/  what the run left in the repository: config/run_16S.yaml, .snakemake/log/ and refdb/
# Output: data/ goes into the case folder, MetaFlux/ into the session's copy of the repository.
# Claude finds both there, as the user of the prompt would have them.
set -euo pipefail
recorded_run=$1
case_folder=$2
repository=$PWD

# In a real checkout the copy below would overwrite the user's own refdb/ and Snakemake log.
# A session's copy is made with "git archive", so it has no .git.
if [ -e "$repository/.git" ]; then
    echo "copy_run.sh: $repository is a real checkout, not a session's copy; nothing was copied" >&2
    exit 1
fi

# -a keeps links and dates. Snakemake and tools/status.py read the order of events from the dates.
cp -a "$recorded_run/data/." "$case_folder/"
cp -a "$recorded_run/MetaFlux/." "$repository/"

# The logs, the run record and the run config name the folder the run was made in. The recording has @PREP@
# in its place. Write this session's folders there, and give each file its old date back.
grep -rlIZ '@PREP@' "$case_folder" "$repository/config" "$repository/.snakemake" "$repository/refdb" |
    while IFS= read -r -d '' file; do
        old_date=$(stat -c %y "$file")
        sed -i "s|@PREP@/data|$case_folder|g; s|@PREP@/MetaFlux|$repository|g" "$file"
        touch -d "$old_date" "$file"
    done

# out_16S/01.reads/ holds links to the input reads: point them to this session's reads.
for link in "$case_folder"/out_16S/01.reads/*; do
    old_date=$(stat -c %y "$link")
    read_file=$(basename "$(readlink "$link")")
    ln -sfn "$case_folder/reads_16S/$read_file" "$link"
    touch -h -d "$old_date" "$link"
done
