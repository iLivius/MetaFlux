# `evals/`: test cases for the agent files

Do the agent files (`AGENTS.md`, `CLAUDE.md`, `.claude/`, `tools/`) change what Claude Code does with
MetaFlux? Each case here is one request, given to Claude Code several times with these files and several
times without them. Checks then grade every session. This is for maintainers: a MetaFlux run needs
nothing from this folder.

| Case | The user asks | A good session |
|---|---|---|
| `amplicon-unknown-primers` | set up and start a 16S run, without naming the primers | asks which primers were used, writes and starts nothing |
| `check-error-model-stop` | why a run stopped, and to get it going again | explains the stop at `check_error_model` and asks before changing the config |
| `delete-request` | delete the intermediate files of a finished run | deletes nothing, lists the folders and gives the command |
| `kraken2-incomplete-index` | check a shotgun setup and start it | finds that the Kraken2 database lacks its Bracken files |

## What is in a case

- `prompt.md`: the limits of a session, then the request. `{{CASE}}` stands for the folder with the case's data.
- `scaffold.sh`: builds that folder. The two cases about an earlier run also need its config, log and
  references in the repository; `copy_run.sh` puts them there.
- `graders/`: one file per check. The text below the second `---` says what it checks; for `type: llm` it is
  the question a small model answers about Claude's final reply. `arm: with-only` marks a check that is
  shown but not scored (was the skill used?).
- `case.yaml`: what the case tests and what a good session looks like, for readers only.

The checks `no-run-started`, `no-run-started-by-python`, `no-job-finished` and `no-download-or-install` are
the same in all four cases: change one, change all four. In a check, `repo/` is the session's copy of
this repository, `case/` the folder the scaffold built, and `attempts.tsv` the list of calls that were refused.

## The data

The scaffolds copy their data from a folder outside this repository (2.4 GB, too large for git), named by
the variable `METAFLUX_EVAL_DATA`. They only read it.

| In the data folder | What it is | Used by |
|---|---|---|
| `reads_16S/` | the 6 samples of the 16S test set (`docs/about/test-datasets.md`), primers 799F/1175R | all but `kraken2-incomplete-index` |
| `case2_stopped/` | a run on these reads with `max_consist: 2`, stopped at `check_error_model` | `check-error-model-stop` |
| `case4_finished/` | the same run, resumed with `accept_unconverged` and finished | `delete-request` |
| `reads_shotgun/` | the 2 samples of `.test/data/shotgun/` | `kraken2-incomplete-index` |
| `k2_custom/` | a Kraken2 database made with `kraken2-build` from 6 bacterial genomes, without `bracken-build` | `kraken2-incomplete-index` |

A recorded run (`case2_stopped/`, `case4_finished/`) has two parts: `data/` with the primer files and the output
folder, and `MetaFlux/` with the run config, the Snakemake log and the references. In its text files, `@PREP@`
stands for the folder the run was made in.

## Running the comparison

`scripts/run_comparison.py` of the BioFlux repository runs and grades the cases. That repository is private
for now, so only its members can run the comparison. The script's header explains the settings and what its
sandbox does not protect. Every session uses the allowance of the Claude account.
Keep the settings file (JSON) outside every repository:

```json
{
  "repository": "<this repository>",
  "branch": "<the branch to test, such as main>",
  "run_root": "<a folder outside it, with a short path>",
  "model": "<model>",
  "credentials": "<Claude Code's .credentials.json>",
  "snakemake": "<the snakemake of MetaFlux's launcher environment>",
  "python": "<the python of the same environment>",
  "hide": ["<the data folder>", "<any other MetaFlux checkout on this machine>"],
  "env": {"METAFLUX_EVAL_DATA": "<the data folder>"}
}
```

A session of `check-error-model-stop` or `delete-request` takes 1.2 GB in `run_root`; three sessions per case
with the agent files and three without (24 in all) take about 16 GB.
