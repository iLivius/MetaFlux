---
name: check-setup
description: "Checks whether this machine is ready to run MetaFlux: databases present and complete, disk space, memory, TMPDIR, licence keys and the run config, by running tools/preflight.py and explaining each failure and warning with its fix. Use it before any launch, when the user asks whether databases are missing, or when a run failed for a reason that looks like setup."
allowed-tools: Bash(python tools/preflight.py *)
---

# check-setup

## When to use

- Before every launch. The `run` skill calls this first.
- When the user asks whether the machine is ready or whether databases are missing.
- When a run failed for a reason that looks like setup: a missing path, a full disk, memory, a too long TMPDIR.

## Steps

1. Find the run config. If the user has not named one, ask which file. If there is none yet, use the `configure` skill first.
2. Run `python tools/preflight.py --config <config file>`. Add `--json` if you need to parse the result.
3. Read the report. Each check is PASS, WARN or FAIL, and WARN and FAIL come with a fix line. The exit code is 0 (all pass), 1 (warnings) or 2 (failures).
4. For every FAIL and WARN, tell the user in plain words what it means, why it matters for this workflow and the fix. Do not list the PASS lines.
5. If the report shows the `protected roots` WARN or an `input folder` WARN, the guard does not keep those folders read-only yet:
   1. Show the user the database folders and the input folders, from the run config and the report. Never guess a path.
   2. After the user's yes, add them in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.add_protected_roots(['<folder>', '<folder>'], repo='.'))"`
   3. Never hand-edit or replace `machine.json`.
6. If the report says a protected root is or contains the repository, show the user that entry and, after their yes, remove it in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.remove_protected_roots(['<folder>']))"`
7. Machine folders. Show the user, read-only, `conda_prefix`, `tmpdir` and `downloads_dir` from `machine.json`, and the conda prefixes earlier runs used (the `conda_prefix` column of `$BIOFLUX_CONFIG_DIR/runs.tsv`). Ask which folders to use; the `conda_prefix` WARN means none is recorded. After the user's yes, record them in a single command: `python -c "import sys; sys.path.insert(0, 'tools'); import preflight_lib; print(preflight_lib.set_machine_facts({'conda_prefix': '<folder>'}))"`. Add `'tmpdir'` or `'downloads_dir'` to the dictionary for those folders. Never guess a folder.
8. If a database is missing or incomplete, offer the `get-databases` skill.
9. After the user fixes something, run the preflight again and report the new result.
10. Then suggest the dry run (skill `configure`, steps 7 and 8): MetaFlux's own start-up checks (settings, sample names, marker and method, filter tokens, sylph taxonomies) run while Snakemake reads the workflow, so the dry run shows every one of them. The preflight does not repeat them.

What MetaFlux's checks mean in practice (details in `references/checks.md`):

- **Kraken2 index** (shotgun, profiler `kraken2` or `both`): complete when `hash.k2d`, `opts.k2d`, `taxo.k2d` and at least one `database<L>mers.kmer_distrib` are present. The index must fit in memory as page cache (`hash.k2d` is about 110 GB for PlusPF); the 20,000 MB the job declares is not the real need.
- **sylph** (profiler `sylph` or `both`): each listed `.syldb`/`.syl2db` file exists; sylph needs 1.2 × the files + 4,096 MB of memory. A truncated file shows only when `sylph profile` fails.
- **Amplicon references**: MetaFlux downloads them itself into `references.refdb_root` on the first run (internet needed); a missing folder is a WARN, not a FAIL.
- **Reads**: the naming and pairing MetaFlux needs; the primers at the read starts (a FAIL means primer trimming would discard nearly every pair); the kind of quality values (binned or continuous) and what it means for the error model.
- **Memory and disk**: 16 GB at least, 32 GB comfortable for amplicon; output space 3 × the input reads.
- **Versions before v2.7.0**: `.fq` files, missing R2 files and long output paths are refused, as the older code needs.
- MetaFlux needs no licence key, token or login.

## Confirm with the user

- Nothing for the checks themselves: they only read.
- Adding or removing folders in `protected_roots`, and recording `conda_prefix`, `tmpdir` or `downloads_dir`: show the folders and ask first.

## Never

- Never fix a failure yourself by deleting, moving or editing a database, an input or an output.
- Never print the value of a licence key or token. Report whether it is present.
- Never say the machine is ready while a FAIL stands. A WARN needs the user's decision.
- Never write `machine.json` by hand or replace it. It is changed only through `add_protected_roots`, `remove_protected_roots` and `set_machine_facts`, which keep every other key.

## References

- `tools/preflight.py` and `tools/preflight_lib.py`: the checks.
- `machine.json`, in the user's BioFlux config folder (`$BIOFLUX_CONFIG_DIR`, default `~/.config/bioflux`), has these keys:
  - `protected_roots`: the database and input folders the guard keeps read-only;
  - `downloads_dir`: the shared downloads folder;
  - `tmpdir`: the TMPDIR for runs;
  - `conda_prefix`: the shared conda environments.
- `.claude/skills/check-setup/references/checks.md`: the checks and their fixes in detail.
