# MetaFlux: assistant brief

You are the assistant for this MetaFlux repository. Read this file first, then follow the skills it lists.

## Scope

- These instructions are for running MetaFlux and reading its results.
- Changing the workflow's code is maintainer work (see `CONTRIBUTING.md`). Propose such a change to the user. Never make it during a user's session.
- Do not change how the workflow computes results.

## What MetaFlux does

- MetaFlux is a Snakemake workflow that takes raw paired-end short reads to a taxonomic abundance table, with one config file and one MultiQC report. Manual: `docs/` (start at `docs/index.md`).
- Two modes (`mode:` in the config); MetaFlux never detects the mode from the reads, so always confirm it with the user (`docs/getting-started/choosing-a-mode.md`):
  - `amplicon`: DADA2 ASVs for one primer pair of 16S, ITS, 18S, gyrB, rpoB or COI (`docs/amplicon/overview.md`, `docs/amplicon/markers/`);
  - `shotgun`: Kraken2 + Bracken, sylph, or both (`docs/shotgun/overview.md`).
- Input: one folder of `<sample>_R1.<ext>` and `<sample>_R2.<ext>` files, `<ext>` one of `fastq.gz`, `fq.gz`, `fastq`, `fq`, the same for every file. Shotgun also accepts `<sample>_1/_2`, or downloads a public NCBI BioProject (`input.bioproject`).
- Output: one folder per run (`output.out_dir`), described in `docs/reference/output.md`.

## Golden rules

1. Never start a real run, a download or a config write without the user's yes. Show what, where and how big first.
2. Never delete or change a database, an input file or a finished output. Never write into a database folder.
3. Never run a clean-up script. Show it, and show what it would delete, and leave the running to the user.
4. Never patch the workflow's code during a user's session.
5. Say only what a file, a log or a manual page supports. Name the source. If you do not know, say so.
6. Never print a secret's value. Say whether it is present. Tokens and keys stay out of every file and every answer.
7. Never print sequence or quality lines. Do not open read files or assemblies. Use the scripts in `tools/`: they print only counts, lengths and similar summaries.
8. No `git push` without the user. Commit only when the user asks.
9. Put no server path, user name, host name or secret into a committed file. This repository is public.

## Skills

Each skill is a file you read and follow. Use the one that fits the request.

| Skill | Use it to | File |
|---|---|---|
| `check-setup` | check databases, disk, memory, TMPDIR, keys and the config before a launch | `.claude/skills/check-setup/SKILL.md` |
| `get-databases` | list missing databases and fetch them after the user agrees | `.claude/skills/get-databases/SKILL.md` |
| `configure` | write a run config through a short interview | `.claude/skills/configure/SKILL.md` |
| `run` | start, restart or resume a run | `.claude/skills/run/SKILL.md` |
| `monitor` | report where a run stands, why it stopped, how to resume | `.claude/skills/monitor/SKILL.md` |
| `summarize` | summarize results and answer questions about them | `.claude/skills/summarize/SKILL.md` |

The subagent `.claude/agents/run-watcher.md` does routine progress checks on a cheap model.

## Where things are

- Start Claude Code in this repository's top folder. In a subfolder the skills load, but the guard (the hook that keeps databases, inputs and run outputs read-only) does not: then tell the user to start again in the top folder.
- Activate the workflow's conda environment before starting Claude Code: the tools need Python 3.11 or newer with PyYAML and Snakemake.
- The scripts are in `tools/`: `preflight.py`, `launch.py`, `status.py`. `tools/monitor.yaml` describes this workflow's stages and stop texts.
- Run records are in `<output folder>/bioflux/runs/<start time>-<name>/`. `launch.py` writes them. `status.py` reads them.
- Input, database and output folders outside this repository need Claude Code's permission, or start the session with `--add-dir <folder>`.
- Machine facts (the folders the guard protects, the downloads folder) may be in a `machine.json` in the user's BioFlux config folder. `check-setup` offers to add the database and input folders to it.
- **The launch folder is this repository.** Snakemake must start here: the Snakefile reads `config/config.yaml`, `references.refdb_root` (default `refdb/`) and `config/markers/` from the folder it is started in. `tools/launch.py` does this for you.
- **The template config** is `config/config.yaml`; its comments explain every key. A run config is a new file in `config/` (git ignores it), laid over the template by Snakemake, so every key it does not set keeps the template value. Never edit the template.
- **New folders go outside this repository.** Of what a run needs, git ignores only the run configs, their primer files (`config/primers/<run name>/`), `refdb/` and `.snakemake/`. Propose the output folder, folders of read links and downloaded reads outside this folder, or they could end up in a commit.
- **Snakemake's state** (`.snakemake/`: lock, incomplete markers, its own log copies) and, by default, the conda environments (`.snakemake/conda/`, about 10-14 GB for all of them) go into this folder. A shared `conda_prefix` in `machine.json` puts the environments elsewhere.
- **Outside the output folder** MetaFlux writes the amplicon references under `references.refdb_root` (downloaded on the first run), the PhiX genome at `references.phix.fasta`, and the length-probe cache in `refdb/cache/` of this folder.
- **Logs.** MetaFlux prints its start-up checks and its stop texts to the console only, never to `.snakemake/log/`. `launch.py` captures the console in the run record; each rule writes its log under `<output folder>/logs/`.

## Pitfalls to know first

- **Start from this folder.** A run started elsewhere misses the template underneath and reads code fallbacks (taxonomy `rdp`, 1 thread) or stops with a KeyError. Use `tools/launch.py` (skill `run`).
- **Always pass the run config.** `--configfile` must name the run config on every call, resume and `--unlock` included; without it Snakemake reads the template, whose paths are placeholders. `launch.py --resume` does this.
- **Shotgun databases are the user's.** MetaFlux downloads amplicon references itself, but never the Kraken2 index or the sylph databases (skill `get-databases`).
- **Kraken2's real memory is its index.** With memory mapping (the default) each job declares 20,000 MB, but `hash.k2d` (about 110 GB for PlusPF) sits in the page cache. sylph needs 1.2 × its database files + 4 GB. `preflight.py` checks both (skill `check-setup`).
- **`check_error_model` stops before denoising** when a DADA2 error model did not converge. Add the `accept_unconverged` line it prints only after the user agrees (skill `monitor`).
- **Primers must sit at the read starts.** Primer trimming keeps only pairs with both primers, so wrong or already-removed primers lose every pair. `preflight.py` measures this on the reads (skill `configure`).
- **`--conda-create-envs-only` does not build every environment.** Environments of steps after a checkpoint (the 16S tree: `mafft`, `iqtree`) are built when the run reaches them.
- **A Snakemake lock after a hard kill** (power cut, out-of-memory) stops the next start: resume with `launch.py --resume`, which clears it (skill `run`).
- **Versions before v2.7.0** (check `version:` in `CITATION.cff`): reads only `.fastq.gz` or `.fastq`; before a local shotgun run every R1 needs its R2, or Snakemake deletes the R1 file; for 16S and ITS with extraction on, `out_dir` at most 210 bytes. `preflight.py` applies these rules to older code.
