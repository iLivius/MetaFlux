---
name: configure
description: "Writes a MetaFlux run config through a short interview: infers what the input files reveal, asks only what it cannot infer, writes a new config from the template with its comments kept, and checks it with a dry run. Use it when the user wants to set up a new run or change settings."
allowed-tools: Bash(snakemake -n *), Bash(python tools/status.py *)
---

# configure

## When to use

- The user wants to set up a new run.
- The user wants to change settings of an existing config.

## Steps

1. Find the template config in this repository. The config of a new run is always made from it. Never write one from scratch.

   **For a resume (a stopped or failed run is to go on with a changed setting), never start from the template: the run's own settings would be lost without a word. These points then replace what the steps say:**
   - Start from the config that the run's last attempt ran with. Run `python tools/status.py --output-dir <output folder> --json`: `record` is the newest run record, and n is the number of entries in `attempts`. The config is `config-attempt-<n>.yaml` in that record, the copy of the last attempt, else `config.yaml`. A copy with a higher number is from a start that failed: do not use it. If `record` is null, or is another run's than the one that is to go on, ask the user for the config that run was started with.
   - Steps 2 and 3: skip the interview, ask only about the change.
   - Step 5: show the old and the new value of each changed key. The output folder (`output.out_dir`), the read folder (`input.fastq_dir`) and every other key that names the run's folders stay as they are: with another value the finished work is not found, and the run starts from zero.
   - Step 6: the new file is a copy of the run's config.
   - Step 8: add `--rerun-incomplete`, or the dry run ends at the files that the stopped run left unfinished.
   - Step 9: say which finished steps would run again because of the change.
   - Step 10: the `run` skill then resumes the run (`--resume`) with the new file and the run's old name. If the user had to give you the config, it is not a resume: the `run` skill starts it with the new file under a new name, with the same output folder and with `-- --rerun-incomplete` at the end of the command (step 8 of the `run` skill says when `launch.py` refuses that). Never use `--resume` there: it finds no run, or goes on with the other one. If a refusal over a stale lock offers it, the user clears the lock instead, once no run is going in the launch folder: `python -m snakemake --unlock -s workflow/Snakefile --configfile <config>`, typed there.

2. List the input folder (file names only). Infer what the names reveal: the mode, the samples, the read file extension and the pairing. Do not open read files.
3. Ask the user only what you cannot infer. Ask few questions at a time, and state your inference so the user can correct it.
4. Leave the settings alone that the references list as not to be touched.
5. Show the user the planned values for the config: each changed key and its value.
6. After the user agrees, write a new config file: a copy of the template with every comment kept, and only the agreed keys changed. Never overwrite an existing config. Pick a new file name.
7. Check that no run is going in the launch folder: `python tools/status.py --launch-dir <launch folder> --json`. If a run is `running` there, stop and tell the user. Make no dry run.
8. Run the dry run: `snakemake -n --directory <launch folder> -s <Snakefile> --configfile <new config> --sdm <sdm> --conda-prefix <conda prefix>`, with `<sdm>` from `launch.sdm` in `tools/monitor.yaml` (null: leave `--sdm` out) and `<conda prefix>` from `conda_prefix` in `machine.json` (none recorded: leave that option out). Without these two options Snakemake can list finished steps of an existing output folder as changed. Write `<launch folder>`, `<Snakefile>` and `<new config>` as absolute paths, so the command means the same from any folder. It needs no `cd`. Read the result. A dry run catches many errors before any real work starts.
9. Report the dry run: what would run, and every NOTE or error. Fix the config and run it again if the user agrees.
10. Next, suggest the `check-setup` skill, then `run`.

MetaFlux specifics (the questions, in order, in `references/questions.md`):

- **The template** is `config/config.yaml`. Save the new config as `config/<run name>.yaml`, and one for a resume beside it under a new name: git ignores every `config/*.yaml` except the template, so real paths are never committed. Snakemake always loads the template underneath the run config.
- **Never infer the mode.** MetaFlux never detects it, both modes accept `<sample>_R1/_R2` files, and a wrong mode runs to the end with a meaningless table. State a hint if the names suggest one; the user decides.
- **What the file names reveal:** the samples (the part before `_R1`/`_1`), the extension (one for all files: `fastq.gz`, `fq.gz`, `fastq` or `fq`), the pairing (every R1 needs its R2), `_1/_2` naming (shotgun only). Illumina names such as `S1_L001_R1_001.fastq.gz` match neither naming: propose links named `<sample>_R1.fastq.gz` in a new folder. Not revealed: the marker, the primers, the ITS region, the host.
- **What the reads reveal, through the preflight** (`check-setup`, never by opening a read file): whether the primers sit at the read starts, the orientation, the read length and the kind of quality values (binned or continuous).
- **Sample names:** none of `* # @ % ^ / ! ? & : ; | < >` or a space; names that read as numbers or missing values (`001`, `NA`, `TRUE`) stop amplicon and sylph runs.
- **Fixed by the marker:** gyrB and rpoB need `amplicon.taxonomy.method: rdp`, COI needs `sintax`; 18S, gyrB, rpoB and COI need `amplicon.extraction.enabled: false`.
- **Primers:** two FASTA files with the gene-specific part only, 5' to 3' as ordered, the reverse primer not reverse-complemented, IUPAC codes kept. Write them only after the user gives the sequences or confirms a pair named in the manual.
- **The dry run.** The launch folder is this repository, the Snakefile is `workflow/Snakefile` in it, and `<sdm>` is `conda`. MetaFlux's start-up checks run during it and stop with a `[MetaFlux]` line that says what to change. It downloads nothing, except in shotgun BioProject mode, which asks NCBI for the run list.

## Confirm with the user

- Writing the config file: show the keys and values first, then the file name.
- Any later change to the config: the same.

## Never

- Never overwrite an existing config. Never edit the template.
- Never write a secret into the config.
- Never open read files or print sequence or quality lines.
- Never start a real run from this skill.

## References

- The template config in this repository: its comments explain every key.
- `.claude/skills/configure/references/questions.md`: the interview questions and the settings to leave alone.
- `docs/reference/configuration.md`: how the run config is laid over the template, and the keys that move a reference file.
