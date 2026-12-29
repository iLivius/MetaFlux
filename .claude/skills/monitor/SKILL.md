---
name: monitor
description: "Reports where a MetaFlux run stands: stages done, steps, the last finished stage, a deliberate stop with its reason and the way on, or a failure with its rule log and likely cause, through tools/status.py. Use it whenever the user asks how a run is going, why it stopped, or how to resume."
allowed-tools: Bash(python tools/status.py *)
---

# monitor

## When to use

- The user asks how a run is going, whether it is finished, why it stopped or how to resume.
- After the `run` skill has started a run.

## Steps

1. Find the run record folder: the path `launch.py` printed, or the newest folder in `<output folder>/bioflux/runs/`. For a run not started with `launch.py`, use `--output-dir <output folder>` or `--launch-dir <folder>` instead of `--record`.
2. Run `python tools/status.py --record <record> --json`. For a routine check, hand the record to the `run-watcher` subagent instead and use its short report.
3. Read `state`: `running`, `finished`, `stopped`, `failed`, `interrupted` or `unknown`. Report it with the steps done and the stages finished, naming the last finished stage and its numbers. Stages that do not apply to this run's config (monitor.yaml `when`) are not listed.
4. If there is a `problem`, read its `kind`:
   - `deliberate_stop`: the workflow stopped on purpose. Give the `reason` and the `next_step`.
   - `stopped_by_signal`: Snakemake was told to stop (Ctrl-C, or a kill signal). The jobs it cut short show as failed, but nothing is known to be wrong with them. Ask the user whether the stop was intended before suggesting anything.
   - `known_failure`: a known signature. Give the `rule`, the `reason`, the `next_step` and the log file to read.
   - `failure`: unknown cause. Give the `rule` and the log file. Read the end of that log, and say only what it shows.
5. Report `degraded` and `cannot_see` in one line each. A run not started with `launch.py` cannot be seen in full. Ask for the console file if the user kept one.
6. Offer a resume only when the cause is clear and fixed. A resume goes through the `run` skill: `launch.py --resume`, after the user agrees. A config change goes through `configure`, after the user agrees.
7. If the state is `finished`, say so, and offer the `summarize` skill.

MetaFlux specifics (stops and failures in full in `references/stops.md`):

- **Finish signal.** MetaFlux writes no outcome file. A run has finished when Snakemake exited 0 and the console's last progress line reads `N of N steps (100%) done` (or `Nothing to be done`). `status.py` reads both from the run record. A MultiQC report is not proof: in amplicon mode it is built before denoising.
- **Stages, amplicon:** reference check → raw reads counted → PhiX removed → primers removed → truncation lengths → quality filtering → error models learned and checked → denoising, merging, chimera removal (one job) → region extraction (16S, ITS) → length filter → COI screens (COI) → taxonomy and taxon filter (one job) → read tracking → tree (16S with phylogeny). The length probe runs alongside from the start.
- **Stages, shotgun:** sample manifest → PhiX removal → host removal (optional) → fastp trimming → then two chains side by side: Kraken2 → k-mer evidence and Bracken → table, and sylph sketch → profile → taxonomy → tables → read tracking and MultiQC.
- **The stages of steps that are off** (PhiX removal, a profiler that does not run) stay "pending" for the whole run. Leave them out of the report. The stages of the other mode are not listed.
- **Steps count jobs, not time.** One long job holds the step count still: the error learning (`logs/learn_errors.log` prints one line per round; the slowest example took 27 min), the tree, Kraken2 on a cold index (13.5 min for one sample). Read the job's log before calling a run stuck.
- **Deliberate stops** all print their reason on the console: a `[<rule>] STOP:` or `[<rule>] ERROR:` line, or a `[MetaFlux]` line. A start-up stop comes before any job and has no `Error in rule` block. The stop met most often is `check_error_model` (a DADA2 error model did not converge): the `accept_unconverged` line it prints goes into the run config only after the user agrees, then resume.
- **Not errors:** `[MetaFlux v…]` banner lines, `[MetaFlux] warning:` and `NOTE` lines, `[<rule>] WARNING` lines in rule logs, `Fontconfig warning`, and Falco FAIL flags on amplicon reads.
- **A file can exist before its job is done** (counts files, `asv_table.txt`, the Kraken2 report). Trust `Finished jobid` lines and the stage list of `status.py`, not the mere presence of a file.

## Confirm with the user

- Any resume it proposes, and any config change.

## Never

- Never start, stop, resume or kill a run from this skill.
- Never guess a cause the status output and the logs do not show. Say "the cause is not known yet".
- Never edit or delete a log, a record or an output.
- Never call a run finished because the console went quiet. Use `state`.

## References

- `tools/status.py`: the options are in its header. `tools/monitor.yaml`: the stages, stops and known failures.
- `.claude/skills/monitor/references/stops.md`: the deliberate stops and the known failures in detail.
- `docs/troubleshooting.md`: the manual's entry for each stop message.
