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

1. Find the run record folder: the path `launch.py` printed, or the newest folder in `<output folder>/bioflux/runs/`. For a run not started with `launch.py`, use `--output-dir <output folder>` instead of `--record`. It reads the newest run record in that folder if there is one, so compare `record` in the answer with the run the user means. Without a record it reads the newest Snakemake log in the current folder that can be about this output folder, unless a Snakemake process of the user is working there (step 5). A start that broke off before its first job does not say which output folder it was for: if `state` is `unknown`, read the end of the log that `console` names, and ask the user whether that start was theirs. MetaFlux prints its own stop texts on the terminal only, so the log may not give the reason: ask the user for that text. Use `--launch-dir <launch folder>` only when the run was started in another folder, or when `record` is another run's: the answer then says nothing about the user's run, and files in the output folder may be from the other one, so tell the user. `--launch-dir` takes the newest log there, whichever run wrote it: ask the user whether the start time in the log's name (`console`) fits their run. If it does not, the whole answer is about another run: do not pass on its `state`. Look in `<launch folder>/.snakemake/log/` for the log whose name has the right start time, read its end, and say only what it shows.
2. Run `python tools/status.py --record <record> --json`. For a routine check, hand the record to the `run-watcher` subagent instead and use its short report.
3. Read `state`: `running`, `finished`, `stopped`, `failed`, `interrupted` or `unknown`. Report it with the steps done and the stages finished, naming the last finished stage and its numbers. Stages that do not apply to this run's config (monitor.yaml `when`) are not listed.
4. If there is a `problem`, read its `kind`:
   - `deliberate_stop`: the workflow stopped on purpose. Give the `reason` and the `next_step`.
   - `stopped_by_signal`: the run was told to stop (Ctrl-C, or a kill signal). The `reason` names the jobs that show as failed since then, with their logs. The stop cut them short, or they failed by themselves: after a plain `kill`, Snakemake lets the running jobs finish. Read the end of each of these logs first, and tell the user which job failed by itself. Ask the user whether the stop was intended before suggesting anything.
   - `not_started`: `launch.py` could not start the run, so nothing was computed and there is no log to read. Give the `reason` and the `next_step`.
   - `known_failure`: a known signature. Give the `rule`, the `reason`, the `next_step` and the log file to read.
   - `failure`: unknown cause. Give the `rule`, the `reason`, the `next_step` and the log file. Read the end of that log, and say only what it shows.

   The `reason` can name further failed jobs with their logs. Pass all of them on: each must be settled before the run goes on. If the list ends with "and <n> more", the console names the others.

   State `interrupted` with a `known_failure` or a `failure`: that job had failed before the run was stopped or broke off. Its cause must be settled before a resume, also when the stop was intended.

   State `interrupted` without a `problem`: the screen session is gone and no exit was recorded, as after a kill, a restart of the machine or too little memory. Say that the cause is not known, read the end of `console.log`, and ask the user whether they know of a kill or a restart.
5. Report `degraded` and `cannot_see` in one line each. A run not started with `launch.py` cannot be seen in full. Ask for the console file if the user kept one. If `cannot_see` says that another run may be going in the output folder, `state` is only the recorded run's: say both, and ask the user which run they mean before you call anything finished. How to read such entries:
   - An entry that begins with "whether another run is going in this output folder" is a sign of another run. This one is no sign, because every answer without a run record has it: "a run started on another host or by another user (only your own Snakemake processes on this machine are seen)".
   - The Snakemake process that such an entry names may belong to a run on another output folder, because all runs share the launch folder: ask the user. If they confirm that, the recorded state stands: go on. Without a run record there is no such state: while `snakemake_pids` names a process, `state` is `running` for every output folder and no log is read. If that process is another run's, say that nothing can be said about the user's run yet, and look again when the process has ended.
   - Only the record's launch folder is searched. A run started from another clone of MetaFlux is not seen. If the user has another clone, ask whether a run is going there.
   - An entry that begins with "the screen session (the run was started" names another host or another user: the screen session cannot be seen from here, so `state` is `unknown`. Name the host or the user, and ask the user to check there. Until that is settled, do not say that the run is over, and offer neither a resume nor a new start in that output folder: `launch.py` refuses both.
   - The entry "screen sessions (screen -ls gave no answer; try again)": whether the run is going is not known at the moment. Run the status check again in a minute, and offer nothing until there is an answer.
   - An entry that begins with "launch.json of the run record": the file that names the run's screen session is missing or damaged, so `state` can be `unknown` while the run is going. Have the user look with `screen -ls` on the machine of that run.
   - An entry that begins with "newer Snakemake logs of the launch folder, which were left out" is no sign of trouble: those logs are about other output folders, do not say which, or come from a command that runs no job, such as an unlock or a report.
   - An entry that begins with "a Snakemake log of this run" means that no log it looked at is known to be about this output folder. `state` is then `unknown`.
6. Offer a resume only when the cause of every failed job is clear and fixed. After `stopped_by_signal`, or state `interrupted` without a failed job, you may offer it once the user has confirmed that nothing of that run is still going, and once each job that failed by itself after the stop is settled. A resume goes through the `run` skill: `launch.py --resume`, after the user agrees. A config change for a resume goes through `configure`, which then starts from the run's own config, after the user agrees.
7. If the state is `finished`, say so. Offer the `summarize` skill only when no other run may be going in the output folder (step 5).

MetaFlux specifics (stops and failures in full in `references/stops.md`):

- **Finish signal.** MetaFlux writes no outcome file. A run has finished when Snakemake exited 0 and the console's last progress line reads `N of N steps (100%) done` (or `Nothing to be done`). `status.py` reads both from the run record. A MultiQC report is not proof: in amplicon mode it is built before denoising.
- **Stages, amplicon:** reference check → raw reads counted → PhiX removed → primers removed → truncation lengths → quality filtering → error models learned and checked → denoising, merging, chimera removal (one job) → region extraction (16S, ITS) → length filter → COI screens (COI) → taxonomy and taxon filter (one job) → read tracking → tree (16S with phylogeny). The length probe runs alongside from the start.
- **Stages, shotgun:** sample manifest → PhiX removal → host removal (optional) → fastp trimming → then two chains side by side: Kraken2 → k-mer evidence and Bracken → table, and sylph sketch → profile → taxonomy → tables → read tracking and MultiQC.
- **The stages of steps that are off** (PhiX removal, a profiler that does not run) stay "pending" for the whole run. Leave them out of the report. The stages of the other mode are not listed.
- **Steps count jobs, not time.** One long job holds the step count still: the error learning (`logs/learn_errors.log` prints one line per round; the slowest example took 27 min), the tree, Kraken2 on a cold index (13.5 min for one sample). Read the job's log before calling a run stuck.
- **Deliberate stops** all print their reason on the console: a `[<rule>] STOP:` or `[<rule>] ERROR:` line, or a `[MetaFlux]` line. A start-up stop comes before any job and has no `Error in rule` block. The stop met most often is `check_error_model` (a DADA2 error model did not converge): the `accept_unconverged` line it prints goes into the config only after the user agrees (`configure`, step 1, "For a resume"), then resume.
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
