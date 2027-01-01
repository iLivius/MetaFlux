---
name: run
description: "Launches a MetaFlux run the safe way: checks first, shows the exact command, cores and expected duration, and after the user agrees starts it in a detached screen session with the console captured and a run record written, through tools/launch.py. Use it whenever the user asks to start, restart or resume a run."
---

# run

## When to use

- The user asks to start, restart or resume a run.

## Steps

1. Run the `check-setup` skill first, with the run config. Do not go on while a FAIL stands. For a WARN, tell the user and let them decide. Before a first launch on this machine, a `conda_prefix` WARN means the run would build every conda environment anew: go to the machine-folder step of `check-setup` first.
2. Pick a short run name with the user (letters, digits and dashes). Choose the number of cores with the user. If you do not know the machine's free cores, ask.
3. Show the plan without starting anything:
   `python tools/launch.py --config <config file> --name <name> --cores <N> --dry-run`
   Add `-- <extra Snakemake arguments>` at the end only when the user asked for them. Never put `--config` or `--configfile` there: `launch.py` refuses them. A changed setting goes into the run config, through the `configure` skill.
4. Read the exit code of the dry run. Exit 2 means refused: tell the user the reason from the output, and do not work around it. Where the reason gives a command that clears a lock or ends the record of a run that is over, do not run it yourself: the user runs it in a terminal, once they have made sure that the run is over. Exit 1 means the checks gave warnings and the warnings are not accepted yet: the plan is shown all the same, unless something else is in the way too, which the output then names after the warnings (a run that is going, a lock). Tell the user the warnings and let them decide. What else is in the way must be settled first: `--accept-warnings` does not get past it.
5. Show the user the exact command from the output, the cores, the memory the run needs and the expected duration. Say where the run record will be.
6. Wait for the user's yes. A yes to the dry run is not a yes to the launch.
7. Start the run: the same command without `--dry-run`. If the dry run exited 1 because of warnings and the user accepted them, add `--accept-warnings`.
8. A resume of a stopped or failed run uses the same command with `--resume`. It continues the newest run record and copies the failed rule logs first. With a changed setting, `--config` takes the new config file that `configure` wrote for this resume, and `--name` stays the run's old name. Show the plan with `--dry-run --resume` and ask first. A run that `launch.py` did not start cannot be resumed this way: it goes on as a new launch under a new name, with the config it was started with, the same output folder and `-- --rerun-incomplete` at the end. `launch.py` refuses a resume and a new start alike while the newest run record in the output folder is from another user or another machine and has no recorded end: its message says what to do.
9. A restart is either `--resume` (continue the newest run record) or a new launch under a new name. Ask the user which one, show the plan with `--dry-run`, and start it only after the user agrees. Never restart with `--forceall`, `--delete-all-output` or by deleting outputs.
10. Give the user what the command printed: the run record folder, the screen session and how to attach to it (`screen -r <session>`). In a later session, the name is `screen_session` in the record's `launch.json`; it changes with each resume. Detach with Ctrl-A then D. Never close it with Ctrl-C. Say that the session stays empty for the whole run: all output goes into the run record, so an empty screen does not mean that the run hangs. To follow the run, the user types `tail -f <record>/console.log` in a terminal (Ctrl-C there ends only `tail`), or asks you.
11. Check how it began: `python tools/status.py --record <record>`. Later checks belong to the `monitor` skill.

MetaFlux specifics:

- **Launch folder.** Snakemake must start in this repository: the Snakefile reads `config/config.yaml`, `references.refdb_root` (default `refdb/`) and `config/markers/` from the folder it starts in. `launch.py` starts it here and always passes `--configfile`, on a resume and on `--unlock` too. Never start MetaFlux from another folder.
- **Cores.** The manual uses 16; the example runs used 6 (amplicon) and 8 (shotgun). Rules ask for up to 16 threads (Kraken2) and are scaled down to `--cores`. Propose what the user can spare on this machine.
- **Memory.** Amplicon: 16 GB at least, 32 GB comfortable. Shotgun: the Kraken2 index in the page cache (about 118 GB for PlusPF) and sylph at 1.2 × its database files + 4,096 MB (34,601 MB for GTDB r232 + fungi RefSeq). Snakemake enforces memory only with `-- --resources mem_mb=<N>`; on a shared machine offer it, with N above the largest single job (sylph's figure, or 20,000 MB for Kraken2, or 16,000 MB for amplicon).
- **Duration.** Measured on the release examples, environments already built, other runs on the same machine:
  - amplicon, 1-6 MiSeq samples (16S, ITS, 18S, gyrB, rpoB) on 6 cores: 2-7 min;
  - COI, one library on 6 cores: 19-34 min (classification against MIDORI2);
  - shotgun with Kraken2 + sylph, 1-4 samples on 8 cores: 8-16 min.
  Time grows with the number of samples and reads, and the DADA2 error learning can take much longer on large data. Say that these are small examples, not a forecast.
- **The first run on a machine** also builds the conda environments (about 14 GB in all; about 1-2 min per batch with a warm package cache, longer when packages must be downloaded) in `.snakemake/conda/` of this folder, unless `--conda-prefix` or `machine.json` names a shared folder, which saves the space for every later checkout. A first amplicon run also downloads its references (skill `get-databases`).
- **No extra options are needed** for a normal run. Never add `--forceall`, `--delete-all-output` or `--delete-temp-output`.
- **The first minutes.** The console starts with `[MetaFlux v<version>]` banner lines and MetaFlux's start-up notes. A start-up stop ends the run within seconds with a `[MetaFlux]` line and no Error block: `status.py` shows it as a deliberate stop with the way on. Then come environment building, reference downloads and the first jobs. In shotgun runs the first Kraken2 job reads the whole index from disk and is slow while the cache is cold; later samples are faster.
- **After `check_error_model` stopped** and the user agreed to the `accept_unconverged` line, `configure` writes the line into a copy of the run's config (its step 1, "For a resume"). The run goes on with `--resume`, its old name and the new file: error learning is not repeated.

## Confirm with the user

- The launch: the exact command, the cores, the memory and the expected duration.
- A resume, after the user has seen the reason the run stopped.
- `--summarize-at-end`, only when the user asks for it.

## Never

- Never start a run without the user's yes to the exact command.
- Never run Snakemake directly. Always use `tools/launch.py`.
- Never start a second run on the same output folder.
- Never delete the run record, the `.snakemake` folder or any output to make a launch pass. Never run a clean-up script.
- Never run `snakemake --conda-cleanup-envs`: it removes this workflow's conda environments, also while another run uses them.
- Never change the workflow's code to get past a refusal.

## References

- `tools/launch.py`: the options are in its header.
- `.claude/skills/monitor/SKILL.md`: what to do after the start.
