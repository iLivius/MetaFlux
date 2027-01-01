"""MetaFlux's tools/monitor.yaml against real MetaFlux consoles.

What this tests: that status.py, reading MetaFlux's own monitor.yaml, gives the known outcome of
recorded runs: finished, stopped at a named rule (a deliberate stop), or failed with a known cause.
The generic behaviour of status.py is tested in test_status.py (a copy from the BioFlux template);
this file tests only MetaFlux's patterns.

Where the fixtures come from (tools/tests/fixtures/metaflux_*.log). Each is a console of a real
MetaFlux run from the v2.7.0 release testing, cut to the lines that matter (the start, the Job stats
table and the end) and passed through BioFlux's scrub_log.py, so paths, user and host names read
"scrubbed". Conda activation lines were left out. They were printed by pre-release code, so the
banner reads v2.6.1.
  metaflux_16S.log                  finished 16S run (from the template)
  metaflux_check_error_model.log    16S run with learning capped at 2 rounds: check_error_model stop
  metaflux_choose_error_model.log   one binned and one continuous sample: choose_error_model stop
  metaflux_startup_missing_r2.log   dry run on a folder whose sample has no R2 file: start-up stop
  metaflux_lock.log                 start after a kill -9: Snakemake's LockException
  metaflux_keyerror_min.log         16S run with a 259-character output path: KeyError: 'min'
Two cases have no whole MetaFlux console on record: Kraken2 without read pairs (the pigz line), and a
converted reference that is missing. Their tests below build a short console around the real lines,
and say so.
"""
import json
from pathlib import Path

import pytest
import status

TOOLS = Path(__file__).resolve().parents[1]
FIXTURES = Path(__file__).parent / "fixtures"
# The real monitor.yaml of this repository, checked by status.load_monitor as launch.py does.
MONITOR = status.load_monitor(TOOLS / "monitor.yaml")


def console(name: str) -> str:
    return (FIXTURES / name).read_text(encoding="utf-8")


def make_record(tmp_path, monkeypatch, console_text: str, exit_code: int | None) -> Path:
    """A run record as launch.py writes it, holding the given console and exit code.
    exit_code None means the run has no exit line yet (still running or killed)."""
    out = tmp_path / "out"
    record = out / "bioflux/runs/20261104-185036-test"
    record.mkdir(parents=True)
    (record / "console.log").write_text(console_text, encoding="utf-8")
    lines = "started 2026-11-04 18:50:36\n"
    if exit_code is not None:
        lines += f"exit {exit_code} 2026-11-04 19:00:40\n"
    (record / "status.txt").write_text(lines, encoding="utf-8")
    (record / "launch.json").write_text(json.dumps(
        {"workflow": "metaflux", "launch_dir": str(tmp_path), "output_dir": str(out),
         "screen_session": "bioflux-test-20261104-185036"}), encoding="utf-8")
    monkeypatch.setattr(status, "screen_alive", lambda session: False)
    monkeypatch.setattr(status, "screen_installed", lambda: True)
    return record


def test_monitor_yaml_is_valid():
    # load_monitor raised at import time if a key were missing; check what MetaFlux needs.
    assert MONITOR["workflow"] == "metaflux"
    assert MONITOR["launch"]["output_dir_key"] == "output.out_dir"
    # The folders the guard should protect; test_preflight.py tests what the preflight says about them.
    assert MONITOR["launch"]["input_dir_keys"] == ["input.fastq_dir", "references.kraken_db"]
    # The generic start-up stop must stay last: the first matching stop wins.
    assert MONITOR["stops"][-1]["match"] == "^\\[MetaFlux\\] "


def test_finished_run(tmp_path, monkeypatch):
    record = make_record(tmp_path, monkeypatch, console("metaflux_16S.log"), 0)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "finished"
    assert payload["problem"] is None  # the [MetaFlux] notes and the banner are benign


def test_check_error_model_stop(tmp_path, monkeypatch):
    # The stop met most often: the way on is the accept_unconverged line, after the user agrees.
    record = make_record(tmp_path, monkeypatch, console("metaflux_check_error_model.log"), 1)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "stopped"
    problem = payload["problem"]
    assert (problem["kind"], problem["rule"]) == ("deliberate_stop", "check_error_model")
    assert "accept_unconverged" in problem["next_step"] and "agree" in problem["next_step"]


def test_choose_error_model_stop(tmp_path, monkeypatch):
    record = make_record(tmp_path, monkeypatch, console("metaflux_choose_error_model.log"), 1)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "stopped"
    assert (payload["problem"]["kind"], payload["problem"]["rule"]) == ("deliberate_stop", "choose_error_model")


def test_start_up_stop_without_error_block(tmp_path, monkeypatch):
    # A start-up stop comes before any job: no "Error in rule" block, only the [MetaFlux] line.
    # The "[MetaFlux] warning:" line above it must not be taken for the stop.
    record = make_record(tmp_path, monkeypatch, console("metaflux_startup_missing_r2.log"), 1)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "stopped"
    assert payload["problem"]["kind"] == "deliberate_stop"
    assert payload["problem"]["rule"] == "(start-up)"


def test_lock_after_a_kill(tmp_path, monkeypatch):
    record = make_record(tmp_path, monkeypatch, console("metaflux_lock.log"), 1)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed"
    assert payload["problem"]["kind"] == "known_failure"
    assert "--resume" in payload["problem"]["next_step"]


def test_long_output_path_before_v270(tmp_path, monkeypatch):
    record = make_record(tmp_path, monkeypatch, console("metaflux_keyerror_min.log"), 1)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed"
    assert payload["problem"]["kind"] == "known_failure"
    assert "File name too long" in payload["problem"]["next_step"]


# A short console built for this test (not a recorded run): a Kraken2 job block and the pigz line
# exactly as the zero-pairs test on v2.7.0 printed it (fastp kept no pair of sample S).
PIGZ_CONSOLE = """Building DAG of jobs...
Job stats:
job        count
-------  -------
kraken2        1
total          1

[Wed Nov 18 10:00:00 2026]
localrule kraken2:
    log: out/logs/kraken2/S.log
    jobid: 5
    wildcards: sample=S
pigz: skipping: 02.classification/kraken2/S_1.fastq does not exist
[Wed Nov 18 10:00:02 2026]
Error in rule kraken2:
    message: None
    jobid: 5
    log: out/logs/kraken2/S.log (check log file(s) for error details)
Exiting because a job execution failed. Look below for error messages
"""


def test_kraken2_with_no_pairs(tmp_path, monkeypatch):
    record = make_record(tmp_path, monkeypatch, PIGZ_CONSOLE, 1)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed"
    assert payload["problem"]["kind"] == "known_failure"
    assert "min_read_length" in payload["problem"]["next_step"]


# A short console built for this test (not a recorded run). The lines from "Waiting" on are those that
# Snakemake 9.23.1 printed for a small test workflow whose input was moved away before its step
# started; the paths and the rule name are MetaFlux's.
MISSING_REFERENCE_CONSOLE = """Building DAG of jobs...
Job stats:
job                count
---------------  -------
assign_taxonomy        1
total                  1

[Tue Dec 29 10:00:00 2026]
rule assign_taxonomy:
    log: out/logs/assign_taxonomy.log
    jobid: 1
Waiting at most 5 seconds for missing files:
/shared/refdb/{name} (missing locally)
"""
MISSING_REFERENCE_END = """WorkflowError in rule assign_taxonomy in file "/scrubbed/MetaFlux/workflow/rules/amplicon/80_taxonomy.smk", line 124:
OSError: Missing files after 5 seconds. This might be due to filesystem latency. If that is the case, consider to increase the wait time with --latency-wait:
/shared/refdb/{name} (missing locally, parent dir contents: .{base}.host.4321.tmp, other_file.fa.gz)
"""


# Every file that a conversion script writes, by its name in workflow/markers/*.yaml ({other} is the
# setting amplicon.taxonomy.silva_other).
@pytest.mark.parametrize("name", [
    "silva/silva_nr99_v144_toGenus_7rank_{other}_trainset.fa.gz",
    "silva/silva_nr99_v144_7rank_{other}_sintax.fa.gz",
    "silva/silva_nr99_v138.2_sintax.fa.gz",
    "pr2/pr2_SSU_UTAX_domain-first.fasta.gz",
    "rpob/rpob_refseq_cc_20240707_domain-d_dada2.fa.gz",
    "midori2/GB273/midori2_gb273_uniq_nuc_sp_co1_metaflux_sintax.fasta.gz",
])
def test_converted_reference_missing_during_a_rebuild(tmp_path, monkeypatch, name):
    # Another MetaFlux folder with the same refdb_root is making the reference again.
    packs = "".join(path.read_text(encoding="utf-8") for path in (TOOLS.parent / "workflow/markers").glob("*.yaml"))
    assert name in packs  # a renamed reference must be renamed in monitor.yaml's pattern too
    name = name.replace("{other}", "other-verbatim")
    text = (MISSING_REFERENCE_CONSOLE + MISSING_REFERENCE_END).format(name=name, base=name.rsplit("/", 1)[-1])
    payload = status.summarize(make_record(tmp_path, monkeypatch, text, 1), None, None, MONITOR)
    assert payload["state"] == "failed"
    assert payload["problem"]["kind"] == "known_failure"
    assert "refdb_root" in payload["problem"]["reason"] and "resume" in payload["problem"]["next_step"]


def test_waiting_for_a_reference_is_not_a_problem_yet(tmp_path):
    # Snakemake waits a few seconds first; the file may come back, so nothing is reported.
    text = MISSING_REFERENCE_CONSOLE.format(name="silva/silva_nr99_v138.2_sintax.fa.gz")
    assert status.match_problem(MONITOR, status.parse_console(text.splitlines()), tmp_path) is None


@pytest.mark.parametrize("line", [
    "[MetaFlux v2.7.0] mode=amplicon, input=local, 6 sample(s) in /scrubbed/reads",
    "[MetaFlux] warning: mode=shotgun but amplicon.primers fields are set — they will be ignored",
    "[MetaFlux] note: amplicon.dada2.learn_errors.max_flat_rounds (20) is not smaller than max_consist (2)",
    "[MetaFlux] sylph databases: 2 files, 26.66 GB; sylph_profile asks for 34,601 MB",
    "[MetaFlux] organelle filter: on — ASVs that Metaxa2 calls mitochondria or chloroplast are removed",
    "[MetaFlux] COI screens: frame check on, off-target guard on",
    "[check_error_model] NOTE: R1:63596cf3 accepted (not converged)",
])
def test_notes_of_a_running_run_are_not_problems(tmp_path, line):
    # While a run is going, a note on the console must not show up as a stop.
    summary = status.parse_console(["Building DAG of jobs...", line, "1 of 99 steps (1%) done"])
    assert status.match_problem(MONITOR, summary, tmp_path) is None


def test_every_console_pattern_starts_at_the_line_start():
    entries = MONITOR["stops"] + MONITOR["failures"]
    assert [e["match"] for e in entries if e["where"] == "console" and not e["match"].startswith("^")] == []


# Error lines as they reach the console: each starts in the first column. Snakemake also prints the whole
# script of a failed job, indented. A text that only stands in that script was never printed as an error.
@pytest.mark.parametrize("line", [
    "host reference missing: /data/host/genome.fa",
    "KeyError: 'min'",
    "ValueError: no 'Input:' and 'Result:' lines in BBDuk log logs/decontam_phix/S.log",
    "LockException:",
    "IncompleteFilesException:",
    "refdb/silva/silva_nr99_v138.2_sintax.fa.gz (missing locally, parent dir contents: )",
])
def test_an_error_line_counts_but_not_the_same_text_in_a_script(tmp_path, line):
    printed = status.parse_console(["Building DAG of jobs...", line])
    assert status.match_problem(MONITOR, printed, tmp_path) is not None
    in_a_script = status.parse_console(["Building DAG of jobs...", f'            echo "{line}" >&2'])
    assert status.match_problem(MONITOR, in_a_script, tmp_path) is None


def test_every_stage_file_is_relative():
    for stage in MONITOR["stages"]:
        assert not stage["done_when"].startswith("/"), stage["name"]
