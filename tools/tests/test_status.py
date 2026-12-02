# bioflux-agent-template 0.1.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import json
from pathlib import Path

import pytest
import status
import yaml

FIXTURES = Path(__file__).parent / "fixtures"

MONITOR = yaml.safe_load(r'''
template_version: "0.1.0"
workflow: toy
outcome_file: logs/run_outcome.json
launch: {output_dir_key: out, snakefile: Snakefile, cores_key: null, sdm: conda,
         tmpdir_max_length: null, exclusive_until_rule: null, cleaned_marker: null}
stages:
  - {name: first step, done_when: a.txt, finished_rule: a,
     extract: [{label: lines, file: a.txt, regex: "lines=(\\d+)"}]}
  - {name: second step, done_when: "{sample}/b.txt", finished_rule: b}
stops:
  - {rule: check_error_model, match: "\\[check_error_model\\] STOP:", where: console,
     reason: "DADA2's error model did not converge", way_on: "Accept the model code, then run again"}
failures:
  - {match: "AF_UNIX path too long", where: rule_log, cause: "TMPDIR is too long",
     fix: "Set TMPDIR to at most 75 characters, then resume"}
benign:
  - "^\\[FunFlux\\] telomere_units "
''')

FINISHED = """Building DAG of jobs...
Job stats:
job      count
-----  -------
a            1
all          1
total        2

[Mon Nov 16 09:00:01 2026]
localrule a:
    jobid: 1
[Mon Nov 16 09:00:02 2026]
Finished jobid: 1 (Rule: a)
1 of 2 steps (50%) done
[FunFlux] telomere_units F01: telomere repeat unit AACCCT
[Mon Nov 16 09:00:03 2026]
Finished jobid: 0 (Rule: all)
2 of 2 steps (100%) done
Complete log(s): /scrubbed/.snakemake/log/x.snakemake.log
"""

FAILED = """Building DAG of jobs...
Job stats:
job      count
-----  -------
b            1
total        2

[Mon Nov 16 09:00:05 2026]
Error in rule b:
    message: None
    jobid: 2
    log: out/logs/b.log (check log file(s) for error details)
    shell:
        exit 3
Exiting because a job execution failed. Look above for error messages
"""

STOPPED = """Building DAG of jobs...
[check_error_model] STOP: the DADA2 error model of the R2 reads did not converge
[Mon Nov 16 09:10:00 2026]
Error in rule check_error_model:
    message: None
    jobid: 7
    log: out/logs/check_error_model.log (check log file(s) for error details)
Exiting because a job execution failed. Look above for error messages
"""


def make_record(tmp_path, console, status_lines, alive=False, monkeypatch=None, **info):
    out = tmp_path / "out"
    record = out / "bioflux/runs/20261116-090000-toy"
    record.mkdir(parents=True)
    (record / "console.log").write_text(console)
    (record / "status.txt").write_text(status_lines)
    (record / "launch.json").write_text(json.dumps(
        {"workflow": "toy", "launch_dir": str(tmp_path), "output_dir": str(out),
         "screen_session": "bioflux-toy-20261116-090000", **info}))
    if monkeypatch is not None:
        monkeypatch.setattr(status, "screen_alive", lambda session: alive)
        monkeypatch.setattr(status, "screen_installed", lambda: True)
    return record, out


def test_parse_finished():
    s = status.parse_console(FINISHED.splitlines())
    assert (s.total_steps, s.done_steps, s.complete_100, s.errors) == (2, 2, True, [])
    assert [(rule, jobid) for rule, jobid, _ in s.finished] == [("a", 1), ("all", 0)]
    assert s.finished[0][2] == "Mon Nov 16 09:00:02 2026"


def test_parse_failed():
    s = status.parse_console(FAILED.splitlines())
    assert s.exiting_failed and not s.complete_100
    assert s.errors == [status.ErrorBlock("b", 2, ["out/logs/b.log"], None)]


def test_checkpoint_raises_the_total():
    s = status.parse_console(["97 of 99 steps (98%) done", "98 of 102 steps (96%) done"])
    assert (s.done_steps, s.total_steps) == (98, 102)


def test_split_attempts():
    marked = ["x", "### bioflux attempt 1 started 2026-11-16 09:00:00", "a",
              "### bioflux attempt 2 started 2026-11-16 10:00:00", "b"]
    assert status.split_attempts(marked) == [["x", marked[1], "a"], [marked[3], "b"]]
    plain = ["Building DAG of jobs...", "a", "Building DAG of jobs...", "b"]
    assert len(status.split_attempts(plain)) == 2


def test_partial_last_line_and_crlf():
    s = status.parse_console("1 of 3 steps (33%) done\r\n2 of 3 steps (67%) done\r\n3 of".splitlines())
    assert (s.done_steps, s.total_steps) == (2, 3)


def test_load_monitor_names_the_missing_key(tmp_path):
    broken = dict(MONITOR, launch={"snakefile": "Snakefile"})
    (tmp_path / "m.yaml").write_text(yaml.safe_dump(broken))
    with pytest.raises(ValueError, match="launch.output_dir_key"):
        status.load_monitor(tmp_path / "m.yaml")
    broken = dict(MONITOR, stops=[{"rule": "x", "match": "y", "where": "console", "reason": "r"}])
    (tmp_path / "m.yaml").write_text(yaml.safe_dump(broken))
    with pytest.raises(ValueError, match=r"stops\[0\].way_on"):
        status.load_monitor(tmp_path / "m.yaml")


def test_stage_states(tmp_path):
    (tmp_path / "a.txt").write_text("lines=42\n")
    states = status.stage_states(MONITOR, tmp_path, status.parse_console(FINISHED.splitlines()))
    assert [(s["name"], s["state"]) for s in states] == [("first step", "done"), ("second step", "pending")]
    assert states[0]["values"] == {"lines": "42"}
    failed = status.stage_states(MONITOR, tmp_path, status.parse_console(FAILED.splitlines()))
    assert failed[1]["state"] == "failed"


def test_deliberate_stop(tmp_path):
    problem = status.match_problem(MONITOR, status.parse_console(STOPPED.splitlines()), tmp_path)
    assert (problem["kind"], problem["rule"]) == ("deliberate_stop", "check_error_model")
    assert problem["next_step"] == "Accept the model code, then run again"


def test_known_failure_from_rule_log(tmp_path):
    (tmp_path / "out/logs").mkdir(parents=True)
    (tmp_path / "out/logs/b.log").write_text("OSError: AF_UNIX path too long\n")
    problem = status.match_problem(MONITOR, status.parse_console(FAILED.splitlines()), tmp_path)
    assert problem["kind"] == "known_failure" and "75 characters" in problem["next_step"]


def test_benign_lines_are_not_problems(tmp_path):
    assert status.match_problem(MONITOR, status.parse_console(FINISHED.splitlines()), tmp_path) is None


@pytest.mark.parametrize("console,lines,alive,state", [
    (FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n", False, "finished"),
    (FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:05\n", False, "failed"),
    (STOPPED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:10:00\n", False, "stopped"),
    ("1 of 2 steps (50%) done\n", "started 2026-11-16 09:00:00\n", True, "running"),
    ("1 of 2 steps (50%) done\n", "started 2026-11-16 09:00:00\n", False, "interrupted"),
])
def test_run_state(tmp_path, monkeypatch, console, lines, alive, state):
    record, _ = make_record(tmp_path, console, lines, alive, monkeypatch)
    assert status.summarize(record, None, None, MONITOR)["state"] == state


def test_outcome_file_decides(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    (out / "logs").mkdir()
    (out / "logs/run_outcome.json").write_text(json.dumps({
        "format": "bioflux-run-outcome/1", "workflow": "toy", "workflow_version": "1", "commit": None,
        "outcome": "error", "ended": "2026-11-16T09:05:00+01:00", "snakemake_version": "9.27.1",
        "snakemake_log": None, "failed_jobs": [{"rule": "b", "jobid": 2, "logs": ["/x/b.log"], "message": None}]}))
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed" and payload["problem"]["rule"] == "b"
    assert payload["outcome"]["outcome"] == "error"


def test_degraded_mode(tmp_path):
    log_dir = tmp_path / ".snakemake/log"
    log_dir.mkdir(parents=True)
    (log_dir / "2026-11-16T090000.000000.snakemake.log").write_text(FINISHED)
    payload = status.summarize(None, tmp_path / "out", tmp_path, MONITOR)
    assert payload["degraded"] and payload["state"] == "finished" and len(payload["cannot_see"]) == 2


def test_real_bacflux_failure():
    s = status.parse_console((FIXTURES / "bacflux_failed.log").read_text().splitlines())
    assert s.errors[-1].rule == "conjscan_models" and s.errors[-1].jobid == 61
    assert s.errors[-1].logs[0].endswith("logs/mobilome_conjscan_models.log")
    assert (s.done_steps, s.total_steps, s.exiting_failed) == (80, 87, True)


def test_real_metaflux_finish():
    s = status.parse_console((FIXTURES / "metaflux_16S.log").read_text().splitlines())
    assert (s.done_steps, s.total_steps, s.complete_100, s.errors) == (102, 102, True, [])
    assert ("all", 0) in [(rule, jobid) for rule, jobid, _ in s.finished]


def test_real_funflux_four_starts():
    sections = status.split_attempts((FIXTURES / "funflux_hybrid.log").read_text().splitlines())
    assert len(sections) == 2
    assert status.parse_console(sections[0]).errors[0].rule == "funannotate_prediction"
    last = status.parse_console(sections[-1])
    assert (last.errors, last.complete_100, last.total_steps) == ([], True, 10)
    attempts = status.read_status(FIXTURES / "funflux_status.txt")
    assert [a.exit for a in attempts] == [1, 1, 1, 0]


def test_payload_is_small(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, (FIXTURES / "metaflux_16S.log").read_text(),
                            "started 2026-11-14 22:57:57\nexit 0 2026-11-14 23:05:37\n", False, monkeypatch)
    assert len(json.dumps(status.summarize(record, None, None, MONITOR))) < 8000


def test_cli(tmp_path, monkeypatch, capsys):
    record, _ = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n",
                            False, monkeypatch)
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(MONITOR))
    assert status.main(["--record", str(record), "--monitor", str(tmp_path / "monitor.yaml"), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["steps"] == {"done": 2, "total": 2, "percent": 100}
    status.main(["--record", str(record), "--monitor", str(tmp_path / "monitor.yaml")])
    text = capsys.readouterr().out
    assert "finished" in text and "2 of 2" in text


# Cases the rules above leave open.

def write_outcome(out, outcome, ended, failed_jobs=()):
    (out / "logs").mkdir(exist_ok=True)
    (out / "logs/run_outcome.json").write_text(json.dumps({
        "format": "bioflux-run-outcome/1", "workflow": "toy", "workflow_version": "1", "commit": None,
        "outcome": outcome, "ended": ended, "snakemake_version": "9.27.1", "snakemake_log": None,
        "failed_jobs": list(failed_jobs)}))


def test_outcome_from_an_earlier_run_is_ignored(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 10:00:00\nexit 0 2026-11-16 10:30:00\n",
                              False, monkeypatch)
    write_outcome(out, "error", "2026-11-16T09:05:00+01:00", [{"rule": "b", "jobid": 2, "logs": [], "message": None}])
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["outcome"], payload["problem"]) == ("finished", None, None)


def test_outcome_error_with_a_deliberate_stop_is_stopped(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, STOPPED, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    write_outcome(out, "error", "2026-11-16T09:10:01+01:00",
                  [{"rule": "check_error_model", "jobid": 7, "logs": [], "message": None}])
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["problem"]["kind"]) == ("stopped", "deliberate_stop")


@pytest.mark.parametrize("console,state", [
    ("Building DAG of jobs...\nNothing to be done (all requested files are present and up to date).\n", "finished"),
    ("Building DAG of jobs...\nThis was a dry-run (flag -n). The order of jobs does not reflect the order of execution.\n",
     "unknown"),
])
def test_exit_0_without_a_100_percent_line(tmp_path, monkeypatch, console, state):
    record, _ = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:01\n",
                            False, monkeypatch)
    assert status.summarize(record, None, None, MONITOR)["state"] == state


def test_failure_outside_any_job(tmp_path, monkeypatch):
    console = "Building DAG of jobs...\nMissingInputException in rule a in file Snakefile, line 3:\n"
    record, _ = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:01\n",
                            False, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed" and payload["problem"]["rule"] is None
    assert payload["problem"]["logs"] == [str(record / "console.log")]


def test_stages_across_attempts(tmp_path, monkeypatch):
    console = ("### bioflux attempt 1 started 2026-11-16 09:00:00\nFinished jobid: 1 (Rule: a)\n"
               "Error in rule b:\n    jobid: 2\n### bioflux attempt 2 started 2026-11-16 10:00:00\n"
               "Building DAG of jobs...\n")
    record, out = make_record(tmp_path, console, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:01:00\n"
                              "started 2026-11-16 10:00:00\n", True, monkeypatch)
    (out / "a.txt").write_text("lines=7\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert [stage["state"] for stage in payload["stages"]] == ["done", "pending"]
    assert (payload["state"], payload["problem"]) == ("running", None)


def test_cli_folders(tmp_path, monkeypatch, capsys):
    record, out = make_record(tmp_path, FINISHED, "started 2026-11-16 09:00:00\nexit 0 2026-11-16 09:00:03\n",
                              False, monkeypatch)
    newer = record.parent / "20261116-100000-toy"
    newer.mkdir()
    (tmp_path / "monitor.yaml").write_text(yaml.safe_dump(MONITOR))
    monitor = ["--monitor", str(tmp_path / "monitor.yaml"), "--json"]
    assert status.main(["--output-dir", str(out), *monitor]) == 0
    assert json.loads(capsys.readouterr().out)["record"] == str(newer)
    assert status.main(["--record", str(tmp_path / "missing"), *monitor]) == 2
    (tmp_path / "bare").mkdir()
    monkeypatch.chdir(tmp_path)
    assert status.main(["--output-dir", str(tmp_path / "bare"), *monitor]) == 0
    assert json.loads(capsys.readouterr().out)["degraded"] is True


# Final wave B1: a stage file from an earlier run in the same output folder.

LATER_RUN = """Building DAG of jobs...
Job stats:
job      count
-----  -------
b            1
all          1
total        2

[Mon Nov 16 10:00:01 2026]
localrule b:
    jobid: 2
"""


def test_stage_file_from_an_earlier_run_in_a_finished_run(tmp_path, monkeypatch):
    console = "Building DAG of jobs...\nFinished jobid: 0 (Rule: all)\n1 of 1 steps (100%) done\n"
    record, out = make_record(tmp_path, console, "started 2026-11-16 10:00:00\nexit 0 2026-11-16 10:00:05\n",
                              False, monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    first = payload["stages"][0]
    assert payload["state"] == "finished" and first["state"] == "done"
    assert "output from an earlier run" in first["evidence"] and first["values"] == {"lines": "42"}


ENDED = "started 2026-11-16 10:00:00\nexit 1 2026-11-16 10:00:05\n"


def test_stage_whose_rule_is_not_scheduled_is_done(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, LATER_RUN, ENDED, False, monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "failed"
    assert [(s["state"], "earlier run" in s["evidence"]) for s in payload["stages"]] == [
        ("done", True), ("pending", False)]


def test_stage_whose_rule_is_scheduled_stays_pending(tmp_path, monkeypatch):
    record, out = make_record(tmp_path, LATER_RUN.replace("b            1", "a            1"), ENDED, False,
                              monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    first = status.summarize(record, None, None, MONITOR)["stages"][0]
    assert first["state"] == "pending" and "rule a has not finished" in first["evidence"]


# Residual fix R1: while the run may be live, a rule absent from the Job stats table can still
# be scheduled by a checkpoint, so its stage stays pending. In an ended run, the stage also
# stays pending when no row of the table could be read, or there is no table.

@pytest.mark.parametrize("alive,info,state", [(True, {}, "running"), (False, {"host": "other-host"}, "unknown")])
def test_unscheduled_stage_of_a_live_run_stays_pending(tmp_path, monkeypatch, alive, info, state):
    record, out = make_record(tmp_path, LATER_RUN, "started 2026-11-16 10:00:00\n", alive, monkeypatch, **info)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    first = payload["stages"][0]
    assert (payload["state"], first["state"], first["values"]) == (state, "pending", {})
    assert "rule a has not finished" in first["evidence"]


UNREAD_TABLE = """Building DAG of jobs...
Job stats:
job      count    min threads    max threads
-----  -------  -------------  -------------
b            1              1              1
total        1              1              1

"""


@pytest.mark.parametrize("console", ["Building DAG of jobs...\n", UNREAD_TABLE], ids=["no table", "unread table"])
def test_stage_stays_pending_without_a_read_job_stats_table(tmp_path, monkeypatch, console):
    assert status.parse_console(console.splitlines()).scheduled is None
    record, out = make_record(tmp_path, console, ENDED, False, monkeypatch)
    (out / "a.txt").write_text("lines=42\n")
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["stages"][0]["state"]) == ("failed", "pending")


# Final wave B2: a run started on another host, or no screen here.

RUNNING = "1 of 2 steps (50%) done\n"


def test_run_on_another_host_is_unknown(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch,
                            host="other-host")
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "unknown"
    assert "the screen session (the run was started on another host: other-host)" in payload["cannot_see"]


def test_run_on_this_host_reads_screen(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch,
                            host=status.this_host())
    assert status.summarize(record, None, None, MONITOR)["state"] == "interrupted"


def test_another_host_with_an_exit_line_is_read_as_usual(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 09:00:05\n",
                            False, monkeypatch, host="other-host")
    assert status.summarize(record, None, None, MONITOR)["state"] == "failed"


def test_without_screen_the_state_is_unknown(tmp_path, monkeypatch):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", False, monkeypatch)
    monkeypatch.setattr(status, "screen_installed", lambda: False)
    payload = status.summarize(record, None, None, MONITOR)
    assert payload["state"] == "unknown"
    assert "screen sessions (screen is not installed here)" in payload["cannot_see"]


@pytest.mark.parametrize("alive,state", [(True, "running"), (False, "interrupted")])
def test_record_without_host_reads_screen(tmp_path, monkeypatch, alive, state):
    record, _ = make_record(tmp_path, RUNNING, "started 2026-11-16 09:00:00\n", alive, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert (payload["state"], payload["cannot_see"]) == (state, [])


# Final wave B3: elapsed time per attempt.

def test_elapsed_per_attempt(tmp_path, monkeypatch, capsys):
    record, _ = make_record(tmp_path, FAILED, "started 2026-11-16 09:00:00\nexit 1 2026-11-16 10:02:03\n"
                            "started 2026-11-16 11:00:00\n", True, monkeypatch)
    payload = status.summarize(record, None, None, MONITOR)
    assert [attempt["elapsed"] for attempt in payload["attempts"]] == [3723, None]
    text = status.render_text(payload)
    assert "exit 1 at 2026-11-16 10:02:03, elapsed 1:02:03" in text
    assert "started 2026-11-16 11:00:00, no exit yet\n" in text + "\n"


# Final wave D2: the optional launch.input_dir_keys.

def test_load_monitor_input_dir_keys(tmp_path):
    path = tmp_path / "m.yaml"
    for keys, loaded in ((["reads.dir", "long_reads.dir"], ["reads.dir", "long_reads.dir"]), (None, [])):
        launch = dict(MONITOR["launch"], **({} if keys is None else {"input_dir_keys": keys}))
        path.write_text(yaml.safe_dump(dict(MONITOR, launch=launch)))
        assert status.load_monitor(path)["launch"]["input_dir_keys"] == loaded
    for bad in ("reads.dir", ["reads.dir", 3], [""], {"reads": "dir"}):
        path.write_text(yaml.safe_dump(dict(MONITOR, launch=dict(MONITOR["launch"], input_dir_keys=bad))))
        with pytest.raises(ValueError, match=r"m\.yaml: launch\.input_dir_keys"):
            status.load_monitor(path)
