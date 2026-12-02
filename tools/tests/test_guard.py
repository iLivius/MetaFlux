# bioflux-agent-template 0.1.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
import ast
import json
import os
import subprocess
import sys
from pathlib import Path

import guard
import pytest

GUARD = Path(guard.__file__)


@pytest.fixture
def tree(tmp_path, monkeypatch):
    for folder in ("db/gtdb", "db/my folder", "reads", "out_done/04.annotation", "out_failed/tmp", "scratch"):
        (tmp_path / folder).mkdir(parents=True)
    for out, last in (("out_done", "exit 0 2026-11-16 10:00:00"), ("out_failed", "exit 1 2026-11-16 10:00:00")):
        record = tmp_path / out / "bioflux/runs/20261116-090000-x"
        record.mkdir(parents=True)
        (record / "status.txt").write_text(f"started 2026-11-16 09:00:00\n{last}\n")
    config = tmp_path / "cfg"
    config.mkdir()
    (config / "machine.json").write_text(json.dumps(
        {"protected_roots": [str(tmp_path / "db"), str(tmp_path / "reads")]}))
    monkeypatch.setenv("BIOFLUX_CONFIG_DIR", str(config))
    return tmp_path


def run_guard(payload, *args):
    raw = payload if isinstance(payload, str) else json.dumps(payload)
    proc = subprocess.run([sys.executable, str(GUARD), *args], input=raw, capture_output=True, text=True,
                          check=False)
    return proc.returncode, proc.stdout, proc.stderr


def bash(command, cwd):
    return {"hook_event_name": "PreToolUse", "tool_name": "Bash", "cwd": str(cwd),
            "tool_input": {"command": command}}


CASES = [
    ("rm in db", "rm -rf {t}/db/gtdb", True),
    ("relative rm after cd", "cd {t} && rm -rf db/gtdb", True),
    ("cleanup by path", "./workflow/scripts/clean_workdir.sh --run", True),
    ("cleanup through bash", "bash workflow/scripts/clean_workdir.sh --run", True),
    ("cleanup through sh -c", "sh -c 'clean_workdir.sh --run'", True),
    ("cleanup listing only", "workflow/scripts/clean_workdir.sh", False),
    ("find -delete", "find {t}/db -name '*.tmp' -delete", True),
    ("find -exec rm", "find {t}/db -name '*.tmp' -exec rm {{}} +", True),
    ("mv out of reads", "mv {t}/reads/s1_R1.fastq.gz {t}/scratch/", True),
    ("mv into db", "mv {t}/scratch/x {t}/db/", True),
    ("rsync --delete into db", "rsync -a --delete {t}/scratch/ {t}/db/", True),
    ("redirect into db", "echo x > {t}/db/version.txt", True),
    ("rm in finished output", "rm -rf {t}/out_done/04.annotation", True),
    ("rm in failed output", "rm -rf {t}/out_failed/tmp", True),
    ("rm in scratch", "rm -rf {t}/scratch", False),
    ("wrapper and assignment", "FOO=1 nice -n 19 rm -r {t}/db/gtdb", True),
    ("glob in db", "rm {t}/db/*.k2d", True),
    ("quoted path with space", 'rm -rf "{t}/db/my folder"', True),
    ("reading is fine", "ls {t}/db; cat {t}/db/version.json | head", False),
    ("dry run is fine", "snakemake -n --configfile config/x.yaml", False),
]


@pytest.mark.parametrize("label,command,blocked", CASES, ids=[c[0] for c in CASES])
def test_bash_commands(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# How the guard reads bash beyond the cases above: comments, here-documents, line
# continuations, quoted operators, file descriptors, reserved words and wrapper options.
PARSING_CASES = [
    ("comment ends at the newline", "cd {t} # into the tree\nrm -rf db/gtdb", True),
    ("apostrophe in a comment", "# let's tidy up\nrm -rf {t}/db/gtdb", True),
    ("here-document body is not run", "cat > {t}/scratch/a.sh <<'EOF'\nrm -rf {t}/db\nEOF", False),
    ("command after a here-document", "cat > {t}/scratch/a.md <<'EOF'\nIt's done.\nEOF\nrm -rf {t}/db/gtdb", True),
    ("line continuation", "rm -rf \\\n{t}/db/gtdb", True),
    ("quoted > is not a redirection", "grep -c '>' {t}/reads/s1.fa", False),
    ("escaped find parentheses", "find {t}/db \\( -name a -o -name b \\) -delete", True),
    ("file descriptor is not a target", "cd {t}/db && rm -f {t}/scratch/x 2>/dev/null", False),
    ("number before a spaced >", "cd {t}/db && rm -rf 2018 >/dev/null", True),
    ("reserved word before rm", "if [ -d {t}/db ]; then rm -rf {t}/db/gtdb; fi", True),
    ("sudo option cluster", "sudo -Eu root rm -rf {t}/db", True),
    ("command substitution", "echo $(rm -rf {t}/db/gtdb)", True),
    ("cd inside sh -c stays there", "sh -c 'cd {t}/db'; rm -rf gtdb", False),
]


@pytest.mark.parametrize("label,command,blocked", PARSING_CASES, ids=[c[0] for c in PARSING_CASES])
def test_bash_parsing(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# Reaching a protected place without naming a path inside it: through a parent, a glob or
# brace group that covers it, a wrapper, or a command that writes into it.
REACH_CASES = [
    ("rm the parent of db", "rm -rf {t}", True),
    ("rm * in the parent", "cd {t} && rm -rf *", True),
    ("glob prefix is an ancestor", "rm -rf {t}/d*", True),
    ("brace alternative names db", "rm -rf {t}/{{db,x}}", True),
    ("glob that cannot reach a place", "rm -f {t}/*.log", False),
    ("parent of a finished output", "rm -rf {t}/out*", True),
    ("mv the parent of reads", "mv {t} {t}.old", True),
    ("mv into a parent is fine", "mv {t}/scratch/x {t}/", False),
    ("find -delete from a parent", "find {t} -name '*.tmp' -delete", True),
    ("rsync --delete into a parent", "rsync -a --delete {t}/scratch/ {t}/", True),
    ("env options and assignments", "env -i FOO=1 rm -rf {t}/db/gtdb", True),
    ("env -C", "env -C {t}/db rm -rf gtdb", True),
    ("env -S", "env -S 'rm -rf {t}/db'", True),
    ("exec", "exec rm -rf {t}/db", True),
    ("eval", "eval 'rm -rf {t}/db/gtdb'", True),
    ("cd inside eval carries on", "eval cd {t}/db; rm -rf gtdb", True),
    ("zsh -c", "zsh -c 'rm -rf {t}/db'", True),
    ("dash -c", "dash -c 'rm -rf {t}/db'", True),
    ("ksh -c", "ksh -c 'rm -rf {t}/db'", True),
    ("cleanup through exec", "exec ./clean_workdir.sh --run", True),
    ("cp into db", "cp {t}/scratch/x {t}/db/", True),
    ("cp -t into db", "cp -t {t}/db {t}/scratch/x", True),
    ("cp out of db is fine", "cp {t}/db/version.json {t}/scratch/", False),
    ("install into reads", "install -m 644 {t}/scratch/x {t}/reads/x", True),
    ("ln into db", "ln -sf {t}/scratch/x {t}/db/x", True),
    ("ln pointing into db is fine", "ln -s {t}/db/gtdb {t}/scratch/gtdb", False),
    ("tee into db", "echo x | tee -a {t}/db/log", True),
    ("dd of= into reads", "dd if=/dev/zero of={t}/reads/x bs=1 count=1", True),
    ("dd reading reads is fine", "dd if={t}/reads/x of={t}/scratch/x", False),
    ("rsync --remove-source-files from reads", "rsync -a --remove-source-files {t}/reads/ {t}/scratch/", True),
    ("rsync copying reads is fine", "rsync -a {t}/reads/ {t}/scratch/", False),
]


@pytest.mark.parametrize("label,command,blocked", REACH_CASES, ids=[c[0] for c in REACH_CASES])
def test_bash_reach(tree, label, command, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


def test_parent_reason_names_the_place(tree):
    code, _, err = run_guard(bash(f"rm -rf {tree}", tree))
    assert code == 2 and f"{tree} contains {tree}" in err and "read-only" in err


def test_symlink_into_db_is_blocked(tree):
    (tree / "scratch/link").symlink_to(tree / "db/gtdb")
    assert run_guard(bash(f"rm -rf {tree}/scratch/link/", tree))[0] == 2
    write = {"tool_name": "Write", "cwd": str(tree), "tool_input": {"file_path": str(tree / "scratch/link/x.txt")}}
    assert run_guard(write)[0] == 2
    assert run_guard(bash(f"rm -rf {tree}/scratch", tree)) == (0, "", "")  # rm -rf does not follow it


def test_symlinked_root_is_resolved(tree):
    (tree / "dblink").symlink_to(tree / "db")
    (Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json").write_text(
        json.dumps({"protected_roots": [str(tree / "dblink")]}))
    assert run_guard(bash(f"rm -rf {tree}/db/gtdb", tree))[0] == 2


# Fix round 1: brace groups, folder destinations, rsync --remove-source-files on a parent,
# cd inside ( ) and $( ), and here-documents read by a shell. Each case runs from the tree or
# from a folder in it; place is the protected place the reason must name, or None when the
# command must pass with nothing on stderr.
ROUND1_CASES = [
    ("brace group holding a path", "rm -rf {t}/{{db/gtdb,x}}", "", "db"),
    ("brace group starting the target", "rm -rf {{{t}/db,/tmp/x}}", "", "db"),
    ("brace group holding ..", "rm -rf {t}/scratch/{{..,y}}", "", "db"),
    ("brace sequence", "rm -rf {t}/db/{{1..3}}", "", "db"),
    ("brace alternatives in scratch", "rm -rf {t}/scratch/{{a,b}} {t}/{{x,y}}", "", None),
    ("cp -r into a parent folder", "cp -r {t}/scratch/db {t}/", "", "db"),
    ("cp -r -t a parent folder", "cp -r -t {t} {t}/scratch/db", "", "db"),
    ("cp -r of another name into a parent", "cp -r {t}/scratch/a {t}/", "", None),
    ("mv into an existing parent folder", "mv {t}/scratch/reads {t}", "", "reads"),
    ("install into a parent folder", "install {t}/scratch/reads {t}/", "", "reads"),
    ("plain rsync into db", "rsync -a {t}/scratch/ {t}/db/", "", "db"),
    ("rsync without a trailing slash into a parent", "rsync -a {t}/scratch/db {t}/", "", "db"),
    ("rsync with a trailing slash out of db", "rsync -a {t}/db/ {t}/scratch/copy/", "", None),
    ("rsync --remove-source-files on a parent", "rsync -a --remove-source-files {t}/ /x/", "", "db"),
    ("rsync --remove-source-files from scratch", "rsync -a --remove-source-files {t}/scratch/ /x/", "", None),
    ("cd inside ( ) stays there", "(cd /tmp && ls); rm -rf db/gtdb", "", "db"),
    ("cd inside $( ) stays there", "X=$(cd /tmp && pwd); rm -rf db/gtdb", "", "db"),
    ("cd into db inside ( ), rm gtdb from scratch", "(cd {t}/db && ls); rm -rf gtdb", "scratch", None),
    ("cd into db inside ( ), rm x from scratch", "(cd {t}/db && ls); rm -rf x", "scratch", None),
    ("cd inside (...)>file stays there", "(cd /tmp; ls)>{t}/scratch/o; rm -rf db/gtdb", "", "db"),
    ("process substitution keeps the folder", "diff <(ls) x; rm -rf db/gtdb", "", "db"),
    ("unbalanced ) keeps the folder", "cd {t}/scratch; ls ); rm -rf ../db/gtdb", "", "db"),
    ("cd inside ( ) around <( )", "(diff <(ls) x; cd /tmp); rm -rf db/gtdb", "", "db"),
    ("here-document read by bash", "bash <<'EOF'\nrm -rf {t}/db\nEOF", "", "db"),
    ("here-document piped into bash", "cat <<'EOF' | bash\nrm -rf {t}/db\nEOF", "", "db"),
    ("here-document written to a file", "cat > notes.txt <<'EOF'\nrm -rf {t}/db\nEOF", "", None),
    ("harmless here-document read by bash", "bash <<'EOF'\necho hi\nEOF", "", None),
]


@pytest.mark.parametrize("label,command,cwd,place", ROUND1_CASES, ids=[c[0] for c in ROUND1_CASES])
def test_round1(tree, label, command, cwd, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


@pytest.fixture
def copy_tree(tree):
    """The tree plus a third root <t>/srv/db/kraken2; a download <t>/dl/db that holds kraken2,
    a new database <t>/dl/newdb that does not, and a scratch folder holding db/kraken2."""
    for path in ("srv/db/kraken2", "dl/db/kraken2", "dl/newdb", "scratch/db/kraken2"):
        (tree / path).mkdir(parents=True)
        (tree / path / "hash.k2d").write_text("x\n")
    machine = Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json"
    roots = json.loads(machine.read_text())["protected_roots"] + [str(tree / "srv/db/kraken2")]
    machine.write_text(json.dumps({"protected_roots": roots}))
    return tree


# Final wave A1: a copy into the folder above a protected place overwrites the place when the
# source holds the same path, or may when the source cannot be inspected. place is the
# protected place the reason must name, or None when the command must pass silently.
COPY_CASES = [
    ("cp -r a folder into the parent of its twin", "cp -r {t}/dl/db {t}/srv/", "srv/db/kraken2"),
    ("rsync folder contents onto its twin", "rsync -av {t}/dl/db/ {t}/srv/db/", "srv/db/kraken2"),
    ("rsync a folder into the parent of its twin", "rsync -av {t}/dl/db {t}/srv/", "srv/db/kraken2"),
    ("rsync scratch contents onto the tree", "rsync -a {t}/scratch/ {t}/", "db"),
    ("cp -r scratch/. onto the tree", "cp -r {t}/scratch/. {t}/", "db"),
    ("cp -rT onto the twin", "cp -rT {t}/dl/db {t}/srv/db", "srv/db/kraken2"),
    ("cp --no-target-directory onto the twin", "cp -r --no-target-directory {t}/dl/db {t}/srv/db", "srv/db/kraken2"),
    ("cp -r -t the parent of the twin", "cp -r -t {t}/srv {t}/dl/db", "srv/db/kraken2"),
    ("mv a folder into the parent of its twin", "mv {t}/dl/db {t}/srv/", "srv/db/kraken2"),
    ("cp a source that does not exist yet", "cp -r {t}/dl/missing/. {t}/srv/db/", "srv/db/kraken2"),
    ("rsync a pattern onto the twin", "rsync -a {t}/dl/d*/ {t}/srv/db/", "srv/db/kraken2"),
    ("rsync from another machine onto the twin", "rsync -a server:/data/db/ {t}/srv/db/", "srv/db/kraken2"),
    ("cp -r a new database beside the root", "cp -r {t}/dl/newdb {t}/srv/", None),
    ("rsync a folder without the root's path onto the twin", "rsync -a {t}/dl/newdb/ {t}/srv/db/", None),
    ("cp -r newdb/. onto the twin", "cp -r {t}/dl/newdb/. {t}/srv/db", None),
    ("cp a file into the parent of the root", "cp {t}/dl/newdb/hash.k2d {t}/srv/db/", None),
]


@pytest.mark.parametrize("label,command,place", COPY_CASES, ids=[c[0] for c in COPY_CASES])
def test_copy_one_level_up(copy_tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=copy_tree), copy_tree))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{copy_tree}/{place}," in err, err


@pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root reads any folder")
def test_copy_from_an_unreadable_folder_is_blocked(copy_tree):
    locked = copy_tree / "dl/locked"
    locked.mkdir()
    locked.chmod(0)
    try:
        code, _, err = run_guard(bash(f"cp -r {locked}/. {copy_tree}/srv/db/", copy_tree))
    finally:
        locked.chmod(0o755)
    assert code == 2 and "cannot be read" in err, err


def test_running_and_failed_outputs_are_protected(tree):
    record = tree / "out_running/bioflux/runs/20261116-090000-x"
    record.mkdir(parents=True)
    (record / "status.txt").write_text("started 2026-11-16 09:00:00\n")
    for out in ("out_running", "out_failed"):  # no exit line yet; exit 1
        for command in (f"rm -rf {tree}/{out}", f"rm -rf {tree}/{out}/tmp"):
            code, _, err = run_guard(bash(command, tree))
            assert code == 2 and f"{tree}/{out}," in err, err
        edit = {"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(tree / out / "notes.txt")}}
        code, _, err = run_guard(edit)
        assert code == 2 and "read-only" in err, err


# Final wave A3: wrappers, pushd and popd, in-place compressors, sed -i, extraction,
# downloads and Snakemake's own deletes. Each runs from a folder in the tree (cwd).
GAP_CASES = [
    ("conda run a clean-up script", "conda run -n x bash clean_workdir.sh --run", "", True),
    ("conda run rm", "conda run -n x rm -rf {t}/db", "", True),
    ("conda run --cwd", "conda run --cwd {t}/db -n x rm -rf gtdb", "scratch", True),
    ("conda run --name= and flags", "conda run --name=x --no-capture-output --live-stream rm -rf {t}/db/gtdb", "", True),
    ("mamba run a clean-up script", "mamba run -n x bash clean_workdir.sh --run", "", True),
    ("mamba run rm", "mamba run -p {t}/scratch/env rm -rf {t}/db", "", True),
    ("micromamba run rm", "micromamba run -n x --debug-wrapper-scripts rm -rf {t}/reads", "", True),
    ("conda run rm in scratch is fine", "conda run -n x rm -rf {t}/scratch/tmp", "", False),
    ("pushd, then rm", "pushd {t}; rm -rf db", "scratch", True),
    ("popd on an empty stack stays", "popd; rm -rf db", "", True),
    ("popd goes back", "pushd {t}/db && popd && rm -rf gtdb", "scratch", False),
    ("popd goes back one folder", "pushd {t}/scratch; pushd {t}; popd; rm -rf db", "", False),
    ("pushd inside ( ) stays there", "(pushd {t}); rm -rf db", "scratch", False),
    ("gunzip reads", "gunzip {t}/reads/s1_R1.fastq.gz", "", True),
    ("gzip reads", "gzip {t}/reads/s1_R1.fastq", "", True),
    ("pigz -d reads", "pigz -d -p 8 {t}/reads/s1_R1.fastq.gz", "", True),
    ("unpigz reads", "unpigz {t}/reads/s1_R1.fastq.gz", "", True),
    ("bgzip in db", "bgzip -@ 4 {t}/db/variants.vcf", "", True),
    ("bgzip -l is a level", "bgzip -l 9 {t}/db/variants.vcf", "", True),
    ("xz in db", "xz -T 4 {t}/db/table.tsv", "", True),
    ("unxz in db", "unxz {t}/db/table.tsv.xz", "", True),
    ("bzip2 -k in db", "bzip2 -k {t}/db/table.tsv", "", True),
    ("bunzip2 in db", "bunzip2 {t}/db/table.tsv.bz2", "", True),
    ("zstd --rm in db", "zstd --rm {t}/db/table.tsv", "", True),
    ("unzstd in db", "cd {t}/db && unzstd table.tsv.zst", "", True),
    ("gzip -r on a parent", "gzip -r {t}", "", True),
    ("gzip -c to scratch", "gzip -c {t}/reads/s1_R1.fastq > {t}/scratch/x.gz", "", False),
    ("pigz -l and gzip -t only read", "pigz -l {t}/reads/a.gz && gzip -t {t}/reads/a.gz", "", False),
    ("gunzip -dc to a pipe", "gunzip -dc {t}/reads/a.gz | head", "", False),
    ("gzip -c into db", "gzip -c {t}/scratch/x > {t}/db/x.gz", "", True),
    ("sed -i", "sed -i 's/a/b/' {t}/db/version.txt", "", True),
    ("sed -i.bak -e", "sed -i.bak -e 's/a/b/' {t}/db/version.txt", "", True),
    ("sed --in-place", "sed --in-place -E 's/a/b/' {t}/db/version.txt", "", True),
    ("sed -i on a relative file", "sed -i -e s/a/b/ version.txt", "db", True),
    ("sed without -i only reads", "sed -n 1p {t}/db/version.txt", "", False),
    ("sed -i in scratch", "sed -i 's/a/b/' {t}/scratch/x.txt", "", False),
    ("tar -x -C db", "tar -xzf {t}/scratch/a.tar.gz -C {t}/db", "", True),
    ("tar --directory=", "tar --extract --file=a.tar --directory={t}/db", "scratch", True),
    ("tar old style in db", "tar xzf {t}/scratch/a.tar.gz", "db", True),
    ("tar -x in reads", "tar -x -f {t}/scratch/a.tar", "reads", True),
    ("tar -x -C scratch", "tar -xzf a.tar.gz -C {t}/scratch", "", False),
    ("tar -t in db only lists", "tar -tzf a.tar.gz", "db", False),
    ("tar -xO to stdout", "tar -xOzf {t}/db/a.tar.gz member | head", "db", False),
    ("unzip -d db", "unzip -o {t}/scratch/x.zip -d {t}/db", "", True),
    ("unzip in db", "unzip -q x.zip", "db", True),
    ("unzip -d scratch", "unzip {t}/db/x.zip -d {t}/scratch", "", False),
    ("unzip -l in db only lists", "unzip -l x.zip", "db", False),
    ("wget -O into db", "wget -O {t}/db/x.tar.gz https://example.org/x.tar.gz", "", True),
    ("wget -P into db", "wget -q -P {t}/db https://example.org/x.tar.gz", "", True),
    ("wget in db", "wget https://example.org/x.tar.gz", "db", True),
    ("wget -O into scratch", "wget -O {t}/scratch/x.tar.gz https://example.org/x.tar.gz", "db", False),
    ("wget -O - to a pipe", "wget -qO- https://example.org/x | head", "db", False),
    ("curl -o into db", "curl -fsSL -o {t}/db/x.tar.gz https://example.org/x.tar.gz", "", True),
    ("curl -O in db", "curl -O https://example.org/x.tar.gz", "db", True),
    ("curl -o into scratch", "curl -o {t}/scratch/x https://example.org/x", "db", False),
    ("curl to stdout", "curl -s https://example.org/x | head", "db", False),
    ("snakemake --delete-all-output", "snakemake --delete-all-output --cores 1", "", True),
    ("snakemake --delete-temp-output", "snakemake -n --delete-temp-output", "", True),
    ("abbreviated --delete-all", "snakemake --delete-all --cores 1", "", True),
    ("python -m snakemake --delete-all-output", "python -u -m snakemake --delete-all-output", "", True),
    ("launch.py -- --delete-all-output", "python tools/launch.py --config c.yaml --name x -- --delete-all-output", "", True),
    ("conda run snakemake --delete-temp-output", "conda run -n x snakemake --delete-temp-output", "", True),
    ("snakemake dry run", "snakemake -n --cores 1", "", False),
    ("launch.py dry run", "python tools/launch.py --config c.yaml --name x --dry-run", "", False),
]


@pytest.mark.parametrize("label,command,cwd,blocked", GAP_CASES, ids=[c[0] for c in GAP_CASES])
def test_everyday_forms(tree, label, command, cwd, blocked):
    code, _, err = run_guard(bash(command.format(t=tree), tree / cwd), "--cleanup-script", "clean_workdir.sh")
    assert (code == 2) is blocked, err
    assert bool(err.strip()) is blocked


# Residual fix R3: bgzip -o, and zstd or unzstd -o without --rm, keep their input files, so only
# the -o file is a write. place is the protected place the reason must name, or None when the
# command must pass with nothing on stderr.
OUTPUT_CASES = [
    ("zstd -d -o out of db", "zstd -d -o /tmp/table.tsv {t}/db/table.tsv.zst", None),
    ("bgzip -d -o out of db", "bgzip -d -o /tmp/v.vcf {t}/db/v.vcf.gz", None),
    ("zstd -o= out of db", "zstd -d -o=/tmp/table.tsv {t}/db/table.tsv.zst", None),
    ("unzstd -o out of reads", "unzstd -o /tmp/s1.fastq {t}/reads/s1.fastq.zst", None),
    ("bgzip --output and --output= out of db",
     "bgzip -d --output /tmp/v.vcf {t}/db/v.vcf.gz; bgzip -d --output=/tmp/w.vcf {t}/db/w.vcf.gz", None),
    ("zstd --rm -o deletes its input", "zstd -d --rm -o /tmp/x {t}/db/x.zst", "db"),
    ("bgzip -o into db", "bgzip -d -o {t}/db/out.vcf /tmp/v.vcf.gz", "db"),
    ("bgzip -oFILE into db", "bgzip -d -o{t}/db/out.vcf /tmp/v.vcf.gz", "db"),
    ("zstd -o= into reads", "zstd -o={t}/reads/s1.fastq.zst /tmp/s1.fastq", "reads"),
]


@pytest.mark.parametrize("label,command,place", OUTPUT_CASES, ids=[c[0] for c in OUTPUT_CASES])
def test_compressor_output_keeps_the_input(tree, label, command, place):
    code, _, err = run_guard(bash(command.format(t=tree), tree))
    if place is None:
        assert (code, err) == (0, ""), err
    else:
        assert code == 2 and f"{tree}/{place}," in err, err


def test_snakemake_deletes_leave_it_to_the_user(tree):
    code, _, err = run_guard(bash("snakemake --delete-all-output", tree))
    assert code == 2 and "--delete-all-output" in err and "user's job" in err


def test_symlink_before_dotdot_is_resolved(tree):
    (tree / "scratch/link2").symlink_to(tree / "db/gtdb")
    for command in (f"rm -rf {tree}/scratch/link2/../x", f"cd {tree}/scratch/link2 && rm -rf ../x"):
        code, _, err = run_guard(bash(command, tree))
        assert code == 2 and f"{tree}/db," in err, err
    # bash's cd is logical, so cd link2/.. lands in scratch and rm -rf x stays there
    assert run_guard(bash(f"cd {tree}/scratch/link2/.. && rm -rf x", tree)) == (0, "", "")


def test_edit_inside_db_is_blocked(tree):
    payload = {"tool_name": "Edit", "cwd": str(tree), "tool_input": {"file_path": str(tree / "db/notes.txt")}}
    code, _, err = run_guard(payload)
    assert code == 2 and "read-only" in err


def test_write_elsewhere_is_allowed(tree):
    payload = {"tool_name": "Write", "cwd": str(tree), "tool_input": {"file_path": str(tree / "scratch/run.yaml")}}
    assert run_guard(payload)[0] == 0


@pytest.mark.parametrize("raw", ["not json", "{}", '{"tool_name": "Read", "tool_input": {}}',
                                 '{"tool_name": "Bash", "tool_input": {}}'])
def test_unexpected_input_fails_open(tree, raw):
    code, _, err = run_guard(raw)
    assert code == 0 and "Traceback" not in err


def test_malformed_machine_facts_keeps_cleanup_protection(tree):
    (Path(os.environ["BIOFLUX_CONFIG_DIR"]) / "machine.json").write_text("{broken")
    assert run_guard(bash("bash clean_workdir.sh --run", tree), "--cleanup-script", "clean_workdir.sh")[0] == 2
    assert run_guard(bash(f"rm -rf {tree}/db/gtdb", tree))[0] == 0


def test_config_reminder(tree):
    payload = {"hook_event_name": "PostToolUse", "tool_name": "Edit", "cwd": str(tree),
               "tool_input": {"file_path": str(tree / "scratch/run.yaml")}}
    code, out, err = run_guard(payload, "--config-reminder")
    assert code in (0, 2) and "snakemake -n --configfile" in out + err
    payload["tool_input"]["file_path"] = str(tree / "scratch/notes.txt")
    assert run_guard(payload, "--config-reminder")[:2] == (0, "")


def test_settings_command_line_runs_the_guard(tree):
    settings = json.loads((GUARD.parents[1] / "settings.json").read_text())
    bash_hook = settings["hooks"]["PreToolUse"][0]
    assert bash_hook["matcher"] == "Bash"
    command = bash_hook["hooks"][0]["command"].replace("CLEANUP_SCRIPT_NAME", "clean_workdir.sh")
    env = dict(os.environ, CLAUDE_PROJECT_DIR=str(GUARD.parents[2]))
    proc = subprocess.run(["sh", "-c", command], input=json.dumps(bash("bash clean_workdir.sh --run", tree)),
                          capture_output=True, text=True, env=env, check=False)
    assert proc.returncode == 2


def test_guard_stays_python38_compatible():
    source = GUARD.read_text()
    ast.parse(source, feature_version=(3, 8))
    for name in ("is_relative_to", "removeprefix", "removesuffix", "functools.cache", "import yaml"):
        assert name not in source
