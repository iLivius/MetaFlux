"""Tests of tools/preflight.py, MetaFlux's own pre-launch checks, on synthetic folders.

What is tested: the read naming and pairing MetaFlux needs, the rules of MetaFlux before v2.7.0,
the primer scan on the read starts, the kind of quality values, the Kraken2 index files and memory,
the sylph memory formula, the output folder, and the run config laid over the template. Each test
builds its own small folder under pytest's tmp_path: tiny gzipped FASTQ files with made-up reads,
empty or sparse database files. No real read or database is touched, and nothing is downloaded.
The generic checks (memory, TMPDIR, protected folders) are tested in test_preflight_lib.py.
"""
import gzip
import json
from pathlib import Path

import pytest
import preflight

PASS, WARN, FAIL = preflight.PASS, preflight.WARN, preflight.FAIL

# Two real primers (515F and 806R, 16S V4) with IUPAC codes, and one plain base sequence each
# that matches them, so that a read can start with the primer.
FWD, FWD_READ = "GTGYCAGCMGCCGCGGTAA", "GTGCCAGCAGCCGCGGTAA"
REV, REV_READ = "GGACTACNVGGGTWTCTAAT", "GGACTACAAGGGTATCTAAT"
INSERT = "ACGTTGCA" * 15           # 120 bases standing in for the amplicon
BINNED = [12, 23, 37]              # NextSeq-like: 3 values above Q2, none next to another
CONTINUOUS = list(range(10, 41))   # MiSeq-like: 31 values


def qualities(values: list[int], length: int) -> str:
    """A quality line of the given length that cycles through the given Phred scores."""
    return "".join(chr(33 + values[i % len(values)]) for i in range(length))


def write_fastq(path: Path, seqs: list[str], values: list[int]) -> Path:
    """A gzipped FASTQ file with one record per sequence."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as handle:
        for number, seq in enumerate(seqs):
            handle.write(f"@read{number}\n{seq}\n+\n{qualities(values, len(seq))}\n")
    return path


def write_pair(folder: Path, sample: str, r1_seqs, r2_seqs, values=CONTINUOUS, ext="fastq.gz"):
    write_fastq(folder / f"{sample}_R1.{ext}", r1_seqs, values)
    write_fastq(folder / f"{sample}_R2.{ext}", r2_seqs, values)


def by_name(checks, name):
    """The one Check whose name starts with the given text."""
    found = [check for check in checks if check.name.startswith(name)]
    assert len(found) == 1, [check.name for check in checks]
    return found[0]


@pytest.fixture
def memory(monkeypatch):
    """Set the machine's memory, in GB, as preflight.py reads it."""
    def set_memory(gb):
        monkeypatch.setattr(preflight, "read_meminfo_total_gb", lambda: gb)
    return set_memory


# ------------------------------------------------------------------ the config

def test_merge_lays_the_run_config_over_the_template():
    template = {"mode": "amplicon", "amplicon": {"type": "16S", "dada2": {"max_ee": [2, 5], "trunc_q": 2}}}
    run = {"amplicon": {"dada2": {"max_ee": [1]}}}
    merged = preflight._merge(template, run)
    # blocks merge key by key, a list is replaced whole (as Snakemake does)
    assert merged == {"mode": "amplicon", "amplicon": {"type": "16S", "dada2": {"max_ee": [1], "trunc_q": 2}}}


def test_load_config_keeps_the_template_underneath(tmp_path):
    run_config = tmp_path / "run.yaml"
    run_config.write_text("mode: shotgun\n")
    merged, problems = preflight.load_config(run_config)
    assert problems == []
    assert merged["mode"] == "shotgun"
    assert "amplicon" in merged and "references" in merged  # keys the run config does not set


def test_unreadable_config_is_a_fail(tmp_path):
    run_config = tmp_path / "run.yaml"
    run_config.write_text("mode: [unclosed\n")
    merged, problems = preflight.load_config(run_config)
    assert merged == {} and problems[0].status == FAIL


def test_unreadable_config_is_reported_without_its_text(tmp_path):
    # The quote in line 2 is never closed. The message gives the line, not what stands in it.
    run_config = tmp_path / "run.yaml"
    run_config.write_text("mode: shotgun\ntoken: 'my-secret\n")
    problem = preflight.load_config(run_config)[1][0]
    assert "line 2" in problem.message
    assert "my-secret" not in problem.message + problem.fix


@pytest.mark.parametrize("line", [b"mode: caf\xe9\n", b"date: 2026-13-45\n"])
def test_bad_characters_or_an_impossible_date_are_a_fail(tmp_path, line):
    # A file that is not UTF-8, and a 13th month. Both used to end the preflight with a Python error
    # and exit code 1, which the run skill reads as "warnings only".
    run_config = tmp_path / "run.yaml"
    run_config.write_bytes(line)
    merged, problems = preflight.load_config(run_config)
    assert merged == {} and problems[0].status == FAIL


# --------------------------------------------------------------------- the reads

def test_find_read_pairs_r1_r2_naming(tmp_path):
    write_pair(tmp_path, "soilA", ["A"], ["A"])
    write_pair(tmp_path, "soilB", ["A"], ["A"])
    found = preflight.find_read_pairs(tmp_path)
    assert found["naming"] == "_R1" and sorted(found["pairs"]) == ["soilA", "soilB"]
    assert found["missing_r2"] == [] and found["extensions"] == ["fastq.gz"]


def test_find_read_pairs_sra_naming_and_missing_mate(tmp_path):
    write_fastq(tmp_path / "SRR1_1.fq.gz", ["A"], CONTINUOUS)
    write_fastq(tmp_path / "SRR1_2.fq.gz", ["A"], CONTINUOUS)
    write_fastq(tmp_path / "SRR2_1.fq.gz", ["A"], CONTINUOUS)
    found = preflight.find_read_pairs(tmp_path)
    assert found["naming"] == "_1" and list(found["pairs"]) == ["SRR1"]
    assert found["missing_r2"] == ["SRR2_2.fq.gz"]


def test_illumina_names_are_not_found(tmp_path):
    write_fastq(tmp_path / "S1_L001_R1_001.fastq.gz", ["A"], CONTINUOUS)
    write_fastq(tmp_path / "S1_L001_R2_001.fastq.gz", ["A"], CONTINUOUS)
    assert preflight.find_read_pairs(tmp_path)["naming"] is None


def amplicon_config(reads: Path, out: Path, **amplicon) -> dict:
    return {"mode": "amplicon", "input": {"fastq_dir": str(reads)}, "output": {"out_dir": str(out)},
            "amplicon": {"type": "16S", "taxonomy": {"method": "sintax"}, **amplicon}}


def test_amplicon_needs_r1_r2_names(tmp_path):
    write_fastq(tmp_path / "reads/S_1.fastq.gz", ["A"], CONTINUOUS)
    write_fastq(tmp_path / "reads/S_2.fastq.gz", ["A"], CONTINUOUS)
    checks = []
    preflight._read_checks(amplicon_config(tmp_path / "reads", tmp_path / "out"), "amplicon", False, checks)
    assert by_name(checks, "read naming").status == FAIL


def test_missing_r2_is_a_fail(tmp_path):
    write_pair(tmp_path / "reads", "A", ["A"], ["A"])
    write_fastq(tmp_path / "reads/B_R1.fastq.gz", ["A"], CONTINUOUS)
    checks = []
    preflight._read_checks(amplicon_config(tmp_path / "reads", tmp_path / "out"), "amplicon", False, checks)
    assert by_name(checks, "read pairs").status == FAIL


def test_old_shotgun_code_warns_that_the_r1_file_is_deleted(tmp_path):
    write_fastq(tmp_path / "reads/B_R1.fastq.gz", ["A"], CONTINUOUS)
    config = {"mode": "shotgun", "input": {"fastq_dir": str(tmp_path / "reads")}}
    checks = []
    preflight._read_checks(config, "shotgun", True, checks)
    assert "deletes its R1 file" in by_name(checks, "read pairs").message


@pytest.mark.parametrize("old_code,status", [(True, FAIL), (False, PASS)])
def test_fq_files_need_v270(tmp_path, old_code, status):
    write_pair(tmp_path / "reads", "A", ["A"], ["A"], ext="fq.gz")
    checks = []
    preflight._read_checks(amplicon_config(tmp_path / "reads", tmp_path / "out"), "amplicon", old_code, checks)
    if status == FAIL:
        assert by_name(checks, "read extensions").status == FAIL
    else:
        assert [check.name for check in checks] == ["read pairs"] and checks[0].status == PASS


def test_mixed_extensions_are_a_fail(tmp_path):
    write_pair(tmp_path / "reads", "A", ["A"], ["A"], ext="fq.gz")
    write_pair(tmp_path / "reads", "B", ["A"], ["A"], ext="fastq.gz")
    checks = []
    preflight._read_checks(amplicon_config(tmp_path / "reads", tmp_path / "out"), "amplicon", False, checks)
    assert by_name(checks, "read extensions").status == FAIL


# ------------------------------------------------------------- the output folder

def test_output_folder_with_files_is_a_warn(tmp_path):
    (tmp_path / "out").mkdir()
    (tmp_path / "out/old.txt").write_text("x")
    checks = preflight._output_checks(amplicon_config(tmp_path, tmp_path / "out"), "amplicon", False)
    assert by_name(checks, "output folder contents").status == WARN


@pytest.mark.parametrize("old_code,expected", [(True, ["output folder length"]), (False, [])])
def test_long_output_path_matters_only_before_v270(tmp_path, old_code, expected):
    out = tmp_path / ("x" * 230)  # over 210 bytes once absolute
    checks = preflight._output_checks(amplicon_config(tmp_path, out), "amplicon", old_code)
    assert [check.name for check in checks] == expected


def test_long_output_path_is_fine_without_extraction(tmp_path):
    out = tmp_path / ("x" * 230)
    config = amplicon_config(tmp_path, out, extraction={"enabled": False})
    assert preflight._output_checks(config, "amplicon", True) == []


# ---------------------------------------------------------------- the primers

@pytest.mark.parametrize("read,expected", [
    (FWD_READ + INSERT, True),                 # primer at the start
    ("NNNNN" + FWD_READ + INSERT, True),       # a spacer of 5 bases before it
    ("N" * 11 + FWD_READ + INSERT, False),     # more than 10 bases in
    ("TTTTTTTT" + FWD_READ[8:] + INSERT, False),  # 8 of 19 bases wrong: over 20 %
    ("GTACCAGCAGCCGCGGTAA" + INSERT, True),    # 1 base wrong: within 20 %
])
def test_primer_at_start(read, expected):
    assert preflight.primer_at_start(read, FWD) is expected


def scan(tmp_path, r1, r2):
    reads = tmp_path / "reads"
    write_pair(reads, "A", r1, r2)
    return preflight._primer_scan(preflight.find_read_pairs(reads)["pairs"], FWD, REV)


def test_primers_in_place(tmp_path):
    check = scan(tmp_path, [FWD_READ + INSERT] * 20, [REV_READ + INSERT] * 20)
    assert check.status == PASS


def test_primers_swapped(tmp_path):
    check = scan(tmp_path, [REV_READ + INSERT] * 20, [FWD_READ + INSERT] * 20)
    assert check.status == WARN and "swapped" in check.message


def test_primers_in_both_orientations(tmp_path):
    r1 = [FWD_READ + INSERT] * 10 + [REV_READ + INSERT] * 10
    r2 = [REV_READ + INSERT] * 10 + [FWD_READ + INSERT] * 10
    check = scan(tmp_path, r1, r2)
    assert check.status == WARN and "both orientations" in check.message


def test_primers_missing(tmp_path):
    # primers already removed: every pair would be discarded by primer trimming
    check = scan(tmp_path, [INSERT] * 20, [INSERT] * 20)
    assert check.status == FAIL and "ask the user" in check.fix


def test_unset_primer_file_and_fixed_method(tmp_path):
    config = amplicon_config(tmp_path, tmp_path / "out", type="gyrB", taxonomy={"method": "sintax"},
                             primers={"fwd": "/path/to/fwd_primer.fasta", "rev": "/path/to/rev_primer.fasta"})
    checks = preflight._amplicon_checks(config, {})
    assert by_name(checks, "taxonomy method").status == FAIL      # gyrB needs rdp
    assert by_name(checks, "primer file amplicon.primers.fwd").status == FAIL


def test_read_primer(tmp_path):
    fasta = tmp_path / "fwd.fasta"
    fasta.write_text(">515F\ngtgycagcmg\nCCGCGGTAA\n>other\nAAAA\n")
    assert preflight.read_primer(fasta) == FWD


# ------------------------------------------------------- the kind of quality values

@pytest.mark.parametrize("values,kind", [
    ({12, 23, 37}, "binned"),
    (set(range(10, 41)), "continuous"),
    ({30, 37}, "too few"),
    ({20, 21, 22, 30}, "undetermined"),   # neighbours: not the gaps of binned values
    (set(range(10, 25)), "undetermined"), # 15 values: between the two kinds
])
def test_quality_kind(values, kind):
    assert preflight.quality_kind(values) == kind


def test_quality_values_ignore_q2_and_below(tmp_path):
    fastq = write_fastq(tmp_path / "A_R1.fastq.gz", ["ACGTACGT"], [2, 12, 23, 37])
    values, longest = preflight.quality_values(fastq)
    assert values == {12, 23, 37} and longest == 8


def test_binned_reads_suggest_simulate(tmp_path):
    write_pair(tmp_path / "reads", "A", [INSERT], [INSERT], values=BINNED)
    pairs = preflight.find_read_pairs(tmp_path / "reads")["pairs"]
    checks = preflight._quality_checks({"amplicon": {"trunc_len": {"method": "quality"}}}, pairs)
    assert by_name(checks, "quality values").status == PASS
    assert by_name(checks, "truncation method").status == WARN


def test_mixed_instruments_warn(tmp_path):
    write_pair(tmp_path / "reads", "nextseq", [INSERT], [INSERT], values=BINNED)
    write_pair(tmp_path / "reads", "miseq", [INSERT], [INSERT], values=CONTINUOUS)
    pairs = preflight.find_read_pairs(tmp_path / "reads")["pairs"]
    checks = preflight._quality_checks({}, pairs)
    assert by_name(checks, "quality values").status == WARN
    assert "choose_error_model" in by_name(checks, "quality values").fix


def test_shotgun_minimum_at_read_length_warns(tmp_path):
    write_pair(tmp_path / "reads", "S", ["A" * 100], ["A" * 100])
    reads = preflight.find_read_pairs(tmp_path / "reads")
    checks = preflight._shotgun_read_length_check({"shotgun": {"fastp": {"min_read_length": 100}}}, reads)
    assert checks[0].status == WARN
    checks = preflight._shotgun_read_length_check({"shotgun": {"fastp": {"min_read_length": 70}}}, reads)
    assert checks[0].status == PASS


# ------------------------------------------------------------------- databases

def kraken_db(folder: Path, hash_bytes: int, kmer_distrib=True) -> Path:
    """A fake Kraken2 index: the files MetaFlux needs, hash.k2d as a sparse file of the given size."""
    folder.mkdir(parents=True)
    with open(folder / "hash.k2d", "wb") as handle:
        handle.truncate(hash_bytes)
    (folder / "opts.k2d").write_bytes(b"x")
    (folder / "taxo.k2d").write_bytes(b"x")
    if kmer_distrib:
        (folder / "database150mers.kmer_distrib").write_text("x")
    return folder


def shotgun_config(**references) -> dict:
    return {"mode": "shotgun", "shotgun": {"profiler": "kraken2"}, "references": references}


def test_complete_kraken2_index(tmp_path, memory):
    memory(64)
    db = kraken_db(tmp_path / "k2", 1024)
    checks = preflight._kraken2_checks(shotgun_config(kraken_db=str(db)))
    assert [check.status for check in checks] == [PASS, PASS]


def test_kraken2_index_without_bracken_files(tmp_path, memory):
    memory(64)
    db = kraken_db(tmp_path / "k2", 1024, kmer_distrib=False)
    check = preflight._kraken2_checks(shotgun_config(kraken_db=str(db)))[0]
    assert check.status == FAIL and "kmer_distrib" in check.message


def test_kraken2_placeholder_is_a_fail():
    check = preflight._kraken2_checks(shotgun_config(kraken_db="/path/to/kraken2_db"))[0]
    assert check.status == FAIL


@pytest.mark.parametrize("mapping,status", [(True, WARN), (False, FAIL)])
def test_kraken2_index_larger_than_memory(tmp_path, memory, mapping, status):
    memory(1)
    db = kraken_db(tmp_path / "k2", 2 * 1024**3)  # 2 GiB, sparse: no real disk used
    config = shotgun_config(kraken_db=str(db))
    config["shotgun"]["kraken"] = {"memory_mapping": mapping}
    assert by_name(preflight._kraken2_checks(config), "Kraken2 index and memory").status == status


def test_sylph_memory_formula(tmp_path, memory):
    db = tmp_path / "gtdb-r232-c200-dbv1.syldb"
    with open(db, "wb") as handle:
        handle.truncate(10 * 1024**2)  # 10 MiB -> int(10 * 1.2) + 4096 = 4,108 MB
    config = {"references": {"sylph_databases": [{"path": str(db), "taxonomy": "GTDB_r232"}]}}
    memory(3)
    check = by_name(preflight._sylph_checks(config), "sylph memory")
    assert check.status == FAIL and "4,108 MB" in check.message
    memory(8)
    assert by_name(preflight._sylph_checks(config), "sylph memory").status == PASS


def test_sylph_wrong_extension_and_missing_table_folder(tmp_path, memory):
    memory(64)
    config = {"references": {"sylph_databases": [{"path": str(tmp_path / "gtdb.tar.gz"), "taxonomy": "GTDB_r232"}],
                             "sylph_taxonomy_dir": str(tmp_path / "no_such_folder")}}
    checks = preflight._sylph_checks(config)
    assert by_name(checks, "sylph database 1").status == FAIL
    assert by_name(checks, "sylph-tax tables").status == FAIL


def test_an_empty_sylph_database_is_a_fail(tmp_path, memory):
    # What a cut-off download or a full disk leaves behind. sylph 1.0.0 stops on it: "not a valid sketch".
    memory(64)
    db = tmp_path / "gtdb-r232-c200-dbv1.syldb"
    db.touch()
    config = {"references": {"sylph_databases": [{"path": str(db), "taxonomy": "GTDB_r232"}]}}
    check = by_name(preflight._sylph_checks(config), "sylph database 1")
    assert check.status == FAIL and "empty" in check.message


def test_no_sylph_database_is_a_fail():
    assert preflight._sylph_checks({"references": {"sylph_databases": []}})[0].status == FAIL


def test_amplicon_reference_folder_still_to_make(tmp_path):
    config = {"mode": "amplicon", "amplicon": {"type": "COI", "taxonomy": {"method": "sintax"}},
              "references": {"refdb_root": str(tmp_path / "refdb")}}
    checks = preflight.database_checks(config)
    assert checks[0].status == WARN and "1.04 GB" in checks[0].message


def test_databases_only_from_the_command_line(tmp_path, capsys):
    (tmp_path / "refdb").mkdir()
    run_config = tmp_path / "run.yaml"
    run_config.write_text(f"mode: amplicon\nreferences:\n  refdb_root: {tmp_path / 'refdb'}\n")
    code = preflight.main(["--config", str(run_config), "--databases-only"])
    assert code in (0, 1)  # 1 only if this disk happens to be nearly full
    assert "amplicon references" in capsys.readouterr().out


# --------------------------------------------------------------- machine folders

@pytest.mark.parametrize("facts, status", [({}, WARN), ({"conda_prefix": "/shared/conda"}, PASS)])
def test_the_report_asks_for_a_shared_conda_folder(tmp_path, monkeypatch, capsys, facts, status):
    # A machine.json of our own, so the test never reads the one of the user running it.
    (tmp_path / "machine.json").write_text(json.dumps(facts))
    monkeypatch.setenv("BIOFLUX_CONFIG_DIR", str(tmp_path))
    run_config = tmp_path / "run.yaml"
    run_config.write_text(f"mode: amplicon\noutput:\n  out_dir: {tmp_path / 'out'}\n")
    preflight.main(["--config", str(run_config), "--json"])
    checks = json.loads(capsys.readouterr().out)["checks"]
    assert [check["status"] for check in checks if check["name"] == "conda_prefix"] == [status]


@pytest.mark.parametrize("database, protected, status", [
    ("own", True, PASS),      # the Kraken2 database is in a folder that machine.json lists
    ("own", False, WARN),     # it is not: the guard would let it be changed
    ("placeholder", False, None),  # no Kraken2 database in this run: no line at all
])
def test_the_report_says_whether_the_kraken2_database_is_protected(tmp_path, monkeypatch, capsys,
                                                                   database, protected, status):
    # A machine.json of our own again, which lists the folder of the database or nothing.
    shared = tmp_path / "shared"
    db = kraken_db(shared / "k2", 1024)
    (tmp_path / "machine.json").write_text(json.dumps({"protected_roots": [str(shared)] if protected else []}))
    monkeypatch.setenv("BIOFLUX_CONFIG_DIR", str(tmp_path))
    run_config = tmp_path / "run.yaml"
    path = db if database == "own" else "/path/to/kraken2_db"  # as in config/config.yaml
    run_config.write_text(f"mode: shotgun\nreferences:\n  kraken_db: {path}\n")
    preflight.main(["--config", str(run_config), "--json"])
    checks = json.loads(capsys.readouterr().out)["checks"]
    found = [check["status"] for check in checks if check["name"] == "database folder references.kraken_db"]
    assert found == ([status] if status else [])


@pytest.mark.parametrize("folder, reads_status, guard_status", [
    ("new", PASS, None),           # MetaFlux makes the folder: no warning that it does not exist
    ("there", PASS, WARN),         # it exists, as in a resume, and the guard does not protect it
    ("placeholder", FAIL, None),   # the template's /path/to/...: the folder was never set
])
def test_the_read_folder_of_a_bioproject_run(tmp_path, monkeypatch, capsys, folder, reads_status, guard_status):
    (tmp_path / "machine.json").write_text(json.dumps({"protected_roots": []}))
    monkeypatch.setenv("BIOFLUX_CONFIG_DIR", str(tmp_path))
    reads = tmp_path / "reads"
    if folder == "there":
        reads.mkdir()
    path = "/path/to/fastq_dir" if folder == "placeholder" else reads  # as in config/config.yaml
    run_config = tmp_path / "run.yaml"
    run_config.write_text(f"mode: shotgun\ninput:\n  bioproject: PRJNA000000\n  fastq_dir: {path}\n")
    preflight.main(["--config", str(run_config), "--json"])
    checks = json.loads(capsys.readouterr().out)["checks"]
    assert [check["status"] for check in checks if check["name"].startswith("reads")] == [reads_status]
    found = [check["status"] for check in checks if check["name"] == "input folder input.fastq_dir"]
    assert found == ([guard_status] if guard_status else [])


# -------------------------------------------------------------------- versions

def test_code_version_from_citation(tmp_path, monkeypatch):
    (tmp_path / "CITATION.cff").write_text("cff-version: 1.2.0\nversion: 2.6.1\n")
    monkeypatch.setattr(preflight, "REPO_ROOT", tmp_path)
    assert preflight.code_version() == (2, 6, 1)


def test_this_checkout_is_v270_or_later():
    # The agent files were written for v2.7.0; the old-code rules must stay off in this checkout.
    assert preflight.code_version() >= (2, 7, 0)
