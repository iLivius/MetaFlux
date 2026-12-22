"""Writing the converted references: workflow/scripts/refdb/write_then_move.py and the
five conversion scripts that use it.

Why this matters: the reference folder can be shared by several MetaFlux folders, and
both classifiers read a reference cut short without an error (write_then_move.py,
WHY). So a converted reference must appear at its final path complete or not at all,
and a conversion that stops must not leave anything behind or destroy the file that
was there.

What is tested
  - written_in_hidden_folder on its own: inside the with-block the file is written in
    the hidden folder and nothing is at the final path; when the block ends normally
    the file is at the final path, with the gzip header it would have had if written
    there directly, and the hidden folder is gone; when the block stops (an error,
    sys.exit, Ctrl-C) the error reaches the caller, the hidden folder is gone with
    the incomplete file, and a file already at the final path is left as it was.
  - the deletion of left-behind folders: on this machine, a folder whose process no
    longer runs, one with this process's own number and one with a number too large
    for any process are deleted, one whose process runs is kept; a folder of another
    machine is kept while recent and deleted once untouched for more than a day;
    names the module does not write and the folders of another file are left alone.
  - each of the five conversion scripts, run as Snakemake runs them (run_script in
    helpers.py), on a tiny input: a good input gives the converted file at the
    output path and leaves no hidden folder, also deleting the folder an earlier,
    killed conversion left; an input the script refuses, and a gzip input cut short
    (a broken download), stop the script, leave the previous file as it was and no
    hidden folder. For the MIDORI2 conversion also the refusal that comes after the
    whole file is written (a removal list made from this very file whose removed
    sequence is missing).
"""
import gzip
import hashlib
import os
import socket
import subprocess
import sys
import time

import pytest

from helpers import SCRIPTS, fake_snakemake, run_script, write_text

REFDB_SCRIPTS = SCRIPTS / "refdb"

# The conversion scripts import write_then_move from their own folder (Snakemake puts
# it on the module search path); the tests below call it directly, so they add that
# folder too.
if str(REFDB_SCRIPTS) not in sys.path:
    sys.path.append(str(REFDB_SCRIPTS))
import write_then_move  # noqa: E402  (needs the line above)


# --- Small helpers -------------------------------------------------------------------
def hidden_folders(folder):
    """Names of the hidden folders write_then_move makes (".<name>...tmp") in folder."""
    return sorted(path.name for path in folder.iterdir()
                  if path.name.startswith(".") and path.name.endswith(".tmp"))


def gzip_header_name(path):
    """The file name stored in a gzip header (field FNAME, present when bit 3 of the
    flag byte is set). Python's gzip module writes no extra field, so the name starts
    at byte 10 and ends at the first zero byte."""
    data = path.read_bytes()
    assert data[3] & 0x08, f"{path}: no file name in the gzip header"
    return data[10:data.index(b"\x00", 10)].decode("latin-1")


def make_hidden_folder(parent, file_name, host, process_number, age_seconds=0):
    """A hidden folder as a conversion makes it, with an incomplete file in it; with
    age_seconds, the folder and the file look untouched for that long."""
    folder = parent / f".{file_name}.{host}.{process_number}.tmp"
    folder.mkdir(parents=True)
    (folder / file_name).write_text("incomplete")
    if age_seconds:
        then = time.time() - age_seconds
        os.utime(folder / file_name, (then, then))
        os.utime(folder, (then, then))
    return folder


def finished_process_number():
    """The number of a process that has just ended, so that no process runs under it
    (the system hands numbers out in increasing order, so it is not reused at once)."""
    process = subprocess.Popen([sys.executable, "-c", "pass"])
    process.wait()
    return process.pid


# --- written_in_hidden_folder on its own -----------------------------------------------
def test_the_file_appears_at_its_place_only_when_the_block_ends(tmp_path):
    final = tmp_path / "refdb" / "ref.fa.gz"
    with write_then_move.written_in_hidden_folder(final) as hidden:
        with gzip.open(hidden, "wt") as handle:
            handle.write(">a\nACGT\n")
        assert hidden.parent.name == f".ref.fa.gz.{socket.gethostname()}.{os.getpid()}.tmp"
        assert hidden.name == "ref.fa.gz"
        assert not final.exists()
    with gzip.open(final, "rt") as handle:
        assert handle.read() == ">a\nACGT\n"
    # The gzip header names the file as if it had been written at its place directly.
    assert gzip_header_name(final) == "ref.fa"
    assert hidden_folders(final.parent) == []


@pytest.mark.parametrize("problem", [
    ValueError("a broken input"),
    SystemExit("a shape check stopped the script"),
    KeyboardInterrupt(),                         # Ctrl-C
])
def test_a_stopped_block_leaves_the_previous_file(tmp_path, problem):
    final = tmp_path / "ref.fa.gz"
    final.write_bytes(b"previous file")
    with pytest.raises(type(problem)):
        with write_then_move.written_in_hidden_folder(final) as hidden:
            hidden.write_bytes(b"half of a new file")
            raise problem
    assert final.read_bytes() == b"previous file"
    assert hidden_folders(tmp_path) == []


def test_left_behind_folders(tmp_path, capsys):
    host = socket.gethostname()
    name = "ref.fa.gz"
    # A process that keeps running for the length of the test.
    sleeper = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    try:
        finished = make_hidden_folder(tmp_path, name, host, finished_process_number())
        own_number = make_hidden_folder(tmp_path, name, host, os.getpid())
        running = make_hidden_folder(tmp_path, name, host, sleeper.pid)
        other_recent = make_hidden_folder(tmp_path, name, "node7.cluster.example", 4242)
        other_old = make_hidden_folder(tmp_path, name, "node7.cluster.example", 4243,
                                       age_seconds=2 * 24 * 60 * 60)
        # A number larger than any process number: no process can be running under it.
        too_large = make_hidden_folder(tmp_path, name, host, 10 ** 20)
        # Names this module does not write: no number, or a number that is not
        # written with the digits 0-9 (a superscript two).
        no_number = tmp_path / f".{name}.not-a-number.tmp"
        no_number.mkdir()
        odd_digit = tmp_path / f".{name}.{host}.².tmp"
        odd_digit.mkdir()
        other_file = make_hidden_folder(tmp_path, "other.fa.gz", host,
                                        finished_process_number())

        write_then_move.remove_left_behind_folders(tmp_path / name)
    finally:
        sleeper.kill()
        sleeper.wait()

    remaining = hidden_folders(tmp_path)
    assert finished.name not in remaining
    assert own_number.name not in remaining
    assert other_old.name not in remaining
    assert too_large.name not in remaining
    assert running.name in remaining
    assert other_recent.name in remaining
    assert no_number.name in remaining
    assert odd_digit.name in remaining
    assert other_file.name in remaining
    # Each deletion is reported on stderr, which Snakemake shows with the job.
    assert capsys.readouterr().err.count("[write_then_move] deleted ") == 4


# --- The five conversion scripts -------------------------------------------------------
# A tiny NCBI taxonomy for the MIDORI2 conversion: Musca domestica (7370) under
# Arthropoda (6656) under the kingdom Metazoa (33208), in the Eukaryota (2759).
MIDORI2_NODES = "".join(
    f"{taxid}\t|\t{parent}\t|\t{rank}\t|\t\t|\n"
    for taxid, parent, rank in [("1", "1", "no rank"), ("2759", "1", "domain"),
                                ("33208", "2759", "kingdom"), ("6656", "33208", "phylum"),
                                ("7370", "6656", "species")])
MIDORI2_NAMES = "33208\t|\tMetazoa\t|\t\t|\tscientific name\t|\n"
REMOVAL_LIST_HEADER = "record_id\tdecision\tsequence_sha1\tmidori2_file_sha256\n"

# One case per script: the rule's output file name and params, a good input with the
# first line the output must start with, and an input the script refuses with a
# fragment of its message.
CASES = {
    "silva_prepare_trainset": dict(
        script="silva_prepare_trainset.py",
        output_name="silva_nr99_v144_toGenus_7rank_other-verbatim_trainset.fa.gz",
        params={"strip_other": False},
        good=(">Bacteria;Pseudomonadati--other;Pseudomonadota;Gammaproteobacteria;"
              "Enterobacterales;Enterobacteriaceae;Escherichia-Shigella;\nACGT\n"
              ">Eukaryota;\nGGGG\n"),
        good_first_line=(">Bacteria;Pseudomonadati;Pseudomonadota;Gammaproteobacteria;"
                         "Enterobacterales;Enterobacteriaceae;Escherichia-Shigella;"),
        # SILVA 138.2's shape: no kingdom, the phylum in second place.
        refused=(">Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;"
                 "Enterobacteriaceae;Escherichia-Shigella;\nACGT\n"),
        refused_message="is not a kingdom name",
    ),
    "silva_to_sintax": dict(
        script="silva_to_sintax.py",
        output_name="silva_nr99_v144_7rank_other-verbatim_sintax.fa.gz",
        params={"rank_letters": ["d", "k", "p", "c", "o", "f", "g"]},
        good=(">Bacteria;Pseudomonadati;Pseudomonadota;Gammaproteobacteria;"
              "Enterobacterales;Enterobacteriaceae;Escherichia-Shigella;\nACGT\n"),
        good_first_line=(">1;tax=d:Bacteria,k:Pseudomonadati,p:Pseudomonadota,"
                         "c:Gammaproteobacteria,o:Enterobacterales,f:Enterobacteriaceae,"
                         "g:Escherichia-Shigella"),
        # Eight ranks (a species added) for seven letters.
        refused=(">Bacteria;Pseudomonadati;Pseudomonadota;Gammaproteobacteria;"
                 "Enterobacterales;Enterobacteriaceae;Escherichia-Shigella;E_coli;\nACGT\n"),
        refused_message="ranks, more than the 7 this converter maps",
    ),
    "frogs_rpob_to_dada2": dict(
        script="frogs_rpob_to_dada2.py",
        output_name="rpob_refseq_cc_20240707_domain-d_dada2.fa.gz",
        params={},
        good=(">WP_000000001.1 Root;k__Bacteria [id: 1];p__Bacillota [id: 2];"
              "c__Bacilli [id: 3];o__Bacillales [id: 4];f__Staphylococcaceae [id: 5];"
              "g__Staphylococcus [id: 6];s__Staphylococcus_simiae [id: 7]\nACGT\n"),
        good_first_line=(">d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;"
                         "f__Staphylococcaceae;g__Staphylococcus;s__Staphylococcus_simiae"),
        # No "Root;" after the accession.
        refused=">WP_000000001.1 k__Bacteria [id: 1];p__Bacillota [id: 2]\nACGT\n",
        refused_message="does not match the expected FROGS shape",
    ),
    "pr2_utax_domain_first": dict(
        script="pr2_utax_domain_first.py",
        output_name="pr2_SSU_UTAX_domain-first.fasta.gz",
        params={},
        good=(">AB353770.1.1740_U;tax=k:Eukaryota,d:TSAR,p:Alveolata-Dinoflagellata,"
              "c:Dinophyceae,o:Peridiniales,f:Peridiniaceae,g:Peridinium,"
              "s:Peridinium_sp.\nACGT\n"),
        good_first_line=(">AB353770.1.1740_U;tax=d:Eukaryota,k:TSAR,p:Alveolata-Dinoflagellata,"
                         "c:Dinophyceae,o:Peridiniales,f:Peridiniaceae,g:Peridinium,"
                         "s:Peridinium_sp."),
        # A file this script has converted already: the domain under d: comes first.
        refused=(">AB353770.1.1740_U;tax=d:Eukaryota,k:TSAR,p:Alveolata-Dinoflagellata,"
                 "c:Dinophyceae,o:Peridiniales,f:Peridiniaceae,g:Peridinium,"
                 "s:Peridinium_sp.\nACGT\n"),
        refused_message="the letters are d,k,p,c,o,f,g,s",
    ),
    "midori2_to_metaflux_sintax": dict(
        script="midori2_to_metaflux_sintax.py",
        output_name="midori2_gb273_uniq_nuc_sp_co1_metaflux_sintax.fasta.gz",
        params={},
        good=(">A1.1.<1.>658;tax=k:Eukaryota_2759,p:Arthropoda_6656,c:Insecta_50557,"
              "o:Diptera_7147,f:Muscidae_7367,g:Musca_7369,s:Musca domestica_7370;\n"
              "ACGTACGT\n"),
        good_first_line=(">A1.1.<1.>658;tax=d:Eukaryota,k:Metazoa,p:Arthropoda,c:Insecta,"
                         "o:Diptera,f:Muscidae,g:Musca,s:Musca_domestica;"),
        refused=">A1.1.<1.>658\nACGTACGT\n",
        refused_message="no ';tax=' part",
    ),
}


def run_conversion(tmp_path, case, fasta, removal_text=REMOVAL_LIST_HEADER):
    """Run one conversion script as its rule would, and return its output path.

    fasta is the input: text, written gzipped, or bytes, written as they are (for a
    gzip file cut short). The MIDORI2 conversion also gets the tiny taxonomy and a
    removal list: removal_text, or a function that gets the SHA-256 of the input file
    and returns the list (a list "made from this file" must carry that SHA-256)."""
    fasta_path = tmp_path / "input.fasta.gz"
    if isinstance(fasta, bytes):
        fasta_path.write_bytes(fasta)
    else:
        with gzip.open(fasta_path, "wt") as handle:
            handle.write(fasta)
    out = tmp_path / "refdb" / case["output_name"]
    inputs = {"fasta": str(fasta_path)}
    outputs = {"fasta": str(out)}
    if case["script"] == "midori2_to_metaflux_sintax.py":
        if callable(removal_text):
            removal_text = removal_text(hashlib.sha256(fasta_path.read_bytes()).hexdigest())
        inputs["nodes"] = write_text(tmp_path / "nodes.dmp", MIDORI2_NODES)
        inputs["names"] = write_text(tmp_path / "names.dmp", MIDORI2_NAMES)
        inputs["removal"] = write_text(tmp_path / "removal.tsv", removal_text)
        outputs["report"] = str(out.parent / "report.tsv")
    sm = fake_snakemake(input=inputs, output=outputs, params=case["params"],
                        log=[str(tmp_path / "logs" / "convert.log")])
    run_script(REFDB_SCRIPTS / case["script"], sm)
    return out


def write_previous_file(tmp_path, case):
    """The file a previous conversion left at the output path."""
    previous = tmp_path / "refdb" / case["output_name"]
    previous.parent.mkdir(parents=True, exist_ok=True)
    previous.write_bytes(b"previous file")
    return previous


@pytest.mark.parametrize("name", sorted(CASES))
def test_conversion_puts_the_finished_file_in_place(tmp_path, name):
    case = CASES[name]
    # What a conversion killed with kill -9 would have left next to the output: its
    # hidden folder, named after a process that no longer runs.
    make_hidden_folder(tmp_path / "refdb", case["output_name"], socket.gethostname(),
                       finished_process_number())
    out = run_conversion(tmp_path, case, case["good"])
    with gzip.open(out, "rt") as handle:
        assert handle.readline().rstrip("\n") == case["good_first_line"]
    assert gzip_header_name(out) == case["output_name"][:-len(".gz")]
    # Neither the conversion's own hidden folder nor the left-behind one remains.
    assert hidden_folders(out.parent) == []


@pytest.mark.parametrize("name", sorted(CASES))
def test_refused_input_leaves_the_previous_file(tmp_path, name):
    case = CASES[name]
    previous = write_previous_file(tmp_path, case)
    with pytest.raises(SystemExit) as stop:
        run_conversion(tmp_path, case, case["refused"])
    assert case["refused_message"] in str(stop.value)
    assert previous.read_bytes() == b"previous file"
    assert hidden_folders(previous.parent) == []


@pytest.mark.parametrize("name", sorted(CASES))
def test_input_cut_short_leaves_the_previous_file(tmp_path, name):
    case = CASES[name]
    previous = write_previous_file(tmp_path, case)
    # The good input, repeated to fill a few kilobytes of gzip, and cut in the middle:
    # the gzip stream ends before its end marker, as a broken download does. Python's
    # gzip module raises EOFError at that point.
    complete = gzip.compress((case["good"] * 300).encode())
    with pytest.raises(EOFError):
        run_conversion(tmp_path, case, complete[:len(complete) // 2])
    assert previous.read_bytes() == b"previous file"
    assert hidden_folders(previous.parent) == []


def test_midori2_file_refused_once_written_is_not_put_in_place(tmp_path):
    # The last check of the MIDORI2 conversion runs after the whole file is written: a
    # removal list made from this very MIDORI2 file must find each removed sequence
    # in it. Here the list removes a sequence (CCCC) the file does not have.
    case = CASES["midori2_to_metaflux_sintax"]
    previous = write_previous_file(tmp_path, case)
    missing_sha1 = hashlib.sha1(b"CCCC").hexdigest()
    with pytest.raises(SystemExit) as stop:
        run_conversion(tmp_path, case, case["good"], removal_text=lambda file_sha256: (
            REMOVAL_LIST_HEADER + f"Z9.1.<1.>658\tremoved\t{missing_sha1}\t{file_sha256}\n"))
    assert "although the list was made from this file" in str(stop.value)
    assert previous.read_bytes() == b"previous file"
    assert hidden_folders(previous.parent) == []
