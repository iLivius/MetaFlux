"""Pre-launch checks for MetaFlux: the machine, the databases and this workflow's own rules.

Usage: preflight.py --config PATH [--json] [--databases-only]
Exit 0: all pass. Exit 1: warnings. Exit 2: failures. It only reads; it never deletes or changes anything.
Standard library and PyYAML only. The shared checks live in preflight_lib.py next to this file.

What it is for. The check-setup skill runs it before every launch, and get-databases runs it with
--databases-only. It catches what MetaFlux's own start-up checks (shown by `snakemake -n`) cannot:
memory and disk for the databases, Kraken2's index against the machine's memory, and what the reads
themselves show (primers at the read starts, the kind of quality values, the read length). It never
prints a read: only counts, rates and lengths (golden rule 7 of AGENTS.md).

Where its input comes from. The run config named by --config, laid over the template
config/config.yaml, as Snakemake does when it starts from the repository root: every key the run
config does not set keeps its template value.
"""
import argparse
import os
import re
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from preflight_lib import (
    FAIL,
    PASS,
    WARN,
    Check,
    check_command,
    check_conda_prefix,
    check_free_space,
    check_inputs_protected,
    check_machine_facts,
    check_memory,
    check_paths_exist,
    check_protected_roots,
    check_repo_root,
    check_snakemake,
    check_tmpdir,
    dotted_get,
    read_meminfo_total_gb,
    report,
    sample_reads,
    yaml_problem,
)

WORKFLOW = "MetaFlux"
REPO_ROOT = HERE.parent
TEMPLATE_CONFIG = REPO_ROOT / "config" / "config.yaml"

# The README asks for Snakemake 9 or newer; MetaFlux is developed and tested with 9.23.1 (CI pin).
MIN_SNAKEMAKE = "9.0"
# NEED: the largest memory a MetaFlux amplicon job declares (learn_errors, dada_seqtab and
# assign_taxonomy: 16,000 MB each). WARN: docs/reference/running.md sizes the jobs for 32 GB.
# Shotgun needs more (sylph, Kraken2's index); database_checks tests those against the databases.
NEED_MEMORY_GB = 16
WARN_MEMORY_GB = 32
# TMPDIR holds three reference downloads while they are unpacked (UNITE, the UCHIME set, the
# FROGS rpoB archive): a few hundred MB. 2 GB leaves room for the jobs' own temporary files.
NEED_TMPDIR_GB = 2
# Output space. Measured on real runs: an amplicon output folder ends at about 2.5 times the
# size of its input FASTQ files (filtered copies of the reads at three steps); a shotgun folder
# ends at 1.1 to 1.3 times, but holds temporary copies of the reads while it runs. 3 times the
# input covers both; never less than 2 GB.
OUTPUT_PER_INPUT = 3.0
MIN_OUTPUT_GB = 2
# The template's placeholder paths all start with this.
PLACEHOLDER = "/path/to/"

# Read naming, as MetaFlux's start-up check finds the samples (00_common.smk, _discover_local).
EXTENSIONS = ("fastq.gz", "fq.gz", "fastq", "fq")
OLD_EXTENSIONS = ("fastq.gz", "fastq")  # what MetaFlux before v2.7.0 can read
R1_NAME = re.compile(r"^(?P<sample>.+)_R1\.(?P<ext>fastq\.gz|fq\.gz|fastq|fq)$")
SRA_R1_NAME = re.compile(r"^(?P<sample>.+)_1\.(?P<ext>fastq\.gz|fq\.gz|fastq|fq)$")

# How many reads the read checks look at, and in how many samples. Enough for a stable rate,
# small enough to finish in seconds on gzipped files.
READS_PER_FILE = 1000
SAMPLES_FOR_PRIMERS = 8

# Size in GB of the references an amplicon run keeps under refdb_root, by marker and taxonomy
# method (the downloads and the files MetaFlux builds from them). MetaFlux fetches them itself
# on the first run.
REFDB_GB = {
    ("16S", "sintax"): 0.58, ("16S", "rdp"): 0.56,
    ("ITS", "sintax"): 0.16, ("ITS", "rdp"): 0.33,
    ("18S", "sintax"): 0.14, ("18S", "rdp"): 0.08,
    ("gyrB", "rdp"): 0.01, ("rpoB", "rdp"): 0.03,
    ("COI", "sintax"): 1.04,
}
# Markers whose taxonomy method is fixed by their reference (00_common.smk stops otherwise).
FIXED_METHOD = {"gyrB": "rdp", "rpoB": "rdp", "COI": "sintax"}
# IUPAC codes of primer sequences: which bases each letter allows.
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


# ------------------------------------------------------------------ the config

def _merge(base: dict, override: dict) -> dict:
    """The template with the run config's keys laid over it: blocks merge key by key, every other
    value (a list included) is replaced. This is how Snakemake combines the two configs."""
    merged = dict(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def load_config(path: Path) -> tuple[dict, list[Check]]:
    """The run config laid over the template config/config.yaml.

    Input: the run config the user named. Output: the merged settings every check below reads.
    A run config that cannot be read is a FAIL; a missing template only means no defaults.
    The FAIL says what is wrong and in which line, but never quotes the line (yaml_problem): a line
    of a config can hold a token."""
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, yaml.YAMLError) as exc:  # a ValueError: not UTF-8, or an impossible date
        return {}, [Check("run config", FAIL, f"{path} cannot be read: {yaml_problem(exc)}", fix="give the path of a valid YAML run config")]
    if not isinstance(data, dict):
        return {}, [Check("run config", FAIL, f"{path} is not a YAML mapping", fix="give the path of a valid YAML run config")]
    try:
        template = yaml.safe_load(TEMPLATE_CONFIG.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        template = {}
    if Path(path).resolve() == TEMPLATE_CONFIG.resolve():
        return data, []
    return _merge(template, data), []


def _text(config: dict, key: str) -> str:
    """A setting as text, empty when it is missing or null."""
    value = dotted_get(config, key)
    return "" if value is None else str(value).strip()


def _placeholder(value: str) -> bool:
    return value.startswith(PLACEHOLDER)


def _repo_path(value: str) -> Path:
    """A path from the config: relative paths count from the repository, the launch folder."""
    path = Path(os.path.expandvars(os.path.expanduser(value)))
    return path if path.is_absolute() else REPO_ROOT / path


def code_version() -> tuple[int, ...]:
    """The MetaFlux version of this checkout, from CITATION.cff (version: X.Y.Z). An unreadable
    file counts as the version these agent files were written for (2.7.0)."""
    try:
        text = (REPO_ROOT / "CITATION.cff").read_text(encoding="utf-8")
    except OSError:
        return (2, 7, 0)
    match = re.search(r"^version:\s*['\"]?(\d+)\.(\d+)\.(\d+)", text, re.MULTILINE)
    return tuple(int(part) for part in match.groups()) if match else (2, 7, 0)


# --------------------------------------------------------------------- the reads

def find_read_pairs(fastq_dir: Path) -> dict:
    """The samples of a local read folder, found the way MetaFlux finds them.

    Input: input.fastq_dir. MetaFlux looks for <sample>_R1.<ext> first and falls back to
    <sample>_1.<ext> (SRA style, shotgun only). Output: a dict with the naming ("_R1" or "_1"),
    the extensions seen, the samples with their R1 and R2 paths, and the samples whose R2 file
    (same naming, same extension) is missing. Only file names are read here."""
    names = sorted(entry.name for entry in fastq_dir.iterdir())
    for naming, pattern, mate in (("_R1", R1_NAME, "_R2"), ("_1", SRA_R1_NAME, "_2")):
        found = [pattern.match(name) for name in names]
        found = [match for match in found if match]
        if found:
            break
    pairs, missing, extensions = {}, [], set()
    for match in found:
        sample, ext = match["sample"], match["ext"]
        extensions.add(ext)
        r1 = fastq_dir / f"{sample}{naming}.{ext}"
        r2 = fastq_dir / f"{sample}{mate}.{ext}"
        if r2.exists():
            pairs[sample] = (r1, r2)
        else:
            missing.append(r2.name)
    return {"naming": naming if found else None, "extensions": sorted(extensions),
            "pairs": pairs, "missing_r2": missing}


def input_bytes(pairs: dict) -> int:
    """Total size of the read files, following links (the example inputs are often links)."""
    total = 0
    for r1, r2 in pairs.values():
        for path in (r1, r2):
            try:
                total += path.stat().st_size
            except OSError:
                pass
    return total


def read_primer(path: Path) -> str:
    """The first sequence of a primer FASTA file, upper case, without line breaks."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    seq = []
    for line in lines:
        if line.startswith(">"):
            if seq:
                break
            continue
        seq.append(line.strip())
    return "".join(seq).upper()


def primer_at_start(read: str, primer: str, max_shift: int = 10) -> bool:
    """Whether the primer sits at the start of the read, allowing up to 20 % mismatches.

    The primer may start up to max_shift bases into the read (spacers before the primer are
    common). IUPAC codes in the primer match any base they stand for. MetaFlux trims primers with
    Cutadapt at an error rate of 0.2 (amplicon.cutadapt.max_error_rate), hence the 20 %."""
    allowed_mismatches = int(0.2 * len(primer))
    for shift in range(0, max_shift + 1):
        window = read[shift:shift + len(primer)]
        if len(window) < len(primer):
            return False
        mismatches = 0
        for base, code in zip(window, primer):
            if base not in IUPAC.get(code, "ACGT"):
                mismatches += 1
                if mismatches > allowed_mismatches:
                    break
        if mismatches <= allowed_mismatches:
            return True
    return False


def quality_values(path: Path) -> tuple[set[int], int]:
    """The distinct Phred scores above Q2 in the first reads of one file, and the longest read.

    MetaFlux's choose_error_model counts the same values (above Q2) in the filtered reads to tell
    binned quality scores (NovaSeq, NextSeq) from continuous ones (MiSeq)."""
    values, longest = set(), 0
    for seq, qual in sample_reads(path, READS_PER_FILE):
        longest = max(longest, len(seq))
        values.update(ord(char) - 33 for char in qual)
    return {value for value in values if value > 2}, longest


def quality_kind(values: set[int]) -> str:
    """The kind of quality values, by MetaFlux's rule: fewer than 3 values is too few, 3 to 10
    values with no two neighbours is binned, 20 or more is continuous, anything else undetermined."""
    ordered = sorted(values)
    if len(ordered) < 3:
        return "too few"
    if len(ordered) <= 10 and all(b - a > 1 for a, b in zip(ordered, ordered[1:])):
        return "binned"
    if len(ordered) >= 20:
        return "continuous"
    return "undetermined"


# ------------------------------------------------------------------- databases

def _amplicon_marker(config: dict) -> tuple[str, str]:
    return _text(config, "amplicon.type"), _text(config, "amplicon.taxonomy.method") or "rdp"


def database_checks(config: dict) -> list[Check]:
    """One Check per database: present and complete, and, for shotgun, whether the machine has
    the memory the database needs.

    Amplicon: MetaFlux downloads its references itself into references.refdb_root on the first
    run, so the check says whether that folder exists and how much the download needs.
    Shotgun: the user provides the Kraken2 index and the sylph databases; MetaFlux never
    downloads them. These checks feed check-setup and get-databases."""
    mode = _text(config, "mode")
    if mode == "amplicon":
        return _amplicon_reference_checks(config)
    if mode == "shotgun":
        profiler = _text(config, "shotgun.profiler") or "kraken2"
        checks = []
        if profiler in ("kraken2", "both"):
            checks += _kraken2_checks(config)
        if profiler in ("sylph", "both"):
            checks += _sylph_checks(config)
        return checks
    return []  # an unknown mode is reported by workflow_checks


def _amplicon_reference_checks(config: dict) -> list[Check]:
    """The amplicon reference folder: present (MetaFlux fetches what is missing) or still to make."""
    marker, method = _amplicon_marker(config)
    refdb = _repo_path(_text(config, "references.refdb_root") or "refdb")
    size_gb = REFDB_GB.get((marker, method))
    size_text = f"about {size_gb:g} GB for {marker} with {method}" if size_gb else "its size depends on the marker"
    if refdb.is_dir():
        check = Check("amplicon references (references.refdb_root)", PASS,
                      f"{refdb} exists; MetaFlux fetches any reference still missing on the first run "
                      f"({size_text}, internet needed)")
    else:
        check = Check("amplicon references (references.refdb_root)", WARN,
                      f"{refdb} does not exist yet; MetaFlux creates it and downloads the references on the "
                      f"first run ({size_text}, internet needed)",
                      fix="use the get-databases skill to choose a shared reference folder, or let the first run fill this one")
    checks = [check]
    if size_gb:
        checks.append(check_free_space(refdb, max(size_gb * 2, 1), "space for the amplicon references"))
    return checks


def _kraken2_checks(config: dict) -> list[Check]:
    """The Kraken2 index: its four kinds of files, and its size against the machine's memory.

    With memory mapping (the default), every Kraken2 job maps hash.k2d and the kernel keeps it in
    the page cache, shared by all jobs: the job declares 20,000 MB, but the index really takes
    memory equal to hash.k2d. Without memory mapping each job loads hash.k2d plus 10 %."""
    value = _text(config, "references.kraken_db")
    if not value or _placeholder(value):
        return [Check("Kraken2 index (references.kraken_db)", FAIL, "references.kraken_db is not set",
                      fix="set references.kraken_db to the Kraken2 index folder (get-databases lists the builds Kraken2 2.17.1 reads)")]
    folder = _repo_path(value)
    checks = check_paths_exist([("Kraken2 index (references.kraken_db)", folder,
                                 ["hash.k2d", "opts.k2d", "taxo.k2d", "*.kmer_distrib"])])
    hash_file = folder / "hash.k2d"
    if not hash_file.is_file():
        return checks
    index_gb = hash_file.stat().st_size / 1024**3
    memory_gb = read_meminfo_total_gb()
    mapping = dotted_get(config, "shotgun.kraken.memory_mapping", True) is not False
    if mapping and memory_gb < index_gb:
        checks.append(Check("Kraken2 index and memory", WARN,
                            f"hash.k2d is {index_gb:.1f} GB and the machine has {memory_gb:.1f} GB: the index cannot stay "
                            "in the page cache, so Kraken2 reads it from disk as it goes (much slower; not tested)",
                            fix="run on a machine with more memory than hash.k2d, or use a smaller index"))
    elif not mapping and memory_gb < index_gb * 1.1:
        checks.append(Check("Kraken2 index and memory", FAIL,
                            f"with shotgun.kraken.memory_mapping: false each Kraken2 job loads hash.k2d plus 10 % "
                            f"({index_gb * 1.1:.1f} GB); the machine has {memory_gb:.1f} GB",
                            fix="keep memory_mapping: true (the default), or use a machine with more memory"))
    else:
        checks.append(Check("Kraken2 index and memory", PASS,
                            f"hash.k2d is {index_gb:.1f} GB; the machine has {memory_gb:.1f} GB. Kraken2 holds the index "
                            "in the page cache, not in the 20,000 MB its job declares"))
    return checks


def _sylph_checks(config: dict) -> list[Check]:
    """The sylph database files, the sylph-tax tables folder, and sylph's memory.

    sylph holds every database file in memory. MetaFlux asks for 1.2 times the total file size
    in MB plus 4,096 MB (00_common.smk), unless resources.mem_mb.sylph_profile sets a number."""
    entries = dotted_get(config, "references.sylph_databases") or []
    if not isinstance(entries, list) or not entries:
        return [Check("sylph databases (references.sylph_databases)", FAIL, "no sylph database is listed",
                      fix="list each database file with its path and taxonomy, or use shotgun.profiler: kraken2")]
    checks, total_bytes = [], 0
    for number, entry in enumerate(entries, 1):
        path_text = str(entry.get("path", "")) if isinstance(entry, dict) else ""
        label = f"sylph database {number}"
        if not path_text:
            checks.append(Check(label, FAIL, "the entry has no path", fix="give each entry a path and a taxonomy"))
            continue
        path = _repo_path(path_text)
        if not path.name.endswith((".syldb", ".syl2db")):
            checks.append(Check(label, FAIL, f"{path} does not end in .syldb or .syl2db", fix="give a sylph database file"))
        elif not path.is_file():
            checks.append(Check(label, FAIL, f"{path} does not exist", fix="correct the path or download the database"))
        elif path.stat().st_size == 0:
            # sylph stops on such a file, but only after every sample has been trimmed and sketched.
            checks.append(Check(label, FAIL, f"{path} is empty (0 bytes), so sylph cannot read it",
                                fix="the download may have been cut off, or the disk was full: download the database again"))
        else:
            total_bytes += path.stat().st_size
            checks.append(Check(label, PASS, f"{path} ({path.stat().st_size / 1024**3:.1f} GB)"))
    tax_dir = _text(config, "references.sylph_taxonomy_dir")
    if tax_dir and not _repo_path(tax_dir).is_dir():
        checks.append(Check("sylph-tax tables (references.sylph_taxonomy_dir)", FAIL, f"{_repo_path(tax_dir)} does not exist",
                            fix="fill it once with: sylph-tax --no-config --taxonomy-dir <folder> download"))
    override = dotted_get(config, "resources.mem_mb.sylph_profile")
    if override and str(override).isdigit():
        need_mb, how = int(override), "resources.mem_mb.sylph_profile"
    else:
        need_mb, how = int(total_bytes // 1024**2 * 1.2) + 4096, "1.2 x the database files + 4,096 MB"
    memory_gb = read_meminfo_total_gb()
    need_gb = need_mb / 1024
    status = PASS if memory_gb >= need_gb else FAIL
    checks.append(Check("sylph memory", status,
                        f"sylph_profile needs {need_mb:,} MB ({how}); the machine has {memory_gb:.1f} GB",
                        fix="use fewer or smaller sylph databases (c 1000 builds need about 5 times less), or a bigger machine"))
    return checks


# ------------------------------------------------------- the workflow's own rules

def workflow_checks(config: dict, args) -> list[Check]:
    """The workflow's own rules: the mode, the reads, the output folder, the primers and the
    version-specific rules. MetaFlux needs no licence key or secret."""
    checks = []
    mode = _text(config, "mode")
    if mode not in ("amplicon", "shotgun"):
        return [Check("mode", FAIL, f"mode is {mode or 'not set'}", fix="set mode: amplicon or mode: shotgun")]
    old_code = code_version() < (2, 7, 0)
    reads = _read_checks(config, mode, old_code, checks)
    checks += _output_checks(config, mode, old_code)
    if mode == "amplicon":
        checks += _amplicon_checks(config, reads)
    else:
        checks += _shotgun_read_length_check(config, reads)
    return checks


def _downloads_reads(config: dict) -> bool:
    """Whether MetaFlux downloads the reads itself: a shotgun run with an NCBI BioProject."""
    return _text(config, "mode") == "shotgun" and bool(_text(config, "input.bioproject"))


def _read_checks(config: dict, mode: str, old_code: bool, checks: list[Check]) -> dict:
    """The read folder: present, named as MetaFlux expects, every R1 with its R2.

    Appends its Checks to checks and returns what it found (find_read_pairs), or an empty dict.
    In a BioProject run MetaFlux downloads the reads into that folder itself, and makes the folder
    when it is missing: the folder must be set, but there are no reads to look at yet."""
    value = _text(config, "input.fastq_dir")
    if not value or _placeholder(value):
        checks.append(Check("reads (input.fastq_dir)", FAIL, "input.fastq_dir is not set",
                            fix="set input.fastq_dir to the folder of FASTQ files; for a BioProject, to the folder they are downloaded into"))
        return {}
    folder = _repo_path(value)
    if _downloads_reads(config):
        checks.append(Check("reads", PASS, f"downloaded by MetaFlux from NCBI BioProject {_text(config, 'input.bioproject')} "
                                            f"into {folder} (paired runs only; internet needed)"))
        return {}
    if not folder.is_dir():
        checks.append(Check("reads (input.fastq_dir)", FAIL, f"{folder} does not exist", fix="correct input.fastq_dir"))
        return {}
    found = find_read_pairs(folder)
    if found["naming"] is None:
        checks.append(Check("reads (input.fastq_dir)", FAIL, f"no <sample>_R1.<extension> file in {folder}",
                            fix="name the files <sample>_R1.fastq.gz and <sample>_R2.fastq.gz; links in a new folder are fine "
                                "(Illumina names such as S1_L001_R1_001.fastq.gz do not match)"))
        return {}
    if mode == "amplicon" and found["naming"] != "_R1":
        checks.append(Check("read naming", FAIL, "amplicon mode needs <sample>_R1/_R2 names; the folder has <sample>_1/_2",
                            fix="link the files as <sample>_R1/_R2 in a new folder"))
    allowed = OLD_EXTENSIONS if old_code else EXTENSIONS
    bad = [ext for ext in found["extensions"] if ext not in allowed]
    if len(found["extensions"]) > 1:
        checks.append(Check("read extensions", FAIL, f"more than one extension: {', '.join(found['extensions'])}",
                            fix="use one extension for every file, R1 and R2"))
    elif bad:
        checks.append(Check("read extensions", FAIL, f".{bad[0]} files cannot be read by this MetaFlux (before v2.7.0)",
                            fix="link or rename the files to .fastq.gz (or .fastq)"))
    if found["missing_r2"]:
        listed = ", ".join(found["missing_r2"][:5]) + (f" and {len(found['missing_r2']) - 5} more" if len(found["missing_r2"]) > 5 else "")
        danger = (" Before v2.7.0 a local shotgun run then plans an SRA download for that sample and deletes its R1 file first."
                  if old_code and mode == "shotgun" else "")
        checks.append(Check("read pairs", FAIL, f"{len(found['missing_r2'])} sample(s) have no R2 file with the same extension: {listed}.{danger}",
                            fix="every sample needs its R1 and R2 file, with the same extension"))
    else:
        checks.append(Check("read pairs", PASS, f"{len(found['pairs'])} samples, each with R1 and R2 "
                                                 f"(.{', .'.join(found['extensions'])})"))
    return found


def _output_checks(config: dict, mode: str, old_code: bool) -> list[Check]:
    """The output folder: set, new or holding an earlier run, and short enough for old code."""
    value = _text(config, "output.out_dir")
    if not value or _placeholder(value):
        return [Check("output folder (output.out_dir)", FAIL, "output.out_dir is not set", fix="set output.out_dir to a new folder")]
    folder = _repo_path(value).resolve()
    checks = []
    if folder.is_dir() and any(folder.iterdir()):
        checks.append(Check("output folder contents", WARN,
                            f"{folder} already holds files: Snakemake goes on from what is there",
                            fix="use a new folder for a new run; keep this one only to resume or extend the same run"))
    extraction = dotted_get(config, "amplicon.extraction.enabled", True) is not False
    marker = _text(config, "amplicon.type")
    if old_code and mode == "amplicon" and marker in ("16S", "ITS") and extraction and len(str(folder).encode()) > 210:
        checks.append(Check("output folder length", FAIL,
                            f"the output path is {len(str(folder).encode())} bytes; before v2.7.0 Metaxa2 and ITSx fail above 210 bytes",
                            fix="choose a shorter output folder, or use MetaFlux v2.7.0 or later"))
    return checks


def output_space_check(config: dict, output_key: str) -> Check:
    """Free space for the output folder: 3 times the input reads (see OUTPUT_PER_INPUT)."""
    value = dotted_get(config, output_key)
    if not value or _placeholder(str(value)):
        return Check("output folder", FAIL, f"the config has no value for {output_key}",
                     fix=f"set {output_key} in the run config")
    output = _repo_path(str(value))
    reads_value = _text(config, "input.fastq_dir")
    need_gb = MIN_OUTPUT_GB
    if reads_value and not _placeholder(reads_value) and _repo_path(reads_value).is_dir():
        pairs = find_read_pairs(_repo_path(reads_value))["pairs"]
        need_gb = max(MIN_OUTPUT_GB, OUTPUT_PER_INPUT * input_bytes(pairs) / 1024**3)
    return check_free_space(output, round(need_gb, 1), "output folder")


def _amplicon_checks(config: dict, reads: dict) -> list[Check]:
    """Amplicon only: the taxonomy method the marker allows, the primer files, and what the reads
    show (primers at the read starts, the kind of quality values)."""
    checks = []
    marker, method = _amplicon_marker(config)
    if marker in FIXED_METHOD and method != FIXED_METHOD[marker]:
        checks.append(Check("taxonomy method", FAIL, f"{marker} needs amplicon.taxonomy.method: {FIXED_METHOD[marker]} (set: {method})",
                            fix=f"set amplicon.taxonomy.method: {FIXED_METHOD[marker]}"))
    primers = {}
    for key in ("fwd", "rev"):
        value = _text(config, f"amplicon.primers.{key}")
        if not value or _placeholder(value):
            checks.append(Check(f"primer file amplicon.primers.{key}", FAIL, "not set",
                                fix="ask the user for the primer pair; write each primer as a FASTA file, 5' to 3' as ordered"))
            continue
        path = _repo_path(value)
        if not path.is_file():
            checks.append(Check(f"primer file amplicon.primers.{key}", FAIL, f"{path} does not exist", fix="correct the path"))
            continue
        primers[key] = read_primer(path)
    if reads.get("pairs") and len(primers) == 2:
        checks.append(_primer_scan(reads["pairs"], primers["fwd"], primers["rev"]))
    if reads.get("pairs"):
        checks += _quality_checks(config, reads["pairs"])
    return checks


def _primer_scan(pairs: dict, fwd: str, rev: str) -> Check:
    """Where the primers sit in the first reads of up to 8 samples.

    "Forward" pairs start R1 with the forward primer and R2 with the reverse one; "reversed" pairs
    the other way round. Primer trimming keeps only pairs with both primers (Cutadapt runs with
    --discard-untrimmed), so primers found in neither read mean every pair would be lost."""
    forward = reverse = total = 0
    for sample in sorted(pairs)[:SAMPLES_FOR_PRIMERS]:
        r1, r2 = pairs[sample]
        for (seq1, _), (seq2, _) in zip(sample_reads(r1, READS_PER_FILE), sample_reads(r2, READS_PER_FILE)):
            total += 1
            if primer_at_start(seq1, fwd) and primer_at_start(seq2, rev):
                forward += 1
            elif primer_at_start(seq1, rev) and primer_at_start(seq2, fwd):
                reverse += 1
    if total == 0:
        return Check("primers in the reads", WARN, "no read could be read", fix="check the read files")
    fwd_pct, rev_pct = 100 * forward / total, 100 * reverse / total
    msg = (f"{fwd_pct:.0f} % of {total} pairs start with forward primer in R1 and reverse primer in R2; "
           f"{rev_pct:.0f} % the other way round")
    if fwd_pct >= 80:
        return Check("primers in the reads", PASS, msg)
    if rev_pct >= 80:
        return Check("primers in the reads", WARN, msg + ": R1 and R2 look swapped",
                     fix="link R1 as R2 and R2 as R1 in a new folder and keep orientation: fixed, after the user agrees")
    if fwd_pct >= 20 and rev_pct >= 20:
        return Check("primers in the reads", WARN, msg + ": the pairs come in both orientations",
                     fix="amplicon.primers.orientation: mixed, after the user agrees")
    if fwd_pct + rev_pct < 20:
        return Check("primers in the reads", FAIL, msg + ": the primers are not at the read starts, so primer trimming "
                     "would discard nearly every pair",
                     fix="ask the user which primers were used, and whether they were already removed from the reads")
    return Check("primers in the reads", WARN, msg, fix="ask the user to confirm the primer pair")


def _quality_checks(config: dict, pairs: dict) -> list[Check]:
    """The kind of quality values in each sample's R1 reads, and what MetaFlux will make of it.

    choose_error_model stops under error_model: auto when samples of different kinds share one
    run, or when a file carries fewer than three values (re-encoded by ENA or SRA Lite). Binned
    values run best with amplicon.trunc_len.method: simulate. This looks at raw reads, MetaFlux
    at filtered ones, so every finding here is a WARN, never a FAIL."""
    kinds: dict[str, list[str]] = {}
    for sample, (r1, _) in sorted(pairs.items()):
        values, _ = quality_values(r1)
        kinds.setdefault(quality_kind(values), []).append(sample)
    summary = "; ".join(f"{kind}: {len(samples)} sample(s)" for kind, samples in sorted(kinds.items()))
    checks = []
    if len(kinds) > 1:
        checks.append(Check("quality values", WARN, f"the samples carry different kinds of quality values ({summary})",
                            fix="under error_model: auto MetaFlux stops at choose_error_model; run each instrument in its own output folder"))
    elif "too few" in kinds or "undetermined" in kinds:
        checks.append(Check("quality values", WARN, summary,
                            fix="files with fewer than 3 quality values were re-encoded: get the original FASTQ files"))
    else:
        checks.append(Check("quality values", PASS, summary))
    method = _text(config, "amplicon.trunc_len.method") or "quality"
    if list(kinds) == ["binned"] and method == "quality":
        checks.append(Check("truncation method", WARN, "binned quality values with amplicon.trunc_len.method: quality",
                            fix="amplicon.trunc_len.method: simulate keeps more pairs on binned data; set it after the user agrees"))
    return checks


def _shotgun_read_length_check(config: dict, reads: dict) -> list[Check]:
    """Shotgun only: the read length against shotgun.fastp.min_read_length. A minimum at or above
    the read length makes fastp drop every read that it trims by one base; a sample left with no
    pair then fails in Kraken2 (pigz: skipping) and in sylph_sketch."""
    if not reads.get("pairs"):
        return []
    first = sorted(reads["pairs"])[0]
    _, longest = quality_values(reads["pairs"][first][0])
    minimum = dotted_get(config, "shotgun.fastp.min_read_length", 100)
    try:
        minimum = int(minimum)
    except (TypeError, ValueError):
        return []
    msg = f"longest read in {first}: {longest} bp; shotgun.fastp.min_read_length: {minimum}"
    if longest and minimum >= longest:
        return [Check("read length", WARN, msg, fix="set shotgun.fastp.min_read_length well below the read length "
                                                     "(the manual gives about 70 for 2 x 100 reads), after the user agrees")]
    return [Check("read length", PASS, msg)]


# ------------------------------------------------------------------ monitor.yaml

def load_monitor_values() -> tuple[str, int | None, list[str], str | None, list[Check]]:
    """The output folder key, the TMPDIR length limit, the input folder keys and launch.sdm from monitor.yaml next to this file."""
    path = HERE / "monitor.yaml"
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        return "output.out_dir", None, [], None, [
            Check("monitor.yaml", FAIL, f"cannot be read: {exc}", fix="restore tools/monitor.yaml from git")]
    launch = data.get("launch") if isinstance(data, dict) else None
    launch = launch if isinstance(launch, dict) else {}
    key = launch.get("output_dir_key") or "output.out_dir"
    limit = launch.get("tmpdir_max_length")
    inputs = launch.get("input_dir_keys")
    inputs = [k for k in inputs if isinstance(k, str) and k.strip()] if isinstance(inputs, list) else []
    sdm = launch.get("sdm")
    return key, limit if isinstance(limit, int) else None, inputs, sdm if isinstance(sdm, str) else None, []


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=f"Pre-launch checks for {WORKFLOW}.")
    parser.add_argument("--config", type=Path, required=True, help="the run config (YAML)")
    parser.add_argument("--json", action="store_true", help="print JSON instead of text")
    parser.add_argument("--databases-only", action="store_true", help="check only the databases")
    args = parser.parse_args(argv)

    config, checks = load_config(args.config)
    if args.databases_only:
        return report(checks + database_checks(config), WORKFLOW, args.json)

    output_key, tmpdir_limit, input_keys, sdm, monitor_checks = load_monitor_values()
    facts, facts_check = check_machine_facts()
    checks += monitor_checks
    if facts_check is not None:
        checks.append(facts_check)
    else:
        checks.append(check_protected_roots(facts, repo=REPO_ROOT))
        # Does the guard keep the user's folders read-only? input_keys (launch.input_dir_keys in
        # monitor.yaml) names them: the reads and the Kraken2 database. A key that still has the
        # template's placeholder is left out: a run without Kraken2 keeps it for references.kraken_db,
        # and every start would warn that /path/to/kraken2_db does not exist. Nothing is missed: a run
        # that needs the folder gets its FAIL from _read_checks or _kraken2_checks.
        input_keys = [key for key in input_keys if not _placeholder(_text(config, key))]
        # The read folder of a BioProject run need not exist before the first start, because MetaFlux
        # makes it. Until then there is nothing to protect, and no path to correct.
        if _downloads_reads(config) and not _repo_path(_text(config, "input.fastq_dir")).exists():
            input_keys = [key for key in input_keys if key != "input.fastq_dir"]
        if input_keys:
            checks += check_inputs_protected(config, input_keys, facts, REPO_ROOT)
        # Every rule runs in a conda environment: without a shared folder on record, the first run
        # of a new checkout builds all of them again (about 14 GB).
        conda_check = check_conda_prefix(facts, sdm)
        if conda_check is not None:
            checks.append(conda_check)
    checks.append(check_repo_root(REPO_ROOT))
    checks.append(check_snakemake(MIN_SNAKEMAKE))
    checks.append(check_command("screen", "launch.py starts the run in a detached screen session"))
    checks.append(check_tmpdir(tmpdir_limit, NEED_TMPDIR_GB))
    checks.append(check_memory(NEED_MEMORY_GB, WARN_MEMORY_GB))
    checks.append(output_space_check(config, output_key))
    checks += database_checks(config)
    checks += workflow_checks(config, args)
    return report(checks, WORKFLOW, args.json)


if __name__ == "__main__":
    sys.exit(main())
