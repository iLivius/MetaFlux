# Shared utilities: mode dispatch, path resolution, sample discovery,
# per-rule resource lookups, and mode-specific globals.
#
# This module is included first in the Snakefile (before any amplicon or shotgun
# rule file), and it runs entirely at PARSE time — before any actual analysis rule
# executes — because everything in it either validates the config outright (calling
# sys.exit with a specific message the moment something is wrong) or builds a Python
# value that later rule files read as a plain variable. A rule elsewhere in the
# workflow that writes `params: threads_for("some_rule")` or reads `AMPLICON_TYPE` is
# relying on this file having already run and set those names at the module level.
#
# Concretely, this file is where these things get decided, once, for the whole run:
#   - which mode is active (MODE) and the absolute paths every rule reads/writes
#     (FASTQ_DIR, OUT, LOGS, BENCH, ...)
#   - per-rule CPU/RAM lookups (threads_for, mem_mb_for) that every `resources:` and
#     `threads:` block in every rule file calls instead of hard-coding a number
#   - for amplicon mode: which marker is running (AMPLICON_TYPE), that marker's full
#     profile of facts (PROFILE, loaded from workflow/markers/<type>.yaml — see the
#     "Marker registry" section below), and every resolved reference-database path
#   - for shotgun mode: which profiler turns the cleaned reads into taxon tables
#     (shotgun.profiler: kraken2, sylph or both), the Kraken2/Bracken settings, the
#     sylph databases and lineage tables, and the PhiX/host decontamination toggles
#   - sample names that R or pandas would read back as numbers, missing values or
#     true/false (a stop in amplicon mode and with sylph, a warning with profiler:
#     kraken2), and, in shotgun mode, out_dirs that already hold another profiler's
#     results (both checked right after sample discovery)
#   - a key written twice in a run config, the settings of DADA2's error learning
#     except nbases (amplicon.dada2.learn_errors), and a second-read file (_R2 or _2)
#     for every sample found in fastq_dir, all checked before any job
#   - whether the keep/discard taxon-filter tokens can match the tables this run
#     writes (amplicon; shotgun when Kraken2 runs), checked before any job
#   - which rule files the Snakefile leaves out of this run (SKIP_RULE_FILES)
#   - which samples exist and how their FASTQ files are named (SAMPLES, EXTN,
#     FASTQ_NAMING), discovered once here rather than re-globbed by every rule
#   - the final target file list `rule all` builds (all_targets(), at the bottom)
#
# If you are reading a rule file and wondering where some ALL_CAPS name or helper
# function it uses comes from, it is almost certainly defined somewhere in this file.

import csv
import hashlib
import json
import os
import re
import struct
import sys
import urllib.parse
import urllib.request
import yaml
from pathlib import Path

from snakemake.io import glob_wildcards
from snakemake.utils import update_config


# ─────────────────── Settings typed inline with --config ───────────────────
# A setting can come from three layers: config/config.yaml, a run config given with
# --configfile, and --config on the command line, each beating the one before it
# (docs/reference/configuration.md, "The config layers"). The first two are YAML
# files, and YAML gives every value its type as it reads them: true and false become
# booleans, 3 and 0.5 numbers. --config does the same only for a top-level value
# (mode=shotgun). A value typed INSIDE a block, as in
#     --config 'amplicon={phylogeny: {enabled: false}, dada2: {max_ee: [3, 3]}}'
# is read by Snakemake with YAML's "base" loader, which keeps every value as text:
# `enabled` arrives as the text "false" and `max_ee` as ["3", "3"]. Such text went
# wrong without a word further down. Python counts any text that is not empty as
# true, so the on/off settings below (the phylogeny, the taxonomy filters, PhiX
# removal, extraction, the two COI screens, the k-mer evidence gate, Kraken2's memory
# mapping) were switched ON by an inline `false`. And DADA2 compared each read's
# expected errors with max_ee as text, where "10.5" <= "3" is true, so its quality
# filter kept reads it should have dropped.
#
# So, before any setting is read, every value given with --config is read again the
# way YAML reads it in a config file, and put back into the run's config at the same
# place. The merge is Snakemake's own (update_config, the function that put the text
# there), so a block is merged key by key and the inline value still beats both
# files. After this a setting means the same whether it was written in a file or
# typed inline, and no line further down has to care where it came from. Only plain
# values change type (true/false, whole numbers, decimals, null); any other text, such
# as a path, a primer or a marker name, stays exactly as typed.
#
# The inline values come from workflow.config_settings.config, where Snakemake keeps
# the parsed --config entries and only those (the merged `config` no longer tells
# which value came from which layer). Without --config it is empty and nothing
# changes. MetaFlux is developed and tested with Snakemake 9, which keeps them there;
# on a Snakemake that does not, the run stops here with a message.
def _as_in_a_config_file(value):
    """Read a value given with --config the way YAML reads it in a config file.

    Parameters
    ----------
    value : one --config entry as Snakemake hands it over: text; a block (dict) or a
        list from a block typed inline, whose values are all text; or a value
        Snakemake has already converted (a top-level number).

    Returns
    -------
    The same structure, in which every text that YAML reads as a boolean, a whole
    number, a decimal or null in a config file has become that value ("false" ->
    False, "3" -> 3, "0.5" -> 0.5, "null" -> None). Any other text comes back as
    typed, and so does a value that is not text. YAML reads 1e8 (no decimal point)
    as text in a config file too; the scripts that take such a number (nbases)
    convert it themselves.
    """
    if isinstance(value, dict):
        return {key: _as_in_a_config_file(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_as_in_a_config_file(item) for item in value]
    if not isinstance(value, str):
        return value
    try:
        typed = yaml.safe_load(value)
    except yaml.YAMLError:
        # Text that is not valid YAML on its own (an unmatched quote, for one) is text.
        return value
    if typed is None or isinstance(typed, (bool, int, float)):
        return typed
    # A list, a block or a date: in this position it was typed as text, so it stays
    # text ("a: b" would otherwise become a block of its own).
    return value


_config_settings = getattr(workflow, "config_settings", None)
if not hasattr(_config_settings, "config"):
    sys.exit(
        "[MetaFlux] This Snakemake does not keep the --config values where MetaFlux reads "
        "them (workflow.config_settings.config), so a setting typed inline could not be "
        "read correctly. MetaFlux is developed and tested with Snakemake 9."
    )
update_config(config, _as_in_a_config_file(dict(_config_settings.config or {})))


# ─────────────────── A key written twice in a run config ───────────────────
# YAML keeps only the last of two keys written in the same block, without a word, and
# Snakemake reads config files that way (PyYAML's FullLoader, through the yte package).
# In a run config this happens when a block is pasted a second time. Several messages
# of MetaFlux ask for one line under amplicon: -> dada2: -> learn_errors:; pasted at the
# end of the file as a new amplicon: block, that block silently replaces the first one,
# and every other amplicon setting of the run config falls back to the template.
# So each file given with --configfile (Snakemake keeps their paths, made absolute, in
# workflow.overwrite_configfiles) is read once more, before any setting is used, with
# the same loader plus one check: it stops at the first key written twice in one block.
# The run then stops with the file, the key and the two lines. The template
# config/config.yaml, loaded by the configfile: line of the Snakefile, is not on that
# list, so it is read here only when it is also given with --configfile (as the quick
# start does after editing it in place). As shipped it needs no check: it is
# MetaFlux's own file, and a test checks that it has no repeated key. A file this
# loader cannot read is left alone, because Snakemake has read it already (a JSON file
# indented with tabs, for one: JSON allows tabs, YAML does not).
class _RepeatedKey(Exception):
    """A key written twice in one block of a YAML file: the key and its two lines."""


class _LoaderRefusingRepeatedKeys(yaml.FullLoader):
    """Snakemake's YAML loader, which stops at the first key written twice in a block.

    construct_mapping is the step that turns one block of the file into a Python dict;
    it runs once per block, nested blocks included. The check runs first, on the keys as
    written; then PyYAML's own construct_mapping (super()) builds the dict, where the
    last of two equal keys would win."""

    def construct_mapping(self, node, deep=False):
        first_line = {}                         # key -> line of its first copy
        for key_node, value_node in node.value:
            # `<<: *name` copies the keys of another block in on purpose, and a key
            # written next to it replaces the copied one: that is no repeat.
            if key_node.tag == "tag:yaml.org,2002:merge":
                continue
            key = self.construct_object(key_node, deep=deep)
            line = key_node.start_mark.line + 1     # the loader counts lines from 0
            if key in first_line:
                raise _RepeatedKey(key, first_line[key], line)
            first_line[key] = line
        return super().construct_mapping(node, deep=deep)


def _check_no_repeated_keys(config_files):
    """Stop the run when a config file writes a key twice in the same block.

    Parameters
    ----------
    config_files : the paths of the files given with --configfile.

    Returns
    -------
    None. Stops with sys.exit, naming the file, the key and both lines, at the first
    repeated key; a file the loader cannot read is skipped (see the comment above).
    """
    for config_file in config_files:
        try:
            with open(config_file, encoding="utf-8") as handle:
                yaml.load(handle, Loader=_LoaderRefusingRepeatedKeys)
        except _RepeatedKey as repeat:
            key, first_line, second_line = repeat.args
            sys.exit(
                f"[MetaFlux] {config_file}: the key {key!r} is written twice in the same "
                f"block (lines {first_line} and {second_line}). YAML keeps only the last of "
                "the two, without a word, so every setting under the first one would be lost: "
                "a second amplicon: block, for example, replaces the whole first one. Merge "
                "the two into one block, each setting once, and start MetaFlux again."
            )
        except (OSError, UnicodeDecodeError, yaml.YAMLError, TypeError):
            # Snakemake has read the file already; this check cannot, so it says nothing.
            # (TypeError: a list or a block used as a key, which no setting is, cannot be
            # compared with the keys seen before it.)
            continue


_check_no_repeated_keys(workflow.overwrite_configfiles)


# ────────────────────────── Mode dispatch ──────────────────────
# The single config key that decides which half of the workflow exists at all. Every
# `if MODE == "amplicon":` / `else:` block further down in this file — and the choice
# of which rules/<mode>/*.smk directory the Snakefile includes — reads this one
# variable. Checked and failed here, at the very top, so a typo in the config
# (`mode: amplikon`) stops the run immediately with a clear message instead of
# surfacing later as a confusing missing-variable error deep in some rule file.
# A value that is not text (mode: left empty, which YAML reads as null, a number,
# true/false) has no lower-case form; it stops here with the same message as a
# misspelt word, instead of a bare Python AttributeError. The same guard sits on the
# other words this file compares case-insensitively (amplicon.type, its_region,
# primers.orientation, taxonomy.method).
_mode_value = config["mode"]
if not isinstance(_mode_value, str) or _mode_value.lower() not in ("amplicon", "shotgun"):
    sys.exit(f"[MetaFlux] config.mode must be 'amplicon' or 'shotgun' (got: {_mode_value!r})")
MODE = _mode_value.lower()

# Rule files the Snakefile leaves out of this run (see the include loop there). It
# stays empty in amplicon mode. In shotgun mode the shotgun block below fills it from
# shotgun.profiler, so the Kraken2 rule files are not even read when only sylph runs,
# and the sylph rule file is not read when only Kraken2 runs.
SKIP_RULE_FILES = []


# ────────────────────────── Path resolution ────────────────────
# Every directory a rule reads from or writes to, computed once here as an absolute
# Path so that no rule file has to know or care what directory `snakemake` happened to
# be launched from. There is deliberately no `workdir:` directive anywhere in this
# workflow — shell commands run from wherever you invoked snakemake, and it is
# `.resolve()` here, not a workdir change, that turns the config's (possibly relative)
# `fastq_dir` / `out_dir` into paths that work regardless.
FASTQ_DIR = Path(config["input"]["fastq_dir"]).resolve()   # where this run's raw reads live
OUT       = Path(config["output"]["out_dir"]).resolve()    # where every output of this run goes
LOGS      = OUT / "logs"
BENCH     = OUT / "benchmarks"

# PhiX is shared (both modes); amplicon also uses the index basename.
REFDB_PHIX_FASTA  = Path(config["references"]["phix"]["fasta"]).resolve()
REFDB_PHIX_PREFIX = REFDB_PHIX_FASTA.with_suffix("")   # strip .fna → bowtie2 index basename

# A cache directory INSIDE the repository (not under OUT), so its contents survive
# across different runs and different output directories. Currently holds only the
# amplicon-probe JSON/FASTA cache (see PROBE_JSON below): the in-silico PCR of a given
# marker's primers against its reference is the same regardless of which samples you
# are running, so it is computed once here and reused by every subsequent run that
# shares the same marker + primer pair, rather than being tied to one out_dir.
PROJECT_DIR     = Path(workflow.basedir).parent.resolve()
PROBE_CACHE_DIR = PROJECT_DIR / "refdb" / "cache"

# Created immediately, before any rule needs it, because BioProject mode (shotgun's
# SRA-fetch path) writes downloaded FASTQs into this directory — it has to exist
# before the first download rule can run, and a plain "does this directory exist" read
# earlier in this file would otherwise fail on a first-ever run.
FASTQ_DIR.mkdir(parents=True, exist_ok=True)


# ────────────────────── Resource lookups ───────────────────────
# Every rule in every rule file asks for its CPU and memory allotment through these
# two functions rather than writing a number directly in its own `threads:` /
# `resources:` block. That means a single YAML block — config["resources"] — is the
# only place per-rule compute limits are ever set; changing how many threads
# `dada_seqtab` gets means editing one line in the config, not hunting through rule
# files for a hard-coded `threads: 8`. A rule not named in the config falls back to
# `threads_default` / `mem_mb_default`, so adding a new rule never requires touching
# the config first.
def threads_for(rule_name: str) -> int:
    cfg = config.get("resources", {})
    return int(cfg.get("threads", {}).get(rule_name, cfg.get("threads_default", 1)))


# Same lookup, but with a fallback chosen by the rule instead of threads_default.
# For almost every rule threads_default is the right thing to land on. Three kinds of
# rule are the exception:
#   - the tree search and the sylph sketch, because there the thread count changes
#     the RESULT and not just the runtime, so their safe value is 1 rather than
#     whatever the machine's default happens to be;
#   - learn_errors (60_dada2.smk), which falls back to the value of dada_seqtab
#     instead. Learning the error model is the heavy half of what dada_seqtab did
#     alone up to v2.6.1 (DADA2 denoises a subsample of the reads round after round),
#     so it needs what dada_seqtab gets, and a value a user tuned for dada_seqtab
#     keeps applying to the learning without a new template line;
#   - error_model_report (60_dada2.smk), which falls back to 1: it draws figures and
#     refits a few curves in one thread, whatever it is given, so more threads would
#     only hold cores that other jobs could use.
# A run config that names the rule under resources.threads still wins.
def threads_for_or(rule_name: str, fallback: int) -> int:
    cfg = config.get("resources", {})
    return int(cfg.get("threads", {}).get(rule_name, fallback))


def mem_mb_for(rule_name: str) -> int:
    cfg = config.get("resources", {})
    return int(cfg.get("mem_mb", {}).get(rule_name, cfg.get("mem_mb_default", 1000)))


# The memory twin of threads_for_or: a fallback chosen by the rule instead of
# mem_mb_default. Used by learn_errors, which takes dada_seqtab's memory (see the
# comment above threads_for_or for why), and by error_model_report, which takes the
# memory of dada_quality_plots, the other DADA2 step that only draws figures (4000 MB
# in the template). A run config that names either rule under resources.mem_mb still
# wins.
def mem_mb_for_or(rule_name: str, fallback: int) -> int:
    cfg = config.get("resources", {})
    return int(cfg.get("mem_mb", {}).get(rule_name, fallback))


# ────────────────────── Marker registry ────────────────────────
# "A marker" here means everything that differs between 16S, ITS, 18S, gyrB, rpoB and COI
# but is a FACT about that marker rather than a choice about your particular run: which
# reference database to measure amplicon length against, which database to classify
# against, whether a region-extraction tool exists for it, and how many taxonomic
# ranks its reference carries. One profile (a "pack") holds all of that per marker.
# Adding a marker means adding an entry here (plus its reference-fetch rule in
# amplicon/10_refdb.smk) — every choice that used to be a scattered
# `if AMPLICON_TYPE == "16S" else ...` now lives in one place, so a new marker can no
# longer silently inherit the ITS branch by falling through an incomplete if-chain.
#
#   probe_mode          "pcr"    — in-silico PCR of the primers against a
#                                  full-length reference (16S/SILVA).
#                       "direct" — the reference is already the trimmed
#                                  subregion; measure its lengths (ITS/UNITE).
#   probe_ref           reference symbol to probe (resolved via REF_PATHS below);
#                       "{region}" is filled from amplicon.its_region.
#   probe_ref_tag       label embedded in the probe-cache filename.
#   probe_stat_key      which amplicon.probe_length_stat.<key> to read (only the
#                       pcr path uses it; the direct path ignores the value).
#   probe_exclude_second_site
#                       OPTIONAL, pcr mode only, default false. true leaves out of
#                       the length statistics every in-silico product that still
#                       holds a second full-length forward-primer site: the forward
#                       primer also matched a look-alike stretch upstream of its real
#                       site, and the product starts there. Set for 16S (on SILVA
#                       144, 6.3 % of the 341F/805R products, 0.69 % with 799F/1175R,
#                       0.15 % with 515F/806R) and rpoB (17 %); see
#                       40a_amplicon_probe.py, pass 3.
#   taxonomy_refdb      reference symbol for the DADA2/RDP training set.
#   taxonomy_species_db reference symbol for DADA2 addSpecies, or None.
#   taxonomy_sintax_db  reference symbol for the VSEARCH SINTAX database.
#   extractor           "metaxa2" | "itsx" | "none" — target-region extractor.
#   tax_levels          ordered rank column names emitted by the classifier
#                       (assignTaxonomy columns / SINTAX ranks): the ranks of the
#                       marker's own reference files (16S on SILVA 144: Domain,
#                       Kingdom, Phylum ... Genus, plus the Species slot that
#                       addSpecies fills). A pack that ships several reference
#                       releases (16S) declares these three fields per release
#                       instead (see _select_pack_releases below).
#   rank_letters        the SINTAX one-letter rank codes paired to tax_levels.
#   rank_prefixes       the output prefixes (d__/k__/p__/…) paired to tax_levels.
#   sintax_tax_levels / sintax_rank_letters / sintax_rank_prefixes
#                       OPTIONAL per-method overrides. The rdp and sintax
#                       references usually share a rank model (16S, ITS), but not
#                       always: PR2 ships 9 ranks in its DADA2 file and only 8 in
#                       its UTAX file, where Division+Subdivision are merged into
#                       one 'p:' field. When absent these fall back to the fields
#                       above. Prefixes are keyed to rank MEANING, so a keep/
#                       discard token works the same under either method at every
#                       rank the two models share (18S: d__, sg__ and c__ ... s__;
#                       see 18S.yaml for dv__ and sbd__).
#   prefix_style        "bare"     — classifier values carry no rank prefix, so
#                                    the builder adds rank_prefixes (SILVA/16S).
#                                    The species slot becomes a Genus+species
#                                    binomial.
#                       "embedded" — values already carry k__/p__ prefixes, so
#                                    the builder emits them verbatim (UNITE/ITS).
#                       (rdp path only; the SINTAX path always normalises to
#                       bare letters then re-adds rank_prefixes.)
#   reference_values    what the taxonomy reference itself must hold, as rules per
#                       rank name: one_of (allowed names), ends_with (allowed
#                       endings), not_one_of (names that must never appear), e.g.
#                       Domain: {one_of: [Bacteria, Archaea, Eukaryota]}. Rule
#                       check_taxonomy_reference (amplicon/10_refdb.smk) checks the
#                       reference against these rules and against the rank model
#                       above before any classification. A rule for a rank that only
#                       one method's rank model has (18S: Division, rdp only) is
#                       tested only under that method. A rule for the rank that
#                       addSpecies fills (16S: Species) stops the run: no file the
#                       check reads has that rank. Required in every pack, at
#                       its top level or in every release block (see
#                       _check_pack_formats below); `{}` checks the rank model only.
#
# The contaminant keep/discard lists are NOT a pack field: they live only in
# config (amplicon.taxonomy.filter.keep / .discard), documented per marker in
# the config template + README — there is no hidden default to reconcile.
#
# These fields are DATA, in workflow/markers/<type>.yaml (see _load_marker_packs).
# Adding a marker means adding a pack file, not editing this module.
MARKERS_SHIPPED_DIR = Path(workflow.basedir) / "markers"
MARKERS_USER_DIR    = Path("config") / "markers"


def _load_marker_packs():
    """Load marker packs from YAML into their OWN namespace.

    Packs are DATA, never merged into `config`: a pack is read as MARKERS[type][...]
    and a run setting as config["amplicon"][...], so no key has two homes and there
    is no precedence rule to remember. A pack therefore cannot silently supply a
    user preference, and a run config cannot accidentally shadow a marker fact.

    workflow/markers/*.yaml ships with the pipeline; config/markers/*.yaml is the
    user's own, shadowing a shipped pack of the same name. Adding a marker is a
    data-only change — no code edit.

    Returns two dicts keyed by marker name: the packs, and the file each pack was
    read from (for a shadowed marker, the file in config/markers/). The files are
    only used to name a pack in a message (_check_pack_formats below).
    """
    packs = {}
    pack_files = {}
    for d in (MARKERS_SHIPPED_DIR, MARKERS_USER_DIR):
        if not d.is_dir():
            continue
        for f in sorted(d.glob("*.yaml")):
            try:
                with open(f) as fh:
                    pack = yaml.safe_load(fh) or {}
            except Exception as e:
                sys.exit(f"[MetaFlux] could not read marker pack {f}: {e}")
            if not isinstance(pack, dict):
                sys.exit(f"[MetaFlux] marker pack {f} must be a YAML mapping")
            packs[f.stem] = pack
            pack_files[f.stem] = f
    if not packs:
        sys.exit(
            f"[MetaFlux] no marker packs found in {MARKERS_SHIPPED_DIR} "
            f"(or {MARKERS_USER_DIR}). The installation looks incomplete."
        )
    return packs, pack_files


MARKERS, MARKER_PACK_FILES = _load_marker_packs()


def _check_pack_formats(packs, pack_files):
    """Stop the run, naming the files, when a marker pack has no reference_values.

    Why: a pack in config/markers/ replaces the shipped pack of the same name
    completely, so an old copy silently brings back everything the shipped pack has
    fixed since (an 18S pack from v2.4.0 still classifies with PR2's original letter
    order, which hides the domain). reference_values arrived with the reference
    check (rule check_taxonomy_reference) in v2.5.0, so a pack without it was
    written for an older MetaFlux, or, for a marker of one's own, before packs had to
    declare what their reference holds.

    Why every pack, whichever marker the run uses: the reference paths of all packs
    are resolved on every amplicon run (the _PACK_REF_FILES loop below), so without
    this check an old 18S pack stops a 16S run with "reference 'pr2_sintax' has no
    path", a message that does not point at the real cause. This check runs first,
    before releases are merged and before any path is resolved, and lists every
    outdated pack in one stop.

    Input : packs as loaded by _load_marker_packs() (release blocks not merged yet),
            and the file each was read from.
    Output: nothing when every pack declares reference_values, at its top level or
            in every one of its release blocks; otherwise one sys.exit message with
            one paragraph per pack.
    """
    paragraphs = []
    for name in sorted(packs):
        pack = packs[name]
        pack_file = pack_files[name]
        if "reference_values" in pack:
            continue

        # A pack with releases (16S) may declare the rules per release instead; then
        # every release block must have them.
        releases = pack.get("releases") or {}
        releases_with = []
        releases_without = []
        for release_name, block in releases.items():
            if isinstance(block, dict) and "reference_values" in block:
                releases_with.append(str(release_name))
            else:
                releases_without.append(str(release_name))
        if releases and not releases_without:
            continue

        # Some release blocks declare the rules and others do not: the pack is of
        # this version, but incomplete.
        if releases_with:
            paragraphs.append(
                f"{pack_file}: its release block(s) {', '.join(releases_without)} "
                f"declare no reference_values, while {', '.join(releases_with)} do. "
                f"Declare them in every release block, or once at the top level of "
                f"the pack for all its releases."
            )
            continue

        # No rules anywhere. Which of three cases: an old copy of a shipped pack, a
        # pack for a marker of one's own, or a shipped pack that has been edited.
        is_user_pack = pack_file.parent == MARKERS_USER_DIR
        shipped_counterpart = MARKERS_SHIPPED_DIR / f"{name}.yaml"
        if is_user_pack and shipped_counterpart.is_file():
            paragraphs.append(
                f"{pack_file} was written for an older MetaFlux: it has no "
                f"reference_values. A pack in config/markers/ replaces the shipped one "
                f"completely, so copy workflow/markers/{name}.yaml again and re-apply "
                f"your change."
            )
        elif is_user_pack:
            paragraphs.append(
                f"{pack_file} has no reference_values. Since v2.5.0 every marker pack "
                f"declares what its reference must hold, checked before classification "
                f"(see workflow/markers/16S.yaml). Write `reference_values: {{}}` to "
                f"check only the rank shape."
            )
        else:
            paragraphs.append(
                f"{pack_file} has no reference_values. Every shipped marker pack "
                f"declares it, so this file is incomplete or was edited; restore it "
                f"from your MetaFlux release."
            )
    if paragraphs:
        sys.exit("[MetaFlux] " + "\n[MetaFlux] ".join(paragraphs))


# Amplicon runs only: a shotgun run uses no marker pack, so an outdated one in
# config/markers/ does not concern it.
if MODE == "amplicon":
    _check_pack_formats(MARKERS, MARKER_PACK_FILES)


# ── SILVA '--other' handling (16S, SILVA 144 onwards) ──
# SILVA 144 marks some clades with the suffix "--other": a clade that does NOT
# contain the nomenclatural type of a taxon, but whose sequences SILVA still
# considers part of that taxon (e.g. "Bacillaceae--other" next to "Bacillaceae").
# amplicon.taxonomy.silva_other chooses what MetaFlux does with it:
#   verbatim (default) — keep the names exactly as SILVA writes them. The keep/
#                        discard filter and the addSpecies genus check then treat
#                        "X--other" as "X" (see 80a/80c), so a token such as
#                        g__Bradyrhizobium still removes g__Bradyrhizobium--other.
#   strip              — remove the suffix from every name before the classifier is
#                        trained, so "X" and "X--other" become one taxon.
# The kingdom is the one exception: it is always written without the suffix,
# whichever value is set (rule convert_silva_train, 10_refdb.smk), because at
# kingdom level the suffix only splits one kingdom into two labels.
# The value only matters for a release that ships the suffix (144); 138.2 has none.
# It is read here, before the marker packs are finalised, because it is part of the
# derived reference FILE NAMES below (the two settings give different files).
_silva_other_cfg = (
    ((config.get("amplicon") or {}).get("taxonomy") or {}).get("silva_other", "verbatim")
)
SILVA_OTHER = str(_silva_other_cfg).strip().lower()
if SILVA_OTHER not in ("verbatim", "strip"):
    sys.exit(
        f"[MetaFlux] amplicon.taxonomy.silva_other must be 'verbatim' or 'strip' "
        f"(got: {_silva_other_cfg!r})"
    )
# The tag that replaces "{other}" in a pack's reference file names.
_SILVA_OTHER_TAG = {"verbatim": "other-verbatim", "strip": "other-stripped"}[SILVA_OTHER]


def _select_pack_releases(packs):
    """Resolve marker packs that ship more than one reference release.

    A pack may carry a `releases:` block (today only 16S, for SILVA 144 and 138.2).
    The run config picks one with references.<release_selector>.release (for 16S:
    references.silva.release); without it the pack's default_release is used. The
    chosen block's fields are copied over the pack's top-level fields — for SILVA:
    probe_ref_tag, probe_ref (SILVA 144 only: its probe reads SILVA's download), the
    rank model (tax_levels, rank_letters, rank_prefixes, which differ between 144
    and 138.2), reference_values and `references` — so every later line of this file
    sees one ordinary pack and does not need to know releases exist.

    "{other}" in a reference file name is filled with the silva_other tag above.

    A pack without `releases:` is returned unchanged.
    """
    for name, pack in packs.items():
        releases = pack.get("releases")
        if not releases:
            continue
        selector = pack.get("release_selector")
        default  = str(pack.get("default_release"))
        # YAML reads an unquoted 138.2 as a number; str() makes "138.2" and 138.2 the same.
        ref_cfg   = (config.get("references") or {}).get(selector) or {}
        requested = ref_cfg.get("release") if isinstance(ref_cfg, dict) else None
        chosen    = default if requested is None else str(requested).strip()
        available = {str(k): v for k, v in releases.items()}
        if chosen not in available:
            sys.exit(
                f"[MetaFlux] references.{selector}.release = {requested!r} is not a release "
                f"the {name} marker pack ships. Available: {sorted(available)} "
                f"(default {default!r})."
            )
        block = available[chosen] or {}
        # Fill "{other}" in every reference file name of the chosen release.
        refs = {}
        for sym, spec in (block.get("references") or {}).items():
            spec = dict(spec)
            if "file" in spec:
                spec["file"] = spec["file"].format(other=_SILVA_OTHER_TAG)
            refs[sym] = spec
        for key, value in block.items():
            if key != "references":
                pack[key] = value
        # Release entries are added to (and win over) any references the pack
        # declares at top level, so a pack can mix release-specific and shared files.
        merged_refs = dict(pack.get("references") or {})
        merged_refs.update(refs)
        pack["references"] = merged_refs
        # Kept on the pack so logs and rules can say which release is running.
        pack["release"] = chosen
        del pack["releases"]
    return packs


MARKERS = _select_pack_releases(MARKERS)

def _as_taxon_list(v):
    """Normalize a keep/discard config value to a list of tokens.
    YAML lets `keep: [k__Fungi]` and `keep: k__Fungi` both parse; the bare scalar
    arrives as a str and MUST NOT reach the scripts unwrapped (Python's list("k__Fungi")
    would char-split it, silently emptying the table). null/empty → []."""
    if v is None:
        return []
    if isinstance(v, str):
        return [v]
    return list(v)


# ── Start-up check of the keep/discard filter tokens ──
# What it is for: the taxon filters compare each keep/discard token with the
# ';'-separated slots of a taxonomy string, one whole slot at a time, prefix included
# (amplicon: 80a_assign_taxonomy.R and 80c_parse_sintax.py; shotgun:
# 45a_finalize_otu_table.py). A token whose prefix the table never writes, or whose
# name can never stand in its slot, matches nothing, and nothing says so. In keep it
# removes every ASV or taxon, and the run stops only at the very end: the amplicon run
# after the denoising and the classification, the shotgun table step after Kraken2 and
# Bracken. In discard it silently removes nothing. The usual cause is a config written
# for MetaFlux v2.4.0 or earlier, which wrote the domain under k__ (k__Bacteria). Since
# v2.5.0 d__ is always the domain slot and k__ always the kingdom slot, and a table has
# a kingdom only where its reference defines one.
# So the tokens are checked when the run starts, before any job, against the slots of
# the table each filter reads, and one stop lists every problem. The rules both modes
# share are in _check_filter_tokens() below; the rules that need the Kraken2 database
# are in _check_shotgun_filter_tokens(), after _kraken2_rank_sets(). The amplicon block
# calls the first right after REFERENCE_VALUES, the shotgun block the second right after
# KRAKEN2_RANK_SETS.
# Why a wrong amplicon name stops the run while a Kraken2 name this database lacks only
# warns: a marker pack's reference_values say which names a slot can hold at all (its
# reference file had to pass the same rules), so a name outside them can never occur.
# Which domains, kingdoms and realms a Kraken2 table holds depends on the database, and
# one config may serve several databases.

# The three domains of cellular life. MetaFlux always writes them under d__, never
# under k__: where a table has a k__ slot (16S on SILVA 144, ITS, Kraken2 tables), that
# slot holds kingdoms such as Pseudomonadati or Fungi.
_DOMAIN_NAMES = ("Bacteria", "Archaea", "Eukaryota")

# A token's rank prefix (one to three lowercase letters and two underscores: d__, k__,
# sg__, dv__, sbd__ ...) and the name after it.
_TOKEN_PATTERN = re.compile(r"^([a-z]{1,3})__(.*)$")


def _value_passes(name, rule):
    """True when a name passes one reference_values rule of a marker pack.

    Example, the SILVA 144 Kingdom rule {ends_with: [ati], one_of: [Incertae Sedis]}:
    "Bacillati" and "Incertae Sedis" pass; "Bacillota" (a phylum) and "Fungi" fail.
    A name fails when it is in not_one_of. Otherwise, when one_of or ends_with is
    given, it must be in one_of or end with one of the endings.

    This is a copy of value_passes() in workflow/scripts/refdb/check_reference_ranks.py,
    on purpose: that script runs in the python_utils conda env, this file in
    Snakemake's own Python, and MetaFlux scripts never import from each other. The two
    must answer the same for every name, because the token check below tests a token's
    name with exactly the rule that the reference file had to pass in rule
    check_taxonomy_reference. Change both together. (An edit of the check script reruns
    the reference check and the taxonomy in every amplicon folder.)
    """
    forbidden_names = rule.get("not_one_of") or []
    if name in forbidden_names:
        return False
    allowed_names   = rule.get("one_of") or []
    allowed_endings = rule.get("ends_with") or []
    if not allowed_names and not allowed_endings:
        return True
    if name in allowed_names:
        return True
    for ending in allowed_endings:
        if name.endswith(ending):
            return True
    return False


def _describe_value_rule(rule):
    """A reference_values rule written out for a message, e.g.
    "one_of [Incertae Sedis]; ends_with [ati]"."""
    parts = []
    for kind in ("one_of", "ends_with", "not_one_of"):
        names = rule.get(kind) or []
        if names:
            parts.append(f"{kind} [{', '.join(names)}]")
    return "; ".join(parts)


def _check_filter_tokens(tokens, slot_names, slot_prefixes, slot_values, where,
                         prefix_notes=None):
    """Check keep or discard tokens against the slots of the table the filter reads.

    Input:
      tokens         one keep or discard list, as the filter gets it (_as_taxon_list)
      slot_names     the table's rank names, top-down (Domain, Kingdom, Phylum ...)
      slot_prefixes  the prefix each of those slots is written with, in the same
                     order; "" for a slot written without one (gyrB's gene tag)
      slot_values    the marker pack's reference_values rules, by rank name, for the
                     slots of this table ({} when there are none, as for Kraken2)
      where          how a problem names the list, e.g. "amplicon.taxonomy.filter.keep"
      prefix_notes   optional {prefix: sentence}, for a prefix that the marker has but
                     this table does not write: why not (another method writes it;
                     16S under method sintax writes no species)
    Output: a list of problems, one sentence each; [] when every token can match.

    The rules, token by token:
      - it is text, and not empty;
      - without a prefix it stands for the slot written without one (gyrB: gyrB or
        other); in a table where every slot has a prefix it is a problem;
      - its prefix is one this table writes, and a name follows it;
      - a domain name (Bacteria, Archaea, Eukaryota) under k__ is a problem even
        where the table has a k__ slot: there k__ holds kingdoms;
      - its name, taken without a trailing "--other" as the amplicon filter reads it,
        passes the pack's reference_values rule for its slot, if there is one.
    Not checked: names in slots without a rule (a genus, a family ...). Any name can
    stand there, and only the classification shows which ones occur.
    """
    if prefix_notes is None:
        prefix_notes = {}

    # The prefixes this table writes, and its slots written out for messages:
    # "Domain (d__), Kingdom (k__), ...", or "Gene (no prefix)" for gyrB's gene tag.
    written_prefixes = []
    slot_descriptions = []
    for slot_name, prefix in zip(slot_names, slot_prefixes):
        if prefix:
            written_prefixes.append(prefix)
            slot_descriptions.append(f"{slot_name} ({prefix})")
        else:
            slot_descriptions.append(f"{slot_name} (no prefix)")
    slots_text = ", ".join(slot_descriptions)

    # The slot that a token without a prefix stands for, if the table has one.
    unprefixed_slot = None
    if "" in slot_prefixes:
        unprefixed_slot = slot_names[slot_prefixes.index("")]

    problems = []
    for token in tokens:
        # YAML reads a bare yes, no, on, off, null or a number as another kind of
        # value than text, and such a value never equals a slot of a taxonomy string.
        if not isinstance(token, str):
            problems.append(f"{where}: {token!r} is not text (YAML reads a bare yes, "
                            f"no, on, off, null or a number as another kind of value). "
                            f"Write the token with its rank prefix, e.g. d__Bacteria, "
                            f"or put it in quotes.")
            continue
        if token.strip() == "":
            problems.append(f"{where}: an empty token ({token!r}); remove it.")
            continue

        # Split the token into its prefix and its name.
        match = _TOKEN_PATTERN.match(token)
        if match is not None:
            prefix = match.group(1) + "__"
            name = match.group(2)
        else:
            prefix = ""
            name = token

        # The amplicon filter reads "X--other" as X (SILVA 144 marks a clade that does
        # not hold the type of taxon X this way; see silva_other), so the name is
        # checked without the suffix.
        if name.endswith("--other"):
            name = name[: -len("--other")]

        # When the name is a domain under any other prefix: where to write it instead.
        # Added to whichever problem the token has below.
        domain_hint = ""
        if name in _DOMAIN_NAMES and prefix != "d__":
            if "d__" in written_prefixes:
                domain_hint = f" {name} is a domain: write d__{name}."
            else:
                domain_hint = (f" {name} is a domain, and this table has no domain "
                               f"rank: its first slot is {slot_descriptions[0]}.")

        # 1. No prefix, in a table where every slot has one.
        if prefix == "" and unprefixed_slot is None:
            problems.append(f"{where}: {token!r} has no rank prefix. A token names one "
                            f"whole slot of the taxonomy string, prefix included; the "
                            f"slots of this table are {slots_text}.{domain_hint}")
            continue

        # 2. A prefix this table does not write. prefix_notes may say why.
        if prefix != "" and prefix not in written_prefixes:
            note = ""
            if prefix in prefix_notes:
                note = " " + prefix_notes[prefix]
            problems.append(f"{where}: {token!r} uses {prefix}, which this table does "
                            f"not write (its slots: {slots_text}).{note}{domain_hint}")
            continue

        # 3. A prefix with no name after it.
        if name == "":
            problems.append(f"{where}: {token!r} has no name after its prefix.")
            continue

        # 4. A domain under k__, also where the table has a k__ slot.
        if prefix == "k__" and name in _DOMAIN_NAMES:
            problems.append(f"{where}: {token!r} puts a domain under k__, which holds "
                            f"kingdoms in this table.{domain_hint}")
            continue

        # 5. A name that the reference cannot hold in this slot: the pack's
        # reference_values rule for the slot, the same rule the reference file passed.
        # (The variable is not called "rule": Snakemake reads a line that starts with
        # that word as the start of a rule definition, also inside a function.)
        if prefix == "":
            slot_name = unprefixed_slot
        else:
            slot_name = slot_names[slot_prefixes.index(prefix)]
        value_rule = slot_values.get(slot_name)
        if value_rule and not _value_passes(name, value_rule):
            problems.append(f"{where}: {token!r}: {name} is not a {slot_name} of this "
                            f"reference (marker pack rule: "
                            f"{_describe_value_rule(value_rule)}).{domain_hint}")
    return problems


def _text_at(data, position):
    """The text that starts at byte `position` of `data` (the bytes of a taxo.k2d file,
    read by _kraken2_rank_sets below), up to the next zero byte."""
    end = data.index(b"\0", position)
    return data[position:end].decode()


def _kraken2_rank_sets(taxo_path):
    """Read which taxa a Kraken2 database ranks as a domain, a kingdom or a virus realm.

    What it is for: rule finalize_otu_table (45_abundance.smk) fills the eight lineage
    slots of otu_table.tsv from the rank codes of the Bracken reports (D, K, P, C, O,
    F, G, S). Two things cannot be read from those codes, and come from the database's
    own taxonomy instead:
      - which nodes are virus realms. A virus has no domain; its d__ slot holds its
        realm, the top rank of virus taxonomy (ICTV), which NCBI keeps in the same
        "domain/realm" column as the domains of cellular life. Kraken2 has no code for
        a realm and prints it as R2, the code it also gives other unranked nodes at
        that depth ("unclassified viruses" is R2 too);
      - whether the codes can be trusted. Kraken2 releases before 2.17 print NCBI's
        2025 domains as R1/R2 instead of D, and reports made with another database
        code other taxa D or K. finalize_otu_table checks every D and K code against
        what this function returns, and stops when they disagree.

    Why taxo.k2d: it is Kraken2's own copy of the database taxonomy, written by
    kraken2-build and read at every classification, so every Kraken2 database has it.
    nodes.dmp and names.dmp ship only with some prebuilt databases, and ktaxonomy.tsv
    and inspect.txt hold only the report codes, in which a realm looks like any other
    R2 node. Reading it takes well under a second.

    The file layout (Kraken2 source, taxonomy.cc, Taxonomy::WriteToDisk). Every number
    is an unsigned 8-byte integer, least significant byte first (little-endian):
      - bytes 0-7: the text K2TAXDAT;
      - bytes 8-31: three numbers: the number of nodes, the size of the name block,
        the size of the rank block;
      - one 56-byte record per node, seven numbers: its parent, its first child, its
        number of children, where its name starts in the name block, where its rank
        name starts in the rank block, its taxid, and one field not used here;
      - the name block, then the rank block: texts, each one ended by a zero byte.
    Node 0 is an empty placeholder (taxid 0) and is skipped.

    Input: the path of taxo.k2d inside references.kraken_db. Stops the run if the file
    is missing, or does not have this layout (a damaged copy, or a file written by a
    future Kraken2 that changed it).
    Returns four {taxid: name} dicts, the taxids as text, as the reports write them:
      "domain"      nodes ranked "domain", or "superkingdom", the name NCBI gave this
                    rank before 2025 (Kraken2 codes both D);
      "kingdom"     nodes ranked "kingdom" (code K), the viral kingdoms included;
      "realm"       nodes ranked "realm" (virus realms);
      "virus_root"  Viruses (NCBI taxid 10239) when the database ranks it superkingdom
                    or domain, as NCBI did before 2025. Empty on newer databases, where
                    Viruses is an "acellular root". It is kept apart from the domains,
                    because Viruses is never written as a domain: on old and new
                    databases alike, a virus gets its realm in d__.
    """
    taxo_path = Path(taxo_path)
    complete_db_hint = ("references.kraken_db must be a complete Kraken2 database "
                        "(hash.k2d, opts.k2d and taxo.k2d).")
    if not taxo_path.is_file():
        sys.exit(f"[MetaFlux] {taxo_path} not found: {complete_db_hint}")
    data = taxo_path.read_bytes()

    # The header: the 8-byte tag, then the three sizes. In the struct format, "<" means
    # little-endian and each "Q" one unsigned 8-byte number.
    header_size = 32
    record_size = 56
    if len(data) < header_size or data[:8] != b"K2TAXDAT":
        sys.exit(f"[MetaFlux] {taxo_path} is not a Kraken2 taxonomy file: {complete_db_hint}")
    node_count, name_block_size, rank_block_size = struct.unpack_from("<QQQ", data, 8)

    # Where the two text blocks start, and the file size this layout implies. A file of
    # any other size is not in this layout, and its numbers cannot be trusted.
    name_block_start = header_size + node_count * record_size
    rank_block_start = name_block_start + name_block_size
    expected_size = rank_block_start + rank_block_size
    if expected_size != len(data):
        sys.exit(f"[MetaFlux] {taxo_path} does not have the layout MetaFlux reads "
                 f"({len(data)} bytes, {expected_size} expected from its header). Is the "
                 f"copy complete? A database built with a Kraken2 newer than the one in "
                 f"workflow/envs/kraken2.yaml may store its taxonomy differently.")

    # The rank names kept, and the set each one goes into.
    set_for_rank = {
        "domain":       "domain",
        "superkingdom": "domain",     # NCBI's name for the domain rank before 2025
        "kingdom":      "kingdom",
        "realm":        "realm",
    }
    rank_sets = {"domain": {}, "kingdom": {}, "realm": {}, "virus_root": {}}

    # Go through the node records one by one (struct.iter_unpack cuts the block into
    # 56-byte records and turns each into its seven numbers). A database uses only a
    # few dozen rank names, so each one is read from the rank block once and remembered
    # by its position there.
    rank_name_at = {}
    node_block = data[header_size:name_block_start]
    for record in struct.iter_unpack("<7Q", node_block):
        name_offset = record[3]
        rank_offset = record[4]
        taxid = record[5]
        if taxid == 0:
            continue                  # node 0, the empty placeholder
        if rank_offset not in rank_name_at:
            rank_name_at[rank_offset] = _text_at(data, rank_block_start + rank_offset)
        rank = rank_name_at[rank_offset]
        if rank not in set_for_rank:
            continue
        which_set = set_for_rank[rank]
        if which_set == "domain" and taxid == 10239:
            which_set = "virus_root"  # Viruses, ranked superkingdom before 2025
        rank_sets[which_set][str(taxid)] = _text_at(data, name_block_start + name_offset)
    return rank_sets


# The eight slots of every otu_table.tsv lineage, d__ to s__, which rule
# finalize_otu_table (45_abundance.smk) fills from the Kraken2 report codes D, K, P,
# C, O, F, G and S, on any Kraken2 database.
_KRAKEN2_SLOT_NAMES    = ["Domain", "Kingdom", "Phylum", "Class", "Order", "Family",
                          "Genus", "Species"]
_KRAKEN2_SLOT_PREFIXES = ["d__", "k__", "p__", "c__", "o__", "f__", "g__", "s__"]


def _check_shotgun_filter_tokens(keep, discard, rank_sets, filter_enabled):
    """Check the shotgun.taxonomy_filter tokens against the slots of otu_table.tsv and
    against the Kraken2 database (see "Start-up check of the keep/discard filter
    tokens" above for why).

    Input: the keep and discard lists (_as_taxon_list), the database's rank sets
    (_kraken2_rank_sets above: {taxid: name} of its domains, kingdoms and virus
    realms), and whether the filter is switched on.
    Output: (problems, warnings), two lists of sentences. Problems stop the run;
    warnings are printed and the run goes on.

    First the rules both modes share (_check_filter_tokens, with the eight slots and
    no name rules), so a wrong prefix or a domain under k__ reads the same as in an
    amplicon run. Then the database:
      problems
        - Viruses under any prefix. No slot ever holds it: a virus has no domain, its
          d__ slot holds its realm, and finalize_otu_table never writes Viruses as a
          domain, also on a database built from NCBI's taxonomy before 2025, which
          ranked Viruses a superkingdom. The message lists this database's realms
          instead, and says that a virus NCBI places in no realm has an empty d__,
          so only a token of a lower rank (family, genus or species) reaches it;
        - a virus realm of this database under k__: realms are written in d__;
        - with the filter on, a keep list of which no token can match a row of this
          database: otu_table.tsv would be empty;
      warnings (the token is well formed, but this database gives it no row; one
      config can serve several databases, so this alone does not stop the run)
        - a d__ name that is neither a domain nor a realm of this database (realm
          names also change between NCBI releases: Monodnaviria became Floreoviria);
        - a k__ token on a database without a kingdom rank (GTDB), or a k__ name that
          is not one of its kingdoms.
    Names under p__ to s__ are not checked: the rank sets hold only domains, kingdoms
    and realms. Names are compared as written: Kraken2 names never carry "--other",
    and the shotgun filter compares whole tokens.
    """
    domain_names  = set(rank_sets["domain"].values())
    kingdom_names = set(rank_sets["kingdom"].values())
    realm_names   = set(rank_sets["realm"].values())

    # This database's names, written out for messages ("none" for an empty set: a
    # GTDB database has no kingdom and no realm).
    if domain_names:
        domains_text = ", ".join(sorted(domain_names))
    else:
        domains_text = "none"
    if kingdom_names:
        kingdoms_text = ", ".join(sorted(kingdom_names))
    else:
        kingdoms_text = "none"
    realm_tokens = []
    for realm_name in sorted(realm_names):
        realm_tokens.append("d__" + realm_name)
    if realm_tokens:
        realms_text = ", ".join(realm_tokens)
    else:
        realms_text = "none"

    problems = []
    warnings = []
    keep_tokens_without_row = []
    for direction, tokens in (("keep", keep), ("discard", discard)):
        where = f"shotgun.taxonomy_filter.{direction}"
        for token in tokens:
            # The shared rules, one token at a time, so that a token they stop gets no
            # database message on top.
            shared_problems = _check_filter_tokens([token], _KRAKEN2_SLOT_NAMES,
                                                   _KRAKEN2_SLOT_PREFIXES, {}, where)
            if shared_problems:
                problems.extend(shared_problems)
                continue

            # The shared rules passed, so the token is one of the eight prefixes
            # followed by a name.
            match = _TOKEN_PATTERN.match(token)
            prefix = match.group(1) + "__"
            name = match.group(2)

            if name == "Viruses":
                problems.append(f"{where}: {token!r}: no slot of otu_table.tsv holds "
                                f"Viruses. A virus has no domain: its d__ slot holds its "
                                f"realm, the top rank of virus taxonomy, and Viruses "
                                f"itself is never written there, also on a database "
                                f"built when NCBI still ranked it a superkingdom. To keep "
                                f"or remove viruses, list their realms (this database: "
                                f"{realms_text}); a virus without a realm has an empty "
                                f"d__ and needs a token of a lower rank (its family, "
                                f"genus or species).")
                continue
            if prefix == "k__" and name in realm_names:
                problems.append(f"{where}: {token!r}: {name} is a virus realm, which "
                                f"otu_table.tsv writes in the d__ slot: write d__{name}.")
                continue

            # A well-formed token that this database gives no row.
            reason = None
            if prefix == "d__" and name not in domain_names and name not in realm_names:
                reason = (f"{name} is neither a domain nor a virus realm of this "
                          f"Kraken2 database (domains: {domains_text}; realms: "
                          f"{realms_text})")
            elif prefix == "k__" and not kingdom_names:
                reason = ("this Kraken2 database has no kingdom rank (a GTDB database "
                          "has none), so k__ is empty in every row")
            elif prefix == "k__" and name not in kingdom_names:
                reason = (f"{name} is not a kingdom of this Kraken2 database (its "
                          f"kingdoms: {kingdoms_text})")
            if reason is None:
                continue
            warnings.append(f"{where}: {token!r}: {reason}. The token matches no row "
                            f"with this database.")
            if direction == "keep":
                keep_tokens_without_row.append(token)

    # With the filter on, a keep list that no row can match leaves an empty table.
    if filter_enabled and keep and len(keep_tokens_without_row) == len(keep):
        problems.append(f"shotgun.taxonomy_filter.keep: none of its tokens "
                        f"({', '.join(keep)}) can match a row with this Kraken2 "
                        f"database (see the warnings above), so otu_table.tsv would be "
                        f"empty.")
    return problems, warnings


# ── The floor of the k-mer evidence gate (shotgun.kmer_evidence.min_distinct_minimizers) ──
def _kmer_floor_setting(value):
    """Check the distinct-minimizer floor of the k-mer evidence gate and return it in
    the form rule kmer_evidence passes to its script.

    What it is for: rule kmer_evidence (40_kmer_evidence.smk) removes a taxon whose
    count of distinct minimizers is below this floor. The setting is either
      - a whole number >= 0: one floor for every sample of the run (300 by default), or
      - the word auto: the script (40a_kmer_evidence.py) works out each sample's own
        floor from that sample's classified read pairs. That can only happen once
        Kraken2 has run, so here the word is only recognised and passed on.
    Input: the value as YAML read it from the config.
    Output: the number as an int, or the text "auto"; the shotgun block below stores it
    in KMER_MIN_DISTINCT. A number comes out as the same int that MetaFlux v2.5.0 gave
    the rule, so a run with a number has the same params as before, and Snakemake has
    no reason to run the step again on account of the setting.

    Accepted: auto in any mix of capitals and with spaces around it ("Auto", " auto ");
    a whole number, also written 300.0 or "300", which MetaFlux has always read as 300.
    Everything else stops the run, with one message that says what is allowed:
    a negative number; a number with a fraction (300.5 used to be cut to 300 without a
    word); true, false, yes or no (YAML reads them as true and false, which Python
    would count as 1 and 0); any other text, such as "automatic".
    """
    stop_message = ("[MetaFlux] shotgun.kmer_evidence.min_distinct_minimizers must be a "
                    "whole number >= 0 (the default is 300) or the word auto, got "
                    f"{value!r}")

    # The word auto, in any mix of capitals, with spaces around it or not.
    if isinstance(value, str) and value.strip().lower() == "auto":
        return "auto"

    # true/false/yes/no: refused here, because the number check below would let them
    # through (Python counts True as the number 1).
    if isinstance(value, bool):
        sys.exit(stop_message)

    if isinstance(value, int):
        number = value
    elif isinstance(value, float) and value.is_integer():
        number = int(value)                  # 300.0 -> 300
    elif isinstance(value, str):
        try:
            number = int(value)              # "300" or " 300 " -> 300
        except ValueError:
            sys.exit(stop_message)
    else:
        sys.exit(stop_message)               # 300.5, a list, an empty value (null) ...

    if number < 0:
        sys.exit(stop_message)
    return number


def _coi_length_tolerance(value):
    """Check amplicon.coi.length_tolerance and return it as a whole number of bases.

    What it is for: the reading-frame check of the COI screens (rule coi_screens,
    80d_coi_screens.py) removes an ASV whose length differs from the run's reference
    length by more than this many bases. A real COI variant gains or loses whole
    codons, so the value must be a multiple of 3 (the default, 9, is three codons).
    Input: the value as YAML read it from the config.
    Output: the number as an int; the amplicon block below stores it in
    COI_LENGTH_TOLERANCE, which rule coi_screens passes to its script. A valid value
    comes out as the same int as before this check existed, so the rule's params do
    not change and Snakemake has no reason to run the step again.

    Accepted: a whole number >= 0 that is a multiple of 3, also written 9.0 or "9".
    Everything else stops the run, with one message that says what is allowed:
    a number that is not a multiple of 3; a negative number; a number with a
    fraction (9.5 used to be cut to 9 without a word); true or false (YAML reads
    yes/no as those too, and Python would count them as 1 and 0); text such as
    "nine", which used to stop the run with a Python traceback; an empty value.
    The same rules as the k-mer floor above (_kmer_floor_setting).
    """
    stop_message = ("[MetaFlux] amplicon.coi.length_tolerance must be a whole number of "
                    "bases, a multiple of 3 and not negative (whole codons; the default "
                    f"is 9), got {value!r}")

    # true/false: refused here, because the number checks below would let them
    # through (Python counts True as the number 1).
    if isinstance(value, bool):
        sys.exit(stop_message)

    if isinstance(value, int):
        number = value
    elif isinstance(value, float) and value.is_integer():
        number = int(value)                  # 9.0 -> 9
    elif isinstance(value, str):
        try:
            number = int(value)              # "9" or " 9 " -> 9
        except ValueError:
            sys.exit(stop_message)
    else:
        sys.exit(stop_message)               # 9.5, a list, an empty value (null) ...

    if number < 0 or number % 3 != 0:
        sys.exit(stop_message)
    return number


# ── The extra last sequencing cycle (amplicon.cutadapt.trim_final_cycle) ──
def _trim_final_cycle_setting(value):
    """Check amplicon.cutadapt.trim_final_cycle and return it as one of the words
    "auto", "true" or "false".

    What it is for: an Illumina run sequences one cycle more than the read length it is
    set up for (2 x 151, 2 x 251, 2 x 301 cycles), and the base calls of that extra last
    cycle are poor. Rule trim_primers (30_preprocess.smk) can remove the last base of
    every read before Cutadapt looks for the primers: with auto (the default), per
    sample and read direction, when DADA2 does not cut that direction to a fixed
    length (ITS; the other markers only with trunc_len.mode: manual and a cut of 0;
    see _read_direction_truncation below) and the longest of the first 10,000 reads
    of its R1 or R2 file is 76, 101, 151, 251 or 301 bp; with true always; with
    false never, as up to v2.6.1. That decision is made per file when the
    rule runs (workflow/scripts/amplicon/30a_final_cycle.py); here the value is checked.
    Input: the value as YAML read it from the config. YAML reads true and false (and
    yes and no) as booleans; the inline --config conversion at the top of this file
    does the same with a value typed inline.
    Output: "auto", "true" or "false"; the amplicon block below stores it in
    TRIM_FINAL_CYCLE, which rule trim_primers passes to the program as a param.

    Accepted: true and false, and the words auto, true and false in any mix of capitals
    and with spaces around them. Everything else stops the run with one message that
    names the three values: an empty value (null), a number (1 and 0 included, which
    YAML does not read as true and false), any other text, a list.
    """
    stop_message = ("[MetaFlux] amplicon.cutadapt.trim_final_cycle must be auto, true or "
                    f"false (the default is auto), got {value!r}")

    if isinstance(value, bool):
        if value:
            return "true"
        return "false"
    if not isinstance(value, str):
        sys.exit(stop_message)               # null, a number, a list ...
    word = value.strip().lower()
    if word not in ("auto", "true", "false"):
        sys.exit(stop_message)
    return word


def _read_direction_truncation(amplicon_type, trunc_cfg, direction):
    """Whether DADA2's filterAndTrim cuts the reads of one direction to a fixed length
    (truncLen), as "truncated" or "untruncated".

    What it is for: with trim_final_cycle: auto, rule trim_primers removes the extra last
    sequencing cycle only from a read direction that is not cut to a fixed length (see
    FINAL_CYCLE_TRUNCATION in the amplicon block below for why).
    Input: the marker (AMPLICON_TYPE), the trunc_len block of the config (amplicon.
    trunc_len, template values included) and the read direction, "r1" or "r2".
    Output: "untruncated" for ITS, whose truncLen 60b_dada_filter.R always sets to 0, 0,
    and, on the other markers, for trunc_len.mode: manual with a cut of 0 for that
    direction (0 means no cut in DADA2); "truncated" for every other case: a cut chosen
    by pick_trunclen (mode auto) or a manual cut above 0. A manual cut that is missing,
    or text that is not a whole number, counts as truncated: pick_trunclen stops the
    run on it. A decimal number is cut down by int(), here as in pick_trunclen
    (250.5 -> 250, 0.5 -> 0).
    The mode and the manual cut are read the way pick_trunclen reads them (the exact
    word "manual"; int() of the cut), so the two always agree.
    """
    if amplicon_type == "ITS":
        return "untruncated"
    if trunc_cfg.get("mode") != "manual":
        return "truncated"
    manual_cut = trunc_cfg.get(f"manual_{direction}")
    try:
        manual_cut = int(manual_cut)
    except (TypeError, ValueError):
        return "truncated"
    if manual_cut == 0:
        return "untruncated"
    return "truncated"


# ── DADA2's error learning (amplicon.dada2.learn_errors) ──
# Rule learn_errors (60_dada2.smk) fits DADA2's error model, once for the R1 reads and
# once for the R2 reads, by repeating two steps: denoise a subsample of the reads with
# the current error rates, then estimate the rates again from the result. The loop
# ends when a round gives back a table it has seen before (DADA2's own stop, which
# MetaFlux calls "converged"), when MetaFlux's flat-rounds rule sees that the model has
# stopped improving, or at a cap on the number of rounds. Rule check_error_model then
# stops the run before denoising when a model did not converge, unless the user has
# accepted that model by its code. Which error function the learning uses (DADA2's
# smooth loess fit for continuous quality values, its binned fit for binned ones) is
# picked by rule choose_error_model from the reads, unless error_model names one; the
# experimental value custom learns with an R function of the user's own, named in
# custom_error_function. The functions below check the five settings of this at
# start-up and return them in the form the rules pass on; the amplicon block further
# down stores them in LEARN_ERRORS_MAX_CONSIST, LEARN_ERRORS_MAX_FLAT_ROUNDS,
# ERROR_MODEL_SETTING, CUSTOM_ERROR_FUNCTION and ACCEPT_UNCONVERGED, and builds
# ERROR_MODEL_REPORT, the file list of the report.
def _whole_number(value, minimum, stop_message):
    """Return `value` as an int when it is a whole number of at least `minimum`.

    Shared by the two round counts below (max_consist, max_flat_rounds), which follow
    the same rules as the k-mer floor and the COI length tolerance above.

    Parameters
    ----------
    value : the setting as YAML read it from the config (or as the inline --config
        conversion at the top of this file turned it into a value).
    minimum : the smallest number allowed.
    stop_message : the text the run stops with when the value is refused.

    Returns
    -------
    int. Accepted: a whole number (200), the same written with a decimal point
    (200.0) or as text (" 200 "), which MetaFlux has always read as that number.
    Everything else stops the run with `stop_message`: true or false (Python would
    count them as 1 and 0), an empty value (null), a number with a fraction (2.5, or
    the text "200.5"), an infinite or missing number (.inf, nan), any other text
    ("Inf", "abc"), a list, and a number below `minimum`.
    """
    # true/false: refused here, because the number checks below would let them
    # through (Python counts True as the number 1).
    if isinstance(value, bool):
        sys.exit(stop_message)

    if isinstance(value, int):
        number = value
    elif isinstance(value, float) and value.is_integer():
        number = int(value)                  # 200.0 -> 200 (inf and nan are not whole)
    elif isinstance(value, str):
        try:
            number = int(value)              # "200" or " 200 " -> 200
        except ValueError:
            sys.exit(stop_message)
    else:
        sys.exit(stop_message)               # 2.5, a list, an empty value (null) ...

    if number < minimum:
        sys.exit(stop_message)
    return number


def _max_consist_setting(value):
    """Check amplicon.dada2.learn_errors.max_consist and return it as an int >= 1.

    What it is for: the most rounds learnErrors may run per read direction (DADA2's
    MAX_CONSIST). Rule learn_errors passes it to its script (60d_learn_errors.R), which
    reads it with as.integer(), as rule dada_seqtab did up to v2.6.1. Unchecked, that
    goes wrong without a word: 0 or less makes DADA2 hand back its rough starting
    estimate as the model, a fraction is cut down (2.5 becomes 2), and Inf or text
    becomes a missing value, which fails at the end of the first round. So the value is
    checked here first.
    Input: the value as YAML read it from the config.
    Output: the int; the amplicon block stores it in LEARN_ERRORS_MAX_CONSIST.
    Accepted and refused: as in _whole_number above, with a smallest value of 1.
    """
    stop_message = (
        "[MetaFlux] amplicon.dada2.learn_errors.max_consist must be a whole number of at "
        f"least 1 (the default is 200), got {value!r}. With 0 or less DADA2 hands back its "
        "rough starting estimate as the model; a fraction is cut down to a whole number "
        "without notice, and Inf or text reaches DADA2 as a missing value, which fails at "
        "the end of the first round."
    )
    return _whole_number(value, 1, stop_message)


def _max_consist_note(max_consist):
    """The start-up note for a max_consist of 999, or None for any other value.

    Why: every config template up to v2.6.1 said 999, and the quick start copies the
    whole template into the run config, so the new default (200) does not reach such a
    run config: a run-config value beats the template. With 999 a model that keeps
    changing runs for days before the check after learning can stop the run.
    Input: the checked int (from _max_consist_setting).
    Output: the note as text, or None; the amplicon block prints it to the terminal.
    """
    if max_consist != 999:
        return None
    return (
        "[MetaFlux] note: amplicon.dada2.learn_errors.max_consist is 999, the value of "
        "every config template up to v2.6.1, probably copied from one. MetaFlux now stops "
        "before denoising when an error model did not converge, and with 999 a model that "
        "keeps changing runs for days before it gets there (about 60 hours per read "
        "direction at the 3.7 minutes per round measured on one such library), unless the "
        "flat-rounds rule ends it first. Delete the line from your run config to use the "
        "new default, 200."
    )


def _max_flat_rounds_setting(value):
    """Check amplicon.dada2.learn_errors.max_flat_rounds and return it as an int >= 0.

    What it is for: the N of MetaFlux's flat-rounds rule. The learning step ends the
    loop early when the change between two rounds has fallen at least 1,000 times
    below round 1's and the lowest change so far fell by less than 10 % over the last
    N rounds; 0 switches the rule off. Rule learn_errors passes the value to its
    script, which applies the rule round by round (see 60d_learn_errors.R).
    Input: the value as YAML read it from the config.
    Output: the int; the amplicon block stores it in LEARN_ERRORS_MAX_FLAT_ROUNDS.
    Accepted and refused: as in _whole_number above, with a smallest value of 0.
    """
    stop_message = (
        "[MetaFlux] amplicon.dada2.learn_errors.max_flat_rounds must be a whole number >= 0 "
        "(the default is 20; 0 switches the early stop off), "
        f"got {value!r}"
    )
    return _whole_number(value, 0, stop_message)


def _max_flat_rounds_note(max_flat_rounds, max_consist):
    """The start-up note for a flat-rounds rule that can never act, or None.

    Why: the rule can stop the learning only in a round after the first N (it needs N
    earlier rounds to compare with), and there are at most max_consist rounds. With N
    at or above max_consist it can never act, which is probably not what was meant.
    0 means "off" and gets no note.
    Input: the two checked ints.
    Output: the note as text, or None; the amplicon block prints it to the terminal.
    """
    if max_flat_rounds == 0 or max_flat_rounds < max_consist:
        return None
    return (
        f"[MetaFlux] note: amplicon.dada2.learn_errors.max_flat_rounds ({max_flat_rounds}) "
        f"is not smaller than max_consist ({max_consist}), so the early stop can never act: "
        f"it needs more than {max_flat_rounds} rounds. Lower max_flat_rounds, or set it to 0 "
        "to switch the early stop off."
    )


def _accept_unconverged_setting(value):
    """Check amplicon.dada2.learn_errors.accept_unconverged and return the codes.

    What it is for: rule check_error_model stops the run before denoising when an
    error model did not converge, and prints the model's code, such as R2:0a55be94
    (the read direction, a colon, and the first 8 characters of an md5 sum of the
    model's numbers; see 60d_learn_errors.R). Listing the code here accepts that one
    model: the run goes on with it, while any other model that does not converge
    stops the run again.
    Input: the value as YAML read it from the config: a list of codes, a single code
    as text, or nothing.
    Output: a sorted list of codes without duplicates, each normalised to "R" and the
    direction digit, a colon, then 8 lower-case characters from 0-9 and a-f
    ("r2:0A55BE94" -> "R2:0a55be94"); the amplicon block stores it in
    ACCEPT_UNCONVERGED and writes it back into the config, where the check reads it.
    Refused, with a message that says what is allowed: true or false (a natural guess
    for a setting named accept_..., but an on/off switch would accept any model, however
    often the data change); a block, a number, or a list item that is not a code
    (R3:..., 7 characters, a dash instead of the colon, a number).
    """
    if value is None:
        return []
    if isinstance(value, bool):
        sys.exit(
            "[MetaFlux] amplicon.dada2.learn_errors.accept_unconverged takes the codes of "
            "the error models you accept, as the stop message prints them, for example "
            '["R2:0a55be94"], not true or false. A code names one model, so a later model '
            "that does not converge stops the run again."
        )
    if isinstance(value, str):
        value = [value]                      # one code given without the brackets
    if not isinstance(value, list):
        value = [value]                      # a block or a number: refused below, by name

    codes = set()
    for item in value:
        stop_message = (
            "[MetaFlux] amplicon.dada2.learn_errors.accept_unconverged must be a list of "
            'model codes such as "R2:0a55be94" (R1 or R2, a colon, then 8 characters from '
            f"0-9 and a-f), got {item!r}"
        )
        if not isinstance(item, str):
            sys.exit(stop_message)
        text = item.strip()
        # The direction is written in capitals (R1, R2) and the md5 characters in lower
        # case, as the stop message prints them; a code typed in other capitals means
        # the same model.
        normalised = text[:2].upper() + text[2:].lower()
        if not re.fullmatch(r"(R[12]):([0-9a-f]{8})", normalised):
            sys.exit(stop_message)
        codes.add(normalised)
    return sorted(codes)


# The error functions a user can choose for DADA2's error learning, by name: the
# entries of the registry in workflow/scripts/amplicon/60_error_functions.R, in the
# order the report draws them. loess is DADA2's default smooth fit, made for continuous
# quality values (MiSeq); binned is DADA2's makeBinnedQualErrfun, made for binned
# quality values (NovaSeq, NextSeq and other recent instruments). A function is
# selectable only when it is in all three places: this list, the registry, and the
# SUITED_CLASS and ON_OTHER_CLASS tables of 60c_choose_error_model.py;
# tests/test_error_model_settings.py checks that they agree.
ERROR_FUNCTION_NAMES = ("loess", "binned")

# The word error_model takes for the user's own error function (EXPERIMENTAL). It is not
# an entry of the registry above: the function lives in an R file of the user's, named in
# amplicon.dada2.learn_errors.custom_error_function (checked by
# _custom_error_function_setting below), and learn_errors adds it to the registry when
# it runs. It suits no particular kind of quality values, so it has no SUITED_CLASS or
# ON_OTHER_CLASS entry in 60c_choose_error_model.py either.
CUSTOM_ERROR_MODEL = "custom"


def _error_model_setting(value):
    """Check amplicon.dada2.learn_errors.error_model and return it in lower case.

    What it is for: the error function DADA2 learns the error models with. auto (the
    default) lets rule choose_error_model pick it per read direction from the quality
    values of the filtered reads: loess for continuous values, binned for binned ones.
    A function name makes the run use that function, with a warning (loess on binned
    values) or a stop (binned on continuous values) when it does not suit the reads.
    custom (experimental) makes the run use the user's own function, named in
    custom_error_function, for both read directions.
    Rule choose_error_model receives the value as a param.
    Input: the value as YAML read it from the config.
    Output: "auto", one of ERROR_FUNCTION_NAMES or "custom"; the amplicon block stores
    it in ERROR_MODEL_SETTING.

    Accepted: auto, a name or custom, in any mix of capitals and with spaces around it
    ("Auto", " Loess "). Everything else stops the run with one message that names the
    allowed words: an instrument name ("novaseq": the kind of quality values is read
    from the reads, never from an instrument), empty text, an empty value (null), true
    or false, a number.
    """
    allowed = ["auto"] + list(ERROR_FUNCTION_NAMES) + [CUSTOM_ERROR_MODEL]
    stop_message = (
        "[MetaFlux] amplicon.dada2.learn_errors.error_model must be one of "
        f"{', '.join(allowed)} (the default is auto), got {value!r}"
    )
    if not isinstance(value, str):
        sys.exit(stop_message)               # null, true/false, a number, a list ...
    word = value.strip().lower()
    if word not in allowed:
        sys.exit(stop_message)
    return word


# Words R keeps for itself (R's help page ?Reserved), which can never be the name of a
# function. "..." and ..1, ..2 and so on are reserved too; _is_r_name below refuses
# them by their pattern.
R_RESERVED_WORDS = (
    "if", "else", "repeat", "while", "function", "for", "in", "next", "break",
    "TRUE", "FALSE", "NULL", "Inf", "NaN", "NA",
    "NA_integer_", "NA_real_", "NA_character_", "NA_complex_",
)


def _is_r_name(text):
    """True when `text` is a name R can give a function without quotes.

    R's rule for such a name (a "syntactically valid" name): letters, digits, dots and
    underscores only, starting with a letter, or with a dot that is not followed by a
    digit, and not one of the words R reserves (R_RESERVED_WORDS above, "..." and ..1,
    ..2, ...). Only the letters A-Z and a-z are accepted here: R takes accented letters
    in some language settings only, so a name with them may fail on another computer.

    Parameters
    ----------
    text : str, the name as typed in the config, spaces around it removed.

    Returns
    -------
    bool.
    """
    if text in R_RESERVED_WORDS or text == "..." or re.fullmatch(r"\.\.[0-9]+", text):
        return False
    starts_with_letter = re.fullmatch(r"[A-Za-z][A-Za-z0-9._]*", text)
    # A dot alone, or a dot followed by a letter, a dot or an underscore. A dot followed
    # by a digit is refused: R reads ".2x" as the number 0.2 followed by x.
    starts_with_dot = re.fullmatch(r"\.([A-Za-z._][A-Za-z0-9._]*)?", text)
    return bool(starts_with_letter or starts_with_dot)


def _custom_error_function_text(value, key):
    """One value of the custom_error_function block (file or name) as plain text.

    Parameters
    ----------
    value : the value as YAML read it from the config.
    key : the setting's full name, for the message.

    Returns
    -------
    str: "" for an empty value (null, or nothing after the key), otherwise the text
    without the spaces around it. A value that is not text (a number, a list, true)
    stops the run with the key named.
    """
    if value is None:
        return ""
    if not isinstance(value, str):
        sys.exit(f"[MetaFlux] {key} must be text, got {value!r}")
    return value.strip()


def _custom_error_function_setting(block, error_model):
    """Check amplicon.dada2.learn_errors.custom_error_function (EXPERIMENTAL) and return
    the user's own error function, or None when the run has none.

    What it is for: a user can write an error function of their own, in the form DADA2's
    learnErrors takes as its errorEstimationFunction: it receives DADA2's table of
    transition counts (16 rows, A2A to T2T; one column per quality score) and returns a
    table of error rates of the same shape. The block names it by the R file that
    defines it (file) and its name in that file (name). With error_model: custom, rule
    learn_errors learns both error models with it; with any other error_model, rule
    error_model_report refits it next to MetaFlux's own functions and draws it in the
    report, for comparison only. Both rules list the file as an input (learn_errors only
    under custom), so an edit of the file makes them run again (60_dada2.smk says what
    else then runs). What only R can check (that the file defines a function of that
    name, and that the function returns a usable table) is checked by learn_errors and
    by the report when they run; what can be checked here, before any job, is checked
    here: a wrong name would otherwise surface only after hours of filtering, as an R
    error inside learn_errors, and a missing file as Snakemake's bare "missing input
    files", which does not say which setting is wrong.
    Input: the block as YAML read it from the config (file and name, or nothing), and
    error_model as _error_model_setting returned it. An empty block (nothing after
    custom_error_function:, or "") counts as a block with both values empty.
    Output: None when file and name are both empty and error_model is not custom.
    Otherwise a dict, which the amplicon block stores in CUSTOM_ERROR_FUNCTION:
      file               - the R file as an absolute path. A relative path is read from
                           the folder snakemake is started in, like every other path of
                           the config (fastq_dir, out_dir, the primers, the references);
      file_as_configured - the path as written in the config, for the record;
      name               - the function's name.

    Refused, each with a message that names the key and says what to do:
      - a value that is not a block of keys (a path written directly after
        custom_error_function:, for example);
      - error_model custom with an empty file, or with an empty name;
      - with any other error_model, a file without a name or a name without a file
        (half a block would otherwise be ignored without a word);
      - a file or a name that is not text (a number, a list);
      - a file that does not exist, is a folder, or cannot be read;
      - a name R cannot give a function (_is_r_name above).
    A complete block while error_model is not custom is allowed: the report then draws
    the function as a comparison.
    """
    key = "amplicon.dada2.learn_errors.custom_error_function"
    # custom_error_function: with nothing below it, or written as "" (a natural way to
    # write "none"): the same as a block whose two values are empty.
    if block is None or block == "":
        block = {}
    if not isinstance(block, dict):
        sys.exit(
            f"[MetaFlux] {key} must be a block with two keys on the lines below it: file "
            "(the R file that defines your error function) and name (the function's name in "
            f"that file); got {block!r}"
        )
    file_text = _custom_error_function_text(block.get("file"), f"{key}.file")
    name_text = _custom_error_function_text(block.get("name"), f"{key}.name")

    # error_model: custom needs both; any other error_model takes the block as a
    # comparison for the report when both are set, and as nothing when both are empty.
    if error_model == CUSTOM_ERROR_MODEL:
        if not file_text:
            sys.exit(
                "[MetaFlux] amplicon.dada2.learn_errors.error_model is custom, so "
                f"{key}.file must give the R file that defines your error function (an "
                "absolute path, or one relative to the folder snakemake is started in); it "
                "is empty. Set it, or set error_model back to auto, loess or binned."
            )
        if not name_text:
            sys.exit(
                "[MetaFlux] amplicon.dada2.learn_errors.error_model is custom, so "
                f"{key}.name must give the name of your error function in {file_text}; it "
                "is empty. Set it, or set error_model back to auto, loess or binned."
            )
    else:
        if not file_text and not name_text:
            return None
        if not file_text or not name_text:
            given, missing = ("name", "file") if name_text else ("file", "name")
            sys.exit(
                f"[MetaFlux] {key} sets a {given} but no {missing}. Set both, and the "
                "report draws your error function next to MetaFlux's own for comparison "
                "(error_model: custom also learns the error models with it), or leave both "
                "empty."
            )

    # The file: resolved like every other path of the config, then it must be a file
    # this user can read (Snakemake would otherwise stop with "missing input files",
    # which does not say which setting is wrong).
    path = Path(file_text).resolve()
    if not path.is_file():
        sys.exit(
            f"[MetaFlux] {key}.file: {path} is not an existing file (written in the config "
            f"as {file_text!r}; a relative path is read from the folder snakemake is "
            f"started in, here {Path.cwd()})"
        )
    try:
        with open(path, "rb"):
            pass
    except OSError as error:
        sys.exit(f"[MetaFlux] {key}.file: {path} cannot be read ({error.strerror or error})")

    # The name: learn_errors and the report fetch the function by it from the file.
    if not _is_r_name(name_text):
        sys.exit(
            f"[MetaFlux] {key}.name must be the name of an R function as you would type it "
            "in R, without quotes: the letters a-z and A-Z (no accented letters), digits, "
            "dots and underscores, starting with a letter or with a dot not followed by a "
            "digit, and not a word R reserves (such as function, TRUE or NA); got "
            f"{name_text!r}"
        )
    return {"file": str(path), "file_as_configured": file_text, "name": name_text}


def _learn_errors_block(amp_cfg):
    """Return the amplicon.dada2.learn_errors block of the merged config, stopping the
    run when that block, or the dada2 block above it, is present but empty.

    What it is for: the amplicon block below reads the five settings of DADA2's error
    learning from this block, and writes the normalised accept_unconverged list back
    into it, where check_error_model reads it. A block missing from the run config keeps
    the template's (config/config.yaml is loaded first, and Snakemake merges the run
    config over it block by block); a block missing from both is created empty here, so
    the defaults written in the checks apply.
    Why the stop: YAML reads a block whose lines are all commented out, such as
        learn_errors:
          # accept_unconverged: ["R2:0a55be94"]
    as empty (null, None in Python), and the merge then replaces the template's whole
    block with that None. Every value of the template under it is lost: nbases, which
    rule learn_errors reads directly, and for an empty dada2: block also max_ee, trunc_q
    and the other values rule params read. Without this check MetaFlux would fail a few
    lines later with a bare Python error ('NoneType' object has no attribute 'get').
    The stop text of check_error_model tells users to create a learn_errors: block
    holding only accept_unconverged, and commenting that one line out later is a
    natural edit, hence a message that says what happened and what to do.
    Input: amp_cfg, config["amplicon"] after the merge (a dict).
    Output: the learn_errors dict, the very one stored in the config (so that what the
    amplicon block writes into it reaches every job that reads the config); stops the
    run, naming the block, when amplicon.dada2 or amplicon.dada2.learn_errors is None.
    """
    def empty_block_text(dotted_name, key, lost_values):
        """The stop text for an empty block: its full name, its key, and examples of
        the template values it throws away."""
        return (
            f"[MetaFlux] {dotted_name} is empty in your run config: the {key}: line has no "
            "setting under it (its lines are commented out, or there are none). YAML reads "
            f"such a block as empty, and it then replaces the whole {key}: block of "
            f"config/config.yaml, so the template's values under it, such as {lost_values}, "
            f"are lost. Delete the {key}: line from your run config, or keep at least one "
            "setting under it."
        )

    # The dada2 block: present but empty stops; missing is created empty.
    if "dada2" in amp_cfg and amp_cfg["dada2"] is None:
        sys.exit(empty_block_text("amplicon.dada2", "dada2", "max_ee, trunc_q and nbases"))
    dada2_cfg = amp_cfg.setdefault("dada2", {})
    # The learn_errors block inside it: the same.
    if "learn_errors" in dada2_cfg and dada2_cfg["learn_errors"] is None:
        sys.exit(empty_block_text("amplicon.dada2.learn_errors", "learn_errors", "nbases"))
    return dada2_cfg.setdefault("learn_errors", {})


def _error_model_report_files(out):
    """The files rule error_model_report (60_dada2.smk) writes, as {key: path}.

    What it is for: one list of the report's files, used in four places so that they
    cannot drift apart: the rule's outputs (output: **ERROR_MODEL_REPORT), the targets
    of a run (_amplicon_targets() below), the input of rule check_error_model, which
    takes the report JSON to make sure the report exists before it runs, and the inputs
    of rule multiqc (90_report.smk), which takes the six files of the MultiQC section.
    The script, 60e_error_model_report.R, writes each file under its key.
    Input: the run's output folder (OUT); the paths are built from it alone, so the
    tests can call this function with any folder.
    Output: a dict of 22 Paths, all under out/stats/dada2/:
      - the tables: the goodness of fit of every error function (fit_tsv), the counted
        and fitted error rates (rates_tsv), the rounds of learning (rounds_tsv), and
        the report JSON (report_json), whose warnings check_error_model repeats;
      - the figures, each as PNG and PDF: the fit of the R1 and the R2 model
        (fit_png_r1 ...), the convergence of both (convergence_png), the quality values
        of the filtered reads (quality_png);
      - DADA2's own plots of the two models (plotErrors), under the names they had when
        dada_seqtab drew them (dada2_plot_r1 ...);
      - the MultiQC section, in its own folder stats/dada2/multiqc/, which rule multiqc
        scans: two tables (mqc_summary, mqc_fit_table) and copies of the four PNG
        figures (mqc_fit_r1 ...). MultiQC shows a file ending in _mqc.png as an image
        and names its section after the file, so these copies carry readable names of
        their own; workflow/multiqc_config.yaml refers to them by those names.
    """
    stats_dada2 = Path(out) / "stats" / "dada2"
    multiqc_dir = stats_dada2 / "multiqc"
    return {
        # Tables
        "fit_tsv":           stats_dada2 / "error_model_fit.tsv",
        "rates_tsv":         stats_dada2 / "error_model_rates.tsv",
        "rounds_tsv":        stats_dada2 / "error_model_rounds.tsv",
        "report_json":       stats_dada2 / "error_model_report.json",
        # Figures
        "fit_png_r1":        stats_dada2 / "error_model_fit_R1.png",
        "fit_pdf_r1":        stats_dada2 / "error_model_fit_R1.pdf",
        "fit_png_r2":        stats_dada2 / "error_model_fit_R2.png",
        "fit_pdf_r2":        stats_dada2 / "error_model_fit_R2.pdf",
        "convergence_png":   stats_dada2 / "error_model_convergence.png",
        "convergence_pdf":   stats_dada2 / "error_model_convergence.pdf",
        "quality_png":       stats_dada2 / "error_model_quality_values.png",
        "quality_pdf":       stats_dada2 / "error_model_quality_values.pdf",
        # DADA2's own plots
        "dada2_plot_r1":     stats_dada2 / "filtered_read_R1_error_plot.png",
        "dada2_plot_r1_pdf": stats_dada2 / "filtered_read_R1_error_plot.pdf",
        "dada2_plot_r2":     stats_dada2 / "filtered_read_R2_error_plot.png",
        "dada2_plot_r2_pdf": stats_dada2 / "filtered_read_R2_error_plot.pdf",
        # The MultiQC section
        "mqc_summary":       multiqc_dir / "error_model_summary_mqc.tsv",
        "mqc_fit_table":     multiqc_dir / "error_model_goodness_of_fit_mqc.tsv",
        "mqc_fit_r1":        multiqc_dir / "error_model_fit_R1_mqc.png",
        "mqc_fit_r2":        multiqc_dir / "error_model_fit_R2_mqc.png",
        "mqc_convergence":   multiqc_dir / "error_model_convergence_mqc.png",
        "mqc_quality":       multiqc_dir / "error_model_quality_values_mqc.png",
    }


def _primer_fields_set_by_user(amplicon_block):
    """The primer fields of amplicon.primers ("fwd", "rev") that name a primer file of
    the user's own, in that order; an empty list when there is none.

    Used by the primer note of shotgun runs (in the shotgun globals below): the note is
    for a config that names primer files while asking for shotgun mode, which may have
    been meant as an amplicon run. A field that is empty or null names nothing. A field
    that still holds a /path/to/ placeholder of the template (config/config.yaml, always
    loaded under the run config, has /path/to/fwd_primer.fasta and
    /path/to/rev_primer.fasta) was not set by the user either. Up to v2.6.1 those
    placeholders counted as set, so the note appeared on nearly every shotgun run.
    `amplicon_block` is config["amplicon"]; it may be missing (None) or hold no primers."""
    primers = (amplicon_block or {}).get("primers") or {}
    fields_set = []
    for key in ("fwd", "rev"):
        value = primers.get(key)
        if not value:
            continue  # empty or null: nothing set
        if str(value).startswith("/path/to/"):
            continue  # the template's placeholder, not a file of the user's own
        fields_set.append(key)
    return fields_set


# ────────────────────── Amplicon-only globals ──────────────────
# Runs only when mode: amplicon. Everything from here down to the matching `else:`
# (shotgun globals) is normally never even evaluated on a shotgun run — this whole
# block exists to turn a config plus a marker pack into the roughly twenty ALL_CAPS
# variables the amplicon rule files (rules/amplicon/*.smk) use directly: which marker
# is active, every resolved reference-database path, the taxonomy rank model, the
# region-extractor choice, and so on. The block is ordered roughly the way a run
# actually needs these facts: references first, then which marker was requested and
# its profile, then the probe (amplicon-length measurement) setup, then extraction and
# taxonomy. Several `sys.exit(...)` calls are mixed in along the way — each one is a
# config or marker-pack problem that would otherwise only surface as a confusing
# crash much later, once DADA2 or a taxonomy rule is already running.
if MODE == "amplicon":
    amp_cfg = config["amplicon"]

    # ── References (resolved paths + symbol table) ──
    # A path comes from the run config when given (so existing configs are
    # unchanged), otherwise from the owning marker pack's references.<symbol>.file
    # relative to references.refdb_root. Packs therefore carry every marker's DB
    # locations and URLs, and the config need only name a reference to RELOCATE it.
    REFDB_ROOT = Path(config["references"].get("refdb_root", "refdb"))

    _PACK_REF_FILES = {}
    PACK_REF_URLS = {}
    for _pack in MARKERS.values():
        for _sym, _spec in (_pack.get("references") or {}).items():
            if not isinstance(_spec, dict):
                continue
            if _spec.get("file"):
                _PACK_REF_FILES.setdefault(_sym, _spec["file"])
            if _spec.get("url"):
                PACK_REF_URLS.setdefault(_sym, _spec["url"])

    def _ref_path(symbol, *cfg_keys):
        """Resolve a reference path: explicit config entry first, else pack default."""
        node = config["references"]
        for k in cfg_keys:
            node = node.get(k) if isinstance(node, dict) else None
        if node:
            return Path(node).resolve()
        if symbol in _PACK_REF_FILES:
            return (REFDB_ROOT / _PACK_REF_FILES[symbol]).resolve()
        sys.exit(
            f"[MetaFlux] reference '{symbol}' has no path. Either set references."
            f"{'.'.join(cfg_keys)} in the config, or give the marker pack a "
            f"references.{symbol}.file entry."
        )

    SILVA_TRAIN          = _ref_path("silva_train",       "silva", "train")
    SILVA_SPECIES        = _ref_path("silva_species",     "silva", "species")
    SILVA_SINTAX         = _ref_path("silva_sintax",      "silva", "sintax")
    UNITE_FASTA          = _ref_path("unite_fasta",       "unite", "fasta")
    UNITE_SINTAX         = _ref_path("unite_sintax",      "unite", "sintax")
    UNITE_UCHIME_ITS1_FA = _ref_path("unite_uchime_ITS1", "unite", "uchime_its1")
    UNITE_UCHIME_ITS2_FA = _ref_path("unite_uchime_ITS2", "unite", "uchime_its2")
    PR2_DADA2            = _ref_path("pr2_dada2",         "pr2",   "dada2")
    PR2_UTAX             = _ref_path("pr2_utax",          "pr2",   "utax")
    PR2_SINTAX           = _ref_path("pr2_sintax",        "pr2",   "sintax")  # built, not downloaded
    SILVA_EUK            = _ref_path("silva_euk",         "silva_euk", "fasta")
    GYRB_DADA2           = _ref_path("gyrb_dada2",        "gyrb",  "dada2")
    RPOB_FROGS           = _ref_path("rpob_frogs",        "rpob",  "frogs")
    # COI. MIDORI2's own SINTAX file and its NCBI taxonomy snapshot are downloaded
    # (rules fetch_midori2_coi / fetch_midori2_taxonomy); the set of bacterial COI
    # homologues comes with its list of MIDORI2 records to remove (fetch_bacterial_cox1);
    # the file VSEARCH classifies against, midori2_coi_sintax, is built from the three
    # (prepare_midori2_coi_sintax), not downloaded. MIDORI2_TAXONOMY is the path of
    # nodes.dmp; names.dmp comes out of the same zip into the same folder.
    MIDORI2_COI_RAW      = _ref_path("midori2_coi_raw",    "midori2", "raw")
    MIDORI2_TAXONOMY     = _ref_path("midori2_taxonomy",   "midori2", "taxonomy")
    MIDORI2_NAMES        = MIDORI2_TAXONOMY.parent / "names.dmp"
    MIDORI2_COI_SINTAX   = _ref_path("midori2_coi_sintax", "midori2", "sintax")  # built, not downloaded
    BACTERIAL_COX1       = _ref_path("bacterial_cox1",           "bacterial_cox1", "fasta")
    BACTERIAL_COX1_FRAGMENTS = _ref_path("bacterial_cox1_fragments", "bacterial_cox1", "fragments")
    BACTERIAL_COX1_MIDORI2_LIST = _ref_path("bacterial_cox1_midori2_list", "bacterial_cox1", "midori2_list")

    # Marker profiles reference DBs by symbol; resolve symbol → Path here.
    REF_PATHS = {
        "silva_train":       SILVA_TRAIN,
        "silva_species":     SILVA_SPECIES,
        "silva_sintax":      SILVA_SINTAX,
        "unite_fasta":       UNITE_FASTA,
        "unite_sintax":      UNITE_SINTAX,
        "unite_uchime_ITS1": UNITE_UCHIME_ITS1_FA,
        "unite_uchime_ITS2": UNITE_UCHIME_ITS2_FA,
        "pr2_dada2":         PR2_DADA2,
        "pr2_utax":          PR2_UTAX,
        "pr2_sintax":        PR2_SINTAX,
        "silva_euk":         SILVA_EUK,
        "gyrb_dada2":        GYRB_DADA2,
        "rpob_frogs":        RPOB_FROGS,
        "midori2_coi_raw":   MIDORI2_COI_RAW,
        "midori2_taxonomy":  MIDORI2_TAXONOMY,
        "midori2_coi_sintax": MIDORI2_COI_SINTAX,
        "bacterial_cox1":    BACTERIAL_COX1,
        "bacterial_cox1_fragments":    BACTERIAL_COX1_FRAGMENTS,
        "bacterial_cox1_midori2_list": BACTERIAL_COX1_MIDORI2_LIST,
    }

    # ── SILVA training set (only for a release whose download needs preparing) ──
    # SILVA 144 lineages have seven ranks, Domain;Kingdom;Phylum;...;Genus, where
    # SILVA 138.2 had six (no kingdom). MetaFlux classifies on the ranks of the
    # chosen release, but SILVA 144's file is not used exactly as published: rule
    # convert_silva_train (10_refdb.smk) first writes every kingdom without SILVA's
    # "--other" suffix (and, with silva_other: strip, removes it from the other
    # ranks too). The pack signals this by declaring the raw download
    # (silva_train_raw); a release without it (138.2) uses its training set as
    # downloaded, with no training-set conversion, and SILVA_TRAIN_RAW stays None.
    SILVA_CONVERTS_TRAIN = "silva_train_raw" in _PACK_REF_FILES
    SILVA_TRAIN_RAW      = None
    if SILVA_CONVERTS_TRAIN:
        SILVA_TRAIN_RAW = _ref_path("silva_train_raw", "silva", "train_raw")
        REF_PATHS["silva_train_raw"] = SILVA_TRAIN_RAW
    SILVA_RELEASE = MARKERS.get("16S", {}).get("release")

    # SINTAX letters for the ranks of the SILVA training set, top-down, read by rule
    # convert_silva_sintax (10_refdb.smk) to write the 16S SINTAX file. They are the
    # 16S pack's letters for the chosen release without the species letter "s": the
    # SILVA toGenus files stop at genus (the Species slot is filled by addSpecies on
    # the rdp path and stays empty under sintax).
    #   SILVA 144   -> d, k, p, c, o, f, g
    #   SILVA 138.2 -> d, p, c, o, f, g
    # The 16S pack is read here, not PROFILE (the active marker, set further down),
    # because the rule exists in every amplicon run; only a 16S sintax run uses it.
    _silva_pack = MARKERS.get("16S", {})
    if "sintax_rank_letters" in _silva_pack:
        _silva_letters = _silva_pack["sintax_rank_letters"]
    else:
        _silva_letters = _silva_pack.get("rank_letters") or []
    SILVA_SINTAX_LETTERS = []
    for _letter in _silva_letters:
        if _letter != "s":
            SILVA_SINTAX_LETTERS.append(_letter)

    # references.silva.kingdom_map pointed at the phylum -> kingdom table MetaFlux
    # once wrote for SILVA 144. MetaFlux now classifies the kingdom like every other
    # rank and writes no such table, so the setting is no longer read. A warning, not
    # a stop: the run is unaffected, but the user should know the line does nothing.
    _silva_ref_cfg = config["references"].get("silva")
    if isinstance(_silva_ref_cfg, dict) and "kingdom_map" in _silva_ref_cfg:
        sys.stderr.write(
            "[MetaFlux] warning: references.silva.kingdom_map is no longer used and is "
            "ignored. MetaFlux classifies the SILVA 144 kingdom like every other rank "
            "and writes no phylum -> kingdom table; remove the line from your run "
            "config.\n"
        )

    # ── Primers (hard error if missing — mode=amplicon requires them) ──
    PRIMER_FWD = Path(amp_cfg["primers"]["fwd"]).resolve()
    PRIMER_REV = Path(amp_cfg["primers"]["rev"]).resolve()
    for _p in (PRIMER_FWD, PRIMER_REV):
        if not _p.exists():
            sys.exit(f"[MetaFlux] mode=amplicon requires primer FASTA but not found: {_p}")

    # Match amplicon.type to a marker pack case-INSENSITIVELY, then adopt the pack's
    # own name as canonical. 16S/ITS/18S are uppercase so this is a no-op for them;
    # mixed-case gene markers (gyrB, rpoB) keep their conventional casing rather than
    # being flattened to GYRB/RPOB in logs and cache filenames. A user may write
    # gyrb / GYRB / gyrB and all resolve to the shipped pack 'gyrB'.
    _marker_by_ci = {name.upper(): name for name in MARKERS}
    _req_type = amp_cfg["type"]
    # Not text (empty, a number such as 16, a list): no marker can match, same message.
    if not isinstance(_req_type, str) or _req_type.upper() not in _marker_by_ci:
        sys.exit(f"[MetaFlux] amplicon.type must be one of {sorted(MARKERS)} (got: {_req_type!r})")
    AMPLICON_TYPE = _marker_by_ci[_req_type.upper()]

    # its_region is read for every marker but only ITS uses it. Text is upper-cased; a
    # value that is not text is kept as it is: harmless for the other markers, and for
    # ITS it fails the check below, which shows it as given.
    _its_region_value = amp_cfg.get("its_region", "ITS2")
    if isinstance(_its_region_value, str):
        ITS_REGION = _its_region_value.upper()
    else:
        ITS_REGION = _its_region_value
    if AMPLICON_TYPE == "ITS" and ITS_REGION not in ("ITS1", "ITS2"):
        sys.exit(f"[MetaFlux] amplicon.its_region must be 'ITS1' or 'ITS2' (got: {ITS_REGION!r})")

    # The active marker's profile — the single source for every dispatch below.
    PROFILE = MARKERS[AMPLICON_TYPE]

    # Symbols the ACTIVE pack can fetch with a plain download. 10_refdb.smk turns
    # each into a generated fetch rule. Entries carrying an `archive` (UNITE .tgz /
    # .zip) need extraction and keep their bespoke rule there instead, as does
    # silva_sintax, which is derived from silva_train rather than downloaded.
    # "md5" is the checksum the pack lists for the file (empty string when it lists
    # none); the generated fetch rule checks the download against it.
    PACK_FETCHABLE = {
        _sym: {"path": REF_PATHS[_sym], "url": _spec["url"], "md5": str(_spec.get("md5") or "")}
        for _sym, _spec in (PROFILE.get("references") or {}).items()
        if isinstance(_spec, dict)
        and _spec.get("url")
        and not _spec.get("archive")
        and _sym in REF_PATHS
    }

    # Text is lower-cased; a value that is not text (empty, true/false) fails the check
    # with the message, shown as given.
    _orientation_value = amp_cfg["primers"].get("orientation", "fixed")
    if isinstance(_orientation_value, str):
        ORIENTATION = _orientation_value.lower()
    else:
        ORIENTATION = _orientation_value
    if ORIENTATION not in ("fixed", "mixed"):
        sys.exit(f"[MetaFlux] amplicon.primers.orientation must be 'fixed' or 'mixed' (got: {ORIENTATION!r})")

    # ── The extra last sequencing cycle (amplicon.cutadapt.trim_final_cycle) ──
    # Whether rule trim_primers removes the last base of every read before it looks for
    # the primers: "auto", "true" or "false", checked by _trim_final_cycle_setting (above
    # the amplicon block). The rule passes the word to its program
    # 30a_final_cycle.py, which decides per sample and read direction. A config without
    # the key gets auto, the template's value.
    _cutadapt_cfg = amp_cfg.get("cutadapt") or {}
    TRIM_FINAL_CYCLE = _trim_final_cycle_setting(_cutadapt_cfg.get("trim_final_cycle", "auto"))

    # Whether DADA2 cuts each read direction to a fixed length (truncLen), checked by
    # _read_direction_truncation (above the amplicon block). With auto, only an
    # untruncated direction loses its last cycle: only there does the last base reach
    # the ASVs whatever happens next (ITS; other markers with a manual cut of 0). Where
    # truncLen is set, the cut decides: below the read length it removes the last base
    # anyway, and at the read-length limit the removal changes the reads pick_trunclen
    # measures, so the cut itself can move (on the 18S test set the R1 cut moved from
    # 271 to 274 and the run kept 1.2 % fewer reads, with the same merging rate).
    # Output: "truncated" or "untruncated" for R1 and R2; rule trim_primers passes each
    # to its program 30a_final_cycle.py as a param, so a change re-runs primer trimming.
    _trunc_cfg = amp_cfg.get("trunc_len") or {}
    FINAL_CYCLE_TRUNCATION = {
        "R1": _read_direction_truncation(AMPLICON_TYPE, _trunc_cfg, "r1"),
        "R2": _read_direction_truncation(AMPLICON_TYPE, _trunc_cfg, "r2"),
    }

    # ── PhiX decontamination toggle (symmetric with shotgun) ──
    # When False, bowtie2 PhiX removal is skipped and Cutadapt reads the raw
    # FASTQs directly. The 'nophix' falco stage / counts / read-tracking column
    # exist only when this is True.
    REMOVE_PHIX  = bool(amp_cfg.get("decontamination", {}).get("remove_phix", True))
    # The stages at which rule falco (20_qc.smk) profiles every sample's reads, in
    # pipeline order: raw (the input files), nophix (after PhiX removal, only when it
    # runs), stripped (after primer trimming; pick_trunclen reads these reports) and
    # filtered (after DADA2's filterAndTrim: the reads the error models are learned
    # from, shown in the MultiQC report). _amplicon_targets() below asks for one Falco
    # folder per sample, read direction and stage, and rule multiqc (90_report.smk)
    # takes the report of each.
    FALCO_STAGES = ["raw", "nophix", "stripped", "filtered"] if REMOVE_PHIX else ["raw", "stripped", "filtered"]

    # ── DADA2 error model (amplicon.dada2.learn_errors) ──
    # The settings of rules choose_error_model, learn_errors, error_model_report and
    # check_error_model (60_dada2.smk), checked once here by the functions above the
    # amplicon block, so that a wrong value stops the run before any job instead of
    # failing hours later inside DADA2.
    # _learn_errors_block (above): a run config without these blocks keeps the template's
    # values (the template is loaded first), a config without them at all gets the
    # defaults written here, and a block left empty in the run config (all its lines
    # commented out, which YAML reads as null and which replaces the template's block)
    # stops the run with a message that names it.
    _learn_cfg = _learn_errors_block(amp_cfg)
    LEARN_ERRORS_MAX_CONSIST     = _max_consist_setting(_learn_cfg.get("max_consist", 200))
    LEARN_ERRORS_MAX_FLAT_ROUNDS = _max_flat_rounds_setting(_learn_cfg.get("max_flat_rounds", 20))
    ERROR_MODEL_SETTING          = _error_model_setting(_learn_cfg.get("error_model", "auto"))
    ACCEPT_UNCONVERGED           = _accept_unconverged_setting(_learn_cfg.get("accept_unconverged", []))
    # The user's own error function (experimental): None, or a dict with its file (an
    # absolute path), the file as written in the config, and its name
    # (_custom_error_function_setting above). Rule learn_errors takes the file as an
    # input and learns with the function only under error_model: custom; rule
    # error_model_report takes it whenever it is set, and draws the function in the
    # report. Under the same two conditions each of the two rules runs in the conda
    # environment dada2_custom.yaml (the DADA2 environment plus the R packages mgcv and
    # scam) instead of dada2.yaml (60_dada2.smk).
    CUSTOM_ERROR_FUNCTION        = _custom_error_function_setting(
        _learn_cfg.get("custom_error_function"), ERROR_MODEL_SETTING)
    # The accepted codes go back into the config, normalised (sorted, R1/R2 in
    # capitals, md5 characters in lower case). This is the one setting a job reads from
    # the config instead of from its params: rule check_error_model reads it inside its
    # job, from snakemake.config. The reason: Snakemake runs a step again when one of
    # its params changes. As a param, removing a code after an accepted run (or adding
    # one for another folder) would make the check run again, and with the code gone it
    # would stop the run again; read from the config, changing the list makes nothing
    # run again. `config` here is the same dict Snakemake hands every script job, so
    # what the check reads is this normalised list, never the raw text of the run config.
    _learn_cfg["accept_unconverged"] = ACCEPT_UNCONVERGED
    # Notes, not stops: a max_consist of 999 copied from an old template, and a
    # flat-rounds N that can never act.
    for _note in (_max_consist_note(LEARN_ERRORS_MAX_CONSIST),
                  _max_flat_rounds_note(LEARN_ERRORS_MAX_FLAT_ROUNDS, LEARN_ERRORS_MAX_CONSIST)):
        if _note:
            sys.stderr.write(f"{_note}\n")
    # The files of rule error_model_report, as {key: path} (_error_model_report_files
    # above): its outputs, part of the run's targets, the report JSON as the input that
    # makes check_error_model wait for the report, and the six files of the MultiQC
    # section as inputs of rule multiqc (90_report.smk).
    ERROR_MODEL_REPORT = _error_model_report_files(OUT)

    # ── Amplicon-probe cache ──
    # Cache key = sha256(fwd_primer + "|" + rev_primer)[:12]. Changing primers
    # invalidates the cache automatically; same primers across runs hit the same key.
    def _primer_pair_hash(fwd: Path, rev: Path) -> str:
        h = hashlib.sha256()
        h.update(fwd.read_bytes())
        h.update(b"|")
        h.update(rev.read_bytes())
        return h.hexdigest()[:12]

    PRIMER_HASH = _primer_pair_hash(PRIMER_FWD, PRIMER_REV)

    # ── Amplicon-probe wiring (from the marker profile) ──
    #   pcr mode    (16S, 18S, rpoB, COI) → in-silico PCR of the primers against a
    #               full-length reference (SILVA / SILVA-Euk / FROGS / MIDORI2).
    #   direct mode (ITS, gyrB)      → lengths read straight from a reference that
    #               is already amplicon-length (UNITE UCHIME / DD7RZ8).
    PROBE_MODE        = PROFILE["probe_mode"]
    if PROBE_MODE not in ("pcr", "direct"):
        sys.exit(
            f"[MetaFlux] marker pack {AMPLICON_TYPE!r} has an invalid probe_mode "
            f"{PROBE_MODE!r} — must be 'pcr' or 'direct'."
        )
    PROBE_REF_FASTA   = REF_PATHS[PROFILE["probe_ref"].format(region=ITS_REGION)]
    PROBE_REF_TAG     = PROFILE["probe_ref_tag"].format(region=ITS_REGION)
    # Reference lineages the probe leaves out of its length statistics (16S:
    # Chloroplast, Mitochondria, Eukaryota — see 40a_amplicon_probe.py). The list
    # changes the result, so it is written into the cache file name as well: a
    # probe computed with a different list (or none, as before v2.5.0) is never
    # picked up by mistake. Markers without the field keep their old cache names.
    PROBE_EXCLUDE_TAXA = list(PROFILE.get("probe_exclude_taxa") or [])
    if PROBE_EXCLUDE_TAXA:
        PROBE_REF_TAG += "_excl-" + "-".join(sorted(t.lower() for t in PROBE_EXCLUDE_TAXA))
    # In-silico products that still hold a second full-length forward-primer site are
    # left out of the length statistics when the pack sets probe_exclude_second_site:
    # true (16S and rpoB; why, and with what numbers, in 40a_amplicon_probe.py, pass 3).
    # It changes the result, so it goes into the cache file name as well, like the
    # lineage list above; packs without the field keep their cache names and their
    # results. (The 16S pack has set it since v2.7.0, so a 16S probe cached by an
    # earlier version, without "_excl-second-site" in its name, is never reused.)
    # Stops the run when the value is not true/false, or when it is set on a
    # direct-mode marker, whose probe searches for no primer at all.
    PROBE_EXCLUDE_SECOND_SITE = PROFILE.get("probe_exclude_second_site", False)
    if not isinstance(PROBE_EXCLUDE_SECOND_SITE, bool):
        sys.exit(
            f"[MetaFlux] marker pack {AMPLICON_TYPE!r}: probe_exclude_second_site must "
            f"be true or false (got {PROBE_EXCLUDE_SECOND_SITE!r})."
        )
    if PROBE_EXCLUDE_SECOND_SITE and PROBE_MODE != "pcr":
        sys.exit(
            f"[MetaFlux] marker pack {AMPLICON_TYPE!r}: probe_exclude_second_site: true "
            f"needs probe_mode: pcr (this pack has {PROBE_MODE!r}, whose probe searches "
            f"for no primer site). Remove the field or set it to false."
        )
    if PROBE_EXCLUDE_SECOND_SITE:
        PROBE_REF_TAG += "_excl-second-site"
    # Every marker except ITS can reach resolve_expected_length() in pick_trunclen.py
    # (ITS returns early and never resolves a stat) — so gate this validation on
    # amp_type, not probe_mode. A direct-mode marker like gyrB still needs a valid
    # probe_length_stat entry if it is ever run with expected_length: auto, even
    # though its own probe never runs an in-silico PCR.
    _stat_key = PROFILE["probe_stat_key"]
    _stat_cfg = config["amplicon"].get("probe_length_stat", {}) or {}
    if AMPLICON_TYPE != "ITS" and _stat_key not in _stat_cfg:
        sys.exit(
            f"[MetaFlux] amplicon.probe_length_stat is missing the '{_stat_key}' key that "
            f"marker {AMPLICON_TYPE} needs. Add it, e.g.\n"
            f"    probe_length_stat:\n"
            f"      {_stat_key}: p95"
        )
    PROBE_LENGTH_STAT = _stat_cfg.get(_stat_key)
    # The key itself (16S, 18S, rpoB, COI; gyrB reads 16S), handed to pick_trunclen
    # (50_trunclen.smk) only so that its stop text can name the exact setting to change,
    # amplicon.probe_length_stat.<key>, which a gyrB user could not guess.
    PROBE_STAT_KEY = _stat_key

    PROBE_JSON         = PROBE_CACHE_DIR / f"probe_{AMPLICON_TYPE}_{PROBE_REF_TAG}_{PRIMER_HASH}.json"
    PROBE_AMPLICONS_FA = PROBE_CACHE_DIR / f"probe_{AMPLICON_TYPE}_{PROBE_REF_TAG}_{PRIMER_HASH}.amplicons.fa.gz"

    def _wants_probe(cfg) -> bool:
        v = cfg.get("expected_length")
        return isinstance(v, str) and v.strip().lower() == "auto"

    WANTS_PROBE = _wants_probe(amp_cfg)

    # ITS's length_filter never resolves expected_length through pick_trunclen.py
    # (its ITS branch always writes expected_length: null to trunclen.json, since
    # truncLen is fixed to c(0,0) for ITS regardless of amplicon length — see
    # 50a_pick_trunclen.py). dada_length_filter's mode=auto has two ways to size its
    # window: the probe JSON (only produced when WANTS_PROBE, i.e. expected_length:
    # 'auto'), or a fallback that reads expected_length out of trunclen.json. For ITS
    # with a manual expected_length, WANTS_PROBE is False (no probe JSON) and the
    # fallback hits that permanent null, crashing on int(None) — AFTER the full DADA2
    # run. Catch the combination here instead, before anything expensive runs.
    if AMPLICON_TYPE == "ITS" and amp_cfg["length_filter"]["mode"] == "auto" and not WANTS_PROBE:
        sys.exit(
            "[MetaFlux] ITS with amplicon.length_filter.mode: auto needs "
            "amplicon.expected_length: 'auto' too, so a probe-based length window can be "
            "built — a manual (non-'auto') expected_length gives the ITS length filter "
            "nothing to size its window from. Either set expected_length: 'auto', or set "
            "length_filter.mode: manual with an explicit length_filter.range."
        )

    # ── Extraction / taxonomy globals (from the marker profile) ──
    EXTRACTION_ENABLED  = amp_cfg["extraction"].get("enabled", True)
    MARKER_EXTRACTOR    = PROFILE["extractor"]           # metaxa2 | itsx | none
    if MARKER_EXTRACTOR not in ("metaxa2", "itsx", "none"):
        sys.exit(
            f"[MetaFlux] marker pack {AMPLICON_TYPE!r} has an invalid extractor "
            f"{MARKER_EXTRACTOR!r} — must be 'metaxa2', 'itsx', or 'none'."
        )

    # A marker whose profile has no region extractor (18S, gyrB, rpoB, COI) defines no
    # target_extract rule in 70_extract.smk. Leaving extraction.enabled true would
    # make the DAG ask for seqs_extracted.fasta, which nothing produces — a
    # confusing missing-input error. Force it off and say so instead.
    if MARKER_EXTRACTOR == "none" and EXTRACTION_ENABLED:
        sys.stderr.write(
            f"[MetaFlux] warning: marker {AMPLICON_TYPE} has no target-region extractor; "
            "ignoring amplicon.extraction.enabled: true (no extraction step will run)\n"
        )
        EXTRACTION_ENABLED = False

    # RDP path (method: rdp). A marker classified by SINTAX only (COI: DADA2's
    # assignTaxonomy would need about 225 GB of memory for MIDORI2 at species level)
    # leaves taxonomy_refdb null, and this stays None; the method guard below
    # refuses method: rdp for such a marker, as it refuses sintax for gyrB and rpoB.
    _rdp_sym            = PROFILE["taxonomy_refdb"]
    TAXONOMY_REFDB      = REF_PATHS[_rdp_sym] if _rdp_sym else None
    TAXONOMY_SPECIES_DB = (
        [str(REF_PATHS[PROFILE["taxonomy_species_db"]])]
        if PROFILE["taxonomy_species_db"] else []
    )

    # SINTAX path (method: sintax). Some markers have no SINTAX build at all
    # (gyrB's DD7RZ8, rpoB's FROGS release ship a DADA2/rdp trainset only), so the
    # pack leaves taxonomy_sintax_db null and this stays None; the method guard
    # below refuses method: sintax for such a marker rather than failing obscurely.
    _sintax_sym         = PROFILE["taxonomy_sintax_db"]
    TAXONOMY_SINTAX_DB  = REF_PATHS[_sintax_sym] if _sintax_sym else None

    # ── Taxonomy rank model (from the marker profile) ──
    # Drives the taxonomy-string builder in both 80a (rdp) and 80c (sintax),
    # replacing the previously hardcoded 7-rank tuples. The ranks are those of the
    # marker's reference: 16S has eight slots on SILVA 144 (Domain, Kingdom, Phylum
    # ... Species) and seven on SILVA 138.2 (no kingdom), declared per release in
    # 16S.yaml; ITS, gyrB and rpoB have seven; 18S/PR2 has nine under rdp and eight
    # under sintax.
    #
    # Guard first: a pack with releases (16S) gets its rank model only from the
    # chosen release block, merged in by _select_pack_releases above. A pack that
    # declares tax_levels, rank_letters or rank_prefixes nowhere, neither at its top
    # level nor in that block (an incomplete pack of one's own in config/markers/,
    # for example), would otherwise stop on the first line below with a bare Python
    # KeyError. Stop here with a sentence that names the pack and the missing fields.
    _missing_rank_fields = []
    for _field in ("tax_levels", "rank_letters", "rank_prefixes"):
        if not PROFILE.get(_field):
            _missing_rank_fields.append(_field)
    if _missing_rank_fields:
        if PROFILE.get("release"):
            _where = f"at its top level or in its release block {PROFILE['release']!r}"
        else:
            _where = "at its top level"
        sys.exit(
            f"[MetaFlux] marker pack {AMPLICON_TYPE!r} has no complete rank model: "
            f"{', '.join(_missing_rank_fields)} not declared {_where}. A pack in "
            f"config/markers/ replaces the shipped one completely; compare it with "
            f"workflow/markers/{AMPLICON_TYPE}.yaml."
        )

    # rdp path rank model
    TAX_LEVELS    = PROFILE["tax_levels"]
    RANK_LETTERS  = PROFILE["rank_letters"]
    RANK_PREFIXES = PROFILE["rank_prefixes"]
    PREFIX_STYLE  = PROFILE["prefix_style"]

    # sintax path rank model — identical to the rdp one unless the marker declares
    # otherwise (18S does: PR2's UTAX file has 8 ranks to the DADA2 file's 9).
    SINTAX_TAX_LEVELS    = PROFILE.get("sintax_tax_levels",    TAX_LEVELS)
    SINTAX_RANK_LETTERS  = PROFILE.get("sintax_rank_letters",  RANK_LETTERS)
    SINTAX_RANK_PREFIXES = PROFILE.get("sintax_rank_prefixes", RANK_PREFIXES)

    # These three (and the sintax_* triad) are positionally matched, hand-maintained
    # lists in the marker pack — nothing else in the pipeline checks they line up.
    # A miscounted pack silently corrupts taxonomy strings instead of erroring: R's
    # out-of-range vector indexing returns NA (80a renders "NAvalue"), and Python's
    # zip() silently truncates to the shortest list (80c drops trailing ranks) —
    # neither crashes. Catch the malformed pack here instead, at parse time.
    if not (len(TAX_LEVELS) == len(RANK_LETTERS) == len(RANK_PREFIXES)):
        sys.exit(
            f"[MetaFlux] marker pack {AMPLICON_TYPE!r} has mismatched rank-model list "
            f"lengths: tax_levels={len(TAX_LEVELS)}, rank_letters={len(RANK_LETTERS)}, "
            f"rank_prefixes={len(RANK_PREFIXES)} — all three must be the same length."
        )
    if not (len(SINTAX_TAX_LEVELS) == len(SINTAX_RANK_LETTERS) == len(SINTAX_RANK_PREFIXES)):
        sys.exit(
            f"[MetaFlux] marker pack {AMPLICON_TYPE!r} has mismatched sintax rank-model "
            f"list lengths: sintax_tax_levels={len(SINTAX_TAX_LEVELS)}, "
            f"sintax_rank_letters={len(SINTAX_RANK_LETTERS)}, "
            f"sintax_rank_prefixes={len(SINTAX_RANK_PREFIXES)} — all three must be the same length."
        )

    # ── Contaminant keep/discard (config-only; no per-marker code default) ──
    # Lists of rank-prefixed tokens (e.g. d__Bacteria, o__Chloroplast) matched
    # against whole taxonomy-string segments. Empty/null list → that direction
    # is a no-op. The recommended per-marker values ship in the config template.
    # The tokens are checked against this run's rank model further down, once the
    # method and REFERENCE_VALUES are known ("Start-up check of the keep/discard
    # tokens").
    _filter_cfg      = amp_cfg["taxonomy"]["filter"]
    # Fail loud on the pre-step-3 schema instead of silently ignoring it: the old
    # include_pattern/exclude_pattern regex keys used to carry per-type defaults;
    # a reused config that still has them (and no keep/discard) would otherwise run
    # with the filter silently disabled.
    if "include_pattern" in _filter_cfg or "exclude_pattern" in _filter_cfg:
        sys.exit(
            "[MetaFlux] amplicon.taxonomy.filter uses the retired include_pattern/"
            "exclude_pattern regex schema. Replace them with keep/discard token lists, e.g.\n"
            "    keep:    [d__Bacteria, d__Archaea]\n"
            "    discard: [o__Chloroplast, f__Mitochondria]   # 16S\n"
            "  or keep: [k__Fungi]   discard: []              # ITS"
        )
    FILTER_ENABLED   = bool(_filter_cfg.get("enabled", True))
    FILTER_KEEP      = _as_taxon_list(_filter_cfg.get("keep"))
    FILTER_DISCARD   = _as_taxon_list(_filter_cfg.get("discard"))

    # Best-hit check of the discard filter: an ASV is also removed when its
    # classifier best hit carries a discard token at the token's rank with at least
    # this much support (percent, 0-100; rdp bootstrap, or SINTAX confidence x 100),
    # even if that rank is below min_boot / sintax_cutoff and so missing from the
    # reported taxonomy. It exists for organelle 16S (see 80a/80c). null or false
    # switches it off, which gives the filter of MetaFlux v2.4.0 and earlier.
    #
    # YAML reads a bare off / no / false as the boolean False, so those switch it off
    # too. A bare on / yes / true arrives as True, and Python counts True as the
    # number 1 (float(True) is 1.0), so without the check below the run would quietly
    # use a 1 % threshold. The value has to be a number, so True is refused.
    _dms = _filter_cfg.get("discard_min_support", 50)
    if _dms is True:
        sys.exit(
            "[MetaFlux] amplicon.taxonomy.filter.discard_min_support must be a number "
            "from 0 to 100, or null (also a bare false / off / no) to switch the "
            "best-hit check off (got: True; YAML reads on / yes / true as True, so "
            "write the number, e.g. 50)"
        )
    if _dms is None or _dms is False:
        FILTER_DISCARD_MIN_SUPPORT = None
    else:
        try:
            FILTER_DISCARD_MIN_SUPPORT = float(_dms)
        except (TypeError, ValueError):
            FILTER_DISCARD_MIN_SUPPORT = -1.0
        if not 0 <= FILTER_DISCARD_MIN_SUPPORT <= 100:
            sys.exit(
                f"[MetaFlux] amplicon.taxonomy.filter.discard_min_support must be a number "
                f"from 0 to 100, or null (also a bare false / off / no) to switch the "
                f"best-hit check off (got: {_dms!r})"
            )

    # ── Organelle filter (16S: Metaxa2's own origin call) ──
    # Metaxa2 (rule target_extract, 70_extract.smk) sorts every ASV it extracts into
    # one origin: bacteria, archaea, eukaryota, chloroplast, mitochondria or uncertain.
    # With organelles: metaxa2 (the default) the taxonomy filter also removes every ASV
    # Metaxa2 called mitochondria or chloroplast, after keep/discard and the best-hit
    # check. It catches plant mitochondria that no token can reach, because the
    # classifier's best hit for them is a bacterium: on the 16S test set, 8 ASVs whose
    # nearest SILVA reference is a mitochondrion (97-99 % identity) are classified as
    # bacteria, mostly Enterobacterales (best hit Pantoea / Erwiniaceae), with SINTAX on
    # SILVA 138.2 and with rdp on either release, and Metaxa2 calls all 8 mitochondrial.
    # Only the organelle call is used. Metaxa2's other calls (eukaryota, uncertain, the
    # domains) remove nothing; the keep tokens still decide domains.
    #
    # The filter can only act when Metaxa2 actually ran: the marker's extractor is
    # metaxa2 (only 16S) and extraction is enabled. config/config.yaml sets the key for
    # every run, because it is the base layer under every --configfile, so for the other
    # markers, or with extraction off, the setting is simply inactive. That gets one
    # info line below, never an error.
    #
    # YAML reads a bare `off` (also no / false) as the boolean False, so False means
    # off here, and so does null, as for discard_min_support. A missing key means the
    # default, metaxa2. `on` / `yes` / `true` arrive as True and are refused: the value
    # names where the organelle call comes from, and today that can only be metaxa2.
    _organelles_cfg = _filter_cfg.get("organelles", "metaxa2")
    if _organelles_cfg is None or _organelles_cfg is False:
        ORGANELLE_SOURCE = "off"
    else:
        ORGANELLE_SOURCE = str(_organelles_cfg).strip().lower()
    if ORGANELLE_SOURCE not in ("metaxa2", "off"):
        # A bare on / yes / true reaches us as True; say so, or "(got: True)" puzzles.
        _yaml_hint = ""
        if _organelles_cfg is True:
            _yaml_hint = " — YAML reads on / yes / true as True; write metaxa2"
        sys.exit(
            f"[MetaFlux] amplicon.taxonomy.filter.organelles must be 'metaxa2' (remove the "
            f"ASVs Metaxa2 calls mitochondria or chloroplast) or 'off' "
            f"(got: {_organelles_cfg!r}{_yaml_hint})"
        )

    # Metaxa2 runs in this run, and so writes its per-ASV origin table
    # (05.dada2/metaxa2_origin.tsv), only for a metaxa2 marker with extraction on.
    # Whenever it does, rule assign_taxonomy reads the table, also with organelles: off,
    # so that the metaxa2_origin column of 06.taxonomy/asv_table_unfiltered.txt is filled
    # in either case. For every other marker the rule's inputs stay as they were.
    METAXA2_RUNS = MARKER_EXTRACTOR == "metaxa2" and EXTRACTION_ENABLED
    METAXA2_ORIGIN_TSV = OUT / "05.dada2" / "metaxa2_origin.tsv"

    # Whether ASVs are actually removed on Metaxa2's organelle call. filter.enabled is
    # the master switch of the whole taxonomy filter, so false switches this off too.
    ORGANELLE_FILTER = ORGANELLE_SOURCE == "metaxa2" and METAXA2_RUNS and FILTER_ENABLED

    # One line on every amplicon run, saying what the organelle filter does and why.
    if ORGANELLE_FILTER:
        _organelle_note = ("on — ASVs that Metaxa2 calls mitochondria or chloroplast "
                           "are removed")
    elif ORGANELLE_SOURCE == "off":
        _organelle_note = "off (amplicon.taxonomy.filter.organelles: off)"
    elif MARKER_EXTRACTOR != "metaxa2":
        _organelle_note = (f"inactive — marker {AMPLICON_TYPE} does not run Metaxa2, "
                           "so there is no organelle call to use")
    elif not EXTRACTION_ENABLED:
        _organelle_note = ("inactive — amplicon.extraction.enabled is false, so Metaxa2 "
                           "does not run")
    else:
        _organelle_note = "inactive — amplicon.taxonomy.filter.enabled is false"
    sys.stderr.write(f"[MetaFlux] organelle filter: {_organelle_note}\n")

    # ── COI screens (COI only) ──
    # Rule coi_screens (80_taxonomy.smk, script 80d_coi_screens.py) measures, for
    # every ASV, its reading frame and length (pseudogenes, NUMTs) and its identity
    # to bacterial COI homologues (B) and to the cleaned MIDORI2 (E). The taxonomy
    # step (80c) then removes the ASVs that fail the frame check (removed_frame) and
    # moves those with B > E to 06.taxonomy/bacterial_cox1_asvs.tsv
    # (moved_bacterial_cox1), before keep/discard, so a bacterial ASV that
    # SINTAX called an animal is never counted as one. The rule runs on every COI
    # run, also with both screens off: it then only measures, and the table still
    # says what each screen would have done. The two switches are independent of
    # amplicon.taxonomy.filter.enabled, which concerns the token lists.
    COI_SCREENS = AMPLICON_TYPE == "COI"
    _coi_cfg = amp_cfg.get("coi") or {}
    COI_FRAME_CHECK = bool(_coi_cfg.get("frame_check", True))
    COI_OFFTARGET_GUARD = bool(_coi_cfg.get("offtarget_guard", True))
    # _coi_length_tolerance() (above, before the amplicon block) checks the value
    # and stops the run on anything but a whole number of codons.
    COI_LENGTH_TOLERANCE = _coi_length_tolerance(_coi_cfg.get("length_tolerance", 9))
    COI_SCREENS_TSV      = OUT / "06.taxonomy" / "coi_screens.tsv"
    BACTERIAL_COX1_ASVS  = OUT / "06.taxonomy" / "bacterial_cox1_asvs.tsv"
    COI_ASV_FLAGS        = OUT / "06.taxonomy" / "coi_asv_flags.tsv"
    if COI_SCREENS:
        sys.stderr.write(
            f"[MetaFlux] COI screens: frame check {'on' if COI_FRAME_CHECK else 'off (measured only)'}, "
            f"off-target guard {'on' if COI_OFFTARGET_GUARD else 'off (measured only)'}\n"
        )

    # Taxonomy method — validated at parse time
    # Text is lower-cased; a value that is not text (empty, a number) fails the check
    # with the message, shown as given.
    _method_value = amp_cfg["taxonomy"].get("method", "rdp")
    if isinstance(_method_value, str):
        TAXONOMY_METHOD = _method_value.lower()
    else:
        TAXONOMY_METHOD = _method_value
    if TAXONOMY_METHOD not in ("rdp", "sintax"):
        sys.exit(
            f"[MetaFlux] amplicon.taxonomy.method must be 'rdp' or 'sintax' "
            f"(got: {_method_value!r})"
        )
    # A marker with no SINTAX reference (gyrB, rpoB) can only be classified by rdp.
    # Catch method: sintax here with a clear message instead of a None-path crash
    # deeper in the sintax rule.
    if TAXONOMY_METHOD == "sintax" and TAXONOMY_SINTAX_DB is None:
        sys.exit(
            f"[MetaFlux] marker {AMPLICON_TYPE} has no SINTAX reference database, so "
            f"amplicon.taxonomy.method: sintax is not available for it. Use method: rdp."
        )
    # The mirror case: a marker classified by SINTAX only (COI) has no rdp training
    # set, so method: rdp would reach the rdp rule with no reference to give it.
    if TAXONOMY_METHOD == "rdp" and TAXONOMY_REFDB is None:
        sys.exit(
            f"[MetaFlux] marker {AMPLICON_TYPE} has no rdp training set, so "
            f"amplicon.taxonomy.method: rdp is not available for it. Use method: sintax."
        )

    # ── SINTAX letters: VSEARCH's fixed rank order ──
    # VSEARCH does not read a SINTAX letter as the name of a rank. It reads the
    # letters as one fixed top-down order, d, k, p, c, o, f, g, s, t (domain, kingdom,
    # phylum, class, order, family, genus, species, strain), and counts the
    # confidence of a rank only over the bootstrap rounds that agreed on every rank
    # above it. So a pack must give its ranks letters in that order, top rank first;
    # a letter may be skipped (16S on SILVA 138.2 goes d, p, c, ... with no kingdom).
    # Otherwise VSEARCH takes a lower rank for a higher one, and a rank loses its call
    # whenever a rank the pack lists BELOW it is uncertain. That is how PR2's own
    # letters (domain under k:, supergroup under d:) hid the 18S domain, and why rule
    # convert_pr2_sintax (10_refdb.smk) exists.
    # The reference check (rule check_taxonomy_reference) compares the letters of
    # each header of the SINTAX file with the PACK's letter order. That catches a
    # wrong file, but not a pack whose order is wrong itself: an 18S pack copied into
    # config/markers/ before v2.5.0 pairs PR2's own letters (k, d, p, ...) with PR2's
    # own UTAX file, the two agree, and the check passes. So the pack's letters are
    # checked here, when the run starts, against VSEARCH's order.
    # Under method sintax only: the rdp path never reads the letters, and gyrB's
    # letters (g, p, c, ..., written for an rdp-only marker) are not in this order.
    #   in : SINTAX_RANK_LETTERS and SINTAX_TAX_LEVELS (the active pack's sintax rank
    #        model, above), MARKER_PACK_FILES (the file each pack was read from)
    #   out: nothing when the letters are in order; otherwise one sys.exit that names
    #        the pack file, its ranks and letters, and how to fix it
    _VSEARCH_LETTER_ORDER = ["d", "k", "p", "c", "o", "f", "g", "s", "t"]
    if TAXONOMY_METHOD == "sintax":
        _letters_in_order = True
        _previous_position = -1
        for _sintax_letter in SINTAX_RANK_LETTERS:
            # A letter VSEARCH does not know has no place in its order at all.
            if _sintax_letter not in _VSEARCH_LETTER_ORDER:
                _letters_in_order = False
                break
            # Each letter must come later in VSEARCH's order than the one before it.
            _position = _VSEARCH_LETTER_ORDER.index(_sintax_letter)
            if _position <= _previous_position:
                _letters_in_order = False
                break
            _previous_position = _position

        if not _letters_in_order:
            _pack_file = MARKER_PACK_FILES[AMPLICON_TYPE]
            # The pack key the letters came from: the sintax override when the pack
            # declares one, else the shared rank_letters (see the rank model above).
            if "sintax_rank_letters" in PROFILE:
                _letters_key = "sintax_rank_letters"
            else:
                _letters_key = "rank_letters"
            # An old copy of a shipped pack is best replaced; a pack of one's own (or
            # an edited shipped pack) has to be corrected by hand.
            _shipped_pack = MARKERS_SHIPPED_DIR / f"{AMPLICON_TYPE}.yaml"
            if _pack_file.parent == MARKERS_USER_DIR and _shipped_pack.is_file():
                _fix_hint = (f"A pack in config/markers/ replaces the shipped one "
                             f"completely, so copy workflow/markers/{AMPLICON_TYPE}.yaml "
                             f"again and re-apply your change.")
            else:
                _fix_hint = (f"Give the ranks their letters in that order in "
                             f"{_letters_key}; the SINTAX reference file must use the "
                             f"same letters.")
            sys.exit(
                f"[MetaFlux] marker pack {AMPLICON_TYPE!r} ({_pack_file}) gives its "
                f"SINTAX ranks ({', '.join(SINTAX_TAX_LEVELS)}) the letters "
                f"{','.join(SINTAX_RANK_LETTERS)} ({_letters_key}). VSEARCH reads "
                f"SINTAX letters as the fixed top-down order "
                f"{','.join(_VSEARCH_LETTER_ORDER)}, so the ranks must take their letters "
                f"in that order, top rank first (a letter may be skipped); otherwise "
                f"VSEARCH drops a rank whenever a rank listed below it is uncertain. "
                f"{_fix_hint}"
            )

    # ── What the taxonomy reference must hold (reference_values) ──
    # The active pack's rules for the names in its reference, per rank name (see
    # "reference_values" in the Marker registry above). Rule check_taxonomy_reference
    # (10_refdb.smk) tests every header of the reference against them before any
    # classification. They are checked here first, when the run starts, because a
    # mistake in them would not stop anything later: a rule on a misspelt rank
    # ("Domian") would test no rank, and a misspelt kind ("oneof") or an empty list
    # (one_of: []) would let every name pass, so the reference check would pass
    # without checking what it should.
    # A pack has two rank models, one per taxonomy method: tax_levels for the rdp
    # path, which reads the DADA2 file, and sintax_tax_levels for the sintax path,
    # which reads the SINTAX file. They are the same list for every marker but 18S,
    # where PR2's DADA2 file has Division and Subdivision and its SINTAX file one
    # joined rank, Division_Subdivision. A rule applies only where its rank exists:
    # every rule is checked here for mistakes, whichever method runs, but the check
    # gets only the rules for the ranks of the active method's model, the model it
    # reads the file with. So an 18S rule for Division is tested under method rdp,
    # and left out under method sintax, with one line saying so. A rank that is in
    # neither model is a mistake and stops the run.
    # So is a rule for the rank that addSpecies fills (16S: Species). addSpecies takes
    # the species from a file of its own, after the classification, so the training
    # set and the SINTAX file built from it stop one rank above, under either method.
    # The check reads only those two files, so such a rule would see no name at all
    # and pass without testing anything.
    #   in : PROFILE["reference_values"] (_check_pack_formats above made sure the
    #        pack declares it; {} or an empty entry means no name rules), the two
    #        rank models (TAX_LEVELS, SINTAX_TAX_LEVELS above) and TAXONOMY_SPECIES_DB
    #        (not empty when addSpecies runs)
    #   out: REFERENCE_VALUES, the rules for the ranks of the active method's model,
    #        read by rule check_taxonomy_reference
    _RULE_KINDS = ("one_of", "ends_with", "not_one_of")

    def _rule_entry_problems(rank_name, kind, names):
        """Mistakes in one entry of a rule, e.g. Domain: {one_of: [...]}, as sentences.
        The names must be a list of text: YAML reads a bare yes / no / 1.0 as a
        boolean or a number, and one name without brackets as plain text, which
        Python would then search letter by letter. The list must not be empty: the
        check script reads an empty one_of or ends_with as "no rule", so
        Kingdom: {one_of: []} would let every name pass. A rank that needs no rule
        is simply left out of reference_values."""
        if kind not in _RULE_KINDS:
            return [f"the rule for {rank_name} has the entry {kind!r}; the only "
                    f"entries are {', '.join(_RULE_KINDS)}"]
        if not isinstance(names, list):
            return [f"{rank_name}: {kind} must be a list of names in brackets, e.g. "
                    f"{kind}: [Bacteria] (got: {names!r})"]
        if not names:
            return [f"{rank_name}: {kind} lists no names; give at least one name, or "
                    f"remove the entry (a rank that needs no rule is left out of "
                    f"reference_values)"]
        problems = []
        for name in names:
            if not isinstance(name, str):
                problems.append(f"{rank_name}: {kind} lists {name!r}, which YAML did not "
                                f"read as text; put it in quotes")
        return problems

    def _reference_value_problems(rules, active_method, active_rank_names,
                                  other_method, other_rank_names, addspecies_rank):
        """Every mistake in a pack's reference_values, as sentences ([] if none).
        rules = rank name -> rule; active_rank_names = the rank model the reference
        check reads the file with in this run (method active_method);
        other_rank_names = the rank model of the other method; addspecies_rank = the
        rank that addSpecies fills (16S: Species), or None when the pack runs no
        addSpecies. A rule for a rank of either model is checked in full, so a
        mistake in it stops the runs of both methods. A rank that is in neither
        model is a mistake itself, and so is the rank addSpecies fills."""
        if not isinstance(rules, dict):
            return [f"it must be a mapping of rank name -> rule, e.g. Domain: "
                    f"{{one_of: [Bacteria, Archaea]}} (got: {rules!r})"]
        problems = []
        for rank_name, rule in rules.items():
            in_active_model = rank_name in active_rank_names
            in_other_model = rank_name in other_rank_names
            if not in_active_model and not in_other_model:
                if list(active_rank_names) == list(other_rank_names):
                    # One model for both methods (every marker but 18S): name it once.
                    problems.append(f"it has a rule for the rank {rank_name!r}, which is "
                                    f"not in the rank model ({', '.join(active_rank_names)})")
                else:
                    problems.append(f"it has a rule for the rank {rank_name!r}, which is "
                                    f"in neither rank model of the pack (method "
                                    f"{active_method}: {', '.join(active_rank_names)}; "
                                    f"method {other_method}: {', '.join(other_rank_names)})")
                continue
            if rank_name == addspecies_rank:
                # The rank is in the model, but only addSpecies fills it, from its own
                # file: neither file the check reads has a name for it to test.
                problems.append(f"it has a rule for the rank {rank_name!r}, which the "
                                f"reference check cannot test: the pack fills that rank "
                                f"with addSpecies (taxonomy_species_db), from a file of "
                                f"its own, so the training set and the SINTAX file that "
                                f"the check reads stop one rank above it. Remove the rule "
                                f"(a rule for that rank works only in a pack without "
                                f"taxonomy_species_db, whose own reference carries the "
                                f"species)")
                continue
            if not isinstance(rule, dict) or not rule:
                problems.append(f"the rule for {rank_name} must give at least one of "
                                f"{', '.join(_RULE_KINDS)} (got: {rule!r})")
                continue
            for kind, names in rule.items():
                problems.extend(_rule_entry_problems(rank_name, kind, names))
        return problems

    # The rank model of each method: the active one, which the check reads the file
    # with in this run, and the other one.
    if TAXONOMY_METHOD == "sintax":
        _active_tax_levels = SINTAX_TAX_LEVELS
        _other_method      = "rdp"
        _other_tax_levels  = TAX_LEVELS
    else:
        _active_tax_levels = TAX_LEVELS
        _other_method      = "sintax"
        _other_tax_levels  = SINTAX_TAX_LEVELS
    # The rank that addSpecies fills: the last rank of the model (16S: Species), in a
    # pack that names an addSpecies file (taxonomy_species_db). This is the same test
    # as the check rule's species_from_addspecies (10_refdb.smk), and the same rank
    # the check script leaves out of its depth test. None for every other marker,
    # whose reference carries its species itself.
    if len(TAXONOMY_SPECIES_DB) > 0:
        _addspecies_rank = _active_tax_levels[-1]
    else:
        _addspecies_rank = None
    _pack_value_rules = PROFILE.get("reference_values") or {}
    _value_rule_problems = _reference_value_problems(
        _pack_value_rules, TAXONOMY_METHOD, _active_tax_levels,
        _other_method, _other_tax_levels, _addspecies_rank,
    )
    if _value_rule_problems:
        _pack_label = f"marker pack {AMPLICON_TYPE!r}"
        if PROFILE.get("release"):
            _pack_label += f", release {PROFILE['release']}"
        sys.exit(
            f"[MetaFlux] reference_values of the {_pack_label} (method "
            f"{TAXONOMY_METHOD}) cannot be used:\n  - " + "\n  - ".join(_value_rule_problems)
        )

    # The rules the check of this run gets: those for a rank of the active method's
    # model, in the pack's order. A rule for a rank that only the other method's
    # model has is left out, and one line says so. No shipped pack has such a rule,
    # so for them REFERENCE_VALUES holds every rule of the pack.
    REFERENCE_VALUES = {}
    _rules_left_out = []
    for _rank_name, _rule in _pack_value_rules.items():
        if _rank_name in _active_tax_levels:
            REFERENCE_VALUES[_rank_name] = _rule
        else:
            _rules_left_out.append(_rank_name)
    if _rules_left_out:
        if len(_rules_left_out) == 1:
            _left_out_text = (f"a rule for {_rules_left_out[0]}, a rank that only the "
                              f"{_other_method} rank model has; this run's check does "
                              f"not test it")
        else:
            _left_out_text = (f"rules for {', '.join(_rules_left_out)}, ranks that only "
                              f"the {_other_method} rank model has; this run's check "
                              f"does not test them")
        sys.stderr.write(
            f"[MetaFlux] reference check: the reference_values of marker pack "
            f"{AMPLICON_TYPE!r} give {_left_out_text} (method {TAXONOMY_METHOD} reads "
            f"the reference with the ranks {', '.join(_active_tax_levels)}).\n"
        )

    # ── Start-up check of the keep/discard tokens ──
    # Why: a token that cannot match the taxonomy strings of this run removes every ASV
    # in keep, or nothing in discard, and the run would only stop after the denoising
    # and the classification (see "Start-up check of the keep/discard filter tokens"
    # near the top of this file). So the tokens are checked here, before any job.
    # The slots are those of the strings this run writes: the active method's rank
    # model, the one the classifier fills (sintax_* under method sintax), with the
    # rules that REFERENCE_VALUES keeps for it just above. A rule for a rank that only
    # the other method's model has is therefore not applied here either: a rule
    # applies only where its rank exists.
    # Two kinds of prefix the marker has but this run's strings never carry get a
    # sentence saying why, added to the stop message:
    #   - the species, under method sintax, when the species comes from addSpecies
    #     (16S): the SINTAX file stops at genus, and addSpecies runs only under method
    #     rdp. The species slot is left out, so an s__ token stops;
    #   - a prefix of the other method's model only (18S: sbd__, Subdivision, is
    #     written only under method rdp; under sintax PR2 has one joined rank,
    #     Division_Subdivision, written dv__).
    # Runs whenever keep or discard lists a token, also with filter.enabled: false, so
    # that a wrong token is caught the first time it is written, not on the run that
    # switches the filter on.
    #   in : FILTER_KEEP, FILTER_DISCARD (the run config), the two rank models,
    #        REFERENCE_VALUES, TAXONOMY_SPECIES_DB (not empty when addSpecies runs)
    #   out: nothing when every token can match; otherwise one sys.exit that lists
    #        every problem, with the token to write instead where there is one
    if FILTER_KEEP or FILTER_DISCARD:
        if TAXONOMY_METHOD == "sintax":
            _token_slot_names    = list(SINTAX_TAX_LEVELS)
            _token_slot_prefixes = list(SINTAX_RANK_PREFIXES)
            _other_slot_names    = list(TAX_LEVELS)
            _other_slot_prefixes = list(RANK_PREFIXES)
        else:
            _token_slot_names    = list(TAX_LEVELS)
            _token_slot_prefixes = list(RANK_PREFIXES)
            _other_slot_names    = list(SINTAX_TAX_LEVELS)
            _other_slot_prefixes = list(SINTAX_RANK_PREFIXES)

        _token_prefix_notes = {}
        # Under sintax, addSpecies' species slot stays empty: leave it out.
        if TAXONOMY_METHOD == "sintax" and len(TAXONOMY_SPECIES_DB) > 0:
            _species_rank   = _token_slot_names[-1]
            _species_prefix = _token_slot_prefixes[-1]
            _genus_rank     = _token_slot_names[-2]
            _genus_prefix   = _token_slot_prefixes[-2]
            _token_slot_names    = _token_slot_names[:-1]
            _token_slot_prefixes = _token_slot_prefixes[:-1]
            _token_prefix_notes[_species_prefix] = (
                f"{AMPLICON_TYPE} under method: sintax writes no "
                f"{_species_rank.lower()}: the SINTAX file stops at "
                f"{_genus_rank.lower()}, and the {_species_rank.lower()} comes only from "
                f"addSpecies, under method: rdp. Use a {_genus_prefix} token, or "
                f"method: rdp."
            )
        # A prefix that only the other method's rank model writes. When that rank is one
        # part of a joined rank of this run's model, the note names the joined rank: in
        # 18S under sintax, Subdivision is part of Division_Subdivision (dv__), because
        # PR2's SINTAX file joins the two into one field. The rank names come from the
        # pack, so no marker is named in the code.
        for _other_rank, _other_prefix in zip(_other_slot_names, _other_slot_prefixes):
            if _other_prefix == "":
                continue
            if _other_prefix in _token_slot_prefixes:
                continue
            if _other_prefix in _token_prefix_notes:
                continue
            _note = (f"{_other_prefix} ({_other_rank}) is written only under method "
                     f"{_other_method}.")
            for _joined_rank, _joined_prefix in zip(_token_slot_names, _token_slot_prefixes):
                _parts_of_joined_rank = _joined_rank.split("_")
                if _joined_rank != _other_rank and _other_rank in _parts_of_joined_rank:
                    _note += (f" Under method {TAXONOMY_METHOD} it is part of "
                              f"{_joined_rank}, written {_joined_prefix}.")
                    break
            _token_prefix_notes[_other_prefix] = _note

        _token_problems = []
        _token_problems.extend(_check_filter_tokens(
            FILTER_KEEP, _token_slot_names, _token_slot_prefixes, REFERENCE_VALUES,
            "amplicon.taxonomy.filter.keep", _token_prefix_notes,
        ))
        _token_problems.extend(_check_filter_tokens(
            FILTER_DISCARD, _token_slot_names, _token_slot_prefixes, REFERENCE_VALUES,
            "amplicon.taxonomy.filter.discard", _token_prefix_notes,
        ))
        if _token_problems:
            _token_table = f"{AMPLICON_TYPE}, method {TAXONOMY_METHOD}"
            if PROFILE.get("release"):
                _token_table += f", release {PROFILE['release']}"
            _token_footer = (
                "A token must equal one whole slot of the taxonomy string, prefix "
                "included. Since v2.5.0 the domain is always written d__, and k__ is the "
                "kingdom where the reference has one."
            )
            if not FILTER_ENABLED:
                _token_footer += (
                    " The filter is switched off in this run (filter.enabled: false), "
                    "but its tokens are checked all the same, so that they are right "
                    "when it is switched on."
                )
            sys.exit(
                f"[MetaFlux] these amplicon.taxonomy.filter tokens can never match a "
                f"taxonomy string of this run ({_token_table}), so the run stops before "
                f"any step:\n  - " + "\n  - ".join(_token_problems) + "\n" + _token_footer
            )

    # One line on every 16S run naming the SILVA release, the silva_other setting
    # and the training-set file, so the log shows which reference classified the run.
    if AMPLICON_TYPE == "16S":
        sys.stderr.write(
            f"[MetaFlux] 16S reference: SILVA {SILVA_RELEASE} "
            f"(silva_other: {SILVA_OTHER}; trainset {TAXONOMY_REFDB.name})\n"
        )

    # ── Optional 16S phylogeny (stage 85) ──────────────────────────────────
    # Opt-in de novo tree for the run's ASVs, so users can compute phylogenetic
    # diversity (Faith's PD, UniFrac) in their own R session. MetaFlux's job ends
    # when the Newick is written — it computes no diversity statistics itself.
    #
    # Everything here is resolved at parse time so that rules/amplicon/85_phylogeny.smk
    # can be defined (or not defined at all) without re-reading the config. Every key
    # is read with an explicit default, following the shotgun kmer_evidence block
    # above: a config written before this feature existed — including one passed with
    # --configfile from outside the repo, where config/config.yaml is NOT loaded as a
    # base layer (see the Snakefile) — must still parse untouched. The guards below
    # can therefore only ever fire on a value the user actually wrote, never on a
    # missing key.
    #
    # WHY 16S ONLY. A de novo tree is meaningful only for a marker that can be
    # globally aligned across divergent taxa. ITS is not reliably alignable above
    # about genus level; gyrB co-amplifies its paralogue parE, which enters a tree as
    # a long out-group branch and inflates Faith's PD; rpoB is mutationally saturated
    # at all three codon positions at phylum/domain scope. 18S is the one marker worth
    # revisiting, but branch lengths from short 18S amplicons are documented to be
    # underestimated and nobody has validated UniFrac/PD from them. See
    # docs/amplicon/phylogeny.md for the citations.
    _phylo_cfg = amp_cfg.get("phylogeny", {}) or {}

    PHYLO_ENABLED          = bool(_phylo_cfg.get("enabled", False))
    PHYLO_BACKEND          = str(_phylo_cfg.get("backend", "iqtree")).strip().lower()
    PHYLO_ALIGNER_STRATEGY = str(_phylo_cfg.get("aligner_strategy", "auto")).strip().lower()
    PHYLO_MODEL            = str(_phylo_cfg.get("model", "auto")).strip()
    PHYLO_SUPPORT          = bool(_phylo_cfg.get("support", False))
    # extra_args must be a mapping (tool -> flag string). A bare string here would
    # otherwise die inside dict() with a Python traceback instead of a sentence.
    _phylo_extra_raw = _phylo_cfg.get("extra_args", {}) or {}
    if not isinstance(_phylo_extra_raw, dict):
        sys.exit(
            "[MetaFlux] amplicon.phylogeny.extra_args must be a mapping of tool -> flag "
            "string, with keys mafft, iqtree, fasttree and/or raxml_ng, e.g.\n"
            "  extra_args:\n    iqtree: \"--fast\"\n"
            f"(got: {_phylo_extra_raw!r})"
        )
    PHYLO_EXTRA_ARGS       = dict(_phylo_extra_raw)

    # There is deliberately NO rooting option. The tree is exported unrooted, full stop:
    # users prune it in R first (decontam against negative controls, abundance
    # filtering), and any root placed here would stop being valid the moment a tip is
    # removed. A `root:` key in the config is from a pre-release draft of this module —
    # refuse it with a pointer rather than silently ignoring a setting the user
    # believes is doing something.
    if "root" in _phylo_cfg:
        sys.exit(
            "[MetaFlux] amplicon.phylogeny.root is not a setting. MetaFlux exports the "
            "tree UNROOTED only — root it in R after pruning to your final ASV set "
            "(see docs/amplicon/phylogeny.md). Remove the 'root' key."
        )

    # Marker guard, in the same "force off with a warning" style as the
    # EXTRACTION_ENABLED guard above: an unsupported marker is a recoverable config
    # combination, not a typo, so coerce it to the safe state and say so rather than
    # aborting a run whose taxonomy half is perfectly valid.
    if PHYLO_ENABLED and AMPLICON_TYPE != "16S":
        sys.stderr.write(
            f"[MetaFlux] warning: amplicon.phylogeny is 16S-only; marker {AMPLICON_TYPE} "
            "is not supported (see docs/amplicon/phylogeny.md for the per-marker "
            "reasons). Ignoring amplicon.phylogeny.enabled: true — no tree will be built.\n"
        )
        PHYLO_ENABLED = False

    # The remaining guards validate values the user typed. They run even when the
    # feature is disabled, so a typo is caught the first time it is written rather
    # than only on the run where it finally matters.
    if PHYLO_BACKEND not in ("iqtree", "fasttree", "raxml-ng"):
        sys.exit(
            f"[MetaFlux] amplicon.phylogeny.backend must be 'iqtree', 'fasttree' or 'raxml-ng' "
            f"(got: {PHYLO_BACKEND!r})"
        )
    if PHYLO_ALIGNER_STRATEGY not in ("auto", "linsi", "fftns2"):
        sys.exit(
            f"[MetaFlux] amplicon.phylogeny.aligner_strategy must be 'auto', 'linsi' or 'fftns2' "
            f"(got: {PHYLO_ALIGNER_STRATEGY!r})"
        )
    # Unknown extra_args keys are a silent no-op otherwise: writing `iqtre: "-x"`
    # would simply never reach any tool, and the user would spend an afternoon
    # wondering why their flag did nothing.
    _PHYLO_EXTRA_KEYS = ("mafft", "iqtree", "fasttree", "raxml_ng")
    _bad_extra = sorted(set(PHYLO_EXTRA_ARGS) - set(_PHYLO_EXTRA_KEYS))
    if _bad_extra:
        sys.exit(
            f"[MetaFlux] amplicon.phylogeny.extra_args has unknown key(s) {_bad_extra}. "
            f"Valid keys are: {', '.join(_PHYLO_EXTRA_KEYS)}"
        )

    # RAxML-NG support values: bootstrapping dominates this backend's runtime, and
    # support values are not inputs to UniFrac or Faith's PD, so the setting buys
    # nothing here. Force it off with a warning rather than silently ignoring it.
    if PHYLO_ENABLED and PHYLO_SUPPORT and PHYLO_BACKEND == "raxml-ng":
        sys.stderr.write(
            "[MetaFlux] warning: amplicon.phylogeny.support is not available for the "
            "raxml-ng backend (bootstrapping dominates its runtime and support values "
            "are not used by any downstream diversity metric). Proceeding without support.\n"
        )
        PHYLO_SUPPORT = False

    # Model resolution. `auto` is MetaFlux's own choice per backend, pinned rather
    # than delegated to the tool's search: IQ-TREE's own default (-m MFP) re-searches
    # 22 base models on every run, which makes runtime data-dependent. On the 16S test
    # data the selection picked TPM3u+R5 (real ASVs) and GTR+F+I+R5 (reference
    # fragments) — GTR-family matrices whose choice barely moves the distances the
    # diversity metrics use (see docs/amplicon/phylogeny.md). IQ-TREE itself documents
    # this select-once-then-pin pattern.
    #
    # A tool's own model search is still reachable — it is the class of automatic
    # behaviour that WRITES DOWN what it picked (IQ-TREE's choice lands in .iqtree,
    # RAxML-NG's in .raxml.bestModel), so provenance survives. Set model: MFP or
    # model: DNA to use it. What is never reachable is automatic behaviour that
    # depends on the machine rather than the data (-T AUTO, --threads auto), because
    # the same input must not behave differently on different hardware.
    _PHYLO_MODEL_AUTO = {
        "iqtree":   "GTR+F+G4",
        "fasttree": "gtr",       # FastTree has only JC and GTR; see the guard below
        "raxml-ng": "GTR+G",
    }
    if PHYLO_MODEL.lower() == "auto":
        PHYLO_MODEL_RESOLVED = _PHYLO_MODEL_AUTO[PHYLO_BACKEND]
    else:
        PHYLO_MODEL_RESOLVED = PHYLO_MODEL

    # FastTree is the one backend with no model selection at all: its nucleotide
    # options are Jukes-Cantor (the default, which is why -gtr is passed explicitly)
    # and GTR, and nothing else. An unrecognised model string would otherwise be
    # dropped on the floor and the user would get a GTR tree while believing they had
    # asked for something else — quietly wrong output, which this workflow treats as
    # worse than a loud failure.
    if PHYLO_BACKEND == "fasttree" and PHYLO_MODEL_RESOLVED.lower() not in ("jc", "gtr"):
        sys.exit(
            f"[MetaFlux] amplicon.phylogeny.model {PHYLO_MODEL!r} is not available for the "
            "fasttree backend, which implements only Jukes-Cantor and GTR (no model "
            "selection). Use 'auto' (= gtr), 'gtr', or 'jc' — or switch to "
            "backend: iqtree / raxml-ng, which do support model selection."
        )

    # Advisory only — never forces anything. The whole point of feeding the tree the
    # POST-taxonomy ASV set is that MetaFlux's contaminant filter has already removed
    # chloroplast, mitochondrial and wrong-domain sequences, which are exactly the
    # off-target ASVs that show up in a de novo tree as long branches and distort
    # UniFrac and Faith's PD. When the filter removes little or nothing, the tree
    # still gets built, but from a poorly filtered set — so say so before the run
    # rather than leaving the user to discover it in the long-branch QC report.
    #
    # Two situations get different messages, because they protect the tree to a
    # different degree:
    #   - nothing filters at all: filter.enabled is false, or the keep/discard lists
    #     are empty and the organelle filter is not acting either (organelles: off,
    #     or extraction off so Metaxa2 never ran);
    #   - the keep/discard lists are empty but the organelle filter still acts
    #     (the shipped 16S default): Metaxa2's mitochondria and chloroplast calls
    #     are removed, but eukaryotic, unclassified and other off-target ASVs are not.
    _filter_lists_empty = not (FILTER_KEEP or FILTER_DISCARD)
    if PHYLO_ENABLED and not FILTER_ENABLED:
        sys.stderr.write(
            "[MetaFlux] warning: phylogeny is enabled but the contaminant filter "
            "(amplicon.taxonomy.filter.enabled) is off. The tree will include any "
            "chloroplast, mitochondrial or off-target ASVs, which typically appear as "
            "long branches and inflate Faith's PD. Check "
            "stats/phylogeny/phylogeny_qc.json's long-branch report.\n"
        )
    elif PHYLO_ENABLED and _filter_lists_empty and not ORGANELLE_FILTER:
        sys.stderr.write(
            "[MetaFlux] warning: phylogeny is enabled but the contaminant filter "
            "(amplicon.taxonomy.filter) has empty keep/discard lists and the organelle "
            "filter is not acting, so no ASV is removed. The tree will include any "
            "chloroplast, mitochondrial or off-target ASVs, which typically appear as "
            "long branches and inflate Faith's PD. Check "
            "stats/phylogeny/phylogeny_qc.json's long-branch report.\n"
        )
    elif PHYLO_ENABLED and _filter_lists_empty:
        sys.stderr.write(
            "[MetaFlux] warning: phylogeny is enabled but amplicon.taxonomy.filter has "
            "empty keep/discard lists. The organelle filter still removes the ASVs "
            "Metaxa2 calls mitochondria or chloroplast, but eukaryotic, unclassified "
            "and other off-target ASVs will reach the tree, where they typically appear "
            "as long branches and inflate Faith's PD. Consider "
            "keep: [d__Bacteria, d__Archaea] and discard: [o__Chloroplast, "
            "f__Mitochondria]. Check stats/phylogeny/phylogeny_qc.json's long-branch "
            "report.\n"
        )

    # Taxonomy always reads the length-filtered outputs (dada_length_filter
    # runs after target_extract — see amplicon/60_dada2.smk).
    def _seqs_for_taxonomy(wildcards=None):
        return OUT / "05.dada2" / "seqs_lenfilt.fasta"

    def _seqtab_for_taxonomy(wildcards=None):
        return OUT / "05.dada2" / "seqtab_lenfilt_head_names.txt"


# ────────────────────── Shotgun-only globals ───────────────────
# The shotgun counterpart of the amplicon block above — runs only when mode: shotgun,
# and only one of the two blocks ever executes for a given run. Shotgun mode has no
# marker packs and no probe/truncation machinery to resolve, so this block is
# considerably shorter. It first reads which profiler turns the cleaned reads into
# taxon tables (shotgun.profiler) and, from that, which rule files the Snakefile reads.
# It then validates the user-supplied Kraken2 database (only when Kraken2 runs),
# resolves the decontamination and classification settings rules/shotgun/*.smk read
# directly, and works out how much memory to give the Kraken2 rule from the database's
# own size on disk (see _kraken_hash_size_mb below) rather than a fixed guess. Last, it
# checks the sylph databases and lineage tables (only when sylph runs) and works out
# sylph_profile's memory the same way, from the database files' size.
else:  # MODE == "shotgun"
    sht_cfg = config["shotgun"]

    # ── Which profiler turns the cleaned reads into taxon tables (shotgun.profiler) ──
    # The read cleaning (PhiX, host, fastp) is the same whichever profiler is chosen:
    #   kraken2  Kraken2 + Bracken, exactly as in earlier versions (the default)
    #   sylph    sylph + sylph-tax instead: genomes detected from k-mer sketches of the
    #            reads, abundance estimated from genome coverage
    #   both     both chains on the same trimmed reads, side by side; never merged
    # Read with a default, so a config written before this key existed still runs as
    # kraken2, with nothing changed in a run that has already finished.
    _profiler_raw = sht_cfg.get("profiler", "kraken2")
    PROFILER = str(_profiler_raw).strip().lower()

    # Stop on any other value here, before a single rule file is read, so that a typo
    # such as "sylp" is never quietly treated as one of the three choices.
    if PROFILER not in ("kraken2", "sylph", "both"):
        sys.exit(
            f"[MetaFlux] shotgun.profiler must be kraken2, sylph or both (got: {_profiler_raw!r}).\n"
            "  kraken2  Kraken2 + Bracken, as in earlier MetaFlux versions (the default)\n"
            "  sylph    sylph genome profiling against references.sylph_databases\n"
            "  both     both on the same reads, side by side; their tables are never merged"
        )
    RUN_KRAKEN2 = PROFILER in ("kraken2", "both")
    RUN_SYLPH   = PROFILER in ("sylph", "both")

    # Whole rule files belong to one profiler, and the Snakefile skips the files of a
    # profiler that does not run (see SKIP_RULE_FILES at the top of this file).
    # Every file in the Kraken2 list reads Kraken2 output; 80_stats.smk is there because
    # its read-tracking script reads the Kraken2 reports. A new rule file that needs
    # Kraken2 output belongs in this list too. 30_preprocess.smk (read cleaning) is in
    # neither list, because every profiler starts from the reads it cleans.
    KRAKEN2_RULE_FILES = [
        "35_kraken2.smk",
        "40_kmer_evidence.smk",
        "45_abundance.smk",
        "55_extract_taxa.smk",
        "80_stats.smk",
    ]
    SYLPH_RULE_FILES = [
        "38_sylph.smk",
    ]
    if not RUN_KRAKEN2:
        SKIP_RULE_FILES += KRAKEN2_RULE_FILES
    if not RUN_SYLPH:
        SKIP_RULE_FILES += SYLPH_RULE_FILES

    # ── Kraken2 database (user-supplied, never downloaded; checked only when Kraken2 runs) ──
    # A sylph-only run may keep the template's /path/to/kraken2_db placeholder, and that
    # must not stop it. When Kraken2 runs, the value and the message are exactly as
    # before: rules kraken2 and bracken pass str(KRAKEN_DB) as a parameter (a changed
    # value would re-run finished runs), and three docs pages quote the message
    # (quick-start.md, installation.md, shotgun/databases.md).
    _kraken_db_cfg = (config.get("references") or {}).get("kraken_db")
    if _kraken_db_cfg:
        KRAKEN_DB = Path(_kraken_db_cfg).resolve()
    else:
        KRAKEN_DB = None
    if RUN_KRAKEN2 and (KRAKEN_DB is None or not KRAKEN_DB.exists()):
        sys.exit(f"[MetaFlux] mode=shotgun requires kraken_db but not found: {KRAKEN_DB}")

    # ── Primer warning (a note, not an error: a config can hold a full amplicon
    # section and still be run in shotgun mode, where that section is never read). ──
    # Only primer fields that name a file of the user's own count: an empty field, or
    # the template's /path/to/ placeholder, gets no note (_primer_fields_set_by_user,
    # above the amplicon globals, says why). Keep the text of the note word for word:
    # docs/getting-started/choosing-a-mode.md quotes it.
    if _primer_fields_set_by_user(config.get("amplicon")):
        sys.stderr.write(
            "[MetaFlux] warning: mode=shotgun but amplicon.primers fields are set — they will be ignored\n"
        )

    # ── Decontamination toggles ──
    _decontam   = sht_cfg.get("decontamination", {}) or {}
    REMOVE_PHIX  = bool(_decontam.get("remove_phix", True))
    HOST_GENOMES = list(_decontam.get("host_genomes", []) or [])
    HOST_MIN_ID  = float(_decontam.get("host_min_id", 0.95))   # BBMap minid for host removal

    # ── fastp ──
    MIN_READ_LEN = int(sht_cfg["fastp"]["min_read_length"])

    # ── Kraken2 / Bracken ──
    KRAKEN_CONF      = float(sht_cfg["kraken"]["confidence"])
    KRAKEN_HIT       = int(sht_cfg["kraken"]["hit_groups"])
    KRAKEN_MMAP      = bool(sht_cfg["kraken"].get("memory_mapping", True))
    KRAKEN2_THREADS  = sht_cfg["kraken"].get("threads") or threads_for("kraken2")
    TAX_LEV          = sht_cfg["bracken"]["tax_lev"]

    # The rank Bracken re-estimates at (rule bracken), which is also the rank of every
    # row of otu_table.tsv (rule finalize_otu_table; both in 45_abundance.smk). Bracken
    # matches the value against the rank codes in the Kraken2 report. Without this
    # check a wrong value failed late: a lowercase letter crashed Bracken, but only
    # after Kraken2 had finished. Stop here instead, before anything runs.
    #
    # D (domain) and K (kingdom) are refused, each with its own message. Both reasons
    # come from the way Bracken files the rows of a report (est_abundance.py): reading
    # from top to bottom, it adds the reads of every row below the target rank to the
    # LAST row of the target rank it has read, whether or not that row is its ancestor.
    # For a taxon that has the target rank, that last row is the taxon's own ancestor,
    # because a Kraken2 report lists every branch right after its parent. A taxon
    # without the rank is counted towards whichever row of that rank happens to come
    # before it. At D and K whole groups of taxa lack the rank. Measured with the pinned
    # Bracken 3.1p1 on two Kraken2 reports made with an NCBI database built in 2025, the
    # Zymo D6331 gut mock (SRR29240428) and a soil sample:
    #   D  Viruses have no domain in NCBI's taxonomy since 2025, and their branch comes
    #      after all cellular organisms. Their reads, and the share of the reads left
    #      at the root that Bracken attributes to them, go to the domain listed last.
    #      Kraken2 lists sister rows by read count, largest first, so that is the
    #      domain with the fewest reads, usually Archaea. Zymo mock: Archaea 6,415
    #      reads at phylum level, 14,028 at D. Soil: 2,612 at phylum level (2,400
    #      summed from its species), 35,636 at D, from only 71 viral reads plus the
    #      root reads attributed to them. Without the viral rows the D count falls back
    #      to the phylum sum, within a few reads (Zymo 6,415; soil 2,617); with Archaea
    #      moved above Eukaryota in the report, Eukaryota gets the extra reads instead.
    #      D is refused on every database, a GTDB one included (it holds no viruses):
    #      one rule is simpler to explain, and the d__ slot gives the domain of every
    #      row on any database.
    #   K  Most protists have no kingdom in NCBI's taxonomy, and a GTDB database has
    #      no kingdom rank at all. Soil: the protists' reads went to Fungi, the kingdom
    #      listed just before them, 12,001 reads at K against 7,957 summed from the
    #      fungal phyla. On a GTDB database Bracken finds no kingdom row and stops
    #      ("no reads found"), but only after Kraken2 has run.
    # The d__ and k__ slots of a table made at a lower rank give the domain and the
    # kingdom of every row instead. At lower ranks the same filing can hit the taxa
    # that lack the rank: in the Zymo mock at O, phages without an order went to the
    # archaeal order Methanobacteriales (6,415 -> 13,484 reads). P to S stay allowed;
    # at S, the default, it cannot happen, because every row below a species row is a
    # strain of that species.
    # P, C, O and F also print a warning (not a stop). The groups that lack one of
    # these ranks are many, from protists without a phylum to phages without an
    # order, and in the measured samples one row could gain several times its own
    # reads: soil, Oomycota 56 -> 1,095 reads at P and Nevskiales 1,393 -> 6,237 at
    # O; Zymo mock, Methanobacteriales 6,415 -> 13,484 at O. G prints nothing: it is
    # the documented choice for a shallow database, and few taxa lack a genus.
    # docs/troubleshooting.md explains the filing and gives these numbers (entry
    # "the run refuses tax_lev D or K"); the warning points there.
    #
    # Only when Kraken2 runs (profiler: kraken2 or both). A sylph-only run never runs
    # Bracken, so tax_lev is not checked; the threshold keys below are still read and
    # checked.
    if RUN_KRAKEN2:
        if TAX_LEV == "D":
            sys.exit("[MetaFlux] shotgun.bracken.tax_lev: D is not allowed. Viruses have "
                     "no domain in NCBI's taxonomy (since 2025), and at this rank Bracken "
                     "adds their reads, with a share of the reads left at the root, to "
                     "the domain the Kraken2 report lists last (usually Archaea). Use P "
                     "or a lower rank. To compare domains, add up the rows of "
                     "otu_table.tsv by their d__ slot; that sum counts the reads Bracken "
                     "placed at the table's rank, not every read of the domain.")
        if TAX_LEV == "K":
            sys.exit("[MetaFlux] shotgun.bracken.tax_lev: K is not allowed. Most protists "
                     "have no kingdom, and a GTDB database has no kingdom rank at all. At "
                     "this rank Bracken adds the reads of a taxon without a kingdom to the "
                     "kingdom the Kraken2 report lists just before it, and on a GTDB "
                     "database it stops after Kraken2. Use P or a lower rank; the k__ slot "
                     "of otu_table.tsv gives the kingdom of each row.")
        if TAX_LEV not in ("P", "C", "O", "F", "G", "S"):
            sys.exit(f"[MetaFlux] shotgun.bracken.tax_lev must be one of P, C, O, F, G, S "
                     f"(a single capital letter), got {TAX_LEV!r}")
        # Why: allowed, but Bracken can put reads on the wrong row at these ranks (the
        # comment above says how much), so say so before the run starts.
        if TAX_LEV in ("P", "C", "O", "F"):
            sys.stderr.write(f"[MetaFlux] warning: shotgun.bracken.tax_lev is {TAX_LEV}. At P, C, O "
                             f"and F, Bracken adds the reads of a taxon that lacks this rank to "
                             f"whichever row of this rank the Kraken2 report lists before it, so "
                             f"some rows of otu_table.tsv can gain the reads of taxa that do not "
                             f"belong to them (the Troubleshooting page of the docs explains it, "
                             f"under 'Shotgun: the run refuses tax_lev: D or K'). S, the default, "
                             f"or G is recommended.\n")

    # Bracken's minimum-read threshold. Either a fixed integer, or the string "auto",
    # in which case the rule works it out per sample from that sample's own classified
    # read count (see the config comment, and the shell block in 45_abundance.smk).
    # It cannot be resolved here: the number of classified reads is only known after
    # Kraken2 has run, which is long after the workflow is parsed.
    _bracken_thresh = sht_cfg["bracken"]["threshold"]
    if isinstance(_bracken_thresh, str) and _bracken_thresh.strip().lower() == "auto":
        BRACKEN_THRESH = "auto"
    else:
        BRACKEN_THRESH = int(_bracken_thresh)
        if BRACKEN_THRESH < 0:
            sys.exit("[MetaFlux] shotgun.bracken.threshold must be >= 0, or the word 'auto'")
    BRACKEN_ALPHA  = float(sht_cfg["bracken"].get("threshold_alpha", 5.0e-05))
    BRACKEN_MIN_T  = int(sht_cfg["bracken"].get("threshold_min", 10))
    if not 0 < BRACKEN_ALPHA < 1:
        sys.exit(f"[MetaFlux] shotgun.bracken.threshold_alpha must be a small fraction "
                 f"(e.g. 5.0e-05), got {BRACKEN_ALPHA}")
    EXTRACT_TAXA     = list(sht_cfg.get("extract_taxa", []) or [])

    # Read extraction (55_extract_taxa.smk) picks reads by the taxon Kraken2 gave each
    # one, and sylph labels no single read. Under profiler: sylph there is nothing to
    # pick reads by, so warn and switch extraction off. Under profiler: both Kraken2
    # runs, so extract_taxa is kept exactly as configured.
    if PROFILER == "sylph" and EXTRACT_TAXA:
        sys.stderr.write(
            f"[MetaFlux] warning: shotgun.extract_taxa needs Kraken2's per-read output, which "
            f"profiler: sylph does not produce. Ignoring extract_taxa {EXTRACT_TAXA}: no reads "
            f"will be extracted (profiler: both keeps it).\n"
        )
        EXTRACT_TAXA = []

    # ── Species-level k-mer evidence (rule kmer_evidence, 40_kmer_evidence.smk) ──
    # The rule itself always runs and always writes its evidence table, plot and
    # gated report. KMER_GATE_ENABLED decides one thing only: whether rule bracken
    # takes the gated report or Kraken2's original (see 45_abundance.smk). Defaults
    # are duplicated here so a config written before this block existed still parses.
    # The floor of 300 distinct minimizers must match config/config.yaml, whose
    # comment explains it: the published 1,000 unique k-mers converted to Kraken2's
    # minimizers (about 333) and rounded down, because the conversion is approximate.
    # KMER_MIN_DISTINCT is that number, or the text "auto", with which the script
    # works out a floor for each sample from its own depth, after Kraken2 has run;
    # _kmer_floor_setting() (above, before the amplicon block) checks the value and
    # stops the run on anything else.
    _kmer_cfg          = sht_cfg.get("kmer_evidence", {}) or {}
    KMER_GATE_ENABLED  = bool(_kmer_cfg.get("enabled", False))
    KMER_MIN_DISTINCT  = _kmer_floor_setting(_kmer_cfg.get("min_distinct_minimizers", 300))
    KMER_MIN_READS     = int(_kmer_cfg.get("min_reads", 0))
    KMER_PROTECT_FRAC  = float(_kmer_cfg.get("never_prune_above_fraction", 0.01))

    if KMER_MIN_READS < 0:
        sys.exit("[MetaFlux] shotgun.kmer_evidence.min_reads must be >= 0")
    if not 0 < KMER_PROTECT_FRAC <= 1:
        sys.exit("[MetaFlux] shotgun.kmer_evidence.never_prune_above_fraction must be "
                 f"a fraction in (0, 1], got {KMER_PROTECT_FRAC}")

    # The k-mer evidence gate filters Kraken2's report before Bracken, and profiler:
    # sylph runs neither, so the setting would do nothing. Warn and switch it off. This
    # sits before the rank warning below, so that warning never fires for a gate that
    # does not run. Under profiler: both the gate works as configured.
    if PROFILER == "sylph" and KMER_GATE_ENABLED:
        sys.stderr.write(
            "[MetaFlux] warning: shotgun.kmer_evidence filters the Kraken2 report before "
            "Bracken, and profiler: sylph runs neither. Ignoring kmer_evidence.enabled: true.\n"
        )
        KMER_GATE_ENABLED = False

    # The default threshold is converted from species-level literature (see the
    # config comment), and the auto floor was fitted on the species calls of
    # MetaFlux's benchmark. Pointed at any coarser rank either one is far too
    # permissive to mean anything — a genus pools every species under it — so say so
    # rather than let it look like a considered choice. A number keeps the wording it
    # always had; auto gets its own, since "auto was derived for species" would not
    # say what was derived.
    if KMER_GATE_ENABLED and TAX_LEV != "S":
        if KMER_MIN_DISTINCT == "auto":
            _kmer_floor_origin = ("min_distinct_minimizers: auto sizes the floor with a rule "
                                  "fitted on SPECIES calls")
        else:
            _kmer_floor_origin = (f"min_distinct_minimizers={KMER_MIN_DISTINCT} was derived "
                                  f"for SPECIES")
        sys.stderr.write(
            f"[MetaFlux] warning: shotgun.kmer_evidence is enabled at rank {TAX_LEV}, but "
            f"{_kmer_floor_origin}. Check the evidence tables before trusting the pruned "
            f"output at this rank.\n"
        )

    # ── OTU-table taxon filter (shotgun counterpart of amplicon keep/discard) ──
    # Same rank-aware token matching; applied to the final otu_table. Config-only,
    # no code default — default OFF (see config comment). The tokens are checked
    # against the table's slots and the Kraken2 database just below, once
    # KRAKEN2_RANK_SETS is read ("Start-up check of the keep/discard tokens").
    _sht_filter        = sht_cfg.get("taxonomy_filter", {}) or {}
    OTU_FILTER_ENABLED = bool(_sht_filter.get("enabled", False))
    OTU_FILTER_KEEP    = _as_taxon_list(_sht_filter.get("keep"))
    OTU_FILTER_DISCARD = _as_taxon_list(_sht_filter.get("discard"))

    # ── What the Kraken2 database ranks as a domain, a kingdom or a virus realm ──
    # Read once, here, from the database's own taxonomy file (taxo.k2d), by
    # _kraken2_rank_sets() near the top of this file, which explains why. Rule
    # finalize_otu_table (45_abundance.smk) gets the four small {taxid: name} sets as
    # params: it takes the realm of a virus for the d__ slot from them, and checks every
    # D and K code of the Bracken reports against them. Only when Kraken2 runs: a
    # sylph-only run builds no Kraken2 table, and may keep the template's placeholder
    # kraken_db, so it reads nothing here.
    KRAKEN2_RANK_SETS = {"domain": {}, "kingdom": {}, "realm": {}, "virus_root": {}}
    if RUN_KRAKEN2:
        KRAKEN2_RANK_SETS = _kraken2_rank_sets(KRAKEN_DB / "taxo.k2d")

    # ── Start-up check of the keep/discard tokens (only when Kraken2 runs) ──
    # Why: a token that cannot match a row of otu_table.tsv removes every taxon in
    # keep, or nothing in discard, and the run would only find out at the table step,
    # after Kraken2 and Bracken (see "Start-up check of the keep/discard filter tokens"
    # near the top of this file). So the tokens are checked here, before any job,
    # against the eight slots of the table and against this database's domains,
    # kingdoms and realms (KRAKEN2_RANK_SETS, just above).
    # Why tokens can stop here while a database value only warns: the eight slots are
    # the same on every Kraken2 database, so a wrong prefix or a domain under k__ can
    # never match; but which domains, kingdoms and realms exist depends on the
    # database (GTDB has no kingdom; realm names change between NCBI releases), and
    # one config may serve several databases. A keep list that this database cannot
    # match at all does stop the run, when the filter is on: the table would be empty.
    # Runs whenever keep or discard lists a token, also with taxonomy_filter.enabled:
    # false, as in amplicon runs. Not for a sylph-only run: the filter acts on
    # otu_table.tsv only, which only the Kraken2 chain writes (the warning below says so).
    #   in : OTU_FILTER_KEEP, OTU_FILTER_DISCARD, OTU_FILTER_ENABLED, KRAKEN2_RANK_SETS
    #   out: one warning line per token this database gives no row; then, if any token
    #        cannot be used, one sys.exit that lists every problem
    if RUN_KRAKEN2 and (OTU_FILTER_KEEP or OTU_FILTER_DISCARD):
        _token_problems, _token_warnings = _check_shotgun_filter_tokens(
            OTU_FILTER_KEEP, OTU_FILTER_DISCARD, KRAKEN2_RANK_SETS, OTU_FILTER_ENABLED,
        )
        for _token_warning in _token_warnings:
            sys.stderr.write(f"[MetaFlux] warning: {_token_warning}\n")
        if _token_problems:
            _token_footer = (
                "A token must equal one whole slot of the lineage, prefix included: d__ "
                "k__ p__ c__ o__ f__ g__ s__. Since v2.5.0 d__ holds the domain (for a "
                "virus, its realm) and k__ the kingdom."
            )
            if not OTU_FILTER_ENABLED:
                _token_footer += (
                    " The filter is switched off in this run (taxonomy_filter.enabled: "
                    "false), but its tokens are checked all the same, so that they are "
                    "right when it is switched on."
                )
            sys.exit(
                f"[MetaFlux] these shotgun.taxonomy_filter tokens cannot be used with the "
                f"Kraken2 database {KRAKEN_DB}, so the run stops before any step:\n  - "
                + "\n  - ".join(_token_problems) + "\n" + _token_footer
            )

    # The taxon filter acts on otu_table.tsv (Kraken2 + Bracken) only. The sylph tables
    # are written unfiltered, so that each column still adds up to the read pairs after
    # QC. Say so, so nobody assumes the filter also cleaned the sylph tables.
    if RUN_SYLPH and OTU_FILTER_ENABLED:
        sys.stderr.write(
            "[MetaFlux] warning: shotgun.taxonomy_filter applies to otu_table.tsv (Kraken2 + "
            "Bracken) only; the sylph tables in 03.abundance/ are written unfiltered, so each "
            "column still adds up to the read pairs after QC.\n"
        )

    # Kraken2 mem_mb is derived from the mmap mode + actual DB size at parse time:
    #   mmap on   → ~20 GB private workspace per process (DB is shared via the OS
    #               file cache, so it doesn't count against this rule's budget).
    #   mmap off  → hash.k2d size + 10% headroom for buffers / read I/O.
    #               Self-adjusts to the actual DB (16 GB pluspf_16gb, ~100 GB pluspf,
    #               200+ GB core_nt, etc).
    def _kraken_hash_size_mb(db_path: Path):
        h = db_path / "hash.k2d"
        return (h.stat().st_size // (1024 * 1024)) if h.exists() else None

    # No kraken_db at all is possible only when Kraken2 does not run (checked above);
    # then there is no database size to read, and the memory figure is never used.
    if KRAKEN_DB is not None:
        _hash_mb = _kraken_hash_size_mb(KRAKEN_DB)
    else:
        _hash_mb = None
    if KRAKEN_MMAP:
        KRAKEN2_MEM_MB = 20000
    elif _hash_mb:
        KRAKEN2_MEM_MB = int(_hash_mb * 1.1)
    else:
        # reached when hash.k2d isn't present under an existing kraken_db dir yet
        # (e.g. the DB is still downloading/being built) — conservative ~100 GB default
        KRAKEN2_MEM_MB = 110000

    # ── BioProject SRA fetch ──
    _inp           = config.get("input", {}) or {}
    BIOPROJECT     = _inp.get("bioproject") or None
    ACCESSION_LIST = _inp.get("accession_list") or None

    # ── sylph databases and lineage tables (profiler sylph | both; user-supplied) ──
    # Everything the sylph rules (38_sylph.smk) need is resolved and checked here,
    # before any job starts. That matters more for sylph than for Kraken2, because
    # sylph and sylph-tax accept most mistakes with exit code 0 and carry on:
    #   - a database file with an unexpected suffix is skipped with only a warning;
    #   - a database sketched more densely (c 100) than MetaFlux sketches the reads
    #     makes sylph skip every sample;
    #   - a lineage table from another release silently gives genomes wrong names.
    # What can only be seen at run time is checked in the rules themselves.
    # The values built here (left empty under profiler: kraken2):
    #   SYLPH_DB_PATHS        the database files, in config order (sylph_profile inputs)
    #   SYLPH_TAXONOMY_ARGS   what sylph-tax -t receives: built-in names or table paths,
    #                         each once (sylph_taxprof)
    #   SYLPH_TAXONOMY_FILES  the lineage tables behind them (sylph_taxprof inputs)
    #   SYLPH_DB_LABELS       'file (taxonomy)' per database: start-up line, table line 1
    #   SYLPH_TAXONOMY_DIR    references.sylph_taxonomy_dir as a full path, or None
    #   SYLPH_PROFILE_MEM_MB  memory for the one sylph_profile job

    # How densely sylph_sketch samples the reads: 1 k-mer in 200. Fixed by design. A
    # sketch can be compared with databases built at the same or a coarser c, so the
    # prebuilt c 200 and c 1000 databases both work, and c 200 finds low-coverage
    # genomes best.
    SYLPH_SKETCH_C = 200

    # sylph-tax 1.9.2's built-in taxonomy names, and the lineage table each one reads
    # from references.sylph_taxonomy_dir. Copied from sylph-tax 1.9.2
    # (sylph_tax/metadata_files.py); update together with the pin in
    # workflow/envs/sylph.yaml. Used here only to check, before anything runs, that
    # the table a run needs is really in the folder.
    SYLPH_TAX_FILES = {
        "FungiRefSeq-latest":     "fungi_refseq_2025-10-11_metadata.tsv.gz",
        "FungiRefSeq-2024-07-25": "fungi_refseq_2024-07-25_metadata.tsv.gz",
        "GTDB_r214":              "gtdb_r214_metadata.tsv.gz",
        "GTDB_r220":              "gtdb_r220_metadata.tsv.gz",
        "GTDB_r226":              "gtdb_r226_metadata.tsv.gz",
        "GTDB_r232":              "gtdb_r232_metadata.tsv.gz",
        "GlobDB_r226":            "globdb_r226_sylph_tax.tsv.gz",
        "GlobDB_r232":            "globdb_r232_taxonomy.tsv.gz",
        "OceanDNA":               "ocean_dna_metadata.tsv.gz",
        "SoilSMAG":               "soil_smag_metadata.tsv.gz",
        "TaraEukaryoticSMAG":     "tara_SMAGs_metadata.tsv.gz",
    }
    # sylph-tax also knows three viral taxonomies. Their ranks (realm, viral kingdom,
    # vFAM, ...) do not fit the seven d__..s__ slots (domain ... species) of the sylph
    # tables, so they are refused instead of producing a table phyloseq would read wrongly.
    SYLPH_TAX_VIRAL = {"IMGVR_4.1", "UHGV_default", "UHGV_ictv"}
    # A database paired with the lineage table of another release gets wrong genome
    # names without any warning (sylph-tax looks each genome up by accession, and most
    # accessions are in both releases), so each pair is checked against what the
    # database file name says. The prebuilt GTDB and GlobDB file names carry their
    # release (gtdb-r232-c200-dbv1.syldb, globdb_r232_sylph_c200.syldb), which
    # _sylph_taxonomy_of_database() below reads with or without separators, so a
    # renamed copy (gtdb_r232_c200.syldb) or a release newer than sylph-tax 1.9.2
    # (gtdb-r236-...) is recognised too. The other prebuilt databases are known by a
    # fixed piece of their name, listed here with the built-in taxonomy that names
    # their genomes (as on sylph's download server and the files used to test MetaFlux).
    # A lineage table given by its path is checked the same way when its file name is
    # that of a built-in table (_sylph_taxonomy_of_table). A table of your own under
    # another name cannot be matched to a release here; for GTDB, rule sylph_tables
    # checks the release once more after profiling (38a_sylph_tables.py, section 2b).
    SYLPH_DB_NAME_HINTS = [
        ("fungi-refseq-2025-10-11", "FungiRefSeq-latest"),
        ("fungi-refseq-2024-07-25", "FungiRefSeq-2024-07-25"),
        ("smag-c", "SoilSMAG"),
        ("oceandna-c", "OceanDNA"),
        ("tara-eukmags", "TaraEukaryoticSMAG"),
    ]

    # GlobDB's own download server ships its sylph lineage table, next to
    # globdb_r232_sylph_c200.syldb, under another name than sylph-tax does. It is the
    # same GlobDB r232 taxonomy, so a path to it counts as GlobDB_r232.
    SYLPH_TABLE_ALIASES = {
        "globdb_r232_taxonomy_sylph.tsv.gz": "GlobDB_r232",
    }

    def _sylph_family(taxonomy):
        """The database family of a built-in taxonomy name: GTDB_r232 -> GTDB,
        GlobDB_r226 -> GlobDB, FungiRefSeq-latest -> FungiRefSeq. Every other name is
        its own family. Two releases of one family share genomes and accessions."""
        if taxonomy.startswith("GTDB_"):
            return "GTDB"
        if taxonomy.startswith("GlobDB_"):
            return "GlobDB"
        if taxonomy.startswith("FungiRefSeq-"):
            return "FungiRefSeq"
        return taxonomy

    def _sylph_taxonomy_of_database(file_name):
        """The sylph-tax taxonomy a database file name points to, or None when the name
        shows none (a database you named yourself).
          gtdb-r232-c200-dbv1.syldb or gtdb_r232_c200.syldb -> GTDB_r232
          globdb_r232_sylph_c200.syldb                       -> GlobDB_r232
          gtdb-r236-c200-dbv1.syldb                          -> GTDB_r236, a release
                                     that sylph-tax 1.9.2 has no lineage table for
          fungi-refseq-2025-10-11-c200-dbv1.syldb            -> FungiRefSeq-latest
        The GTDB and GlobDB release is read from 'gtdb' or 'globdb', then an optional
        '-' or '_', then 'r' and the release number."""
        name = file_name.lower()
        gtdb_release = re.search(r"gtdb[-_]?r(\d+)", name)
        if gtdb_release is not None:
            return "GTDB_r" + gtdb_release.group(1)
        globdb_release = re.search(r"globdb[-_]?r(\d+)", name)
        if globdb_release is not None:
            return "GlobDB_r" + globdb_release.group(1)
        for name_piece, taxonomy in SYLPH_DB_NAME_HINTS:
            if name_piece in name:
                return taxonomy
        return None

    def _sylph_family_of_database(file_name):
        """The family a database file name shows (GTDB, GlobDB, FungiRefSeq, ...), or
        None. Used for an entry whose taxonomy is a table of your own, which names no
        family itself. A fungal build of a date not listed above still counts as
        FungiRefSeq."""
        taxonomy = _sylph_taxonomy_of_database(file_name)
        if taxonomy is not None:
            return _sylph_family(taxonomy)
        if re.search(r"fungi[-_]refseq", file_name.lower()):
            return "FungiRefSeq"
        return None

    def _sylph_taxonomy_of_table(file_name):
        """The built-in taxonomy that a lineage table given by its path is a copy of,
        judged by its file name (gtdb_r226_metadata.tsv.gz -> GTDB_r226), or None for a
        table of your own. An unzipped copy (.tsv without .gz) counts as well."""
        if file_name.endswith(".gz"):
            zipped_name = file_name
        else:
            zipped_name = file_name + ".gz"
        for taxonomy, table_file in SYLPH_TAX_FILES.items():
            if table_file == zipped_name:
                return taxonomy
        if zipped_name in SYLPH_TABLE_ALIASES:
            return SYLPH_TABLE_ALIASES[zipped_name]
        return None

    def _sylph_c_in_name(file_name):
        """The sketch density written in a database file name, or None.
        'gtdb-r232-c200-dbv1.syldb' -> 200, 'uhgv_c100_dbv1.syldb' -> 100. The 'c' and
        its number must stand between separators (- _ .) or at either end of the name,
        so a custom name such as 'soil_c50k.syldb' is not misread as c 50."""
        match = re.search(r"(^|[-_.])c(\d+)([-_.]|$)", file_name.lower())
        if match is None:
            return None
        return int(match.group(2))

    def _sylph_prebuilt_name(file_name):
        """True when a database file name looks like one of sylph's prebuilt databases:
        it names a known database (a GTDB or GlobDB release, or a piece listed in
        SYLPH_DB_NAME_HINTS) or carries sylph's own database-version tag ('-dbv1',
        '_dbv1', 'v0.3'). Such names say truthfully what the file is; a name you chose
        yourself may not."""
        name = file_name.lower()
        if _sylph_taxonomy_of_database(name) is not None:
            return True
        if re.search(r"[-_]dbv\d", name):
            return True
        if "v0.3" in name:
            return True
        return False

    # Shown with the messages below: what a working entry looks like, and how to fill
    # the lineage-table folder.
    _SYLPH_EXAMPLE = (
        "  references:\n"
        "    sylph_databases:\n"
        "      - path: /path/to/gtdb-r232-c200-dbv1.syldb\n"
        "        taxonomy: GTDB_r232\n"
        "      - path: /path/to/fungi-refseq-2025-10-11-c200-dbv1.syldb\n"
        "        taxonomy: FungiRefSeq-latest\n"
        "    sylph_taxonomy_dir: /path/to/sylph_taxonomy\n"
        "Databases: https://sylph-docs.github.io/ (page 'Pre-built databases')"
    )
    _SYLPH_DOWNLOAD = (
        "Fill the folder once (about 80 MB) with sylph-tax 1.9.2 (bioconda):\n"
        "  sylph-tax --no-config --taxonomy-dir /path/to/sylph_taxonomy download\n"
        "or download only the tables you need; see docs/shotgun/sylph.md"
    )

    _refs = config.get("references") or {}
    _syl_dbs_cfg = _refs.get("sylph_databases") or []
    _syl_dir_cfg = _refs.get("sylph_taxonomy_dir")
    if _syl_dir_cfg:
        SYLPH_TAXONOMY_DIR = Path(str(_syl_dir_cfg)).resolve()
    else:
        SYLPH_TAXONOMY_DIR = None
    SYLPH_DB_PATHS       = []
    SYLPH_TAXONOMY_ARGS  = []
    SYLPH_TAXONOMY_FILES = []
    SYLPH_DB_LABELS      = []
    _syl_families = []      # the family of each entry whose family is known (family checks)

    if RUN_SYLPH:
        # Why: MetaFlux never downloads sylph databases, and sylph needs at least one.
        if not isinstance(_syl_dbs_cfg, list) or not _syl_dbs_cfg:
            sys.exit(f"[MetaFlux] shotgun.profiler: {PROFILER} needs at least one sylph database in "
                     f"references.sylph_databases (MetaFlux does not download them), e.g.\n"
                     + _SYLPH_EXAMPLE)
        # Why: a mistyped folder would otherwise surface only as a sylph-tax error at the end.
        if SYLPH_TAXONOMY_DIR is not None and not SYLPH_TAXONOMY_DIR.is_dir():
            sys.exit(f"[MetaFlux] references.sylph_taxonomy_dir not found: {SYLPH_TAXONOMY_DIR}\n"
                     + _SYLPH_DOWNLOAD)

        for _i, _entry in enumerate(_syl_dbs_cfg, 1):
            _where = f"references.sylph_databases entry {_i}"

            # Why: each entry must pair a database file with the taxonomy naming its genomes.
            if not isinstance(_entry, dict):
                sys.exit(f"[MetaFlux] {_where} must have a 'path' and a 'taxonomy' (got: {_entry!r}), e.g.\n"
                         + _SYLPH_EXAMPLE)
            # Why: a misspelt key (taxonmy) would otherwise read as a missing taxonomy.
            _unknown_keys = []
            for _key in _entry:
                if _key not in ("path", "taxonomy"):
                    _unknown_keys.append(str(_key))
            if _unknown_keys:
                sys.exit(f"[MetaFlux] {_where} has unknown key(s) {sorted(_unknown_keys)}; "
                         f"the allowed keys are path and taxonomy")
            # Why: there is no database to profile against without a path.
            if not _entry.get("path"):
                sys.exit(f"[MetaFlux] {_where} has no 'path'")
            _db = Path(str(_entry["path"])).resolve()

            # Why: sylph decides what a file is from its name and silently skips anything
            # else. Checked before the file's existence, so that a Kraken2 index FOLDER
            # given here by mistake gets this message.
            if _db.suffix not in (".syldb", ".syl2db"):
                sys.exit(f"[MetaFlux] {_where}: {_db.name} must end in .syldb or .syl2db. sylph decides "
                         f"what a file is from its name and silently skips anything else (a Kraken2 index "
                         f"folder does not work here)")
            # Why: a missing file would only fail inside sylph, after every sample is sketched.
            if not _db.is_file():
                sys.exit(f"[MetaFlux] {_where}: sylph database not found: {_db}")
            # Why: the same genomes loaded twice make sylph's output change from run to run.
            if _db in SYLPH_DB_PATHS:
                sys.exit(f"[MetaFlux] {_where}: {_db.name} is listed twice")

            # Why: a database denser than the sketches (c below 200) makes sylph skip every
            # sample with exit code 0. A prebuilt file name is trusted, so it stops here; a
            # name you chose may use 'c' for something else, so it only warns (rule
            # sylph_profile still stops on sylph's own error if the file really is c 100).
            _db_c = _sylph_c_in_name(_db.name)
            if _db_c is not None and _db_c < SYLPH_SKETCH_C:
                if _sylph_prebuilt_name(_db.name):
                    sys.exit(f"[MetaFlux] {_where}: {_db.name} looks like a database sketched at c {_db_c} "
                             f"(from its file name). MetaFlux sketches reads at c {SYLPH_SKETCH_C}, and sylph "
                             f"skips every sample against a denser database. Use a c 200 or c 1000 build")
                sys.stderr.write(f"[MetaFlux] warning: {_where}: the file name {_db.name} suggests a database "
                                 f"sketched at c {_db_c}. MetaFlux sketches reads at c {SYLPH_SKETCH_C}; if the "
                                 f"database really is denser, sylph_profile will stop with sylph's own error.\n")

            # Why: without a taxonomy, sylph-tax cannot name the genomes of this database.
            _tax = str(_entry.get("taxonomy") or "").strip()
            if not _tax:
                sys.exit(f"[MetaFlux] {_where} ({_db.name}) has no 'taxonomy'. Give the sylph-tax name of its "
                         f"lineage table (GTDB_r232 for gtdb-r232-*.syldb, FungiRefSeq-latest for "
                         f"fungi-refseq-2025-10-11-*.syldb, ...) or the path of your own table")
            # Why: viral ranks do not fit the seven d__..s__ slots of the sylph tables.
            if _tax in SYLPH_TAX_VIRAL:
                sys.exit(f"[MetaFlux] {_where}: taxonomy {_tax} is a viral taxonomy whose ranks (realm, viral "
                         f"kingdom, ...) do not fit the seven d__..s__ slots (domain ... species) of the "
                         f"sylph tables. Viral sylph databases are not supported yet; remove {_db.name} "
                         f"from references.sylph_databases")
            # Why: GlobDB r226 cannot fill the domain slot. Its lineage table
            # (globdb_r226_sylph_tax.tsv.gz) gives 754 of its genomes 'Unclassified' as
            # their first rank instead of a domain (Bacteria or Archaea). MetaFlux writes
            # the domain in the first slot of every sylph table, so rule sylph_tables
            # stops as soon as sylph has detected one of these genomes in a sample, which
            # is known only after every sample has been sketched and profiled. GlobDB
            # r232 places every genome in a domain. So GlobDB r226 is refused here, before
            # anything runs and before the lineage-table checks below (so that nobody
            # downloads the table only to be told it cannot be used):
            #   - its lineage table, by the built-in name GlobDB_r226, or by a path whose
            #     file name is the built-in one (with or without .gz). The name is
            #     compared without regard to capitals: a misspelt globdb_r226 would
            #     otherwise reach the near-match check further down, whose advice
            #     ('did you mean GlobDB_r226?') points to the very name refused here;
            #   - a database whose file name says GlobDB r226 (globdb_r226_..., read as
            #     _sylph_taxonomy_of_database reads it: any capitals, with '-', '_' or
            #     nothing between 'globdb' and 'r226'), whatever taxonomy it is paired
            #     with. Paired with another built-in taxonomy, the release check further
            #     down would stop the run too, but with the advice to use GlobDB_r226;
            #     this message says what works. Paired with a lineage table of your own,
            #     the run would start, and a renamed copy of the r226 table counts as a
            #     table of your own: the same 754 genomes would have no domain and stop
            #     the run at sylph_tables, after profiling. GlobDB r232 replaces r226, so
            #     nothing is lost by refusing the r226 database itself.
            # Left out: a database renamed so that its name no longer says r226 (such as
            # my_globdb.syldb), paired with a table of your own. Nothing in the config
            # shows what it is; if sylph detects a genome that the table gives no domain,
            # rule sylph_tables stops on it (38a_sylph_tables.py).
            _tax_file_name = Path(_tax).name       # the table's file name when _tax is a path
            _tax_is_globdb_r226 = (_tax.lower() == "globdb_r226"
                                   or _sylph_taxonomy_of_table(_tax_file_name) == "GlobDB_r226")
            _db_is_globdb_r226 = (_sylph_taxonomy_of_database(_db.name) == "GlobDB_r226")
            if _tax_is_globdb_r226 or _db_is_globdb_r226:
                sys.exit(f"[MetaFlux] {_where} ({_db.name}, taxonomy {_tax}): GlobDB r226 cannot be used. "
                         f"Its lineage table gives 754 genomes no domain (their first rank is "
                         f"'Unclassified'), and MetaFlux writes the domain in the first slot of every "
                         f"sylph table, so a run that detects one of them would stop at sylph_tables, "
                         f"after profiling. Use GlobDB r232 instead, which places every genome in a "
                         f"domain: the database globdb_r232_sylph_c200.syldb with taxonomy: GlobDB_r232")

            if _tax in SYLPH_TAX_FILES:
                # A built-in name: its table lives in references.sylph_taxonomy_dir.
                # Why: sylph-tax needs the folder to find the table behind a built-in name.
                if SYLPH_TAXONOMY_DIR is None:
                    sys.exit(f"[MetaFlux] {_where}: taxonomy {_tax} is read from references.sylph_taxonomy_dir, "
                             f"which is not set.\n" + _SYLPH_DOWNLOAD)
                # Why: a folder filled by an older sylph-tax can lack a newer table.
                _tax_file = SYLPH_TAXONOMY_DIR / SYLPH_TAX_FILES[_tax]
                if not _tax_file.is_file():
                    sys.exit(f"[MetaFlux] {_where}: taxonomy {_tax} needs {_tax_file.name} in "
                             f"{SYLPH_TAXONOMY_DIR}, and it is not there (folders made before sylph-tax 1.9.2 "
                             f"lack globdb_r232_taxonomy.tsv.gz).\n" + _SYLPH_DOWNLOAD)
                _tax_builtin = _tax       # the built-in taxonomy this entry uses
                _tax_arg = _tax
                _tax_label = _tax
            else:
                # Not a built-in name, so it must be the path of your own lineage table.
                # Why: built-in names are case-sensitive, and gtdb_r232 is an easy typo.
                _near = []
                for _builtin_name in SYLPH_TAX_FILES:
                    if _builtin_name.lower() == _tax.lower():
                        _near.append(_builtin_name)
                if _near:
                    sys.exit(f"[MetaFlux] {_where}: taxonomy {_tax!r} is not a sylph-tax name (names are "
                             f"case-sensitive); did you mean {_near[0]}?")
                # Why: anything else must be an existing table file.
                _tax_file = Path(_tax).resolve()
                if not _tax_file.is_file():
                    sys.exit(f"[MetaFlux] {_where}: taxonomy {_tax!r} is neither a sylph-tax name nor an existing "
                             f"file. Names (capitals matter): {', '.join(sorted(SYLPH_TAX_FILES))}")
                # A table given by its path can still be a copy of a built-in table (a
                # gtdb_r226_metadata.tsv.gz kept elsewhere, say) or GlobDB's own sylph
                # table. Recognised by its file name, it gets the release and family
                # checks below as if its built-in name had been given; sylph-tax is
                # still handed the path. None for a table of your own.
                _tax_builtin = _sylph_taxonomy_of_table(_tax_file.name)
                _tax_arg = str(_tax_file)
                _tax_label = _tax_file.name

            # Why: a taxonomy from another release names genomes wrongly without any warning.
            # Checked when both the database file name and the taxonomy show which
            # database they belong to, and they disagree.
            _db_taxonomy = _sylph_taxonomy_of_database(_db.name)
            if _tax_builtin is not None and _db_taxonomy is not None and _tax_builtin != _db_taxonomy:
                if _tax == _tax_builtin:
                    _tax_shown = _tax
                else:
                    _tax_shown = f"{_tax} (the {_tax_builtin} lineage table)"
                if _db_taxonomy in SYLPH_TAX_FILES:
                    sys.exit(f"[MetaFlux] {_where}: {_db.name} looks like a {_db_taxonomy} database (from its "
                             f"file name) but is paired with taxonomy {_tax_shown}. A taxonomy from another "
                             f"release names genomes wrongly without any warning (tested: GTDB_r226 names on an "
                             f"r232 profile). Use taxonomy: {_db_taxonomy}, or rename the file if its name is wrong")
                # Why: a release newer than the pinned sylph-tax has no built-in table, so
                # any built-in taxonomy would be from another release.
                sys.exit(f"[MetaFlux] {_where}: {_db.name} looks like a {_db_taxonomy} database (from its "
                         f"file name), a release that sylph-tax 1.9.2 (the version MetaFlux pins) has no "
                         f"lineage table for, but it is paired with taxonomy {_tax_shown}. A taxonomy from "
                         f"another release names genomes wrongly without any warning. Give the path of a "
                         f"lineage table made for that release as its taxonomy, or rename the file if its "
                         f"name is wrong")

            # The family of this database (GTDB, GlobDB, ...), for the family checks after
            # the loop: from its taxonomy when that is a built-in one or a copy of one,
            # otherwise from the database file name. A database you named yourself, with
            # a table of your own, has none and is left out of those checks.
            if _tax_builtin is not None:
                _syl_families.append(_sylph_family(_tax_builtin))
            else:
                _db_family = _sylph_family_of_database(_db.name)
                if _db_family is not None:
                    _syl_families.append(_db_family)

            SYLPH_DB_PATHS.append(_db)
            if _tax_arg not in SYLPH_TAXONOMY_ARGS:
                SYLPH_TAXONOMY_ARGS.append(_tax_arg)
                SYLPH_TAXONOMY_FILES.append(_tax_file)
            SYLPH_DB_LABELS.append(f"{_db.name} ({_tax_label})")

        # Why: two databases of one family (two GTDB releases, or the c 200 and c 1000
        # build of one release) share genomes and accessions: sylph then picks one copy of
        # each shared genome arbitrarily, and sylph-tax keeps only one release's names.
        # The families come from the loop above: from each taxonomy, or from the database
        # file name when the taxonomy is a table of your own, so a table given by its
        # path cannot slip past this check.
        _repeated_families = []
        for _family in _syl_families:
            if _syl_families.count(_family) > 1 and _family not in _repeated_families:
                _repeated_families.append(_family)
        if _repeated_families:
            sys.exit(f"[MetaFlux] references.sylph_databases lists two databases of the same family "
                     f"({', '.join(sorted(_repeated_families))}): two releases, or the c200 and c1000 (or "
                     f".syldb and .syl2db) build of one release. They share genomes and accessions, so sylph "
                     f"picks one copy of each shared genome arbitrarily and sylph-tax keeps only one release's "
                     f"names. Keep one (the family is read from each taxonomy or, for a lineage table of "
                     f"your own, from the database file name)")
        # Why: GTDB and GlobDB are refused in the same run. GlobDB is built on GTDB: it
        # holds every genome of the GTDB database (GTDB's species representatives),
        # with the same lineage, under its accession without the version suffix
        # (GCF_003096595 in GlobDB is GTDB's GCF_003096595.1), and adds genomes from
        # MAG catalogues. Listing both therefore loads each GTDB genome twice. The two
        # copies are identical, so sylph reports one of them, and which one can change
        # from sample to sample: the genome then ends up on two rows of
        # sylph_table.tsv, each with zeros where the other copy was reported, and
        # genome-level counts, prevalence and diversity are wrong. The pair also needs
        # more memory and finds no extra species, since GlobDB alone covers GTDB
        # (measured: 40.5 GB for GlobDB r232 alone, 66.4 GB with GTDB r232 c200 added,
        # so about 26 GB more; a c1000 GTDB build would add about a fifth of that). So
        # the run stops here, before any job, and the message says what to list instead.
        # What it reads: _syl_families, filled in the loop above. Each entry's family is
        # taken from its taxonomy (a built-in name, or a lineage table given by its path
        # under a built-in table's file name), or, for a lineage table of your own, from
        # the database file name (_sylph_family_of_database). So the check holds however
        # the taxonomy is given. It compares families, not releases, so any GTDB release
        # with any GlobDB release is refused.
        # Still allowed: a fungal database (FungiRefSeq) next to either one, since it is
        # a family of its own; and a database you named yourself with a table of your
        # own, which shows no family and is left out of this check.
        if "GTDB" in _syl_families and "GlobDB" in _syl_families:
            sys.exit("[MetaFlux] references.sylph_databases lists both a GTDB and a GlobDB database, and "
                     "the two cannot be used together. GlobDB already contains the GTDB genomes, so listing "
                     "both loads each GTDB genome twice: sylph then reports such a genome from one copy or "
                     "the other, which can split it over two rows of sylph_table.tsv, and the run needs more "
                     "memory for no extra species (about 26 GB more with GTDB r232 at c 200). List GlobDB "
                     "alone (it covers GTDB), or GTDB alone. A fungal database (FungiRefSeq) can stay next "
                     "to either one. (GTDB and GlobDB are recognised from each taxonomy or, for a lineage "
                     "table of your own, from the database file name)")

    # What rule sylph_taxprof passes before the word taxprof: the lineage-table folder,
    # or nothing when every taxonomy is a table path of your own.
    if SYLPH_TAXONOMY_DIR is not None:
        SYLPH_TAXONOMY_DIR_OPTION = ["--taxonomy-dir", str(SYLPH_TAXONOMY_DIR)]
    else:
        SYLPH_TAXONOMY_DIR_OPTION = []

    # Memory for the ONE sylph_profile job. sylph holds every database in memory: with
    # sylph 1.0.0 the measured peak was 1.01-1.11 x the database files' size on disk
    # (26.9-29.7 GB for GTDB r232 c200 + fungi, which are 26.66 GB of files). Ask for
    # 1.2 x their size + 4 GB (34,601 MB for that pair), unless the config sets a number
    # in resources.mem_mb.sylph_profile (e.g. on a cluster). It is worked out only when
    # sylph runs (profiler sylph | both): under profiler: kraken2 there is no
    # sylph_profile rule, so a sylph-only setting must never stop a Kraken2 run.
    SYLPH_PROFILE_MEM_MB = None      # profiler: kraken2 has no sylph_profile rule
    if RUN_SYLPH:
        _resources_cfg = config.get("resources") or {}
        _mem_mb_cfg = _resources_cfg.get("mem_mb") or {}
        _syl_mem_cfg = _mem_mb_cfg.get("sylph_profile")
        if _syl_mem_cfg:
            # Why: a word such as 'auto' would otherwise end in a Python traceback.
            if not str(_syl_mem_cfg).isdigit():
                sys.exit(f"[MetaFlux] resources.mem_mb.sylph_profile must be a whole number of MB, "
                         f"or null to work it out from the database files (got: {_syl_mem_cfg!r})")
            SYLPH_PROFILE_MEM_MB = int(_syl_mem_cfg)
        else:
            _syl_db_bytes = 0
            for _db in SYLPH_DB_PATHS:
                _syl_db_bytes += _db.stat().st_size
            _syl_db_mb = _syl_db_bytes // (1024 * 1024)
            SYLPH_PROFILE_MEM_MB = int(_syl_db_mb * 1.2) + 4096

    # Why: databases listed under profiler: kraken2 are easy to mistake for a sylph run.
    if PROFILER == "kraken2" and _syl_dbs_cfg:
        sys.stderr.write("[MetaFlux] warning: references.sylph_databases is set, but shotgun.profiler is "
                         "kraken2, so sylph will not run.\n")


# ────────────────────── Sample discovery ───────────────────────
# Works out the run's sample list exactly once, here, rather than letting every rule
# file glob fastq_dir independently — SAMPLES, EXTN and FASTQ_NAMING (below) are then
# just plain variables every rule file's `expand(..., sample=SAMPLES)` calls read.
# Discovery differs by source: local files are found by globbing fastq_dir for a
# {sample}_R1 / {sample}_1 naming pattern (_discover_local); a shotgun BioProject fetch
# instead asks NCBI which SRA runs belong to that BioProject (_fetch_bioproject_runs)
# and treats each run accession as a "sample".
ALLOWED_EXTENSIONS = ("fastq", "fq", "fastq.gz", "fq.gz")
BAD_CHARS = set("*#@%^/! ?&:;|<>")             # underscore allowed — SRR ids don't use it


def _fetch_bioproject_runs(bioproject: str, cache_path: Path):
    """Resolve PAIRED SRA runs for a BioProject via NCBI e-utils.
    Caches the runinfo CSV so subsequent invocations are offline."""
    if not cache_path.exists():
        sys.stderr.write(f"[MetaFlux] resolving {bioproject} via NCBI...\n")
        esearch = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            f"?db=sra&term={urllib.parse.quote(bioproject)}[BioProject]"
            "&retmax=10000&retmode=json"
        )
        with urllib.request.urlopen(esearch, timeout=60) as r:
            ids = json.load(r).get("esearchresult", {}).get("idlist", [])
        if not ids:
            sys.exit(f"[MetaFlux] no SRA records for {bioproject}")
        efetch = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=sra&id={','.join(ids)}&rettype=runinfo&retmode=text"
        )
        with urllib.request.urlopen(efetch, timeout=120) as r:
            cache_path.write_text(r.read().decode())

    # Only keep PAIRED runs — single-end metagenomes don't fit the rest of the pipeline.
    runs = []
    with open(cache_path) as f:
        for row in csv.DictReader(f):
            if row.get("Run") and row.get("LibraryLayout", "").upper() == "PAIRED":
                runs.append(row["Run"])
    return sorted(set(runs))


def _discover_local(fastq_dir: Path):
    """Glob paired FASTQs. Prefers {sample}_R1/_R2 (amplicon + our default),
    falls back to {sample}_1/_2 (raw fasterq-dump convention).
    Returns (samples, extensions, naming) where naming is '_R1' or '_1'."""
    sR, eR = glob_wildcards(str(fastq_dir / "{sample}_R1.{extn}"))
    if sR:
        return list(sR), list(eR), "_R1"
    s1, e1 = glob_wildcards(str(fastq_dir / "{sample}_1.{extn}"))
    return list(s1), list(e1), "_1"


def _samples_without_r2(fastq_dir: Path, samples, naming: str, extn: str):
    """The samples of a local run whose second-read file is missing.

    _discover_local finds the samples from their first-read files only
    ({sample}_R1.<extn>, or {sample}_1.<extn>). Every rule then reads the second-read
    file under the same naming and with the same extension (raw_fastq() below):
    {sample}_R2.<extn> next to an _R1 file, {sample}_2.<extn> next to an _1 file.
    Returns, in the order given, the samples for which that file does not exist; an R2
    file with another extension counts as missing. Empty when every pair is complete.
    """
    second_mate = "_R2" if naming == "_R1" else "_2"
    missing = []
    for sample in samples:
        r2_file = fastq_dir / f"{sample}{second_mate}.{extn}"
        if not r2_file.exists():
            missing.append(sample)
    return missing


# Resolve SAMPLES + extension + naming at parse time.
# SRA_RUNINFO_CSV is the NCBI run info of the BioProject, cached in fastq_dir by
# _fetch_bioproject_runs; rule sra_runinfo (shotgun 30_preprocess.smk) copies the rows
# of this run's samples from it to the output folder. None outside BioProject mode.
SRA_RUNINFO_CSV = None
if MODE == "shotgun" and BIOPROJECT:
    SRA_RUNINFO_CSV = FASTQ_DIR / f"{BIOPROJECT}_runinfo.csv"
    SAMPLES = _fetch_bioproject_runs(BIOPROJECT, SRA_RUNINFO_CSV)
    if ACCESSION_LIST:
        SAMPLES = [s for s in SAMPLES if s in set(ACCESSION_LIST)]
    if not SAMPLES:
        sys.exit("[MetaFlux] no samples after filtering accession_list")
    EXTN         = "fastq.gz"                  # download_sra always produces .gz
    FASTQ_NAMING = "_R1"                       # download_sra renames SRA's _1/_2 to _R1/_R2
    INPUT_MODE   = "bioproject"
else:
    _samples, _exts, FASTQ_NAMING = _discover_local(FASTQ_DIR)
    if not _samples:
        sys.exit(f"[MetaFlux] no *{FASTQ_NAMING}.* FASTQs found in {FASTQ_DIR}")
    if len(set(_exts)) != 1 or _exts[0] not in ALLOWED_EXTENSIONS:
        sys.exit(f"[MetaFlux] mixed or unsupported FASTQ extensions: {set(_exts)}")
    SAMPLES    = sorted(_samples)
    EXTN       = _exts[0]
    INPUT_MODE = "local"

    if MODE == "amplicon" and FASTQ_NAMING != "_R1":
        sys.exit(
            f"[MetaFlux] mode=amplicon requires {{sample}}_R1/_R2 naming; "
            f"found {{sample}}_1/_2 in {FASTQ_DIR}"
        )

    # Every sample needs its second-read file, named like the first and with the same
    # extension: the rules build both paths from the naming and the extension found
    # above (raw_fastq() below), and the glob looked at the first-read files only.
    # Without this check a missing R2 file showed up only later, and in shotgun mode
    # badly: under _R1/_R2 naming, the missing "<sample>_R2.fastq.gz" is an output of
    # rule download_sra, so Snakemake planned an SRA download for the local sample and,
    # as it does before every job, first deleted the job's existing outputs, among them
    # the sample's own R1 file.
    _missing_r2 = _samples_without_r2(FASTQ_DIR, SAMPLES, FASTQ_NAMING, EXTN)
    if _missing_r2:
        _second_mate = "_R2" if FASTQ_NAMING == "_R1" else "_2"
        _expected = [f"{s}{_second_mate}.{EXTN}" for s in _missing_r2]
        _listed = ", ".join(_expected[:5])
        if len(_expected) > 5:
            _listed += f" and {len(_expected) - 5} more"
        sys.exit(
            f"[MetaFlux] {len(_missing_r2)} sample(s) in {FASTQ_DIR} have no {_second_mate} file "
            f"with the extension of their {FASTQ_NAMING} file (.{EXTN}): {_listed} not found. "
            f"Every sample needs a {FASTQ_NAMING} and a {_second_mate} file with the same extension."
        )

# Sample-name sanity check — snakemake gets unhappy when wildcards contain
# special characters; fail fast with a clear message.
for _s in SAMPLES:
    if any(c in _s for c in BAD_CHARS):
        sys.exit(f"[MetaFlux] sample '{_s}' has disallowed characters")

# ── Sample names read back as numbers (amplicon and sylph: stop; Kraken2: warning) ──
# Some readers guess the type of every value, and they rewrite a sample name that
# looks like a number, a missing value or a true/false word. Two cases are refused
# here, and one gets a warning, each with its own message below:
#   - shotgun.profiler sylph | both: sylph-tax reads sylph's profile with pandas, and
#     the name is rewritten on the way, with exit code 0. Tested with sylph-tax 1.9.2 /
#     pandas 3.0.6: samples '01' and '1' were summed into ONE file (relative abundance
#     200 %), '001' became '1', and 'NA' was dropped.
#   - mode: amplicon: the rdp taxonomy step (80a_assign_taxonomy.R) reads the sequence
#     table with data.table's fread, which reads the sample names "01", "1" and "002"
#     as the numbers 1, 1 and 2, quotes and all (tested with MetaFlux's R environment),
#     so "002" would come out as sample 2 and "01" and "1" as one name. The tables
#     MetaFlux writes are read the same way afterwards: pandas (2.3.3 tested) turns the
#     sample column of stats/read_tracking.txt into numbers, R's read.table names a
#     count column "01" X01, and a metadata table keyed by such names no longer
#     matches its samples.
#   - shotgun.profiler kraken2 (a warning; the run goes on): nothing on the Kraken2
#     path reads the names back. Tested with samples '01', '1', '002', '1e5' and 'NA':
#     samples.tsv, otu_table.tsv, stats/read_tracking.txt and the MultiQC tables keep
#     every name as given, and '01' and '1' stay two samples. Whoever reads those
#     tables afterwards meets the problem above, though: pandas (2.3.1 tested) reads
#     '01' and '1' in read_tracking.txt both as 1.0, and R's read.delim renames the
#     otu_table.tsv column '01' X01.
# The number test mirrors pandas, not Python's float(): float() also accepts
# underscores ('12_3' -> 123.0), but pandas keeps '12_3', '2019_05' or '1_000' as text,
# so those names are fine. pandas is not pinned by sylph-tax, so the test errs on the
# safe side: every name that pandas 3 reads as a number is caught (a stop in amplicon
# mode and with sylph, a warning with profiler: kraken2), even when it would survive
# the round trip, like '1'. SRA run accessions (SRR10043840) always pass: they start
# with letters.

# pandas' default missing-value words (read_csv na_values). Several contain
# characters BAD_CHARS already refuses; they are kept so the list stays complete.
_PANDAS_NA = {"", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND",
              "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null"}


def _pandas_reads_as_number(name):
    """True for what pandas reads as a number: digits with an optional sign, decimal
    point and exponent ('007', '+5', '5.', '.5', '1e5'), or inf / infinity / nan in any
    capitals with an optional sign ('Infinity'). False for '12_3' or 'S001'."""
    if re.fullmatch(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?", name):
        return True
    if re.fullmatch(r"[+-]?(inf|infinity|nan)", name, flags=re.IGNORECASE):
        return True
    return False


def _pandas_rewrites(name):
    """True when pandas would change this sample name when it reads it back: a missing
    value word, true/false in any capitals, or a number (_pandas_reads_as_number)."""
    if name in _PANDAS_NA:
        return True
    if name.lower() in ("true", "false"):
        return True
    return _pandas_reads_as_number(name)


def _names_read_as_numbers(samples):
    """The sample names, in the order given, that a reader guessing types would rewrite
    (_pandas_rewrites). Empty when every name is safe. Used by the three checks below."""
    bad_names = []
    for name in samples:
        if _pandas_rewrites(name):
            bad_names.append(name)
    return bad_names


if MODE == "shotgun" and RUN_SYLPH:
    _bad_names = _names_read_as_numbers(SAMPLES)
    if _bad_names:
        sys.exit(f"[MetaFlux] shotgun.profiler: {PROFILER} cannot use these sample names: {_bad_names}. "
                 f"sylph-tax reads sample names with pandas, which rewrites names that look like numbers "
                 f"or missing values (tested: '001' becomes '1', samples '01' and '1' end up summed in one "
                 f"file, 'NA' is dropped). Rename the FASTQ files so that each name starts with a letter "
                 f"and is not a word such as NA, None, nan, inf or true (e.g. 001_R1.fastq.gz -> "
                 f"S001_R1.fastq.gz), or use profiler: kraken2.")

if MODE == "amplicon":
    _bad_names = _names_read_as_numbers(SAMPLES)
    if _bad_names:
        sys.exit(f"[MetaFlux] mode: amplicon cannot use these sample names: {_bad_names}. "
                 f"R and pandas read names that look like numbers or missing values back as numbers "
                 f"or missing values, MetaFlux's own rdp taxonomy step included (tested: '002' becomes "
                 f"2, and samples '01' and '1' become one name), so the samples would no longer match "
                 f"their reads or their metadata. Rename the FASTQ files so that each name starts with a "
                 f"letter and is not a word such as NA, None, nan, inf or true (e.g. 001_R1.fastq.gz -> "
                 f"S001_R1.fastq.gz).")

if MODE == "shotgun" and PROFILER == "kraken2":
    _bad_names = _names_read_as_numbers(SAMPLES)
    if _bad_names:
        sys.stderr.write(f"[MetaFlux] warning: these sample names look like numbers or missing values: "
                         f"{_bad_names}. MetaFlux keeps them as given, but pandas and R read them back as "
                         f"numbers or missing values when they load the tables ('01' and '1' both become 1, "
                         f"'NA' a missing value), so the samples may no longer match their metadata. "
                         f"Renaming the FASTQ files so that each name starts with a letter and is not a word "
                         f"such as NA, None, nan, inf or true avoids this (e.g. 001_R1.fastq.gz -> "
                         f"S001_R1.fastq.gz).\n")

# ── Output folders that already hold results of another profiler ──
# Snakemake decides what to run from the files in out_dir. The trimmed reads both
# profilers start from are temporary (deleted once read), so re-creating them re-runs
# every step downstream of them that already finished. Switching profiler in a
# finished out_dir can therefore do far more than the user expects; these checks stop
# or warn before anything runs. They look only at files in out_dir.
if MODE == "shotgun":

    def _sylph_sketch_file(sample):
        """The kept sylph sketch of one sample (rule sylph_sketch, 38_sylph.smk)."""
        return OUT / "02.classification" / "sylph" / "sketches" / f"{sample}.paired.sylsp"

    def _trimmed_r1_file(sample):
        """The temporary trimmed R1 reads of one sample (rule trim_adapters)."""
        return OUT / "01.preprocessing" / f"{sample}_trim_R1.fastq.gz"

    def _kraken2_report_file(sample):
        """The Kraken2 report of one sample (rule kraken2, 35_kraken2.smk)."""
        return OUT / "02.classification" / "kraken2" / f"{sample}_report.txt"

    # Why: a sylph-only run in a Kraken2 folder would re-create the trimmed reads and
    # replace the MultiQC report with one that no longer shows Kraken2, next to Kraken2
    # tables from an earlier run.
    # The test looks for 02.classification/kraken2/, not for 02.classification/ itself:
    # a sylph run keeps its own files in 02.classification/sylph/, so the parent folder
    # also exists in a folder where only sylph ever ran.
    _kraken2_results_here = ((OUT / "02.classification" / "kraken2").is_dir()
                             or (OUT / "03.abundance" / "otu_table.tsv").exists())
    if PROFILER == "sylph" and _kraken2_results_here:
        sys.exit(f"[MetaFlux] shotgun.profiler is 'sylph', but {OUT} already holds Kraken2 results "
                 f"(02.classification/kraken2/ or 03.abundance/otu_table.tsv). A sylph-only run here would "
                 f"re-create the trimmed reads and replace the MultiQC report with one that no longer shows "
                 f"Kraken2, next to Kraken2 tables from an earlier run. Use a new out_dir (or profiler: both, "
                 f"if this folder was made with profiler: both).")

    if PROFILER == "both":
        # Why: adding sylph to a FINISHED Kraken2 run needs the deleted trimmed reads,
        # so fastp would run again and then Kraken2, Bracken and every Kraken2 table.
        _would_rerun_kraken2 = []
        for _s in SAMPLES:
            _kraken2_done = _kraken2_report_file(_s).exists()
            _sketched = _sylph_sketch_file(_s).exists()
            _reads_left = _trimmed_r1_file(_s).exists()
            if _kraken2_done and not _sketched and not _reads_left:
                _would_rerun_kraken2.append(_s)
        if _would_rerun_kraken2:
            _shown = ", ".join(_would_rerun_kraken2[:10])
            if len(_would_rerun_kraken2) > 10:
                _shown += ", ..."
            sys.exit(f"[MetaFlux] Kraken2 has already finished in {OUT} for {len(_would_rerun_kraken2)} "
                     f"sample(s), and their trimmed reads were deleted after use (they are temporary files). "
                     f"sylph needs exactly those reads, so Snakemake would run fastp again and then re-run "
                     f"Kraken2, Bracken and every Kraken2 table for these samples. To add sylph to this finished "
                     f"run, use profiler: sylph with a NEW out_dir. Samples: {_shown}")

        # Why: the reverse (adding Kraken2 to a finished sylph run) is allowed, but it also
        # re-runs the sylph steps, so say so.
        _sylph_only_done = []
        for _s in SAMPLES:
            _kraken2_done = _kraken2_report_file(_s).exists()
            _sketched = _sylph_sketch_file(_s).exists()
            _reads_left = _trimmed_r1_file(_s).exists()
            if _sketched and not _kraken2_done and not _reads_left:
                _sylph_only_done.append(_s)
        if _sylph_only_done:
            sys.stderr.write(f"[MetaFlux] warning: adding Kraken2 to a finished sylph run in {OUT}: the trimmed "
                             f"reads are re-created, so sylph_sketch and the sylph steps after it run again too "
                             f"(same results: sketches are made with one thread).\n")

    # Why: sylph tables left from an earlier run are no longer updated under kraken2.
    if PROFILER == "kraken2" and (OUT / "03.abundance" / "sylph_table.tsv").exists():
        sys.stderr.write(f"[MetaFlux] warning: {OUT} holds sylph results from an earlier run "
                         f"(03.abundance/sylph_table.tsv); with profiler: kraken2 they are left as they are "
                         f"and no longer updated.\n")

# The one-line summary every run prints before anything starts. In shotgun mode it also
# names the profiler, so a log shows at a glance which chain made the tables. The
# amplicon line stays word for word as before (the docs quote it).
if MODE == "shotgun":
    _profiler_part = f", profiler={PROFILER}"
else:
    _profiler_part = ""
sys.stderr.write(
    f"[MetaFlux v2.7.0] mode={MODE}{_profiler_part}, input={INPUT_MODE}, "
    f"{len(SAMPLES)} sample(s) in {FASTQ_DIR}\n"
)
# When sylph runs, a second line names its databases (with the taxonomy of each) and
# the memory the one sylph_profile job will ask for, so a log shows both at a glance.
if MODE == "shotgun" and RUN_SYLPH:
    sys.stderr.write(f"[MetaFlux] sylph databases: {', '.join(SYLPH_DB_LABELS)}; "
                     f"sylph_profile asks for {SYLPH_PROFILE_MEM_MB:,} MB\n")


# ────────────────────── Path helpers (shared) ──────────────────
def raw_fastq(sample: str, read: int) -> str:
    """Resolve a sample's raw FASTQ path for read 1 or 2.

    Built from what sample discovery found above: the run's naming (FASTQ_NAMING,
    _R1/_R2 or _1/_2) and the run's one extension (EXTN: fastq.gz, fq.gz, fastq or
    fq), so the path names exactly the files discovery saw; the R2 files were checked
    there as well (_samples_without_r2). In BioProject mode the files do not exist yet:
    EXTN is then fastq.gz and the naming _R1, which gives the paths rule download_sra
    writes, so Snakemake runs the download first. Before 2.7.0 the path was always
    .fastq.gz or .fastq, so .fq and .fq.gz files passed the start-up check and were
    then not found.
    """
    if read == 1:
        mate = FASTQ_NAMING
    else:
        mate = "_R2" if FASTQ_NAMING == "_R1" else "_2"
    return str(FASTQ_DIR / f"{sample}{mate}.{EXTN}")


def raw_r1(sample: str) -> str:
    return raw_fastq(sample, 1)


def raw_r2(sample: str) -> str:
    return raw_fastq(sample, 2)


# ────────────────── Shotgun-only chain helpers ─────────────────
# Preprocessing chain: raw → (phix) → (host) → fastp. Each function picks the
# correct upstream stage so the consumer rule doesn't have to know what ran before.
if MODE == "shotgun":
    def fastp_upstream(wildcards):
        s = wildcards.sample
        if HOST_GENOMES:
            return {
                "r1": str(OUT / "01.preprocessing" / f"{s}_dehost_R1.fastq.gz"),
                "r2": str(OUT / "01.preprocessing" / f"{s}_dehost_R2.fastq.gz"),
            }
        if REMOVE_PHIX:
            return {
                "r1": str(OUT / "01.preprocessing" / f"{s}_dephix_R1.fastq.gz"),
                "r2": str(OUT / "01.preprocessing" / f"{s}_dephix_R2.fastq.gz"),
            }
        return {"r1": raw_r1(s), "r2": raw_r2(s)}

    def host_upstream(wildcards):
        s = wildcards.sample
        if REMOVE_PHIX:
            return {
                "r1": str(OUT / "01.preprocessing" / f"{s}_dephix_R1.fastq.gz"),
                "r2": str(OUT / "01.preprocessing" / f"{s}_dephix_R2.fastq.gz"),
            }
        return {"r1": raw_r1(s), "r2": raw_r2(s)}


# ────────────────── Amplicon-only chain helper ─────────────────
# Cutadapt reads from the PhiX-filtered stage when PhiX removal is on, otherwise
# straight from the raw FASTQs — so trim_primers doesn't hard-code the upstream.
if MODE == "amplicon":
    def primer_trim_upstream(wildcards):
        s = wildcards.sample
        if REMOVE_PHIX:
            return {
                "r1": str(OUT / "02.no_phix" / f"{s}_R1.fastq.gz"),
                "r2": str(OUT / "02.no_phix" / f"{s}_R2.fastq.gz"),
            }
        return {"r1": raw_fastq(s, 1), "r2": raw_fastq(s, 2)}


# ────────────────────── rule all targets ───────────────────────
# Snakemake builds only what it is asked to build, starting from a target file and
# working backwards through whatever rules produce it. `rule all` in the Snakefile
# (`input: all_targets()`) is what gets asked for on a plain `snakemake` invocation
# with no specific file named on the command line, so the two functions below are, in
# effect, the definition of "a complete run" for each mode: every file listed here
# (and everything upstream of it in the DAG) gets built; anything NOT listed here does
# not, even if some rule in the workflow is capable of producing it. Adding a new
# final output to the pipeline means adding its path to the relevant list here, or
# `snakemake` will happily finish without ever having produced it.
def _amplicon_targets():
    """Default target list for mode=amplicon — the files `rule all` requests for an amplicon run."""
    targets = [
        # Raw FASTQ symlinks (01.reads/ — visibility only)
        *expand(OUT / "01.reads" / "{sample}_R{r}.fastq.gz", sample=SAMPLES, r=[1, 2]),
    ]
    # PhiX-removed FASTQs and their read count exist only when PhiX removal runs.
    if REMOVE_PHIX:
        targets += [
            *expand(OUT / "02.no_phix" / "{sample}_R{r}.fastq.gz", sample=SAMPLES, r=[1, 2]),
            OUT / "stats" / "02.nophix_reads.counts",
        ]
    targets += [
        # Preprocessing outputs
        *expand(OUT / "03.stripped" / "{sample}_R{r}.fastq.gz", sample=SAMPLES, r=[1, 2]),
        # Read count summaries
        OUT / "stats" / "01.raw_reads.counts",
        OUT / "stats" / "03.stripped_reads.counts",
        # Falco QC (per sample, per direction, per stage — 'nophix' only if REMOVE_PHIX;
        # 'filtered' profiles the reads after filterAndTrim, see FALCO_STAGES)
        *expand(OUT / "stats" / "falco" / "{sample}_R{r}_{stage}",
                stage=FALCO_STAGES, sample=SAMPLES, r=[1, 2]),
        # TruncLen decision
        OUT / "stats" / "trunclen.json",
        # DADA2 quality diagnostic plots
        OUT / "stats" / "dada2" / "stripped_read_R1_qual_plot.png",
        OUT / "stats" / "dada2" / "stripped_read_R2_qual_plot.png",
        OUT / "stats" / "dada2" / "stripped_read_R1_qual_plot.pdf",
        OUT / "stats" / "dada2" / "stripped_read_R2_qual_plot.pdf",
        # DADA2 filterAndTrim
        *expand(OUT / "04.filtered" / "{sample}_R1_filt.fastq.gz", sample=SAMPLES),
        *expand(OUT / "04.filtered" / "{sample}_R2_filt.fastq.gz", sample=SAMPLES),
        # DADA2 error model (rules choose_error_model, learn_errors, error_model_report
        # and check_error_model in 60_dada2.smk): the choice of error function, the two
        # models, the record of how their learning ended, the report and the verdict of
        # the check. The choice and the models are read by later steps anyway; the
        # record, the report and the verdict are asked for here because Snakemake makes
        # a missing file only when something asks for it.
        # The verdict is the important one: as a target it makes sure that an
        # acceptance takes effect. After a stop, a code added to accept_unconverged
        # changes no param and no file; the missing verdict, asked for here, makes the
        # check run again and, through it (dada_seqtab takes the verdict as an input),
        # dada_seqtab and the steps after it, even when nothing else would make them run.
        # Not asked for: stats/dada2/quality_values.tsv, the table of every sample's
        # quality values that choose_error_model writes next to the choice for people
        # to read (no step reads it). As a target, deleting it would make
        # choose_error_model run again and, through the choice, the learning and every
        # step after it; now a deleted copy comes back whenever choose_error_model
        # runs again for another reason.
        # In an output folder made with v2.6.1 or earlier these files do not exist, so
        # the choice, learning, the report, the check and dada_seqtab with every step
        # after it run once there, whatever --rerun-triggers says. So does dada_filter,
        # for every sample: the choice needs the quality values it now writes to a file
        # of its own (stats/dada2/{sample}.quality_values.json), which such a folder
        # lacks, and Snakemake makes the missing inputs of a step that has to run. That
        # file is not asked for here: as a target, deleting it would filter that sample
        # again, and through the new filtered reads learn the models again.
        OUT / "stats" / "dada2" / "error_model_choice.json",
        OUT / "05.dada2" / "error_model_R1.rds",
        OUT / "05.dada2" / "error_model_R2.rds",
        OUT / "stats" / "dada2" / "error_model.json",
        *ERROR_MODEL_REPORT.values(),
        OUT / "stats" / "dada2" / "error_model_check.txt",
        # DADA2 core
        OUT / "05.dada2" / "seqs.fasta",
        OUT / "05.dada2" / "seqtab_head_seqs.txt",
        OUT / "05.dada2" / "seqtab_head_names.txt",
        OUT / "05.dada2" / "read.counts",
        # ASV length distribution stats + filter
        OUT / "stats" / "dada2" / "asv_length_stats.json",
        OUT / "stats" / "dada2" / "asv_length_hist.png",
        # Taxonomy
        # The report of the reference check (rule check_taxonomy_reference in
        # 10_refdb.smk). assign_taxonomy already takes it as an input; it is asked for
        # here as well because of --rerun-triggers mtime. Under that setting Snakemake
        # makes a new file only when something asks for it, and an input of a rule
        # whose outputs already exist is not enough: an output folder made before the
        # check existed would then never run it, and would keep its old taxonomy
        # tables without anyone noticing. The same holds, under any setting, for a
        # folder whose Snakemake records are missing (one run from another checkout,
        # for example). As a target, the report is made in every folder, and
        # assign_taxonomy reruns once after it.
        OUT / "stats" / "taxonomy_reference_check.json",
        OUT / "06.taxonomy" / "asv_table.txt",
        OUT / "06.taxonomy" / "asv_table_seqs.txt",
        OUT / "06.taxonomy" / "taxon_seq_table.txt",
        # Every ASV that reached the taxonomy filter, removed ones included (same rule
        # as the three tables above, so it adds no job).
        OUT / "06.taxonomy" / "asv_table_unfiltered.txt",
        # Combined read-tracking table
        OUT / "stats" / "read_tracking.txt",
        # MultiQC aggregate
        OUT / "multiqc" / "multiqc_report.html",
    ]
    # The orientation table of trim_primers, one per sample, only under orientation:
    # mixed (see "The orientation table" above rule trim_primers in 30_preprocess.smk).
    # No rule reads it. It is asked for here because Snakemake makes a missing file
    # only when the run asks for it, or when a step that has to run anyway needs it:
    # an output folder trimmed with mixed by MetaFlux v2.5.0 or earlier has no table,
    # so asking for it makes trim_primers run again there, with every step after it,
    # whether or not Snakemake has records of that folder and whatever
    # --rerun-triggers says. That is what brings the orientation fix to such a folder.
    # Under fixed nothing is added, so a fixed run asks for exactly the files it asked
    # for before.
    if ORIENTATION == "mixed":
        targets += [
            *expand(OUT / "stats" / "orientation" / "{sample}.tsv", sample=SAMPLES),
        ]
    # COI only: the screens' measurements (rule coi_screens) and the two tables the
    # taxonomy step writes from them (same rule as the tables above, so the last two
    # add no job).
    if COI_SCREENS:
        targets += [COI_SCREENS_TSV, BACTERIAL_COX1_ASVS, COI_ASV_FLAGS]
    # Optional 16S phylogeny (stage 85). ONE target is registered, and it is the QC
    # report rather than the tree — which needs explaining, because it looks like the
    # tree has been left unregistered by mistake.
    #
    # The reason is the spec's requirement that a run with fewer than 4 eligible ASVs
    # produce a documented skip rather than a crash: 3 sequences cannot make a
    # meaningful tree. That decision depends on a number nobody knows until taxonomy
    # has finished, but this list is built at PARSE time, before anything has run. Ask
    # for the tree here and a legitimate skip ends the run with a missing-output error.
    #
    # So phylo_input is a Snakemake *checkpoint* — a rule after which Snakemake re-reads
    # the situation and works out the rest of the graph from what that rule actually
    # produced. phylo_qc's input list is then a function (see 85_phylogeny.smk): with 4
    # or more ASVs it asks for the alignment, tree, and params file, which is what pulls
    # that whole chain into the run; with fewer, it asks for none of them and records
    # the skip instead. Every file in the spec's 07.phylogeny/ layout is still produced
    # on any normal run — it arrives as a dependency of this one target rather than as
    # a target itself.
    #
    # Practical consequence worth knowing: because the tree is not itself a target,
    # deleting it while phylogeny_qc.json survives will not trigger a rebuild on its
    # own. Delete the QC report too, or re-run with `snakemake -R phylo_export`.
    if PHYLO_ENABLED:
        targets += [
            OUT / "stats" / "phylogeny" / "phylogeny_qc.json",
        ]
    return targets


def _shotgun_targets():
    """Default target list for mode=shotgun — the files `rule all` requests for a shotgun run."""
    # The fastp report of every sample: the read cleaning runs whichever profiler is
    # chosen.
    out = [
        *expand(OUT / "01.preprocessing" / "{s}_fastp.json",          s=SAMPLES),
    ]
    # Kraken2 + Bracken (profiler kraken2 or both). Kraken2 and the k-mer evidence step
    # write to 02.classification/kraken2/, Bracken and the OTU table to 03.abundance/.
    if RUN_KRAKEN2:
        out += [
            *expand(OUT / "02.classification" / "kraken2" / "{s}_report.txt",           s=SAMPLES),
            *expand(OUT / "02.classification" / "kraken2" / "{s}_output.txt",           s=SAMPLES),
            *expand(OUT / "02.classification" / "kraken2" / "{s}_R1.fastq.gz",          s=SAMPLES),
            *expand(OUT / "02.classification" / "kraken2" / "{s}_R2.fastq.gz",          s=SAMPLES),
            # k-mer evidence: requested unconditionally, so the evidence table and plot
            # exist on every shotgun run even when the gate is switched off. Asking for
            # these also builds the gated report (same rule, three outputs), which is
            # what makes "diff it before you trust it" possible.
            *expand(OUT / "02.classification" / "kraken2" / "{s}_species_evidence.tsv", s=SAMPLES),
            *expand(OUT / "02.classification" / "kraken2" / "{s}_report_gated.txt",     s=SAMPLES),
            *expand(OUT / "stats" / "kmer_evidence" / "{s}_evidence.png",               s=SAMPLES),
            *expand(OUT / "03.abundance" / "{s}_report.txt",                            s=SAMPLES),
            *expand(OUT / "03.abundance" / "{s}_output.txt",                            s=SAMPLES),
            OUT / "03.abundance" / "otu_table.tsv",
        ]
    # sylph (profiler sylph or both): the raw sylph profile, the per-genome tables made
    # from it, and the per-sample summary that MultiQC shows.
    if RUN_SYLPH:
        out += [
            OUT / "03.abundance" / "sylph_profile.tsv",
            OUT / "03.abundance" / "sylph_table.tsv",
            OUT / "03.abundance" / "sylph_table.genome_copies.tsv",
            OUT / "03.abundance" / "sylph_table.biom",
            OUT / "03.abundance" / "sylph_genomes.tsv",
            OUT / "stats" / "sylph" / "sylph_summary.tsv",
        ]
    # Shared by every profiler: the read-tracking table (written by
    # aggregate_read_counts in 80_stats.smk when Kraken2 runs, by sylph_read_tracking
    # in 38_sylph.smk under profiler: sylph), the MultiQC report and the sample manifest.
    out += [
        OUT / "stats" / "read_tracking.txt",
        OUT / "multiqc" / "multiqc_report.html",
        OUT / "samples.tsv",
    ]
    # BioProject mode only: NCBI's run info of each sample, next to samples.tsv (rule
    # sra_runinfo in 30_preprocess.smk). Local reads come with no run info.
    if INPUT_MODE == "bioproject":
        out.append(OUT / "sra_runinfo.tsv")
    # Per-taxon extracted reads — only added when extract_taxa is non-empty.
    for taxon in EXTRACT_TAXA:
        # Slugify for clean wildcards; map back to the scientific name at runtime.
        slug = taxon.lower().replace(" ", "_")
        out.extend(expand(OUT / "04.extracted_reads" / f"{{s}}_{slug}_R1.fastq.gz", s=SAMPLES))
        out.extend(expand(OUT / "04.extracted_reads" / f"{{s}}_{slug}_R2.fastq.gz", s=SAMPLES))
    return out


def all_targets():
    return _amplicon_targets() if MODE == "amplicon" else _shotgun_targets()
