# Amplicon length probe — only when amplicon.expected_length == "auto".
#
# pcr mode (16S, 18S, rpoB):    two-pass cutadapt against a full-length reference
#                    (SILVA / SILVA-Euk / FROGS) — keep reference sequences that
#                    contain both the fwd primer and revcomp(rev).
#                    Surviving trimmed sequences = the in-silico PCR products.
#                    16S and rpoB add a third pass (pack field
#                    probe_exclude_second_site): products that still hold a second
#                    full-length forward-primer site are left out of the statistics,
#                    because their start is not the real forward-primer site (see
#                    40a_amplicon_probe.py). The share left out depends on the primers:
#                    on SILVA 144, 6.3 % of the 16S products with 341F/805R (with
#                    them the 95th percentile of the product lengths is 582 bp,
#                    without them 429 bp), 0.69 % with 799F/1175R (V5-V7) and 0.15 %
#                    with 515F/806R (V4); on FROGS, 17 % of the rpoB products.
#
# direct mode (ITS, gyrB): measure lengths directly from a reference that is
#                    ALREADY amplicon-length — UNITE UCHIME's pre-extracted
#                    ITS1/ITS2 subregions (ITS), or DD7RZ8's pre-trimmed
#                    in-silico amplicons (gyrB). No primer binding sites needed;
#                    cutadapt is not used. For ITS this also avoids the unreliable
#                    in-silico PCR approach, where primers (ITS1F, ITS4) bind in
#                    flanking rRNA regions absent from UNITE sequences.
#
# Both modes compute the same length distribution statistics and write a JSON;
# downstream pick_trunclen reads probe_length_stat from config to select which
# statistic to use as expected_length. Two other rules read this same JSON:
# dada_filter (ITS only, to derive its per-read min_len floor) and
# dada_length_filter (to size its ASV-length keep window) — see 60_dada2.smk.
#
# Output is cached under refdb/cache/ and survives across pipeline reruns.
# Filename encodes amplicon type, reference tag, and a hash of both primer
# sequences, so the probe step is skipped whenever those three inputs are unchanged.

rule amplicon_probe:
    input:
        ref_fasta = PROBE_REF_FASTA,
        fwd       = PRIMER_FWD,
        rev       = PRIMER_REV,
    output:
        json      = PROBE_JSON,
        amplicons = PROBE_AMPLICONS_FA,
    params:
        probe_mode  = PROBE_MODE,
        max_err     = config["amplicon"]["cutadapt"]["max_error_rate"],
        pcr_min_len = 30,                       # broad floor for PCR mode; full distribution reported anyway
        amp_type    = AMPLICON_TYPE,
        primer_hash = PRIMER_HASH,
        ref_tag     = PROBE_REF_TAG,
        # lineages left out of the length statistics (pack field probe_exclude_taxa)
        exclude_taxa = PROBE_EXCLUDE_TAXA,
        # true: also leave out products that hold a second full-length forward-primer
        # site (pack field probe_exclude_second_site; 16S and rpoB)
        exclude_second_site = PROBE_EXCLUDE_SECOND_SITE,
    log:
        LOGS / "amplicon_probe.log",
    conda:
        "../../envs/cutadapt.yaml"
    threads: lambda wc: threads_for("cutadapt")
    resources:
        mem_mb = lambda wc: mem_mb_for("cutadapt"),
    script:
        "../../scripts/amplicon/40a_amplicon_probe.py"
