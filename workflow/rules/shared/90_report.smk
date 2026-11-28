# Aggregate QC across upstream rule outputs via MultiQC — the very last rule
# in the pipeline, for EITHER mode, and shared by both.
#
# This file is included last in the Snakefile, after whichever mode's rule
# files (rules/amplicon/*.smk or rules/shotgun/*.smk) were pulled in — see the
# comment in the Snakefile itself. That ordering matters because the two
# functions below (_multiqc_inputs / _multiqc_scan_dirs) branch on MODE and
# list the exact stats/log files the ACTIVE mode's rules produce (falco,
# cutadapt, bowtie2 and the DADA2 error-model section for amplicon; fastp,
# kraken2, bracken, sylph, BBDuk/BBMap for shotgun) — those rules need to
# already exist in the DAG for Snakemake to know how to build their
# outputs, which is only guaranteed once this file
# comes after them. Separately, at RUN time, the MultiQC tool itself also
# walks the directories named in scan_dirs looking for anything else it
# recognizes: inputs[] is what tells Snakemake's dependency graph which files
# must exist first; scan_dirs is what tells MultiQC where to look once they do.
#
# Because this file works for either mode, nothing below should assume an
# amplicon-only or shotgun-only file exists outside of the two MODE branches
# in _multiqc_inputs/_multiqc_scan_dirs — that's the only place the two modes
# are told apart.
#
# Inputs and scan dirs are mode-dependent: amplicon path adds falco, cutadapt,
# bowtie2 (PhiX) logs and the section on DADA2's error models; shotgun path adds
# fastp, BBDuk PhiX stats, (when host_genomes is set) BBMap host-removal stats, and
# then whatever the chosen profiler (shotgun.profiler) writes: the Kraken2 and
# Bracken reports, the sylph summary table, or both.

def _multiqc_inputs():
    """Resolve MultiQC inputs based on MODE — only the files actually produced
    by the active workflow are listed here."""
    if MODE == "amplicon":
        out = {
            # One Falco report per sample, read direction and stage (FALCO_STAGES in
            # 00_common.smk: raw, nophix when PhiX removal runs, stripped, and filtered,
            # the reads after filterAndTrim that the error models are learned from).
            "falco": expand(
                OUT / "stats" / "falco" / "{sample}_R{r}_{stage}" / "fastqc_data.txt",
                stage=FALCO_STAGES, sample=SAMPLES, r=[1, 2],
            ),
            "cutadapt_json": expand(
                OUT / "stats" / "cutadapt" / "{sample}.{pass_}.cutadapt.json",
                sample=SAMPLES, pass_=["passA_5prime", "passA_3prime"],
            ),
        }
        # bowtie2 PhiX logs exist only when PhiX removal runs.
        if REMOVE_PHIX:
            out["rm_phix_logs"] = expand(LOGS / "rm_phix" / "{sample}_phixFilter.log", sample=SAMPLES)
        # The "DADA2 error model" section: two tables and four figures that
        # error_model_report (60_dada2.smk) writes into stats/dada2/multiqc/ (see
        # _error_model_report_files in 00_common.smk). As inputs they make MultiQC wait
        # for the report, but not for check_error_model, so with --keep-going a run
        # that the check stops still gets a MultiQC report with this section, which is
        # the user's evidence for accepting the model. A stop before the report
        # (choose_error_model, or learn_errors itself) leaves no MultiQC report.
        out["error_model"] = [
            ERROR_MODEL_REPORT[key]
            for key in ("mqc_summary", "mqc_fit_table", "mqc_fit_r1", "mqc_fit_r2",
                        "mqc_convergence", "mqc_quality")
        ]
    else:  # shotgun
        # fastp runs whichever profiler is chosen (shotgun.profiler).
        out = {
            "fastp":   expand(OUT / "01.preprocessing" / "{s}_fastp.json", s=SAMPLES),
        }
        # The Kraken2 and Bracken reports exist only when Kraken2 runs (profiler
        # kraken2 or both): Kraken2's in 02.classification/kraken2/, Bracken's in
        # 03.abundance/.
        if RUN_KRAKEN2:
            out["kraken"]  = expand(OUT / "02.classification" / "kraken2" / "{s}_report.txt", s=SAMPLES)
            out["bracken"] = expand(OUT / "03.abundance" / "{s}_report.txt", s=SAMPLES)
        # The sylph summary table, shown by MultiQC as a custom-content table
        # (profiler sylph or both).
        if RUN_SYLPH:
            out["sylph"] = OUT / "stats" / "sylph" / "sylph_summary_mqc.tsv"
        if REMOVE_PHIX:
            out["dephix_stats"] = expand(OUT / "01.preprocessing" / "{s}_dephix_stats.txt", s=SAMPLES)
        if HOST_GENOMES:
            out["dehost_stats"] = expand(OUT / "01.preprocessing" / "{s}_dehost_stats.txt", s=SAMPLES)
    return out


def _multiqc_scan_dirs():
    """Directories MultiQC walks. Kept distinct from _multiqc_inputs because
    MultiQC accepts either explicit files or directory trees on the CLI; we use
    directories for cleaner sample naming and let inputs[] enforce the DAG."""
    if MODE == "amplicon":
        dirs = [
            OUT / "stats" / "falco",
            OUT / "stats" / "cutadapt",
        ]
        if REMOVE_PHIX:
            dirs.append(LOGS / "rm_phix")
        # The section on DADA2's error models (inputs above). Only this subfolder of
        # stats/dada2/ is scanned: it holds exactly the six files of the section, and
        # nothing else in stats/dada2/ (the report's own tables and figures, the
        # per-sample filter statistics) is meant for MultiQC. The folder always exists
        # when MultiQC runs, because its files are inputs. multiqc_config.yaml gives
        # the section its name, descriptions and order.
        dirs.append(OUT / "stats" / "dada2" / "multiqc")
        return dirs
    # Shotgun. Only folders the chosen profiler actually fills are listed: MultiQC
    # stops with an error on a scan folder that does not exist. The rule records the
    # list as a parameter, so a different list re-runs MultiQC in a finished run.
    # For Kraken2 the scan folder is 02.classification/kraken2/, never its parent
    # 02.classification/, which also holds sylph's files (see below). The kraken2/
    # folder also holds the k-mer evidence step's gated copy of each report
    # (<sample>_report_gated.txt), which MultiQC would show as a second Kraken2 sample;
    # multiqc_config.yaml leaves it out by its sample name.
    dirs = [OUT / "01.preprocessing"]
    if RUN_KRAKEN2:
        dirs += [OUT / "02.classification" / "kraken2", OUT / "03.abundance"]
    # stats/sylph holds only the summary table MultiQC should show. The sylph-tax
    # files in 02.classification/sylph/ are deliberately NOT scanned: MultiQC's own
    # sylph-tax module would pick them up and present genome copies as if they were read
    # shares. Checked with MultiQC 1.35; envs/multiqc.yaml is not pinned to it, so a
    # later MultiQC could behave differently. stats/sylph is scanned only when sylph
    # runs, so sylph files left over from an earlier run never reach a Kraken2-only
    # report.
    if RUN_SYLPH:
        dirs.append(OUT / "stats" / "sylph")
    return dirs


# Runs the MultiQC tool once over every stats/log directory listed in
# scan_dirs, and writes one aggregate HTML report (plus its accompanying
# multiqc_data/ directory of parsed tables) — the single-file summary a
# human actually looks at after a run finishes. This is the last rule in the
# DAG for either mode: rule all (all_targets() in 00_common.smk) lists
# multiqc_report.html as a target for both amplicon and shotgun runs, so
# nothing downstream of this rule exists.
rule multiqc:
    input:
        **_multiqc_inputs(),
        mqc_config = workflow.basedir + "/multiqc_config.yaml",
    output:
        report = OUT / "multiqc" / "multiqc_report.html",
        data   = directory(OUT / "multiqc" / "multiqc_data"),
    params:
        outdir     = OUT / "multiqc",
        scan_dirs  = _multiqc_scan_dirs(),
        mqc_config = workflow.basedir + "/multiqc_config.yaml",
        # -d --dirs-depth 1 prefixes every sample name with its immediate parent
        # directory (e.g. '01.preprocessing | SRR123_fastp'; for a Kraken2 report in
        # 02.classification/kraken2/ the prefix is 'kraken2'), making the regex
        # patterns in multiqc_config.yaml unambiguous and insensitive to whether
        # a module derives its name from the filename or from file content.
        # Amplicon mode does not need this because its modules use filename-based
        # naming consistently and the existing regexes already work without -d.
        dirs_flag  = "-d --dirs-depth 1" if MODE == "shotgun" else "",
    log:
        LOGS / "multiqc.log",
    conda:
        "../../envs/multiqc.yaml"
    threads: lambda wc: threads_for("multiqc")
    resources:
        mem_mb = lambda wc: mem_mb_for("multiqc"),
    shell:
        # Falco output is FastQC-format, so MultiQC reads it with its FastQC
        # module, which MultiQC 1.35 titles "Falco" when every report comes from
        # Falco — expected behavior. The amplicon side uses regex renames in
        # multiqc_config.yaml to give each stage a readable label.
        """
        mkdir -p {params.outdir}
        multiqc {params.scan_dirs} \
                {params.dirs_flag} \
                --config {params.mqc_config} \
                --outdir {params.outdir} \
                --force \
                > {log} 2>&1
        """
