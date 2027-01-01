# Running MetaFlux

MetaFlux is launched with `snakemake`. Everything that varies between runs lives
in the config file, so the command line stays short and looks the same for both
modes.

## Run from the repository root

The Snakefile resolves `configfile: "config/config.yaml"` against the directory the
command was launched from, not against its own location. Two more lookups behave
the same way: `references.refdb_root` defaults to the relative path `refdb`, and
user-supplied marker packs are read from `config/markers/`. Launching from
somewhere else silently changes where all three point.

Paths inside the config (`input.fastq_dir`, `output.out_dir`, `references.kraken_db`,
the primer FASTAs) are best given as absolute paths, which makes them immune to this.

## The two commands

```bash
# Always preview the plan first
snakemake --sdm conda --cores 16 --configfile config/config.yaml --dry-run

# Execute
snakemake --sdm conda --cores 16 --configfile config/config.yaml
```

A dry run (`--dry-run`, or `-n`) builds the job list and prints it without running
any job. MetaFlux still does what it does at every start-up: it creates `fastq_dir` if
it is missing and, in BioProject mode, fetches the run table from NCBI once and caches
it there. Do a dry run before every run: MetaFlux does most of its checks while the
workflow is read, before any job starts. A dry run therefore
catches, among others:

- `mode` set to something other than `amplicon` or `shotgun`;
- an `amplicon.type` that matches no marker pack;
- primer FASTAs that do not exist (amplicon), or a `kraken_db` (shotgun with Kraken2) or sylph database (shotgun with sylph) that does not exist;
- a config still using the retired `include_pattern` / `exclude_pattern` filter keys;
- a keep/discard token that can never match the run's taxonomy strings, such as
  `k__Bacteria` from a config written for MetaFlux v2.4.0 or earlier (now `d__Bacteria`);
- a marker pack in `config/markers/` written for MetaFlux v2.4.0 or earlier, which has no
  `reference_values` (a later copy passes, so copy the shipped pack again after an upgrade);
- ITS combined with `length_filter.mode: auto` but a manual `expected_length`, which would otherwise crash *after* the full DADA2 run.

While reading the workflow, MetaFlux also prints a banner line to stderr:

```text
[MetaFlux v2.7.2] mode=amplicon, input=local, 24 sample(s) in /data/fastq
```

Before it, an amplicon run prints a line saying whether the organelle filter is on, and
a 16S run one more naming the SILVA release in use — the quickest check that
`references.silva.release` and `amplicon.taxonomy.silva_other` were picked up:

```text
[MetaFlux] organelle filter: on — ASVs that Metaxa2 calls mitochondria or chloroplast are removed
[MetaFlux] 16S reference: SILVA 144 (silva_other: verbatim; trainset silva_nr99_v144_toGenus_7rank_other-verbatim_trainset.fa.gz)
```

Checking that the sample count is the expected one costs nothing and catches a
mistyped `fastq_dir` or a mate-naming mismatch before a long run starts.

!!! note "`--configfile` is optional"

    The Snakefile already loads `config/config.yaml`. Passing `--configfile` makes
    the choice explicit, and is how a different config — one per marker, or one per
    project — is selected.

## `--sdm conda` and `--conda-prefix`

`--sdm conda` is short for `--software-deployment-method conda`. It tells Snakemake
to build each rule's own conda environment from the YAML files in
`workflow/envs/` and to run that rule inside it. Only Snakemake itself has to be
installed by hand; DADA2, Cutadapt, Kraken2, Bracken and the rest are installed by
the workflow on first use. Leaving the flag out makes every rule run against
whatever happens to be on `PATH`, which is exactly what the per-rule environments
exist to avoid.

The environments are built once and then reused. By default they go into
`.snakemake/conda/` inside the working directory, which is why running from the
repository root keeps reusing the same ones. `--conda-prefix` moves them somewhere
else:

```bash
snakemake --sdm conda --conda-prefix ~/.metaflux-envs --cores 16
```

That is useful when several checkouts, several users, or several working
directories should share one set of environments instead of each building its own —
they are a few gigabytes in total, and building them takes minutes.

!!! tip "Pre-build the environments"

    `--conda-create-envs-only` builds every environment and stops. Handy before a
    cluster run, so the compute nodes are not each waiting on conda, and on
    machines where the network is only reachable from the login node.

## Useful patterns

```bash
# Override the mode without editing the config
snakemake --sdm conda --cores 16 --config mode=shotgun

# Cap concurrent memory (e.g. memory-bound steps)
snakemake --sdm conda --cores 16 --resources mem_mb=32000

# Resume after an interruption
snakemake --sdm conda --cores 16 --rerun-incomplete

# Cluster execution: supply a profile (e.g. SLURM) — per-rule threads/mem_mb are honoured
snakemake --sdm conda --profile <slurm-profile>
```

**Overriding the mode.** `--config mode=shotgun` replaces the top-level `mode` key
for that invocation only; the file on disk is untouched and every other setting
still comes from it. The shotgun section of the config has to be filled in for this
to work — `references.kraken_db` in particular, which is checked while the workflow
is read. Nested settings (`amplicon.type`, for instance) cannot be reached with a dotted
key — `--config` only accepts plain top-level identifiers — but their block can be
given as inline YAML: `--config 'amplicon={type: ITS}'`. The block is merged into
the config key by key, as a run config is, so this changes `amplicon.type` and
nothing else in `amplicon`. Its values are read as YAML reads them in a config file:
`false` switches a setting off and `3` is a number. Keeping one config file per
marker and selecting it with `--configfile` is clearer.

!!! warning "Give each mode its own `out_dir`"

    Both modes write `stats/read_tracking.txt` and `multiqc/multiqc_report.html`.
    Running the second mode into the first mode's output directory overwrites them.
    The same applies to running two markers into one directory: the ASV files in
    `05.dada2/` are not named after the marker.

**Limiting concurrency.** `--cores` is the total CPU budget on the machine; a rule
asking for more threads than that is scaled down to fit. Lowering `--cores` is
therefore the way to run fewer heavy jobs side by side. Memory is capped
separately: every heavy rule declares a `mem_mb` — from `resources.mem_mb.*` in the
config, except Kraken2 and `sylph_profile`, whose figures are computed while the
workflow is read — so `--resources mem_mb=32000` lets Snakemake start jobs only while
their declared memory still fits in 32 GB. This matters most for Kraken2 with
`shotgun.kraken.memory_mapping: false`, where every concurrent process loads its own
full copy of the database, and for the DADA2 steps, which hold all samples in
memory at once.

`--jobs` is not a second lever here. On a local run Snakemake treats it as an alias
for `--cores`, and passing both switches the core budget off rather than adding a
job cap on top of it — `--jobs 4 --cores 16` would run four jobs at once whatever
their thread counts add up to. It belongs on cluster runs only, see below.

**Resuming.** An interrupted run leaves two kinds of debris. Files that a job was
part-way through writing are marked incomplete, and `--rerun-incomplete` rebuilds
them instead of trusting them. A run killed outright (`Ctrl-C` twice, a node
failure, an OOM kill) can also leave the working directory locked, which Snakemake
reports on the next launch; `snakemake --unlock` clears it. Everything that
finished cleanly is kept and not recomputed.

**Cluster execution.** A profile holds the submission settings for the scheduler
(partition, account, how `threads` and `mem_mb` map to `sbatch` arguments), so the
MetaFlux command line does not change. The per-rule values come from
`resources.threads.<rule>` and `resources.mem_mb.<rule>` in the config, falling back
to `threads_default` (4) and `mem_mb_default` (2000) for most rules not listed. The
exceptions are described under [Resources](configuration.md#resources-shared):
`learn_errors`, which has no line in the template, takes the values of `dada_seqtab`
(8 threads and 16000 MB in the template); `error_model_report` takes 1 thread and the
memory of `dada_quality_plots`; `phylo_tree` and `sylph_sketch` fall back to 1 thread.
Two memory requests are computed while the workflow is read: that of Kraken2, from
`shotgun.kraken.memory_mapping` and the actual size of the database's `hash.k2d` —
20000 MB with memory mapping on (the database itself is shared through the operating
system's file cache), otherwise the hash size plus 10 % headroom — and that of
`sylph_profile` when its entry is `null`, from the size of the sylph database files. With
a profile, `--jobs` becomes the cap on jobs queued with the scheduler at once —
the one setting where it does something `--cores` does not. Two amplicon steps are
never sent to the cluster: `choose_error_model`, which picks the error function before
DADA2's error learning, and `check_error_model`, the check after it, run on the machine
Snakemake runs on, so their messages, when they stop the run, reach your terminal. A
stop inside `learn_errors` itself
goes, like the output of every cluster job, to the scheduler's log of that job; its
reason is always at the end of `logs/learn_errors.log` in the output folder.

## What happens on a re-run

Snakemake only rebuilds what is missing or out of date. Re-running a completed
workflow from the same MetaFlux folder (the repository root it is started from, see
[Run from the repository root](#run-from-the-repository-root)) with no changes does
nothing at all and says so. Four practical consequences:

- **A deleted output is rebuilt if the run asks for it, with the steps that read
  it.** Deleting `06.taxonomy/asv_table.txt` re-runs `assign_taxonomy` and the steps
  that read its tables; the DADA2 steps upstream are already satisfied and are
  skipped. The files a run asks for are those that make up a complete run: in
  amplicon mode the read files of each stage with their counts and QC, under
  `primers.orientation: mixed` the orientation table of each sample, the truncation
  lengths, the choice of DADA2's error function,
  the two DADA2 error models with the record of their learning, the report on them
  and the verdict of the check after it, the DADA2 tables, plots and FASTA, the
  taxonomy tables (in a COI run with the three files of the COI screens), the read
  tracking and the MultiQC report; in shotgun
  mode the fastp reports, the Kraken2, k-mer
  evidence, Bracken and sylph files, the OTU table, the read tracking and the MultiQC
  report (for maintainers: the lists are `_amplicon_targets()` and
  `_shotgun_targets()` in `workflow/rules/shared/00_common.smk`). A deleted file that
  is not one of them, such as the phylogeny's tree, Cutadapt's JSON reports or
  `stats/dada2/quality_values.tsv`, goes unnoticed: it is made again only when a step
  that reads it has to run anyway, or when the step that writes it runs again;
  `--forcerun` with the name of that step makes it again, and the steps after it run
  too. Two kinds of deletion cost more than their own step: a sample's Falco folder of
  the primer-trimmed or the filtered reads (the DADA2 steps after them run again, the
  learning of the error models included), and any file of the report on the error
  models (the report is drawn again, and `check_error_model`, `dada_seqtab` and every
  step after it run again); the [`stats/` table of Output files](output.md#stats) gives
  the details for each. An output edited by hand
  is not rebuilt, because it is now newer than the files it was made from; the steps
  that read it run again, on the edited file.
- **A changed command, setting or environment, or a newer script, marks a step out of
  date.** Snakemake keeps a record of every finished step in `.snakemake/`, inside the
  folder it is started from (for MetaFlux, the MetaFlux folder): the text of the step's
  command, comments included, its parameters, the list of its input files, and its
  conda environment with its pin file. A step whose record no longer matches runs
  again, and so does every step after it. A step that runs a script is judged by the
  script file's date instead of its text: it runs again whenever the script is newer
  than its outputs. Because the contaminant keep/discard lists reach `assign_taxonomy`
  as rule parameters, editing them re-runs the taxonomy step and the steps after it,
  and leaves the denoising untouched. `amplicon.dada2.learn_errors.accept_unconverged`
  is the one setting a step reads from the config when it runs rather than as a
  parameter, so adding or removing a code makes no step run again, and a changed code
  takes effect only when the check runs again, for example with
  `--forcerun check_error_model` (see
  [Troubleshooting](../troubleshooting.md#amplicon-dada2s-error-model-never-converges)). `--rerun-triggers mtime params input
  software-env` leaves out the command and script checks; `--rerun-triggers mtime`
  leaves out everything except the dates of each step's input files, which Snakemake
  always checks. Either holds only for the run it is given to: the records keep the
  old state, so a later run without it finds the same changes.
- **The records belong to the MetaFlux folder, not to the output folder.** A fresh
  clone, an unpacked release or a second worktree (another checkout of the same
  repository, made with `git worktree`) has no records of output folders made from
  another MetaFlux folder, and its files are newer than the outputs made before it.
  Pointed at such an output folder, it runs every step that runs a script
  again, with the steps after it, but notices no change to a command or a setting.
  Re-run an output folder from the MetaFlux folder that made it, brought up to date
  with `git pull`.
- **A dry run shows what would run.** `-n` prints the jobs a re-run would execute,
  each with the reason.

Each note below covers one update, from the release in its title to the next. For a
folder made with an older release, every note from that release on applies: a folder
made with v2.6.0 and re-run with v2.7.0 runs again what the v2.6.0 and the v2.6.1 notes
list, and its results change as both describe.

!!! note "Re-running an output folder made with v2.7.1 (update to v2.7.2)"

    - **After a `git pull` in the MetaFlux folder that made the output folder.** Only
      MultiQC runs again, in every folder, because its settings file now names v2.7.2.
    - **From a fresh clone, a release archive or a second worktree.** Every step that runs
      a script, with the steps after it, as at every release.
    - **The results** are those of v2.7.1, as between any two identical runs; a run config
      written for v2.7.1 needs no edit.

!!! note "Re-running an output folder made with v2.7.0 (update to v2.7.1)"

    - **After a `git pull` in the MetaFlux folder that made the output folder.** MultiQC
      runs again in every folder, because its settings file now names v2.7.1. The five
      scripts that convert a downloaded reference changed: each now writes its file in a
      hidden folder and moves it into place once it is complete. So each converted
      reference a folder uses is made again, once, with the same content, and the steps
      that read it run again, with the steps after them (the steps up to primer trimming
      are kept):
        - 16S: the reference check, the taxonomy, the read tracking and, where it is
          switched on, the phylogeny; nothing with `method: rdp` on SILVA 138.2, whose
          `rdp` files are both downloads;
        - 18S with `method: sintax`: the reference check, the taxonomy and the read
          tracking; nothing with `method: rdp`;
        - rpoB and COI: the reference check, the taxonomy and the read tracking, in COI
          folders also the COI screens; where `expected_length: auto`, also the length
          probe, which reads the converted file, `pick_trunclen` and DADA2 from
          `dada_filter` on;
        - ITS, gyrB and shotgun: MultiQC only.
    - **From a fresh clone, a release archive or a second worktree.** Every step that runs
      a script, with the steps after it, as at every release.
    - **With a `refdb_root` shared by several MetaFlux folders,** a converted reference
      made again by one of them is newer than the outputs that the others made from it,
      so their output folders run the same steps again on their next run (see the note on
      a shared `refdb_root` under
      [Marker databases](../getting-started/installation.md#marker-databases-fetched-automatically)).
    - **`--rerun-triggers mtime params input software-env`** leaves only MultiQC, as long
      as no run without it has made the converted references again.
    - **The results** are those of v2.7.0, as between any two identical runs: the
      converted references are identical once decompressed.

    The 2.7.1 entry of the
    [CHANGELOG](https://github.com/iLivius/MetaFlux/blob/main/CHANGELOG.md) gives the
    details; a run config written for v2.7.0 needs no edit.

!!! note "Re-running an output folder made with v2.6.1 (update to v2.7.0)"

    - **After a `git pull` in the MetaFlux folder that made the output folder.** Amplicon
      mode: `trim_primers` for every sample, because it has a new input, the program that
      decides whether the last sequencing cycle is removed (see
      [the extra last cycle](../amplicon/overview.md#the-extra-last-cycle); the reads
      change only where the cycle is removed, by default on ITS), and with it
      Falco and the read count of the primer-trimmed reads, `pick_trunclen` and
      `dada_quality_plots`; `dada_filter` for every sample, because it now also counts the
      quality values of the filtered reads, into a new file per sample; Falco on the
      filtered reads, a new stage; the four new steps of DADA2's error model,
      `choose_error_model`, `learn_errors`, `error_model_report` and `check_error_model`;
      and `dada_seqtab` with every step after it. Where `expected_length: auto`, the
      length probe runs again too: in 16S folders under a new name, with new statistics
      (see [the 16S length probe](../amplicon/markers/16S.md#amplicon-length-probe-probe_mode-pcr));
      in COI folders on the converted MIDORI2 file, which is made again with version 2 of
      the set of bacterial COI homologues, so its statistics can change; elsewhere because
      its script changed, with the same result. So does the raw read count, whose command now
      also reads `.fq` names, with the same counts. The read links, the PhiX removal, Falco
      of the raw and PhiX-filtered reads and the reference databases are kept, except in
      COI folders, which download version 2 of the set of bacterial COI homologues and
      convert the MIDORI2 file again. MultiQC runs again in both modes, because its
      settings changed; in shotgun mode nothing else does, except the new step
      `sra_runinfo` in BioProject mode, which writes its file.
    - **From a fresh clone, a release archive or a second worktree.** Every step that runs
      a script, with the steps after it, as at every release, and `trim_primers`, whose
      new input is newer than the trimmed reads.
    - **`--rerun-triggers mtime params input software-env` saves little this time:** the
      raw read count and, outside 16S and COI folders, the length probe. The new steps
      write files the run asks for, and the choice of the error function reads the quality
      values that `dada_filter` now writes (`stats/dada2/{sample}.quality_values.json`),
      which the folder lacks. So `dada_filter`, learning, the report, the check and
      `dada_seqtab` with every step after it run whatever `--rerun-triggers` says.
      `trim_primers` runs again under any set, because its new input is newer than the
      trimmed reads.
    - **The results.** With the loess fit, and where neither the cap nor the early stop
      acts, the tables are those of v2.6.1 except where this release changes them on
      purpose: the 18S, gyrB and rpoB test sets gave them byte for byte, apart from the
      first header cell of the four tables of `06.taxonomy/`, now named `asv_id`
      (`sequence` in `asv_table_seqs.txt`). The tables of 16S folders change with the new
      length probe where its statistics move (on the 16S test set the R1 cut is one base
      shorter), those of ITS folders with the removal of the last sequencing cycle and the
      new floor of the ASV length window, and those of COI folders with version 2 of the
      set of bacterial COI homologues. Four more changes can move a folder's tables:
      outside ITS, reads shorter than half the expected amplicon length (a short
      off-target product) no longer pull a sample's read-length limit down, so `truncLen`
      can move; outside ITS, the last cycle can now also be removed from a read direction
      with `trunc_len.mode: manual` and a cut of 0; the error models learn from files
      sorted byte by byte, which can draw other samples than v2.6.1 did in a UTF-8 shell
      for names that mix capitals and small letters, or `-`, `_` and `.`; and samples
      whose R2 files v2.6.1 swapped under `LANG`/`LC_ALL=C` are now merged with their
      own. A model ended by the cap (`max_consist`, now 200) or by the early stop
      (`max_flat_rounds`, 20) stops the run before denoising, for you to look at it and
      accept it by its code (see
      [DADA2 error model](../amplicon/error-model.md#the-check-and-acceptance-by-code)).
      Binned quality scores get the binned fit under `error_model: auto`, so their tables
      change on purpose; `error_model: loess` keeps the fit of v2.6.1.

    The 2.7.0 entry of the
    [CHANGELOG](https://github.com/iLivius/MetaFlux/blob/main/CHANGELOG.md) gives the
    details, and what to edit in a run config written for v2.6.1.

!!! note "Re-running an output folder made with v2.6.0 (update to v2.6.1)"

    After a `git pull` in the MetaFlux folder that made the output folder, MultiQC runs
    again in every folder, because its settings file now names v2.6.1. A COI folder also
    runs the MIDORI2 conversion again, because its script changed (it now writes its log),
    and every step that follows from the converted reference: the length probe,
    `pick_trunclen`, DADA2, the COI screens, the taxonomy and the read tracking. The steps
    up to primer trimming are kept, and the results are those of v2.6.0, as between any
    two identical runs. From a fresh
    clone, a release archive or a second worktree, every step that runs a script runs
    again, as at every release. `--rerun-triggers mtime params input software-env` leaves
    only MultiQC. The 2.6.1 entry of the
    [CHANGELOG](https://github.com/iLivius/MetaFlux/blob/main/CHANGELOG.md) gives the
    details, and what to do with a run that typed a setting inline with `--config`.

!!! note "Re-running an output folder made with v2.5.0 (update to v2.6.0)"

    What runs again depends on how you got v2.6.0:

    - **After a `git pull` in the MetaFlux folder that made the output folder.** Amplicon
      mode, every marker and both `primers.orientation` settings: `trim_primers` and
      every step after it, because the command of `trim_primers` changed; the steps
      before it, the reference databases and the length probe are kept. Shotgun mode with Kraken2
      (`profiler: kraken2` or `both`): `kmer_evidence` for every sample, because its
      script changed, and with `kmer_evidence.enabled: true` also `bracken` and
      `finalize_otu_table`; Kraken2 does not run again. Every folder: MultiQC, because
      its settings file, one of its inputs, now names v2.6.0.
    - **From a fresh clone, a release archive or a second worktree.** Every step that
      runs a script, with the steps after it (see above); in amplicon mode that includes
      fetching the reference databases and computing the length probe again, unless
      `refdb/` was carried over. `trim_primers` runs a command, not a script, so it
      runs again only in a folder made with `mixed`.
    - **A folder made with `primers.orientation: mixed`** runs `trim_primers` and every
      step after it again in every case, whatever `--rerun-triggers` says: the run now
      asks for the orientation table of each sample (`stats/orientation/{sample}.tsv`),
      which v2.5.0 did not write. Its results change on purpose: reversed pairs now
      merge to the full amplicon, and hardly any pair is written twice (see
      [the mixed-orientation second pass](../amplicon/overview.md#the-mixed-orientation-second-pass)).
      In every other folder the steps that run again give the results of v2.5.0, except
      that under `method: rdp` a few bootstrap values, and now and then a lineage, can
      move, as between any two identical runs.
    - **To skip the reruns**, give `--rerun-triggers mtime params input software-env` to
      that run and to every later run on the same output folder: then only MultiQC runs
      again, apart from the `mixed` folders above. From a fresh clone with this option, a
      changed setting is not noticed either, because there is no record to compare it
      with: switching to `min_distinct_minimizers: auto` then needs
      `--forcerun kmer_evidence`.

    The 2.6.0 entry of the
    [CHANGELOG](https://github.com/iLivius/MetaFlux/blob/main/CHANGELOG.md), under "What
    runs again in a folder made with v2.5.0", gives every case in full.

!!! note "Re-running an output folder made with v2.4.0 (update to v2.5.0)"

    **Every step runs again.** The output folders have new names: the amplicon folders
    `1.reads` to `7.phylogeny` are now `01.reads` to `07.phylogeny`, and the read-count
    files in `stats/` take the same two digits (`01.raw_reads.counts` …); in shotgun mode
    the Kraken2 files move from `02.classification/` into `02.classification/kraken2/`,
    together with the k-mer evidence files of `02b.evidence/`. The few steps whose files
    kept their names run again too, because MetaFlux now ships a pin file next to every
    conda environment (the exact package builds it was tested with; see
    [Installation](../getting-started/installation.md#3-what-sdm-conda-does)) and
    Snakemake counts that file as part of the software a step ran with: the QC of the raw
    reads in `stats/`, the primer reverse complements in `_aux/`, the reference files
    already in `refdb/` (downloaded and built again, same content) and, in BioProject
    mode, the download of the SRA runs. Only `samples.tsv` is kept, the one step without
    a conda environment whose file kept its name. To keep the SRA runs and the reference
    downloads already on disk, give `--rerun-triggers mtime params input code` to that
    run and to every later run on the same output folder: it leaves the
    software-environment trigger out, and everything that moved runs again anyway.
    Snakemake keeps the old records of the steps it skips, so a later run without the
    option would still rebuild them. The old folders and count files, the old files
    directly in `02.classification/`, and `03.abundance/otu_table.raw.biom` (v2.4.0's
    intermediate table, which a run made with `--notemp` keeps) are left as they are and
    can be deleted.

    **Results that change on purpose:**

    - Taxonomy strings: `d__` is always the domain slot and `k__` the kingdom slot (see
      [taxonomy strings](output.md#taxonomy-strings-in-the-final-tables)). 16S moves to
      SILVA 144, the new default: `d__Bacteria;k__Pseudomonadati;p__…`. On SILVA 138.2
      (`references: {silva: {release: "138.2"}}`, the release v2.4.0 used) and on rpoB:
      `d__Bacteria;p__…`. ITS, 18S and gyrB keep their ranks. The shotgun `otu_table`
      has eight slots on every Kraken2 database, a virus carries its realm in `d__`,
      species names are whole, and in `otu_table.biom` the sample `Id` is the plain
      sample name (it was `<sample>_report`).
    - 16S on SILVA 138.2: the length probe now leaves chloroplast, mitochondrial and
      eukaryote references out. For 799F/1175R, 515F/806R and 341F/805R the probe's p95
      does not change, so neither do `truncLen` and the denoised ASVs and counts; the
      `auto` ASV length window can move by a base (for 799F/1175R, the primers of the
      16S [test dataset](../about/test-datasets.md), its lower edge moves from 324 to
      325 bp).
    - 18S with `sintax`: almost every ASV whose taxonomy was empty now carries its
      domain, nearly always `d__Eukaryota` (158 of 159 on the 18S
      [test dataset](../about/test-datasets.md)).
    - ITS with `rdp`: the species reads `Genus_epithet`, as with `sintax`. All taxonomy
      tables have one format under both methods (`""` as first header cell, `NA` for a
      rank not reached), and the rank cells of `taxon_seq_table.txt` hold bare names.
    - The taxon filter can remove more organelle ASVs (best-hit check, organelle
      filter). A lineage near the cutoff can gain or lose a rank (VSEARCH 2.32 under
      `sintax`; under `rdp`, as between two identical runs), so an ASV at the cutoff of a
      `keep` token's rank can be kept by one version and removed by the other.
    - Shotgun: Kraken2 2.17.1, Bracken 3.1p1 and bbmap 39.52 are pinned, so a folder made
      with other releases can get slightly different results; at a `tax_lev` other than
      `S` the OTU table is now built correctly (see
      [Troubleshooting](../troubleshooting.md#shotgun-empty-or-nearly-empty-otu-table-with-tax_lev-other-than-s));
      `nophix` in the read tracking now counts exactly the read pairs BBDuk kept, so
      `raw` minus `nophix` is the pairs it removed (a pair with PhiX in one mate only
      used to count as half a pair).

    **Stops at start-up:** a filter token such as `k__Bacteria` (the message names the
    one to write, `d__Bacteria`); a `shotgun.bracken.tax_lev` other than `P`, `C`, `O`,
    `F`, `G` or `S` (such as `D` or `K`); a marker pack in `config/markers/` written for
    an older MetaFlux (copy the shipped pack again and re-apply your change). See [Troubleshooting](../troubleshooting.md).

    **Reference files:** the SILVA 144 files are downloaded and built once, and the 18S
    PR2 SINTAX file is built once (neither existed in v2.4.0); the rpoB reference is
    built again under a new name (the FROGS rpoB archive is downloaded again); the SILVA
    138.2 SINTAX file is rebuilt under its old name, with the same content, so a refdb
    folder shared with a v2.4.0 checkout keeps working for both.

Two caches survive across runs and across output folders as long as they stay on
disk: reference databases under `refdb/`, and the amplicon-length probe result under
`refdb/cache/` inside the MetaFlux checkout — that second path is fixed and does
not follow `references.refdb_root`. The probe's filename encodes the marker, its
reference (for 16S also the lineages left out of the statistics; for 16S and rpoB
`_excl-second-site`, because products that hold a second forward-primer site are left
out), and a hash of the two primer files (their whole content, FASTA headers included),
so it is reused whenever those are unchanged
and recomputed when a primer changes. A fresh clone starts without them (unless
`references.refdb_root` points at a folder outside it, which then keeps serving the
reference databases); they are fetched or computed again when a step that needs them
has to run. See [output files](output.md) for what a run writes where.

## Two mode-specific notes

!!! note "Shotgun, BioProject mode"

    Setting `input.bioproject` to an NCBI accession makes MetaFlux resolve the
    project's PAIRED runs through NCBI e-utils and download them into `fastq_dir`
    before anything else. Single-end runs are skipped — they do not fit the rest of
    the pipeline. The run list is cached as `{accession}_runinfo.csv` in `fastq_dir`,
    so later invocations do not need the network for that step, and
    `input.accession_list` narrows the set to named runs.

!!! note "Shotgun, first Kraken2 call"

    The first Kraken2 job reads the whole database off disk. That is slow while the
    cache is cold and fast once the operating system has the database in memory, so
    a first sample that seems to hang is usually just loading.

## See also

- [Configuration](configuration.md) — every key referred to here.
- [Output files](output.md) — what the run produces and which file feeds which step.
- [Troubleshooting](../troubleshooting.md) — YAML errors, empty tables, and the `truncLen` trap.
