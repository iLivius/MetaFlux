# Installation

MetaFlux is a Snakemake workflow, not a compiled program: the clone contains rule
files, scripts and marker definitions, and nothing needs to be installed
system-wide. Only Snakemake has to be present before the first run. Every tool the
workflow actually calls — DADA2, Cutadapt, bowtie2, Kraken2, Bracken and the rest —
is installed by conda while the workflow runs. The one exception is the system's
`unzip`, which unpacks the ITS and COI downloads (see
[Marker databases](#marker-databases-fetched-automatically)).

## 1. Clone the repository

```bash
git clone https://github.com/iLivius/MetaFlux.git
cd MetaFlux
```

The clone is the working copy. Four places in it matter:

| Path | What is in it |
|------|---------------|
| `config/config.yaml` | The configuration template — every parameter of a run |
| `workflow/rules/` | The rule files, split into `shared/`, `amplicon/`, `shotgun/` |
| `workflow/envs/` | One conda environment specification per tool stack, each with its pin file for Linux |
| `workflow/markers/` | One file per amplicon marker (`16S`, `ITS`, `18S`, `gyrB`, `rpoB`, `COI`), declaring that marker's reference databases and download URLs |

A fifth directory, `refdb/`, appears on the first run: it is where downloaded
reference databases are cached. It is git-ignored, so it never ends up in a commit.

## 2. Create the launcher environment

Snakemake 9 or newer:

```bash
conda create -n snakemake -c conda-forge -c bioconda snakemake
conda activate snakemake
```

This environment is only a launcher. It reads the config, plans the run and starts
jobs; it does not contain any of the analysis software. There is no reason to add
DADA2 or Kraken2 to it, and doing so does not help — the rules will not see them.

## 3. What `--sdm conda` does

Every MetaFlux run is started with `--sdm conda`. `--sdm` is short for
`--software-deployment-method`, the modern spelling of the deprecated `--use-conda`
flag:

```bash
snakemake --sdm conda --cores 16 --configfile config/config.yaml
```

Each rule names an environment file in `workflow/envs/` — the DADA2 rules point at
`dada2.yaml`, the Kraken2 rule at `kraken2.yaml`, and so on. With `--sdm conda`,
Snakemake builds each of those environments the first time a rule that needs it is
about to run, then reuses them on every later run. The environments are created
under `.snakemake/conda` in the directory snakemake was started from, which is also
git-ignored.

Two practical consequences:

- **The first run is slower.** Downloading and installing the conda environments takes
  several minutes; later runs reuse them and start at once.
- **Tools never have to coexist.** The R/DADA2 stack, Cutadapt, Kraken2 and MultiQC
  each get their own environment, so an upgrade to one cannot break another. The
  yaml files fix some tools to an exact version and others only to a minimum; on
  Linux, the pin files described next fix every package build.

**Pinned environments on Linux.** Next to every `workflow/envs/<tool>.yaml` sits a
`<tool>.linux-64.pin.txt`: the exact package builds, each with its download address
and checksum, of the environment MetaFlux was tested with. On a Linux machine
(x86-64) Snakemake finds that file by itself and installs the environment from it,
without solving, so two installations of the same MetaFlux version run the same
software down to the build. On other platforms (macOS, or Linux on ARM) there is no
pin file and Snakemake solves the environment from the yaml, as before: the versions
the yaml fixes still hold, the packages around them may differ. If a pinned build can
no longer be downloaded, Snakemake warns and falls back to the yaml.

**Refreshing the pins** (maintainers, after editing a yaml). Delete the old pin file
first: as long as it exists, Snakemake installs the old builds from it and never
reads the edit. Then build the environment from the yaml once, for example with
`snakemake --sdm conda --conda-create-envs-only --cores 1 --configfile <a config
that uses it>`, find its folder under `.snakemake/conda/` (the `<hash>_` whose
`<hash>_.yaml` is a copy of the edited yaml) and export it:

```bash
conda list --explicit --md5 -p .snakemake/conda/<hash>_ > workflow/envs/<tool>.linux-64.pin.txt
```

`snakedeploy pin-conda-envs workflow/envs/<tool>.yaml` does the same in one step.
Snakemake treats a new or changed pin file like a changed yaml: in output folders made
before the change, the steps that use that environment run again, and the steps after
them. One pin is made differently: `dada2_custom.linux-64.pin.txt` must keep the builds
of `dada2.linux-64.pin.txt`, so it is built from that pin instead of solved
(`CONTRIBUTING.md` gives the commands).

!!! note

    Only the environments the selected mode actually needs are built. The Snakefile
    includes `workflow/rules/amplicon/*.smk` **or** `workflow/rules/shotgun/*.smk`
    depending on `mode`, so an amplicon run never solves the Kraken2 environment and
    a shotgun run never solves the DADA2 one. Within amplicon mode, `dada2_custom.yaml`
    (the DADA2 environment plus the R packages mgcv and scam) is built only for a run
    that names an error function of its own; as shipped it cannot be built on Apple
    Silicon Macs or Linux on ARM (see [R packages](../amplicon/error-model.md#r-packages)).

## 4. Reference databases

Taxonomic assignment needs a reference. MetaFlux splits these into two groups: the
marker databases, which it downloads itself, and the shotgun databases, which are
too large and too version-sensitive to fetch behind the scenes and must be supplied
by hand.

| Database                           | Mode               | Provisioning                                                           |
|------------------------------------|--------------------|------------------------------------------------------------------------|
| PhiX                               | both modes         | **Auto-fetched** (NCBI) for amplicon; BBDuk's bundled copy for shotgun |
| SILVA 144 (toGenus + species + SINTAX) | amplicon (16S) | **Auto-fetched + converted** — toGenus and species from SILVA (md5-checked); the training set keeps its seven ranks, kingdom included, with the kingdom names written without SILVA's `--other` suffix, and the SINTAX file is built locally; SILVA 138.2 (from Zenodo) when the run config sets `references.silva.release: "138.2"` |
| UNITE (general + UCHIME + SINTAX)  | amplicon (ITS)     | **Auto-fetched** from PlutoF on first run                              |
| PR2 (DADA2 + UTAX) + SILVA-Euk     | amplicon (18S)     | **Auto-fetched** from GitHub/Zenodo on first run                       |
| DD7RZ8 (DADA2 trainset)            | amplicon (gyrB)    | **Auto-fetched** from Recherche Data Gouv                              |
| FROGS RefSeq (converted to DADA2)  | amplicon (rpoB)    | **Auto-fetched + converted** on first run                              |
| MIDORI2 (SINTAX) + bacterial COI homologues | amplicon (COI) | **Auto-fetched + converted** — MIDORI2 GB273 with its taxonomy snapshot (md5- and SHA-256-checked) and the set of bacterial COI homologues (SHA-256-checked), both from Zenodo; the SINTAX file MetaFlux classifies against is built locally |
| Kraken2 database                   | shotgun (`profiler: kraken2` or `both`) | **User-supplied** (see below)                     |
| sylph databases + lineage tables   | shotgun (`profiler: sylph` or `both`) | **User-supplied** (see [sylph](../shotgun/sylph.md#databases-and-lineage-tables-set-up-once)) |
| Host genome(s)                     | shotgun (optional) | **User-supplied** (path or URL)                                        |

### Marker databases (fetched automatically)

Each marker file in `workflow/markers/` declares the database files that marker
needs, where they live under `refdb_root`, and the URL to get them from. The
workflow turns a plain download straight into a fetch rule; references that arrive
inside an archive, or in a format DADA2 or VSEARCH cannot read, keep a dedicated
rule that unpacks or reshapes them.

Only the databases of the marker set in `amplicon.type` are downloaded. Running 16S
does not pull UNITE or PR2.

| Marker | Files created under `refdb_root` | Where they come from |
|--------|----------------------------------|----------------------|
| 16S | `silva/silva_nr99_v144_toGenus_trainset.fa.gz`, `silva/silva_v144_assignSpecies.fa.gz`, plus two built files: `silva/silva_nr99_v144_toGenus_7rank_other-verbatim_trainset.fa.gz`, `silva/silva_nr99_v144_7rank_other-verbatim_sintax.fa.gz` | SILVA's `release_144` DADA2 folder, md5-checked; the seven-rank trainset is built by `convert_silva_train`, the SINTAX file by `convert_silva_sintax`. With `references.silva.release: "138.2"`: `silva_nr99_v138.2_toGenus_trainset.fa.gz` and `silva_v138.2_assignSpecies.fa.gz` from Zenodo (md5-checked), and `silva_nr99_v138.2_sintax.fa.gz` built from the trainset. With either release the species file is fetched only for `method: rdp`, and the SINTAX file is built only for `method: sintax` |
| ITS | `unite/sh_general_release_dynamic_s_all_19.02.2025.fasta`, `unite/utax_reference_dataset_all_19.02.2025.fasta.gz`, `unite/uchime_its1.fasta`, `unite/uchime_its2.fasta` | PlutoF; the general release arrives as a `.tgz` and the UCHIME subregions as a `.zip`, both unpacked by `fetch_unite` / `fetch_uchime` |
| 18S | `silva_euk/silva_132.18s.dada2.fa.gz`, `pr2/pr2_SSU_dada2.fasta.gz`, `pr2/pr2_SSU_UTAX.fasta.gz`, plus one built file: `pr2/pr2_SSU_UTAX_domain-first.fasta.gz` | Zenodo (SILVA-Euk v132) and the PR2 v5.1.1 GitHub release; the built file is the UTAX file with its domain moved to the SINTAX letter `d:`, made by `convert_pr2_sintax` and only for `method: sintax` |
| gyrB | `gyrb/train_set_gyrB_v6.fa.gz` | Recherche Data Gouv (INRAE Dataverse), DOI 10.57745/DD7RZ8 |
| rpoB | `rpob/rpob_refseq_cc_20240707_domain-d_dada2.fa.gz` | FROGS rpoB databank (INRAE Toulouse); downloaded as a `.tar.gz` and rewritten into a DADA2 trainset, with the domain written `d__`, by `convert_rpob_to_dada2` |
| COI | `midori2/GB273/MIDORI2_UNIQ_NUC_SP_GB273_CO1_SINTAX.fasta.gz`, `midori2/GB273/taxonomy/nodes.dmp` and `names.dmp`, `bacterial_cox1/gtdb-r232.v2/bacterial_cox1_gtdb-r232.v2.fasta.gz`, `bacterial_cox1/gtdb-r232.v2/bacterial_cox1_gtdb-r232.v2_fragments.fasta.gz`, `bacterial_cox1/gtdb-r232.v2/bacterial_cox1_gtdb-r232.v2_midori2_gb273_records.tsv`, plus one built file: `midori2/GB273/midori2_gb273_uniq_nuc_sp_co1_metaflux_sintax.fasta.gz` | MIDORI2's Zenodo record (the SINTAX zip and the taxonomy zip, unpacked by `fetch_midori2_coi` / `fetch_midori2_taxonomy`) and the Zenodo record of the bacterial COI homologues (`fetch_bacterial_cox1`); the built file is made by `prepare_midori2_coi_sintax` from the three, with the domain under `d:`, the kingdom added and the bacterial COI homologues filed under eukaryote names left out |

The ITS and COI zip files are unpacked with the system's `unzip` (by `fetch_uchime`,
`fetch_midori2_coi` and `fetch_midori2_taxonomy`), not with a tool from a conda
environment. `unzip` is present on most Linux systems; on one without it, such as a
minimal container, install it before the first ITS or COI run.

`refdb_root` defaults to `refdb`, i.e. inside the clone:

```yaml
references:
  refdb_root: refdb            # where fetched databases are cached
```

Point it somewhere else — a shared filesystem, say — and every marker database
follows. The `references` block lists no marker databases at all, because the marker
files already know their own paths. An entry here is needed only to choose the SILVA
release for 16S (`silva: {release: "138.2"}`) or to **relocate** a single database, for
example when a copy already exists on the machine:

```yaml
references:
  silva: {species: /shared/dbs/silva_v144_assignSpecies.fa.gz}
```

Every download whose marker pack lists a checksum (md5 or SHA-256), such as the SILVA
and COI files, is checked
after download; a mismatch deletes the file and stops the run, so a broken download is
never used.

Downloads happen once. A database is a normal Snakemake output: present on disk, its
fetch rule does not run again, so a second project reusing the same `refdb_root`
starts classifying immediately.

!!! note "A `refdb_root` shared by several MetaFlux folders"

    A MetaFlux folder is the clone, release archive or worktree a run is started from.
    When the run configs of several MetaFlux folders set `refdb_root` to the same
    folder, each download is made once for all of them. The built files of the table
    above are different: a script makes each of them from the downloads, and Snakemake
    makes such a file again when a run needs it and the script is newer than the file
    (see [What happens on a re-run](../reference/running.md#what-happens-on-a-re-run)).
    A new clone, release archive or worktree therefore makes again, once, each built
    file its runs need, and an update does the same for the built files whose script
    it changed. With the same script, the new file has the same content as the old one.
    On their next run, output folders that read the new file run again the steps that
    read it and every step after them, whichever MetaFlux folder they are run from;
    where the length probe reads it (COI and rpoB, with `expected_length: auto`), that
    includes DADA2.

    While a built file is being made, it is missing from `refdb_root`. A run from
    another MetaFlux folder that reaches a step reading the file in that time stops
    with a missing-file error; run it again once the file is back. From v2.7.1 on, the
    script writes the file in a hidden folder next to it and moves it into place once
    it is complete, so a run never reads a half-written file. A MetaFlux folder of an
    earlier version writes the file in place, and a run that reads it in the meantime
    gets part of the reference, without an error.

!!! note "The probe cache is not under `refdb_root`"

    The amplicon-length probe result is cached separately, always in `refdb/cache/`
    inside the repository, whatever `refdb_root` is set to. For 16S, 18S, rpoB and COI
    the probe is an in-silico PCR of the primers against a full-length reference; for ITS
    and gyrB it is a direct length measurement of a reference that is already
    amplicon-length. Its filenames carry the marker, the reference version (for 16S
    also the lineages left out of the statistics; for 16S and rpoB `_excl-second-site`, because
    products that hold a second forward-primer site are left out) and a 12-character
    fingerprint of the two primer FASTA files, so a change of primers produces a
    different name and the probe is recomputed rather than silently reused. See
    [amplicon length and truncation](../amplicon/length-and-truncation.md).

### PhiX

PhiX is spiked into most Illumina runs and both modes can remove it, but they get
the reference differently:

- **Amplicon** — `fetch_phix` downloads the NCBI phiX174 genome
  (`GCF_000819615.1`) to `refdb/phix/phix.fna` and `build_phix_index` builds the
  bowtie2 index next to it. Both run automatically on the first run with
  `amplicon.decontamination.remove_phix: true`.
- **Shotgun** — nothing is downloaded. BBDuk ships `phix2.fa.gz`, BBTools' own
  corrected copy of the PhiX genome, inside its own conda package and MetaFlux uses
  that.

### Kraken2 database (shotgun, required)

Shotgun mode has no default database and does not fetch one: Kraken2 indexes are
large, dated, and the choice of index determines what can be detected at all. The
path goes in the config:

```yaml
references:
  kraken_db: /path/to/db/k2_pluspf   # [shotgun] — user-supplied
```

This must be the **directory** holding the index files (`hash.k2d`, `opts.k2d`,
`taxo.k2d` and the `*.kmer_distrib` files Bracken needs), not one of the files. If
the path does not exist, MetaFlux stops before any job runs, with:

```text
[MetaFlux] mode=shotgun requires kraken_db but not found: /path/to/db/k2_pluspf
```

MetaFlux also reads `taxo.k2d` itself when the run starts, to build the lineages of
the OTU table, so a directory without a readable `taxo.k2d` stops the run there too
(see [reference databases](../shotgun/databases.md#pointing-metaflux-at-the-database)).
A run with `shotgun.profiler: sylph` needs no Kraken2 database at all: it reads sylph
databases instead (see [sylph](../shotgun/sylph.md#databases-and-lineage-tables-set-up-once)).

Pre-built indexes, with sizes, build dates and md5 checksums, are listed in Ben
Langmead's [catalog](https://benlangmead.github.io/aws-indexes/k2). A standard
choice is the **PlusPF** index. A single `wget` stream works but is slow on a
~100 GB file; a multi-connection downloader is faster and resumable.

Use one of the builds Kraken2 2.17.1 reads (listed under
[Kraken2 version](../shotgun/databases.md#kraken2-version)). The example downloads
`k2_pluspf_20260626`, the build the [shotgun test run](../about/test-datasets.md#shotgun-test-dataset)
uses:

```bash
mkdir -p /path/to/db && cd /path/to/db

aria2c -x16 -s16 https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_20260626.tar.gz

# verify integrity against the md5 listed in the catalog
md5sum k2_pluspf_20260626.tar.gz

# contains hash.k2d, opts.k2d, taxo.k2d, *.kmer_distrib
tar -xzf k2_pluspf_20260626.tar.gz
```

`aria2c` is an external download helper, not part of MetaFlux. If the AWS CLI is
installed, `aws s3 cp --no-sign-request s3://genome-idx/kraken/k2_pluspf_20260626.tar.gz .`
is the fastest option (parallel multipart; it takes the `s3://` address of the file, not
its `https://` URL). Plain `wget -c <url>` also works and resumes a partial download.

!!! warning "Memory, not just disk"

    The full PlusPF index is ~100 GB. With memory-mapping enabled
    (`shotgun.kraken.memory_mapping: true`, the default), Kraken2 reads the database
    through the operating system's file cache: the memory request is a fixed ~20 GB
    of private workspace per process, and parallel jobs share the cached database
    instead of each loading a copy. With memory-mapping off, each process loads the
    whole hash privately and MetaFlux sizes the request from the actual `hash.k2d`
    file plus 10%. Index size therefore matters only in that second case: a capped
    index such as `pluspf_16gb` lowers the request when memory-mapping is off, but
    with it on the request stays at the fixed ~20 GB. Details in
    [shotgun reference databases](../shotgun/databases.md).

### Host genome (shotgun, optional)

Host removal is off unless `shotgun.decontamination.host_genomes` lists something.
Each entry is a local FASTA path or a URL; several entries are concatenated and
indexed once.

For human material, use a **masked** reference. Masking ribosomal and low-complexity
regions, and sequences homologous to microbes, plants and fungi, stops real
microbial reads from being thrown away with the host. The masked hg19 + viral
reference (Handley 2020) is a good choice:

```bash
# hg19 + viral masking, ~889 MB
wget -O /path/to/db/human_virus_masked.fasta.gz \
  "https://zenodo.org/records/4116107/files/human_virus_masked.fasta.gz"
```

A URL can be given directly in `host_genomes`, but downloading once to a local path
and pointing at the file avoids re-fetching ~900 MB on every fresh run. See
[decontamination](../shotgun/decontamination.md).

## Next

- [Quick start](quick-start.md) — the shortest path from a clone to a first result.
- [Choosing a mode](choosing-a-mode.md) — amplicon or shotgun, and what each needs.
- [Configuration](../reference/configuration.md) — every config key in detail.
