# MetaFlux pre-launch checks in detail

`tools/preflight.py --config <run config>` reads the run config laid over the template `config/config.yaml`, as Snakemake does. Each line is PASS, WARN or FAIL, with a fix for WARN and FAIL. It only reads; it never prints a read.

What the preflight leaves to MetaFlux: every start-up check MetaFlux runs while Snakemake reads the workflow (setting values, sample names, marker against method, taxonomy filter tokens against the Kraken2 database, sylph taxonomy names). Run the dry run (skill `configure`, steps 7 and 8) after the preflight: it shows them all, before any job.

## Machine

| Check | Tests | Fails when | Fix |
|---|---|---|---|
| protected roots | the folders listed in `machine.json`, which the guard keeps read-only | WARN: none listed, or one that does not exist, holds this repository or cannot be used | SKILL.md steps 5 and 6 |
| input folder, database folder | the read folder and the Kraken2 database of the run config are under a protected root. A run without Kraken2 has no `database folder` line, a BioProject run has no `input folder` line until MetaFlux has made the read folder, and the sylph files are not looked at | WARN: not protected yet, or the path does not exist | show the folders, add them after the user's yes (SKILL.md step 5) |
| conda_prefix | a shared folder for the conda environments is recorded in `machine.json` | WARN: none recorded; the first run then builds every environment again (about 14 GB) | ask for the folder and record it after the user's yes (SKILL.md step 7) |
| repository root | Claude Code runs in the repository's top folder | WARN: another folder, or a subfolder, where the guard does not load | start Claude Code in the top folder |
| snakemake | version 9 or newer (MetaFlux is tested with 9.23.1) | FAIL: missing or older | activate the launcher environment (`conda activate snakemake`, README) |
| screen | `launch.py` runs the job in a detached screen session | FAIL: not installed | install screen |
| TMPDIR | exists, 2 GB free (three reference downloads are unpacked there) | FAIL | point TMPDIR at a folder with space |
| memory | 16 GB at least (the largest amplicon jobs declare 16,000 MB), 32 GB comfortable (`docs/reference/running.md`) | FAIL below 16, WARN below 32 | a bigger machine; shotgun needs are checked with the databases |
| output folder | free space for 3 × the input reads (an amplicon folder ends at about 2.5 ×; a shotgun run holds temporary read copies) | FAIL short, WARN tight | another disk or more space |

## Databases

| Check | Complete when | Fails when | Fix |
|---|---|---|---|
| Kraken2 index (`references.kraken_db`) | `hash.k2d`, `opts.k2d`, `taxo.k2d` and `*.kmer_distrib` are in the folder. MetaFlux itself reads `taxo.k2d` at start-up and stops if it is missing or damaged. Bracken takes the `database<L>mers.kmer_distrib` closest to the read length. | FAIL: not set, missing folder, a file missing. WARN: one of these files is empty, as a cut-off download or a full disk leaves it | get-databases |
| Kraken2 index and memory | with `shotgun.kraken.memory_mapping: true` (default) the index lives in the page cache, shared by every Kraken2 job; with `false` each job loads `hash.k2d` + 10 % | WARN: less memory than `hash.k2d` (Kraken2 then reads the index from disk; slow, not tested). FAIL: memory mapping off and memory below `hash.k2d` × 1.1 | keep memory mapping on; a bigger machine or a smaller index |
| sylph databases (`references.sylph_databases`) | each entry's `path` exists, is not empty and ends in `.syldb` or `.syl2db` | FAIL | correct the path, or download the database (get-databases) |
| sylph-tax tables (`references.sylph_taxonomy_dir`) | the folder exists. MetaFlux checks at start-up that the table of each taxonomy is in it. | FAIL | `sylph-tax --no-config --taxonomy-dir <folder> download` |
| sylph memory | the machine holds `resources.mem_mb.sylph_profile`, or 1.2 × the database files in MB + 4,096 MB (GTDB r232 c200 + fungi RefSeq: 34,601 MB) | FAIL | fewer databases, c 1000 builds (about 5 × less memory), a bigger machine |
| amplicon references (`references.refdb_root`, default `refdb/` in the repository) | MetaFlux downloads what the marker and method need on the first run and builds the derived files itself | WARN: the folder does not exist yet | choose a shared folder (get-databases) or let the first run fill this one |

## Reads and settings

| Check | Tests | Fails when | Fix |
|---|---|---|---|
| reads (`input.fastq_dir`) | the folder exists and holds `<sample>_R1.<ext>` (shotgun also `<sample>_1.<ext>`). For a BioProject run only: the folder is set | FAIL | link the files under these names in a new folder (Illumina names such as `S1_L001_R1_001.fastq.gz` do not match) |
| read naming | amplicon needs `_R1/_R2` | FAIL | links named `_R1/_R2` |
| read extensions | one extension for all files: `fastq.gz`, `fq.gz`, `fastq` or `fq` (before v2.7.0 only `fastq.gz` or `fastq`) | FAIL | rename or link |
| read pairs | every R1 has its R2, same extension. Before v2.7.0 a local shotgun sample without R2 gets an SRA download planned, and Snakemake deletes its R1 file first | FAIL | complete the pairs |
| output folder contents | `output.out_dir` is new | WARN: it holds files; Snakemake goes on from them | a new folder for a new run |
| output folder length (before v2.7.0 only) | 16S or ITS with `amplicon.extraction.enabled: true`: the absolute `out_dir` at most 210 bytes | FAIL: Metaxa2 or ITSx fail silently above | a shorter path, or v2.7.0 |
| taxonomy method | gyrB and rpoB need `rdp`, COI needs `sintax` (the template default is `sintax`) | FAIL | set `amplicon.taxonomy.method` |
| primer files | `amplicon.primers.fwd` and `.rev` name FASTA files | FAIL: unset or missing | ask the user for the primer pair (configure) |
| primers in the reads | in the first 1,000 pairs of up to 8 samples, R1 starts with the forward primer and R2 with the reverse one (IUPAC codes, up to 20 % mismatches, up to 10 bases in) | FAIL: below 20 % either way (primer trimming discards pairs without both primers). WARN: R1/R2 swapped, or both orientations | ask which primers were used and whether they were already removed; swapped: links with R1 and R2 exchanged; both: `orientation: mixed` |
| quality values | distinct quality values above Q2 in each sample's first 1,000 R1 reads: 3-10 without neighbours = binned (NovaSeq, NextSeq), 20 or more = continuous (MiSeq) | WARN: kinds differ between samples (`choose_error_model` stops under `error_model: auto`); fewer than 3 values (re-encoded files) | one output folder per instrument; the original FASTQ files |
| truncation method | binned values with `amplicon.trunc_len.method: quality` | WARN | `simulate` keeps more pairs on binned data (`docs/amplicon/length-and-truncation.md`) |
| read length (shotgun) | the longest read of the first sample against `shotgun.fastp.min_read_length` | WARN: the minimum is at or above the read length; a sample left with no pair fails in Kraken2 (`pigz: skipping`) | a lower minimum (about 70 for 2 × 100 reads) |
