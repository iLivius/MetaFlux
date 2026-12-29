# MetaFlux databases in detail

Two groups:

- **Amplicon references**: MetaFlux downloads them itself. The user only chooses the folder.
- **Shotgun databases**: the user supplies them. MetaFlux never downloads a Kraken2 index or a sylph database.

Sizes are in decimal units (1 GB = 10^9 bytes), measured on MetaFlux v2.7.0 copies.

## Amplicon references (downloaded by MetaFlux)

### How fetching works

- **Where.** A file goes to `<references.refdb_root>/<name in the marker pack>`. `refdb_root` defaults to `refdb`, read from the launch folder, so the default is `refdb/` in this repository. A `references.<db>.<file>` key in the run config moves a single file, for example `silva: {species: /shared/refdb/silva_v144_assignSpecies.fa.gz}`.
- **Two exceptions.** PhiX goes to `references.phix.fasta` (default `refdb/phix/phix.fna`) and does not follow `refdb_root`. The length-probe cache always goes to `refdb/cache/` of this repository. So a run config that moves `refdb_root` should move `references.phix.fasta` too.
- **When.** During a normal run, the first time a job needs the file. Nothing is downloaded by a dry run. There is no separate download step.
- **What.** Only the files the run's `amplicon.type`, `amplicon.taxonomy.method`, `amplicon.expected_length` and SILVA release need.
- **Once.** A file already on disk is not fetched again. Files MetaFlux builds from a download (marked "built" below) are rebuilt when a script or setting they come from changes. A fresh checkout has new file dates, so the builds run again and every output folder that reads them reruns the steps after.
- **Checksums.** SILVA (md5), MIDORI2 (md5 of the zip, sha256 of the member) and the bacterial COI homologues (sha256) are checked. On a mismatch the file is deleted and the rule fails; its log is `<output folder>/logs/refdb/fetch_<name>.log`.
- **Temporary space.** UNITE (both archives) and the FROGS rpoB archive are unpacked in `$TMPDIR` (2 GB is ample). The two MIDORI2 zips are unpacked beside their target and deleted afterwards.
- **Host tools.** `unzip` must be installed on the machine (UNITE UCHIME and MIDORI2). `wget` comes from MetaFlux's own environment.
- **Parallel launches** from different checkouts that share one `refdb_root` do not see each other's downloads in progress (each checkout has its own Snakemake lock). Let one run fetch the references before starting the others. This is inferred, not tested.
- **Built files with several MetaFlux folders on one `refdb_root`.** A new checkout makes each built file its runs need again, once, with the same content; so does an update that changes the conversion script (v2.7.1 changed all of them). Until the new file is done, it is missing from `refdb_root`. A run from another folder that is about to read it stops with a missing-file error: wait until the file is back, then resume (skill `monitor`, `references/stops.md`, "Known failures"). MetaFlux before v2.7.1 writes the file in place instead, and a run that reads it in the meantime gets part of the reference without an error, so bring every folder that shares the references to v2.7.1 or later. Manual: `docs/getting-started/installation.md`.
- **v2.6.x and later versions sharing one folder.** Only the COI references differ: v2.7.0 and later use the bacterial COI homologues `gtdb-r232.v2` (new folder) and build the converted MIDORI2 file under the same name from a different list. Keep a separate `refdb_root` for COI runs of each version.

### What each marker downloads

Sources and checksums are fixed in `workflow/markers/<marker>.yaml`.

| Marker and method | Files kept under `refdb_root` | Kept on disk |
|---|---|---|
| 16S, SILVA 144, sintax (template default) | `silva/`: toGenus training set (download), 7-rank training set (built), SINTAX file (built) | 0.57 GB |
| 16S, SILVA 144, rdp | `silva/`: toGenus training set, 7-rank training set (built), assignSpecies | 0.55 GB |
| 16S, SILVA 138.2 (`references.silva.release: "138.2"`) | `silva/`: training set from Zenodo 14169026, plus assignSpecies (rdp) or a built SINTAX file (sintax) | 0.21 GB (rdp), about 0.26 GB (sintax) |
| ITS, sintax, length `auto` | `unite/`: UNITE UTAX 19.02.2025, UCHIME ITS1 and ITS2 subregions | 0.15 GB (plus about 0.17 GB in `$TMPDIR` during the first fetch) |
| ITS, rdp, length `auto` | `unite/`: UNITE general release dynamic s_all 19.02.2025, UCHIME files | about 0.32 GB |
| 18S, sintax, length `auto` | `pr2/`: PR2 5.1.1 UTAX file and its domain-first copy (built); `silva_euk/`: SILVA-Euk 132 (for the length probe) | 0.14 GB |
| 18S, rdp, length `auto` | `pr2/`: PR2 5.1.1 DADA2 file; `silva_euk/` | about 0.08 GB |
| gyrB (rdp only) | `gyrb/`: DD7RZ8 v6 training set (DOI 10.57745/DD7RZ8) | 0.003 GB |
| rpoB (rdp only) | `rpob/`: FROGS RefSeq rpoB 20240707, converted to a DADA2 training set (built). The 0.18 GB archive is temporary; rebuilding the training set downloads it again. | 0.03 GB |
| COI (sintax only) | `midori2/GB273/`: MIDORI2 GB273 CO1 SINTAX file, its NCBI taxonomy, the converted file and its count report (built); `bacterial_cox1/gtdb-r232.v2/`: three files (DOI 10.5281/zenodo.24189850) | 1.04 GB (plus the 0.58 GB and 0.07 GB zips during the first fetch) |
| PhiX, every marker with `amplicon.decontamination.remove_phix: true` (default) | `references.phix.fasta` and its bowtie2 index (built) | 0.008 GB |
| Length-probe cache, `expected_length: auto` | `refdb/cache/` of this repository, one pair of files per marker and primer pair | 0.003-0.057 GB each |

No model is downloaded: DADA2 learns its error models in each run, and Metaxa2 and ITSx bring their profiles in their conda packages.

### What to propose

- One shared reference folder per machine, outside every checkout and every output folder, set in each run config as `references.refdb_root: <folder>` and `references.phix.fasta: <folder>/phix/phix.fna`.
- If a reference folder already exists on this machine (ask the user), reuse it rather than a second copy.
- The first run that needs the files fetches them: it needs internet access and the space in the table.

## Shotgun databases (supplied by the user)

### Kraken2 + Bracken index

- **Needed when:** `shotgun.profiler: kraken2` (default) or `both`.
- **Config key:** `references.kraken_db`, the folder, not a file.
- **Complete when:** `hash.k2d`, `opts.k2d`, `taxo.k2d` and `database<L>mers.kmer_distrib` files are present. MetaFlux reads `taxo.k2d` at start-up and stops if it is missing or damaged. Bracken takes the `.kmer_distrib` closest to the read length.
- **Source:** the pre-built index catalog named in `docs/shotgun/databases.md` ("Choosing an index"). The same page gives the download, the md5 check and the unpacking ("Downloading").
- **Version:** MetaFlux runs Kraken2 2.17.1. The manual lists the builds it has read: `k2_pluspf_20251015`, `k2_pluspf_20260626`, `k2_gtdb_genome_reps_20250609`, `k2_NCBI_reference_20251007`. Propose one of these and record the dated build for the methods.
- **Size:** PlusPF 2026-06-26 is 118.6 GB unpacked, of which `hash.k2d` is 118.0 GB. The tarball and the unpacked files sit on disk together until the tarball is removed (removing it is the user's step).
- **Memory:** with `shotgun.kraken.memory_mapping: true` (default) the index should fit in the page cache; capped builds (`pluspf_16gb` and similar) fit smaller machines, with more unclassified reads.
- **Tool check:** `kraken2-inspect --db <folder> --skip-counts`.

### sylph databases

- **Needed when:** `shotgun.profiler: sylph` or `both`.
- **Config key:** `references.sylph_databases`, a list of `path` (a `.syldb` or `.syl2db` file) and `taxonomy` (a sylph-tax name, or the path of a table of the user's own).
- **Source:** sylph's Pre-built databases page (`docs/shotgun/sylph.md`). The GlobDB file is on GlobDB's own server.
- **Pairs:** `gtdb-r232-c200-dbv1.syldb` → `GTDB_r232`; `gtdb-r226-…` → `GTDB_r226`; `globdb_r232_sylph_c200.syldb` → `GlobDB_r232`; `fungi-refseq-2025-10-11-c200-dbv1.syldb` → `FungiRefSeq-latest`.
- **Rules MetaFlux checks at start-up:** built at c 200 or c 1000 (c 100 stops); one database per family (not two GTDB releases, not c 200 and c 1000 of one release); GTDB or GlobDB, not both; GlobDB r226 is refused; no viral databases.
- **Sizes:** GTDB r232 c 200: 25.9 GB; fungi RefSeq 2025-10-11 c 200: 0.78 GB. c 1000 builds are about 5 × smaller in memory.
- **Memory:** 1.2 × the files + 4,096 MB is what MetaFlux requests (measured peak 1.01-1.11 × the files).
- **Complete when:** the file has its published size. MetaFlux checks only the name and that the file exists; a truncated file fails in `sylph profile`.
- **Tool check:** `sylph inspect <file>`.

### sylph-tax lineage tables

- **Needed when:** a `taxonomy` above is a sylph-tax name.
- **Config key:** `references.sylph_taxonomy_dir`.
- **Fetch:** `sylph-tax --no-config --taxonomy-dir <folder> download` with sylph-tax 1.9.2 (MetaFlux's `workflow/envs/sylph.yaml`), about 80 MB, every table at once; one failed table stops the command. Or one `wget` per table, with the URLs in `docs/shotgun/sylph.md`.
- **Complete when:** the table of every listed taxonomy is in the folder; otherwise the run stops at start-up. A folder filled before GlobDB r232 was added may lack `globdb_r232_taxonomy.tsv.gz`.

### Host genomes (optional)

- **Key:** `shotgun.decontamination.host_genomes` (default `[]`, no host removal).
- A URL there is fetched into `<output folder>/01.preprocessing/refs/` of every new output folder; a local file avoids that. The manual's suggested masked human file is about 0.9 GB (`docs/shotgun/decontamination.md`).

### Not needed in shotgun mode

- PhiX: BBDuk uses the copy inside its own package. `references.phix.fasta` is still read at start-up, so keep the key.

## Other network access

- conda-forge and bioconda, the first time each environment is built.
- Shotgun with `input.bioproject`: NCBI is queried when the workflow is read (also in a dry run), and the reads are downloaded into `input.fastq_dir`.
