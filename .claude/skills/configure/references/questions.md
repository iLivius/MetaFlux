# MetaFlux run config: the interview and the settings to leave alone

The template `config/config.yaml` explains every key in its comments. Snakemake always loads it underneath the run config, as long as Snakemake starts in this repository.

## Before asking

- List the input folder (names only) and state what the names show: samples, extension, pairing, `_R1/_R2` or `_1/_2`.
- After the marker and primers are known, run `check-setup`: its primer scan, read length and quality kind answer questions 7, 10 and 11 below from the reads.

## The questions, in order

Ask only what the files cannot tell. Give the default and the reason with each question.

### Every run

1. **Mode** (`mode`). Were the libraries made by PCR with one primer pair (`amplicon`), or from total DNA (`shotgun`)? Default `amplicon`. Never infer it: a wrong mode runs to the end. Manual: `docs/getting-started/choosing-a-mode.md`.
2. **Reads** (`input.fastq_dir`). Where are the paired-end FASTQ files? Shotgun alternative: an NCBI BioProject to download (`input.bioproject`, optionally `input.accession_list`); only paired runs are kept, and the reads land in `input.fastq_dir`.
   - Names: `<sample>_R1.<ext>` and `<sample>_R2.<ext>`; shotgun also `<sample>_1/_2`.
   - Other names (Illumina `S1_L001_R1_001.fastq.gz`): links under the expected names in a new folder, after the user's yes.
   - Sample names: none of `* # @ % ^ / ! ? & : ; | < >` or a space. Names read as numbers or missing values (`001`, `NA`, `TRUE`) stop amplicon and sylph runs, and give a warning with Kraken2 alone.
3. **Output folder** (`output.out_dir`). Where should the results go? One new folder per run. A folder that holds results is resumed in place; changing the profiler in a finished shotgun folder stops or warns. Manual: `docs/reference/output.md`.

### Amplicon

4. **Marker** (`amplicon.type`: `16S`, `ITS`, `18S`, `gyrB`, `rpoB`, `COI`). For ITS also the region (`amplicon.its_region`, default `ITS2`): ITS1F/ITS2 amplify ITS1; ITS3, fITS7 or gITS7 with ITS4 amplify ITS2 (general knowledge, not in the manual). A wrong region leaves ITSx empty and stops the run. Manual: `docs/amplicon/markers/index.md`.
5. **Primers** (`amplicon.primers.fwd`, `.rev`, two FASTA files). Which pair was used? The manual names validated pairs per marker:
   - test-data pairs: 16S 799F/1175R, ITS ITS3/ITS4, 18S TAReuk454FWD1/TAReukREV3, gyrB F64/R353, rpoB Univ_rpoB_deg_F/R, COI BF3/BR2 (`.test/primers/<marker>/`);
   - named in the marker pages: 16S 341F/805R and 515F/806R; COI mlCOIintF-XT/jgHCO2198 and fwhF2/fwhR2n; five 18S pairs (`docs/amplicon/markers/18S.md`).
   Files: gene-specific part only, 5' to 3' as ordered, the reverse primer not reverse-complemented, IUPAC codes kept. Put them next to the run config, in `config/primers/<run name>/` (git ignores it, like the run config), not into `.test/`, whose primers are tracked test data.
6. **Reference folder** (`references.refdb_root`, default `refdb/` in this repository; with it `references.phix.fasta`, default `refdb/phix/phix.fna`). Propose a shared folder outside the checkout so later checkouts reuse the downloads (skill `get-databases`).
7. **Orientation** (`amplicon.primers.orientation`, default `fixed`). From the preflight's primer scan:
   - nearly every R1 starts with the forward primer: `fixed`;
   - nearly every R1 starts with the reverse primer: links with R1 and R2 exchanged in a new folder, and keep `fixed`;
   - a real mix (adapters ligated onto finished amplicons): `mixed`, which drops 0.006-0.15 % of pairs.
   - A primer found in neither read means wrong or already-removed primers. Primer trimming keeps only pairs with both primers, so every pair would be lost: ask the user before going on.
8. **Taxonomy method** (`amplicon.taxonomy.method`, template `sintax`).
   - gyrB and rpoB: `rdp`, required. COI: `sintax`, required. The other value stops the run.
   - 16S, ITS, 18S: ask. 16S species names need `rdp` (SILVA assignSpecies). sintax needs about 2-3 GB of memory; rdp is given 16 GB.
9. **Taxon filter** (`amplicon.taxonomy.filter.keep`, `.discard`; commented out in the template, so no filtering by name). Which organisms should the table keep, and which contaminants of the blank controls should it drop? Usual values from the template comments:
   - 16S: keep `[d__Bacteria, d__Archaea]`, discard `[o__Chloroplast, f__Mitochondria]`;
   - ITS: keep `[k__Fungi]`;
   - 18S: keep `[d__Eukaryota]`;
   - COI: keep `[k__Metazoa]` for animal surveys;
   - gyrB, rpoB: none.
   A token that can never match the reference stops the run at start-up. Manual: `docs/amplicon/taxon-filter.md`.
10. **Expected length** (`amplicon.expected_length`, default `auto`, measured on the reference with the primers). Ask only when needed:
    - 18S V9 (Euk1391F/EukBr): set it by hand, for example `[115, 150]`;
    - reads too short for the measured length: `pick_trunclen` stops with the shortfall and the setting to change; `amplicon.probe_length_stat.<marker>` (`median`, `q3`) or a number is the usual fix;
    - ITS: keep `auto`.
    Known 95th-percentile lengths: 16S 341F/805R 429 bp, 799F/1175R 385 bp, 515F/806R 255 bp; rpoB 395 bp; gyrB about 247 bp. R1 + R2 minus both primers should reach the amplicon length + 12 bp. Manual: `docs/amplicon/length-and-truncation.md`.
11. **Truncation method** (`amplicon.trunc_len.method`, default `quality`). From the preflight's quality kind:
    - binned values (NovaSeq, NextSeq, MiSeq i100): propose `simulate`, which put 6-7 % more reads into ASVs on binned mock data, with the same true sequences;
    - continuous values (MiSeq): keep `quality`;
    - binned and continuous samples in one folder, or files with fewer than 3 quality values (rewritten by ENA or SRA Lite): `choose_error_model` would stop; one output folder per instrument, or the original files.
    Not yet tested on NovaSeq 6000 or XLEAP-SBS data.

Optional, only if the user raises them:

- `amplicon.phylogeny.enabled` (default `false`): 16S only, a tree for UniFrac and Faith's PD.
- `references.silva.release` (unset = 144; alternative `"138.2"`; not in the template).

### Shotgun

4. **Profiler** (`shotgun.profiler`, default `kraken2`; `sylph` or `both`). Follows from the databases the user has. Read extraction and the k-mer evidence need Kraken2. Adding sylph to a finished Kraken2 folder needs a new output folder.
5. **Kraken2 index** (`references.kraken_db`, a folder). Where is it? Then the preflight checks the files (skill `check-setup`); a missing index goes to `get-databases`.
6. **sylph** (`references.sylph_databases`, each entry `path` + `taxonomy`; `references.sylph_taxonomy_dir`). Where are the files and the lineage tables? The taxonomy follows from the file name (`gtdb-r232-c200-dbv1.syldb` → `GTDB_r232`, `fungi-refseq-2025-10-11-c200-dbv1.syldb` → `FungiRefSeq-latest`, `globdb_r232_sylph_c200.syldb` → `GlobDB_r232`). Memory: 1.2 × the files + 4,096 MB.
7. **Host** (`shotgun.decontamination.host_genomes`, default `[]` = no host removal). Did the samples come from a host whose DNA should be removed first? Propose a local file rather than a URL (a URL is fetched again for every new output folder). The human index needs about 24-28 GB of memory. Manual: `docs/shotgun/decontamination.md`.
8. **Minimum read length** (`shotgun.fastp.min_read_length`, default `100`). From the preflight's read length: it must sit below the read length; about 70 for 2 × 100 reads.
9. In shotgun runs, setting both amplicon primer keys to `null` silences the placeholder-primer note.

Optional, only if the user raises them: `shotgun.bracken.tax_lev: G` for a shallow index; `shotgun.taxonomy_filter.*`; `shotgun.extract_taxa`.

## Writing the file

- Copy `config/config.yaml` to `config/<run name>.yaml` and change only the agreed keys. Keep every comment. For a resume, copy the run's own config instead (step 1 of the skill).
- A key written twice in one block stops the run at start-up.
- A block whose lines are all commented out replaces the template's block with nothing; for `dada2:` and `learn_errors:` that stops the run.
- A list replaces the whole list: `max_ee: [1]` drops the R2 value.
- Never create `config/markers/<marker>.yaml`: it replaces the shipped marker pack whole.

## Settings to leave alone

Change one only when a MetaFlux stop message or the user asks, and say why.

| Key | Default | Why |
|---|---|---|
| `amplicon.seed` | `42` | Fixes the error-model draw, the taxonomy bootstrap and the tree; `0` makes VSEARCH pick a random seed. |
| `amplicon.cutadapt.max_error_rate` | `0.2` | Above Cutadapt's 0.1 on purpose: a pair without a primer match is discarded. The length probe uses it too. |
| `amplicon.cutadapt.trim_final_cycle` | `auto` | The extra last cycle agreed with the other mate in only 60-86 % of MiSeq pairs; `auto` cuts it only where DADA2 does not truncate. |
| `amplicon.trunc_len.mode`, `.q_threshold`, `.q_floor`, `.resolve_policy` | `auto`, `20`, `15`, `raise_trunc` | Manual cuts only after `auto` fails; a pair that cannot merge is lost, hence `raise_trunc`. |
| `amplicon.trunc_len.min_read_coverage_pct` | `95` | On the 18S set a 288 bp cut kept 9 of 908,768 pairs; 271 bp kept 90.9 %. |
| `amplicon.probe_length_stat.16S`, `.18S`, `.rpoB`, `.COI` | `p95` | Keep all four keys: the running marker's key is required at start-up. |
| `amplicon.min_overlap`, `amplicon.dada2.merge.min_overlap`, `.max_mismatch` | `12`, `12`, `0` | DADA2 defaults. With 10 and 2, 1.4 % more 16S reads merged and the run had 22.7 % more ASVs, mostly rare. |
| `amplicon.dada2.max_ee`, `.trunc_q` | `[2, 5]`, `2` | A raised `trunc_q` strips the low quality values, and `error_model: auto` then stops. |
| `amplicon.dada2.filter.min_len_stat` | `null` | For ITS, `q1` puts the floor near 175 bp, above about 24 % of UNITE. |
| `amplicon.dada2.learn_errors.max_consist` | `200` | 186 of 194 learning runs converged within 8 rounds, the slowest in 101; `999` can run about 60 h per read direction. |
| `amplicon.dada2.learn_errors.max_flat_rounds` | `20` | On replayed runs the early stop changed at most 0.04 % of reads. |
| `amplicon.dada2.learn_errors.error_model` | `auto` | Chosen per read direction from the quality values; `loess` or `binned` only when a stop message asks. |
| `amplicon.dada2.learn_errors.accept_unconverged` | `[]` | Takes only the code a `check_error_model` stop prints, in that output folder's run config, after the user agrees (skill `monitor`). |
| `amplicon.dada2.learn_errors.custom_error_function.*` | `""` | Experimental; its environment cannot be built on Apple Silicon or Linux on ARM. |
| `amplicon.dada2.pool`, `.learn_errors.nbases`, `.dada.omega_a` | `false`, `1e8`, `1e-40` | DADA2 defaults. Pooling finds more rare variants, costs time and changes the table. |
| `amplicon.dada2.chimera.method`, `.min_fold_parent`, `.allow_one_off` | `consensus`, `4`, `false` | Chosen on purpose (4 removes fewer sequences than DADA2's default). |
| `amplicon.dada2.merge.just_concatenate`, `.trim_overhang` | `false`, `true` | `just_concatenate` joins every pair with Ns without an overlap check. |
| `amplicon.taxonomy.min_boot`, `.sintax_cutoff`, `.try_rc`, `.silva_other` | `80`, `0.8`, `true`, `verbatim` | The two cut-offs match each other; `silva_other` switches SILVA files, which are then built again. |
| `amplicon.taxonomy.filter.enabled`, `.discard_min_support`, `.organelles`; `amplicon.extraction.enabled` (16S, ITS) | `true`, `50`, `metaxa2`, `true` | On the 16S set, 8 plant-mitochondrial ASVs were classified as bacteria and only Metaxa2 caught them. |
| `amplicon.coi.frame_check`, `.length_tolerance`, `.offtarget_guard` | `true`, `9`, `true` | On the COI mocks they removed bacterial ASVs and 0.1-0.6 % of reads and lost no specimen; the tolerance must be a multiple of 3. |
| `amplicon.length_filter.mode`, `.window_margin`, `.range` | `auto`, `50`, `null` | The window comes from the length probe. |
| `amplicon.decontamination.remove_phix`, `references.phix.fetch_url` | `true`, NCBI | Removes the PhiX spike-in. |
| `amplicon.phylogeny.*`, `resources.threads.phylo_tree` | as shipped, `1` | Fixed so two runs give identical trees. |
| `shotgun.kraken.confidence`, `.hit_groups` | `0.15`, `3` | The Bracken threshold and the k-mer floor were fitted at these values. |
| `shotgun.kraken.memory_mapping` | `true` | Jobs share the index through the file cache; with `false` each job declares `hash.k2d` + 10 % (about 124 GB for PlusPF). |
| `shotgun.bracken.threshold`, `.threshold_alpha`, `.threshold_min` | `auto`, `5.0e-05`, `10` | A fixed threshold of 10 cost 0.43 F1 on the D6331 mock. |
| `shotgun.bracken.tax_lev` | `S` | `D` and `K` stop the run; `P` to `F` warn. `G` for a shallow index. |
| `shotgun.kmer_evidence.*` | off, floor `300` | Report only by default; the `auto` floor removed 2.7-15.1 % of read pairs and assumes 2 × 150 reads. |
| `shotgun.decontamination.remove_phix`, `.host_min_id` | `true`, `0.95` | PhiX is still spiked in; 0.95 suits a host reference of the same species. |
| `resources.threads.sylph_sketch` | `1` | At 8 threads the sketch differed between runs. |
| `resources.mem_mb.sylph_profile` | `null` | Worked out from the database files. |
| other `resources.*` | as shipped | Threads are scaled down to `--cores`; memory is a command-line question (`--resources mem_mb=...`), not a config edit. |
