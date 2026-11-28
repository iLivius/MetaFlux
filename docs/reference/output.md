# Output files

Everything a run produces goes under the directory named in `output.out_dir`.
Two things are deliberately written elsewhere: reference databases, which are
cached under `references.refdb_root` (`refdb/` by default) so that every run
reuses the same downloads, and — in shotgun BioProject mode — the FASTQs fetched
from SRA, which land in `input.fastq_dir`.

Inside `out_dir` the directories are numbered, with two digits, in the order the
stages run, so a plain `ls` reads like the pipeline itself. Both modes also write
`logs/` (mostly one log per rule, or one per sample where the rule runs per sample; see
[below](#logs-benchmarks-and-_aux)),
`stats/read_tracking.txt` and `multiqc/multiqc_report.html`.

!!! warning "One output directory per mode"

    Amplicon and shotgun runs use different numbered directories, but they share
    the names `stats/read_tracking.txt` and `multiqc/multiqc_report.html`. Pointing
    both modes at the same `out_dir` overwrites those two files. Give each mode its
    own `out_dir`.

---

## Amplicon mode

### Layout

```text
out_dir/
├── 01.reads/         # symlinks to the input FASTQs (visibility only)
├── 02.no_phix/       # PhiX-filtered reads      (absent when remove_phix: false)
├── 03.stripped/      # primer-trimmed reads
├── 04.filtered/      # DADA2 filterAndTrim output
├── 05.dada2/         # ASV sequences and count tables at each stage, and the two error models
├── 06.taxonomy/      # asv_table.txt, asv_table_seqs.txt, taxon_seq_table.txt,
│                     # asv_table_unfiltered.txt (every ASV, removed ones included)
│                     # (+ _sintax_raw.tsv on the sintax path)
│                     # (+ coi_screens.tsv, bacterial_cox1_asvs.tsv,
│                     #    coi_asv_flags.tsv for COI)
├── 07.phylogeny/     # alignment + unrooted tree  (only when phylogeny.enabled: true)
├── stats/            # read counts, falco/, cutadapt/, trunclen.json, dada2/
│                     # (with the error-model report and its MultiQC files),
│                     # taxonomy_reference_check.json
│                     # (+ orientation/ when primers.orientation: mixed)
│                     # (+ phylogeny/ when phylogeny.enabled: true)
├── multiqc/          # multiqc_report.html + multiqc_data/
├── logs/             # per-rule logs
├── benchmarks/       # runtime/memory for rm_phix and trim_primers
└── _aux/primers/     # reverse-complemented primers used by Cutadapt
```

Three files carry the result of an amplicon run: `06.taxonomy/asv_table.txt`
(ASV × sample counts plus a taxonomy string), `05.dada2/seqs_lenfilt.fasta` (the
sequences those ASV IDs refer to, and also those of the ASVs that the taxon filter and,
in COI runs, the COI screens remove later; `06.taxonomy/taxon_seq_table.txt` holds the
sequences of the kept ASVs only), and `stats/read_tracking.txt` (how many reads
survived each stage, per sample). Next to them, `06.taxonomy/asv_table_unfiltered.txt`
is the same table before the taxon filter, with the step that removed each ASV.
Everything else is intermediate data or QC.

### Reads: `01.reads/` → `04.filtered/`

| Directory | Files | Rule | What happened |
|---|---|---|---|
| `01.reads/` | `{sample}_R1.fastq.gz`, `_R2` | `link_reads` | Symlinks pointing back at `input.fastq_dir`. Nothing reads from here — the downstream rules open the originals. The links exist so the run directory shows which files went in. They are named `.fastq.gz` whatever the extension of the input, so with uncompressed input (`.fastq` or `.fq`) they point to plain FASTQ files. |
| `02.no_phix/` | `{sample}_R1.fastq.gz`, `_R2` | `rm_phix` | Bowtie2 against the fetched PhiX reference; the pairs that do *not* align are kept. Present only when `amplicon.decontamination.remove_phix` is `true` (the default). |
| `03.stripped/` | `{sample}_R1.fastq.gz`, `_R2` | `trim_primers` | Cutadapt removes the primers at the 5' end and any read-through of the opposite primer at the 3' end. Before that it can remove the last base of every read, by default from untruncated (ITS) reads of a run with an extra last sequencing cycle (`cutadapt.trim_final_cycle`, see [the extra last cycle](../amplicon/overview.md#the-extra-last-cycle)). With `primers.orientation: mixed` a second pass recovers the pairs that arrived the other way round and swaps their two mates back, so that their forward read is in R1; in a mixed library the R1 file then holds read 1 of some pairs and read 2 of the others. Both 5′ calls then need at least 10 primer bases, so that hardly any pair is kept by both passes and written here twice (see [the mixed-orientation second pass](../amplicon/overview.md#the-mixed-orientation-second-pass)). |
| `04.filtered/` | `{sample}_R1_filt.fastq.gz`, `_R2_filt` | `dada_filter` | DADA2 `filterAndTrim` with the `truncLen` decided in `stats/trunclen.json`. This is the last per-sample FASTQ; from here DADA2 works on all samples at once. |

### Inside `05.dada2/`

Most files here are two kinds of output — the **ASV sequences** and the **ASV count
table** — written again after each processing step. The table reads left to right in
pipeline order. Within the count tables,
`head_names` columns are `ASV_#` identifiers and `head_seqs` columns are the full
ASV sequence; the counts are identical, only the labels differ.

| Output | DADA2 | + Extraction *(optional)* | + Length filter |
|---|---|---|---|
| **ASV sequences** (FASTA) | `seqs.fasta` | `seqs_extracted.fasta` | `seqs_lenfilt.fasta` |
| **Counts** — `ASV_#` keyed | `seqtab_head_names.txt` | `seqtab_extracted_head_names.txt` | `seqtab_lenfilt_head_names.txt` |
| **Counts** — sequence keyed | `seqtab_head_seqs.txt` | — | `seqtab_lenfilt_head_seqs.txt` |
| **Extras** | `read.counts` | Metaxa2 / ITSx results and working dir | — |

The rules behind the columns are `dada_seqtab`, `target_extract` and
`dada_length_filter`, in that order; `dada_seqtab` denoises with the two error models
that `learn_errors` saved next to them (see "The error models" below).

The last populated column is the final result. `assign_taxonomy` reads two of these
files: the length-filtered FASTA `seqs_lenfilt.fasta` and the `ASV_#`-keyed
`seqtab_lenfilt_head_names.txt`. For 16S with extraction on it also reads Metaxa2's
call for each ASV, `metaxa2_origin.tsv` (see the extraction trail below), for the
organelle filter. (The read-tracking step also opens
`read.counts` and the `head_names` seqtabs, but only to count reads per stage.)
The sequence-keyed tables — `seqtab_head_seqs.txt` and
`seqtab_lenfilt_head_seqs.txt` — are terminal deliverables: the same counts
relabelled by sequence, convenient for merging runs or feeding another tool, but
no rule in the workflow reads them.

With extraction switched off, the middle column does not exist and the length
filter runs straight on the DADA2 output. Extraction is off whenever
`amplicon.extraction.enabled` is `false`, and is forced off (with a warning) for
markers that have no region extractor — 18S, gyrB, rpoB and COI.

**The extras.** `read.counts` is a TSV written by `dada_seqtab`: one row per
sample, columns `stripped`, `filtered`, `denoised`, `merged`, `non_chimeric`. It
is the raw material for the DADA2 part of `stats/read_tracking.txt`.

**The error models.** `error_model_R1.rds` and `error_model_R2.rds` are the error
models DADA2's `learnErrors` fitted to the filtered R1 and R2 reads: for each quality
score, how often each base is read as each other base. They are written by
`learn_errors`, exactly as `learnErrors` returned them (the final table, the table that
went into each round, and the counts the final table was fitted to), and read by
`error_model_report`, which draws them, and by `dada_seqtab`, which denoises with them.
In R, `readRDS()` opens them and `dada2::plotErrors()` draws them. How their learning
ended is in `stats/dada2/error_model.json` (below). How the models are learned, checked
and reported on: [DADA2 error model](../amplicon/error-model.md).

The extraction step leaves a per-extractor trail:

| Marker | Extractor | Files in `05.dada2/` |
|---|---|---|
| 16S | Metaxa2 | `metaxa2_extraction.results.txt` (Metaxa2's own summary), `metaxa2_origin.tsv` (Metaxa2's origin call per extracted ASV, read by the organelle filter), `metaxa2_collapse_map.tsv`, plus the raw `seqs.*` working files under `metaxa2/` |
| ITS | ITSx | `itsx_extraction.summary.txt`, `itsx_collapse_map.tsv`, plus the raw `seqs.*` working files under `_itsx_tmp/` |

Some of the raw working files differ between two identical runs, also of earlier
versions, while every table of the extraction stays the same: `metaxa2/seqs.summary.txt`
and `_itsx_tmp/seqs.summary.txt` (with its copy `itsx_extraction.summary.txt`) hold the
start and end times, Metaxa2's own classification in `metaxa2/seqs.taxonomy.txt` can
change in a few rows, and ITSx writes `_itsx_tmp/seqs.graph` in the order its searches
finish. Leave them out when you compare two runs.

`itsx_collapse_map.tsv` and `metaxa2_collapse_map.tsv` record how ASVs were merged
after extraction. Two ASVs can differ only in the part the extractor cuts away: the
flanking 5.8S/LSU sequence under ITSx, which always trims, or, now and then, an end of a
16S ASV that Metaxa2 trims. What remains is then identical, so the ASVs are merged into
one, the lowest-numbered (the most abundant), and their counts are added. Each row of
the map is one ASV left after merging, with the original `ASV_#` IDs that went into it;
most rows of a 16S map hold one ID.

### `06.taxonomy/`

Three tables, all written by `assign_taxonomy`, all built from the same filtered
set of ASVs: two count tables that differ only in what labels the rows (the `ASV_#` ID
or the sequence), and `taxon_seq_table.txt`, with one column per rank and then the
sequence. A fourth,
`asv_table_unfiltered.txt`, is written by the same rule and holds every ASV that
reached the filter, the removed ones included (see below).

With `taxonomy.method: sintax` (the value set in the template `config/config.yaml`;
when the key is missing, MetaFlux uses `rdp`), the directory also holds
`_sintax_raw.tsv`, the raw VSEARCH `--tabbedout` result the parser was fed. It is
kept for troubleshooting and no rule reads it. Above one thread its lines come in the
order VSEARCH finishes them, so sort it before comparing two runs; the tables built from
it do not depend on that order.

| File | Rows | Columns |
|---|---|---|
| `asv_table.txt` | `ASV_#`, in a first column named `asv_id` | one per sample, then `taxonomy` |
| `asv_table_seqs.txt` | the ASV sequence, in a first column named `sequence` | one per sample, then `taxonomy` |
| `taxon_seq_table.txt` | `ASV_#`, in a first column named `asv_id` | one per taxonomic rank, then `sequence` |
| `asv_table_unfiltered.txt` | `ASV_#`, in a first column named `asv_id`; every ASV that reached the filter | one per sample, then `taxonomy`, `metaxa2_origin`, `filter_status` |

`asv_table_unfiltered.txt` is `asv_table.txt` before the filter, with two more
columns. `metaxa2_origin` is Metaxa2's call for the ASV (`mitochondria`,
`chloroplast`, `bacteria`, `archaea`, `eukaryota`, `uncertain`), or `NA` when
Metaxa2 did not run (markers other than 16S, or extraction off) or made no call.
`filter_status` is `kept` or the first filter step that removed the ASV, in the order
the steps run: for COI first `removed_frame` (the reading-frame check) and
`moved_bacterial_cox1` (the off-target guard), then `removed_keep`, `removed_discard`,
`removed_best_hit`, `removed_organelle`. The `kept` rows are exactly `asv_table.txt`, and the read
counts of all rows add up to the `post_length_filter` column of
`stats/read_tracking.txt`. Use it when the removed ASVs matter, for instance to
compare how many organelle reads two primer pairs pick up — see
[keeping and discarding taxa](../amplicon/taxon-filter.md#the-table-with-everything-asv_table_unfilteredtxt).
Nothing in the pipeline reads it except, in COI runs, the read tracking, which takes the
reads of its `removed_frame` and `moved_bacterial_cox1` rows to work out the columns
`post_frame_check` and `post_bacterial_cox1`; the tree and every other table use the
filtered set.

The rank columns in `taxon_seq_table.txt` come from the marker pack, so they
match the reference's actual depth: `Domain, Kingdom, Phylum … Species` for 16S on
SILVA 144 and for COI, `Domain, Phylum … Species` for 16S on SILVA 138.2 and for rpoB,
`Kingdom … Species` for ITS, `Gene, Phylum … Species` for gyrB, and for 18S PR2's
nine ranks
(`Domain, Supergroup, Division, Subdivision, Class, Order, Family, Genus, Species`)
under `method: rdp`, or eight under `method: sintax`, where PR2's UTAX file joins
Division and Subdivision into one `Division_Subdivision` column. The same column can
therefore sit at a different position from one marker or release to the next: pick the
columns by name (see [reading the tables in R](#reading-the-tables-in-r)).

!!! note "File format"

    The four tables written by `assign_taxonomy` follow R's `write.table` conventions,
    and the rdp and the sintax path write them in exactly the same format:
    tab-separated, with text values (the ASV IDs and sequences, taxonomy strings, rank
    names) wrapped in double quotes and counts as bare numbers. A missing value is an
    unquoted `NA`, as R writes it: a rank the classifier did not reach in
    `taxon_seq_table.txt`, and a missing `metaxa2_origin`. The first column holds the
    row labels and its header cell names it: `"asv_id"`, or `"sequence"` in
    `asv_table_seqs.txt`.
    `read.table(..., sep = "\t", header = TRUE, row.names = 1)` in R and
    `pd.read_csv(..., sep = "\t", index_col = 0)` in pandas both read them, the
    first column as row labels and `NA` as a missing value. Without `row.names = 1`,
    R reads the labels as an ordinary first column, named `asv_id` or `sequence`.

    Up to v2.6.1 that first header cell was empty (`""`), as R writes it for a column
    of row names. In `taxon_seq_table.txt`, where every other cell is text, readers
    that guess whether the first line is a header (`data.table::fread`, for one) took
    the header line for a data row. The two readers above give the same table from
    either version. Read as an ordinary column, the first column used to get a
    stand-in name (`X` in R's `read.table`, `V1` in `fread`, `Unnamed: 0` in pandas);
    it is now called `asv_id` or `sequence`.

!!! note "What stays the same from one version to the next"

    From v2.7.0 on, these properties of the four tables are kept, and any change to them
    is announced in the CHANGELOG:

    - the format in the note above: R's `write.table` conventions, with the first
      column named in the header, `asv_id` (`sequence` in `asv_table_seqs.txt`);
    - the `taxonomy` column right after the sample columns, as the last column of
      `asv_table.txt` and `asv_table_seqs.txt` (in `asv_table_unfiltered.txt` it is
      followed by `metaxa2_origin` and `filter_status`);
    - the rank prefixes of the taxonomy strings: each slot starts with the prefix the
      marker pack lists for its rank (the table [below](#taxonomy-strings-in-the-final-tables);
      gyrB's first slot, the gene tag, has none);
    - the whole species name in the `s__` slot, genus included (its exact form follows
      the reference, see the table of species slots below);
    - no confidence values in these tables: each lineage is cut at the last rank that
      reaches `min_boot` or `sintax_cutoff`, and the values themselves are not written.
      Under `method: sintax`, VSEARCH's own output, with its confidences, is kept as
      `_sintax_raw.tsv`, which is not one of the four tables.

    The `ASV_#` IDs are not among them: they number the ASVs of one run, by read count,
    and the same sequence can get another number in another run or another version.
    Across runs, match ASVs by their sequence, the first column of `asv_table_seqs.txt`.

The contaminant filter (`amplicon.taxonomy.filter.keep` / `.discard`, the best-hit
check and, for 16S, the organelle filter) has already been applied when these tables
are written, so the ASVs it removed are absent here, except from
`asv_table_unfiltered.txt` — see [keeping and discarding taxa](../amplicon/taxon-filter.md).

**COI only.** Three more files, from the COI screens (see
[COI](../amplicon/markers/coi.md#the-coi-screens)). In all three, the column `E` is an
ASV's identity (%) to its closest MIDORI2 record, and in the first two `B` is its identity
(%) to its closest bacterial COI homologue; the off-target guard moves an ASV when B > E.
Nothing in the pipeline reads the last two.

| File | Written by | Rows | Contents |
|---|---|---|---|
| `coi_screens.tsv` | `coi_screens` | every ASV that reached the filter | the ASV's reads summed over all samples, length, open reading frames, `frame_ok`, `length_ok`, B and the closest bacterial gene with its GTDB taxonomy, E, the closest MIDORI2 record, and the species of every record tied at that identity (joined by a vertical bar; `no_species` stands for a tied record without a formal species name), and the verdict (`frame`, `bacterial`, `pass`); read by `assign_taxonomy`. The verdict applies only the screens that are on, the frame check first (an ASV that fails both is `frame`); for a screen that is off, `frame_ok` and `length_ok` (frame check) or B against E (off-target guard) show what it would have done |
| `bacterial_cox1_asvs.tsv` | `assign_taxonomy` | the ASVs the off-target guard moved, in a first column named `asv_id` | counts per sample, what SINTAX had called the ASV, B, the closest bacterial gene and its taxonomy, E, the closest MIDORI2 record, the sequence |
| `coi_asv_flags.tsv` | `assign_taxonomy` | the ASVs of `asv_table.txt`, in a first column named `asv_id` | E, the closest MIDORI2 record, the species of the tied records as in `coi_screens.tsv`, `species_flag` (`ok`, `low_identity`, `shared_sequence`, `no_species`; here `no_species` means that SINTAX called no species) and `far_from_midori2` (1 when E is below 80 %) |

### `07.phylogeny/`

Only when `amplicon.phylogeny.enabled: true` (16S only). The whole directory is absent
otherwise. See [Phylogeny](../amplicon/phylogeny.md).

| File | What it is | What reads it |
|---|---|---|
| `asv_16s.unrooted.nwk` | **The deliverable.** Newick tree of the contaminant-filtered ASVs, tips labelled `ASV_N`. Unrooted on purpose — root it in R after pruning. | Nothing in MetaFlux. Your R session. |
| `asv_16s.aln.fasta` | The MAFFT alignment the tree was built from. Retained so it can be inspected or reused. | `phylo_tree`, `phylo_export`, `phylo_qc`. |
| `asv_16s.fasta` | The extracted ASV sequences, bare `ASV_N` headers — the module's input. | `phylo_align`. |
| `phylogeny.params.json` | Everything resolved at run time: aligner strategy, model, thread counts, tool versions, seed, input checksums, `extra_args`. | `phylo_qc`; and you, when you need to pin a choice. |
| `input.json` | Eligible ASV count, per-ASV lengths, input checksums, and two ordered ID lists: `asv_ids` as the taxonomy table lists them, and `fasta_order`, the sequence-sorted order the alignment was actually built in. Also what decides whether a tree is attempted. | `phylo_qc`, `phylo_export`. |
| `aln_run.json` | Per-step provenance for the alignment, merged into `phylogeny.params.json`. | `phylo_export`. |
| `<backend>/` | The backend's own files — `iqtree/`, `fasttree/` or `raxml-ng/` — plus `tree_run.json`. Inspection only. | `phylo_export` reads the tree and `tree_run.json`; the rest is for you. |

Two things to know about what is and is not here:

- **With fewer than 4 eligible ASVs, only `asv_16s.fasta` and `input.json` are written.**
  No tree is built and the run still succeeds — `stats/phylogeny/phylogeny_qc.json`
  records why. Below four tips there is only one possible unrooted topology.
- **Switching `backend` leaves the previous backend's directory in place**, deliberately,
  so results can be compared. The `phylo_export` log notes when it finds one. The
  canonical files at the top level always come from the backend configured *now*.

!!! note "Rebuilding a deleted tree"
    `stats/phylogeny/phylogeny_qc.json` is the file the run asks for; the tree and the
    alignment are built because the QC report needs them. So deleting
    `asv_16s.unrooted.nwk` on its own does not trigger a rebuild. Delete the QC report as
    well, or add `--forcerun phylo_export` to the command the run was started with (for
    example `snakemake --sdm conda --cores 16 --configfile my_run.yaml --forcerun phylo_export`).

### `stats/`

| Path | Contents |
|---|---|
| `read_tracking.txt` | The per-stage summary, described below. |
| `01.raw_reads.counts` | R1 read count per sample, `{sample} : N`, with a trailing total. |
| `02.nophix_reads.counts` | Same, after PhiX removal. Only when `remove_phix: true`. |
| `03.stripped_reads.counts` | Same, after primer trimming. |
| `trunclen.json` | The truncation decision: what `truncLen` was chosen for R1 and R2 and how. See [amplicon length and truncation](../amplicon/length-and-truncation.md). |
| `taxonomy_reference_check.json` | What the reference check saw in the file the classifier reads: the file, the number of records, the ranks per record, the SINTAX letters (under `sintax`) and the names found in each rank the marker pack has a rule for. Written by `check_taxonomy_reference` before any classification, and only when the file passes; `assign_taxonomy` waits for it, and nothing reads its content. See [the reference check](../amplicon/markers/index.md#the-reference-check-reference_values). |
| `falco/{sample}_R{1,2}_{stage}/` | Falco QC per sample, per read direction, per stage (`raw`, `nophix` when PhiX removal runs, `stripped`, and `filtered`: the reads `filterAndTrim` kept, which the error models are learned from), each holding `fastqc_data.txt`, `fastqc_report.html` and `summary.txt`. `pick_trunclen` reads the tables of the `stripped` stage; the other stages are read only by MultiQC. `choose_error_model` waits for the `filtered` reports without reading them, because its stop messages point to them; deleting a sample's `filtered` folder therefore makes Falco run again for it, and then the error models are learned again with every DADA2 step after them, as deleting a `stripped` folder already does through `pick_trunclen`. Deleting one file inside such a folder changes nothing at first: the file is made again only when a step that reads it runs for another reason (MultiQC reads `fastqc_data.txt` of every stage), and then the error models are learned again and every DADA2 step after them runs too. On binned quality scores, the box plots of a `filtered` report sit on the common values the reads carry, while MultiQC shows only the mean quality; see [per-stage QC](../amplicon/overview.md#3-per-stage-qc). |
| `cutadapt/{sample}.passA_5prime.cutadapt.json` and `.passA_3prime.` | Cutadapt's own report for the 5' and 3' calls of the first pass. These feed MultiQC. The second pass run under `orientation: mixed` keeps no JSON here: its reports go to `logs/trim_primers/{sample}.log`, and the counts of its 5′ call to `orientation/{sample}.tsv`, so in MultiQC the pairs that only it keeps count as discarded by the first pass. `03.stripped_reads.counts` counts the pairs of both passes, and counts twice the rare pair that both passes keep. |
| `orientation/{sample}.tsv` | Only with `primers.orientation: mixed`. One file per sample, written by `trim_primers`: a header line and one row, with the columns `sample`, `read_pairs_in` (the read pairs that went into primer trimming), `kept_as_sequenced` (the pairs the first pass kept, forward primer in R1), `pct_as_sequenced`, `kept_swapped` (the pairs the second pass kept and wrote with their mates swapped) and `pct_swapped`. The two percentages are of `read_pairs_in`, with two decimals (`NA` for a sample with no pairs). The counts are those of the two 5′ calls, where the orientation of a pair is decided, taken from Cutadapt's own reports; the 3′ calls can still drop a pair that ends up shorter than `min_length`, and the rare pair kept by both passes counts in both columns. Nothing in the pipeline reads it, and MultiQC does not show it. A folder trimmed with `mixed` by MetaFlux v2.5.0 or earlier lacks it, which is what makes primer trimming run again there (see [the mixed-orientation second pass](../amplicon/overview.md#the-mixed-orientation-second-pass)). A folder switched from `mixed` to `fixed` keeps the file of its last `mixed` run. |
| `phylogeny/phylogeny_qc.json` | Only when `phylogeny.enabled: true`. Tip accounting, alignment shape, and the long-branch report — or a record of why no tree was built. Written on every enabled run, including a skipped one. Nothing reads it back; it is for you. See [Phylogeny](../amplicon/phylogeny.md#the-long-branch-report). |
| `dada2/{sample}.filter_stats.json` | Per-sample `filterAndTrim` result, written by `dada_filter`: `reads_in` and `reads_out`, which `dada_seqtab` reads for the read tracking. |
| `dada2/{sample}.quality_values.json` | The quality values of the sample's filtered reads, written by `dada_filter` and read by `choose_error_model`: per read direction the reads scanned (the first 100,000 of the filtered file, or all of a smaller one), the distinct quality values found and the bases at each (`scan_limit` records the 100,000). |
| `dada2/error_model_choice.json` | The error function each error model is learned with, written by `choose_error_model`: the setting (`requested`), `trunc_q` (the setting `amplicon.dada2.trunc_q`, which the messages name when it is above 2), the thresholds of the decision, and per read direction `quality_class` (`binned`, `continuous` or `undetermined`), `error_function` (`loess` or `binned`, or `custom` for your own function under the experimental `error_model: custom`), `decided_by` (`auto` or `setting`), `quality_values` (the values of the voting samples, Q2 and below included: the anchors of the binned fit), `values_above_q2` and `n_values_above_q2` (the values above Q2, and their number), `bases_per_value` (summed over the voting samples), `samples_voting` and `samples_not_voting` (samples with fewer than 1,000 filtered reads do not vote); then the warnings and the values of every sample. Read by `learn_errors`; `error_model_report` takes it as an input, so the report is drawn again when the choice changes. |
| `dada2/quality_values.tsv` | One row per sample and read direction: reads scanned, whether the sample voted, the number of distinct values above Q2, the values, the kind of quality values on its own, and the bases at or below Q2. Written by `choose_error_model` for you; nothing reads it, and the run does not ask for it, so a deleted copy comes back only when `choose_error_model` runs again. |
| `dada2/stripped_read_R{1,2}_qual_plot.png` and `.pdf` | Aggregate quality profile of the primer-trimmed reads, all samples pooled, drawn by `dada_quality_plots` for a check by eye. Nothing reads them: the automatic `truncLen` choice reads the quality from the Falco tables of the `stripped` stage (above), not from these plots. |
| `dada2/filtered_read_R{1,2}_error_plot.png` and `.pdf` | The two error models, drawn by `error_model_report` with DADA2's `plotErrors`, as MetaFlux has always drawn them. Points: the error rates counted in the reads `learnErrors` learned from; black line: the model; red line: the rate the quality score promises. The title names the error function (for the binned fit with the quality values it was anchored on) and how the learning ended, for example `R2 error model: loess fit - converged (round 5 repeated its starting table)`, `R2 error model: binned fit on 9, 20, 34 - converged (round 6 repeated its starting table)`, or `NOT converged: flat-rounds rule, round 42 (code R2:7ebe3bed)`. On binned data the binned fit is drawn as straight pieces between those values, bowed on the log axis, with points at averaged quality scores between them (see [Troubleshooting](../troubleshooting.md#amplicon-the-error-plot-shows-straight-segments-between-a-few-quality-values)). For a model ended by the flat-rounds rule, the points are the counts the kept table was fitted to, those of the round before the last. The report's own fit figures (next row) show the same model with more detail. All the report's files are written before the check below, so they exist even when the run stops there. A bad fit here explains a bad ASV set downstream. |
| `dada2/error_model_fit_R{1,2}.png` and `.pdf` | The fit of each error model, drawn by `error_model_report`: one panel per kind of misread (`A2C`, a true A read as C, to `T2G`), the consensus quality score (the mean quality of identical reads) along the bottom, the error rate up the side on a log scale. Grey points: the rates counted in the reads `learnErrors` drew, sized by the bases at that score; filled at the quality values the reads carry, open at the averaged qualities of identical reads, small triangles at the bottom where no error was counted. Solid line: the model used, in the colour of its error function. Dashed: every other error function MetaFlux offers, refitted on the same counts (cut off at the edge of a panel where it runs outside the range of the points, the model and the nominal line). Black dotted: the nominal rate of the quality score. Ticks along the bottom: the quality values in the filtered reads. The solid line should follow the filled points and fall as quality rises. |
| `dada2/error_model_convergence.png` and `.pdf` | How the learning of both models ended, drawn by `error_model_report`: per round, how much the model changed (black) and how far that round's starting table is from the final model (grey, dashed, DADA2's `checkConvergence`), on a log scale. A dashed line marks 1/1000 of the change in round 1; a grey band marks DADA2's own stop (a repeat or a cycle) or the window of the flat-rounds rule; vertical lines mark the flat-rounds stop and the cap. |
| `dada2/error_model_quality_values.png` and `.pdf` | The bases at each quality value in the first 100,000 filtered reads of each voting sample, pooled, per read direction: the numbers `choose_error_model` chose the error function from. |
| `dada2/error_model_fit.tsv` | One row per read direction and error function, written by `error_model_report`: whether it is the function the model was learned with (`model_used`), its anchors (binned fit), `refit_status`, `refit_reproduces_model` (for the function used: whether its refit on the counts gives back the model exactly), the bases, the share of them at the quality values the reads carry, and how closely the fitted rates follow the counted ones: `loglik_per_base`, the deviance per million bases (in total, at the reads' quality values and at the averaged columns), the typical fold difference between fitted and counted rates (the same three ways; 1.00 = on the counted rates), `cells_with_errors`, and `rising_steps` out of `steps_compared` (neighbouring quality scores where the fitted rate rises by more than 10 %) with `substitutions_with_rise`; `note` says where the numbers of a row mislead. A run that names an error function of your own (experimental, `amplicon.dada2.learn_errors.custom_error_function`) has a row `custom` too, whose note names the function and the first 8 characters of the md5 sum of its file. The comparison refits only the smoothing step on the counts the model used was fitted to: it shows how closely each function describes those counts, not which one would have given the better ASVs. Nothing reads it. |
| `dada2/error_model_rates.tsv` | One row per read direction, kind of misread and quality score, written by `error_model_report`: `column_kind` (`read_value`, `averaged` or `no_data`), the bases and errors counted, `observed_rate`, `nominal_rate`, `model_rate` and the rate of each refitted function (`rate_loess`, `rate_binned`, and `rate_custom` when an error function of your own is named). The numbers behind the fit figures. Nothing reads it. |
| `dada2/error_model_rounds.tsv` | One row per read direction and round of learning, written by `error_model_report`: the change in the round, the lowest change so far, the distance to the final model, `depth_limit` (1/1000 of the change in round 1), `in_flat_window` and `event` (`matched_round`, `dada2_repeat`, `flat_stop` or `cap` on the round where it happened). The numbers behind the convergence figure. Nothing reads it. |
| `dada2/error_model_report.json` | The report in one file, written by `error_model_report`: the statement of what the comparison of the error functions can and cannot show; per read direction how the learning ended, the model code, the error function, the share of bases at the reads' quality values, the share of counted misreads at the averaged columns, and the rows of `error_model_fit.tsv`; and the report's own `warnings` (a figure it could not draw is replaced by a picture that states the error, and listed here). `check_error_model` waits for this file and repeats its warnings in a note. |
| `dada2/multiqc/` | The "DADA2 error model" section of the MultiQC report, written by `error_model_report` for rule `multiqc`, which scans this folder: `error_model_summary_mqc.tsv` and `error_model_goodness_of_fit_mqc.tsv` (two tables; when an error function of your own is named, the summary has a column "Custom error function" with its name, the first 8 characters of the md5 sum of its file, and whether the model was learned with it) and copies of the four figures above (`*_mqc.png`). Open the report's own files instead; these exist for MultiQC. They are not spare copies, though: like every file of the report, the PDFs included, they are files the run asks for, so deleting any of them draws the report again, which makes `check_error_model`, `dada_seqtab` and every step after it run again. |
| `dada2/error_model.json` | How the learning of each error model ended, written by `learn_errors` and read by `error_model_report` (the report) and `check_error_model`. Its fields are listed below the table. |
| `dada2/error_model_check.txt` | The verdict of `check_error_model`, one line, for example `R1:0a55be94 converged; R2:7ebe3bed accepted (not converged: flat-rounds rule, round 42)`. Written only when the run went on: both models converged, or the code of each model that did not is listed in `amplicon.dada2.learn_errors.accept_unconverged`. `dada_seqtab` copies it into its log. In a finished run, `converged: false` in `error_model.json` therefore means a model accepted by its code; in a run that stopped at the check, this file is missing. |
| `dada2/asv_length_stats.json` and `asv_length_hist.png` | ASV length distributions, described below. |

**`read_tracking.txt`** is one row per sample, one column per stage, in pipeline
order:

```text
sample → raw → [nophix] → stripped → filtered → denoised → merged → non_chimeric
    → [post_extraction] → post_length_filter
    → [post_frame_check → post_bacterial_cox1] → post_taxonomy_filter
```

`nophix` appears only when PhiX removal ran, `post_extraction` only when the
extraction step ran, and `post_frame_check` and `post_bacterial_cox1` only in COI runs:
the reads left after the reading-frame check, and after the off-target guard moved the
bacterial ASVs out (their reads are in `06.taxonomy/bacterial_cox1_asvs.tsv`). The last column counts reads still present after the
contaminant filter, so the drop from the column before it (`post_length_filter`, or
`post_bacterial_cox1` in COI runs) to `post_taxonomy_filter` is exactly what the taxon
filter removed: the keep/discard lists, the best-hit check and, for 16S, the organelle
filter. In COI runs the drop from `post_length_filter` to `post_taxonomy_filter` also
holds the reads of the two COI screens.
`06.taxonomy/asv_table_unfiltered.txt` shows which of them removed each ASV. A sample
that collapses at one particular column points straight at the step to inspect.

**The fields of `dada2/error_model.json`.** At the top level:

- `dada2_version`; `requested` (the setting `error_model`); `nbases`, `max_consist`,
  `seed` and `max_flat_rounds`; `flat_rule`, the two constants of the flat-rounds rule
  (`depth_factor`, `min_gain`);
- `custom_error_function`: under the experimental `error_model: custom`, your own function
  (`name`, `file_as_configured`, `file` as resolved, the `md5` sum of the file, and
  `packages_loaded`, the R packages loaded while the file was read or the function ran,
  with their versions); `null` otherwise;
- `warnings`: those of the choice of error function.

Per read direction (`R1`, `R2`):

- `error_function` and `error_function_label` (`custom` and
  `custom error function <name> (experimental)` for your own function); `quality_class`,
  `decided_by` and `quality_values`, from `error_model_choice.json`;
- `anchors_used` and `anchors_dropped` (binned fit only; `null` and `[]` for loess): the
  quality values the final table was anchored on, and those left out because the reads
  `learnErrors` drew had no bases there or, between the lowest and the highest anchor, no
  bases of one of the four nucleotides;
- `bases_learned`, `reads_learned` and `samples_learned`, from DADA2's own line in the log
  (`null` when it cannot be read), and `rounds`;
- `converged` (`true` only when a round gave back a table that already went into a
  round), `stopped_by` (`dada2_repeat`, `flat_rounds` or `cap`), `matched_round` and
  `cycle_length` (which round's table was repeated, and how many rounds the repeat spans;
  `1` is a plain repeat of the round's own starting table), and `flat_stop_round`;
- `change_per_round` (how much the model moved in each round, summed over all its rates;
  after a flat-rounds stop it includes the change of the stop round), `distance_to_final`
  (how far each round's starting table is from the final one: DADA2's `checkConvergence`)
  and `depth_limit` (1/1000 of the change in round 1);
- `model_code` and `model_md5`; `counts_behind_model`: the transition counts the final
  table was fitted to (those of the last round, or after a flat-rounds stop those of the
  round before);
- `warnings`: those of the error function, each distinct text once with the round it
  first appeared in (your own function's included, and MetaFlux's warning when your
  function returns a rate below 1e-7), and a note when the bases, reads and samples could
  not be read from DADA2's line in the log.

**`asv_length_stats.json`** and the matching histogram record ASV lengths at
three points: `pre_extraction_asvs` (straight out of DADA2), `filter_source_asvs`
(what the length filter was actually given — the extracted sequences when
extraction ran, otherwise the same as pre-extraction), and `kept_asvs` (what
survived the length window). The JSON also records the window itself
(`filter_window`, with `min`, `max` and where those came from) and
`n_dropped_by_length_filter`. This is most informative for ITS, where ITSx trims
a lot; for 16S the first two distributions usually look the same.

### `multiqc/`

`multiqc_report.html` collects the Falco reports of every read stage (four, or three
without PhiX removal), the Cutadapt JSONs and the Bowtie2 PhiX logs into one page.
`multiqc_data/` holds the parsed numbers behind it. Falco writes FastQC-format output,
which MultiQC reads with its FastQC module and shows under the heading "Falco"
(MultiQC 1.35, the version of the pin file). MultiQC renames the Falco stages to
`QC | raw reads`, `QC | PhiX-filtered reads`, `QC | primer-trimmed reads` and
`QC | quality-filtered reads`; the renaming rules are in the shipped MultiQC config.
The quality-filtered rows show the reads `filterAndTrim` kept, which the error models
are learned from: their number and their mean quality along the read. MultiQC shows
means only, so binned quality values do not show there: each sample's own Falco page
shows the common ones, and the error-model section below shows them all.

The last module, "DADA2 error model", shows the report on the two error models in six
sections: a summary (per read direction the error function and how it was chosen, how
the learning ended, the change in rounds 1, 2 and the last, and the model code), the
quality values of the filtered reads, the convergence figure, the fit figures of R1 and
R2, and the goodness of fit of every error function. Its description says what the
comparison of the error functions can and cannot show; [the report](../amplicon/error-model.md#the-report)
explains each section. MultiQC waits for this report but
not for `check_error_model`, so with `--keep-going` a run that the check stops still gets
its MultiQC report, with this module. A stop before the report (in `choose_error_model`
or inside `learn_errors`) leaves no MultiQC report; the per-sample Falco reports in
`stats/falco/` are there all the same.

### `logs/`, `benchmarks/` and `_aux/`

`logs/` holds the captured stdout/stderr of the rules, mostly laid out as
`logs/<rule>/<sample>.log` for per-sample rules and `logs/<rule>.log` for the
rest; a few rules write none (`link_reads`) or use other names, such as
`logs/falco/{sample}_R{1,2}_{stage}.log`, `logs/rm_phix/{sample}_phixFilter.log`,
`logs/count_reads/raw.log`, and `logs/refdb/<rule>.log` for the rules that prepare and
check the reference databases, the MIDORI2 conversion `prepare_midori2_coi_sintax` among
them. `logs/count_reads/*.log` and `logs/revcomp_primers.log` are normally empty.
`logs/` is the first place to look when a rule fails. `logs/learn_errors.log` holds
DADA2's `selfConsist step` lines, one per round of error learning, with MetaFlux's line
for each round (the change of the model, the lowest change so far, the seconds the round
took) and, at the end, how each learning ended and the two model codes; follow a long
learning with `tail -f`. `logs/check_error_model.log` holds the full text of a stop
before denoising, or the verdict. `logs/error_model_report.log` holds one line per read
direction and error function with the main numbers of the goodness of fit, and every
warning of the report (a figure it could not draw, for example).
`logs/choose_error_model.log` holds the quality values of every sample and read
direction, the choice of error function with its reason, and the full text of a stop
there. `logs/trim_primers/{sample}.log` opens with one line per read direction that says
whether the last base of every read was removed, with the longest read and the reason
(see [the extra last cycle](../amplicon/overview.md#the-extra-last-cycle)), followed by
Cutadapt's reports.

`benchmarks/` holds Snakemake's runtime and memory measurements, but only for the
two rules that declare them: `rm_phix` and `trim_primers`.

`_aux/primers/` holds the reverse-complemented primer FASTAs that Cutadapt needs
for 3' read-through trimming. They are generated from the primer files given in
`amplicon.primers`, and are of no interest after the run.

### Outside `out_dir`: the probe cache

When `amplicon.expected_length` is `auto`, the amplicon-length probe writes its
result to `refdb/cache/` inside the MetaFlux checkout, not to `out_dir`. This one
path is fixed: unlike the reference databases it does not follow
`references.refdb_root`.

```text
refdb/cache/probe_{type}_{reference-tag}_{primer-hash}.json
refdb/cache/probe_{type}_{reference-tag}_{primer-hash}.amplicons.fa.gz
```

The filename carries the marker, the reference it was probed against (for 16S also
the lineages left out of the statistics; for 16S and rpoB `_excl-second-site`, because products
that hold a second forward-primer site are left out), and a hash of the two primer files
(their whole content, FASTA headers included), so the probe is skipped on every later run
with the same marker and primer files —
including runs writing to a different `out_dir`. Changing a primer changes the hash and
the probe runs again.

---

## Shotgun mode

### Layout

```text
out_dir/
├── 01.preprocessing/    # QC reports and decontamination stats (reads are temporary)
├── 02.classification/
│   ├── kraken2/         # Kraken2 reports, per-read output, classified reads, k-mer
│   │                    # evidence (profiler kraken2 | both)
│   └── sylph/           # sylph sketches and sylph-tax files (profiler sylph | both)
├── 03.abundance/        # Bracken reports + otu_table.tsv / otu_table.biom; sylph tables
├── 04.extracted_reads/  # per-taxon reads (only when extract_taxa is set)
├── stats/               # read_tracking.txt;
│                        # kmer_evidence/ plots (profiler kraken2 | both);
│                        # sylph/ summary (profiler sylph | both)
├── multiqc/             # multiqc_report.html + multiqc_data/
├── samples.tsv          # sample → source → FASTQ manifest
├── sra_runinfo.tsv      # BioProject mode only: NCBI's run info of each sample
├── logs/                # per-rule logs
└── benchmarks/          # runtime/memory for sylph_profile (profiler sylph | both)
```

The result of a shotgun run is `03.abundance/otu_table.tsv` (taxon × sample
abundances) with its BIOM twin `otu_table.biom`, the per-sample Bracken reports
next to them, and `stats/read_tracking.txt`. With `shotgun.profiler: sylph` the
Kraken2 and Bracken files are not made and the result is
`03.abundance/sylph_table.tsv` instead; with `both` there are both (see
[below](#with-shotgunprofiler-sylph-or-both)).

### `01.preprocessing/`

The cleaned FASTQs here are **temporary** — Snakemake removes a file marked that
way as soon as every rule that needed it has finished: `_dephix` goes once host
removal (or fastp) has read it, `_dehost` once fastp has, and `_trim` once Kraken2
has, or `sylph_sketch`, or both, depending on `shotgun.profiler`. What persists is the
QC and the counts:

| File | Written by | Contents |
|---|---|---|
| `{sample}_fastp.html` / `_fastp.json` | `trim_adapters` | fastp's adapter and quality trimming report. The JSON is also read by MultiQC, by the read-tracking step, and by Bracken (to pick the k-mer distribution matching the post-trim read length). |
| `{sample}_dephix_stats.txt` | `decontam_phix` | BBDuk's statistics: the total reads and the reads that matched PhiX, each mate counted on its own. Read by MultiQC. The read tracking takes its numbers from BBDuk's log (`logs/decontam_phix/{sample}.log`) instead, because BBDuk removes the whole pair when one mate matches. Only when `shotgun.decontamination.remove_phix: true`. |
| `{sample}_dehost_stats.txt` | `decontam_host` | Surviving non-host pairs after BBMap. Only when `shotgun.decontamination.host_genomes` is non-empty. |
| `refs/bbmap_index/` | `build_host_index` | The BBMap index of the host reference, built once and reused for every sample. Host removal only. |

The temporary FASTQs are named for the stage they came off:
`{sample}_dephix_R{1,2}.fastq.gz` (BBDuk, PhiX) → `{sample}_dehost_R{1,2}.fastq.gz`
(BBMap, host) → `{sample}_trim_R{1,2}.fastq.gz` (fastp). Each stage is optional;
the chain simply skips what is switched off. The concatenated host reference
`refs/host_combined.fna.gz` is temporary too — it is deleted once the BBMap index
has been built from it. See [decontamination](../shotgun/decontamination.md).

### `02.classification/`

One subfolder per profiler: `kraken2/` when Kraken2 runs (`shotgun.profiler: kraken2`
or `both`) and `sylph/` when sylph runs (`sylph` or `both`; see
[below](#with-shotgunprofiler-sylph-or-both)). `kraken2/` holds:

| File | Contents |
|---|---|
| `{sample}_report.txt` | Kraken2's tree report. |
| `{sample}_output.txt` | Kraken2's per-read assignment — one line per read pair. Large, and only useful for read extraction and troubleshooting. |
| `{sample}_R1.fastq.gz`, `_R2` | The reads Kraken2 managed to classify. Kept, because per-taxon extraction reads them. |
| `{sample}_species_evidence.tsv`, `{sample}_report_gated.txt` | The k-mer evidence of every taxon at the Bracken rank, and the Kraken2 report without the taxa that fail it. Written on every run; Bracken reads the gated report only when `shotgun.kmer_evidence.enabled` is `true`. The `reason` column of the evidence table gives the floor a removed taxon failed; with `min_distinct_minimizers: auto` that is the sample's own floor, rounded up and marked `(auto)`, and `logs/kmer_evidence/{sample}.log` shows how it was worked out (the classified read pairs, the *Homo sapiens* read pairs left out, the floor). `stats/kmer_evidence/{sample}_evidence.png` draws the floor on a plot of reads against distinct minimizers. See [species-level k-mer evidence](../shotgun/kmer-evidence.md). |

!!! warning "The Kraken2 report has extra columns"

    MetaFlux runs Kraken2 with `--report-minimizer-data`, which inserts two
    minimizer-count columns into the report. The result has 8 columns rather than
    the standard 6, with rank, taxid and name pushed to the right. Anything that
    parses these reports by column position needs to know that — including the
    workflow's own read-tracking script, which reads rank from column 6.

### `03.abundance/`

Bracken re-estimates abundance from the Kraken2 report at the rank set in
`shotgun.bracken.tax_lev`, correcting the read counts that Kraken2 leaves stranded
at higher ranks.

| File | Contents |
|---|---|
| `{sample}_report.txt` | The Bracken-corrected report, same layout as a Kraken2 report. Feeds the OTU table and MultiQC. Since v2.5.0 MetaFlux uses Bracken 3.1p1, bioconda's build of 3.1 with a fix for the report: plain 3.1 writes `0` in the third column (reads assigned directly to the taxon) on almost every row when `tax_lev` is not `S`. The second column, the clade count, is correct in both, and it is the only count MetaFlux uses. |
| `{sample}_output.txt` | Bracken's own per-taxon table for that sample. |
| `otu_table.biom` | Cross-sample abundance table in BIOM (HDF5) format. |
| `otu_table.tsv` | The same table as tab-separated text. |

Rule `finalize_otu_table` builds both OTU tables straight from the per-sample Bracken
reports, from the same rows and numbers, so they always agree. Each row is one taxon at
`tax_lev`, each column one sample, and each value is the clade count of that taxon's row
in the sample's Bracken report (0 where the sample does not have it). Each row carries
a lineage of eight slots taken from the reports' own rank codes (see
[below](#taxonomy-strings-in-the-final-tables)). Rows come in the order the taxa are
first met, reading the samples in the order of the table's columns, which are sorted by
sample name (as in `samples.tsv`). The rule then applies the optional
`shotgun.taxonomy_filter` keep/discard lists. In the BIOM file the sample metadata
field `Id` holds the plain sample name.

### With `shotgun.profiler: sylph` or `both`

sylph writes its own files, next to the Kraken2 ones under `both` and instead of them
under `sylph`. The two sets are never merged.

| File | Contents |
|---|---|
| `03.abundance/sylph_table.tsv` | Read pairs per genome and sample, estimated from genome coverage, plus a last row `unassigned`. Each column adds up to `trimmed` in `stats/read_tracking.txt`, except by a few pairs per million in a sample sylph explains to 100 % (see [Reading the numbers](../shotgun/sylph.md#reading-the-numbers)). |
| `03.abundance/sylph_table.biom` | The same table in BIOM (HDF5) format. |
| `03.abundance/sylph_table.genome_copies.tsv` | Each genome's share of genome copies (%) among the detected genomes; same rows, no `unassigned`. |
| `03.abundance/sylph_genomes.tsv` | One row per genome: species name, whether it is a placeholder, the FASTA header of the reference genome, the placeholder-genus flag, the number of samples it was detected in, best coverage and ANI. |
| `03.abundance/sylph_profile.tsv` | sylph's own output, unchanged: one row per sample and genome. |
| `stats/sylph/sylph_summary.tsv` | One row per sample: read pairs after QC, the share the detected genomes explain, genomes found, flagged genomes. `sylph_summary_mqc.tsv` next to it is the copy MultiQC reads. |
| `02.classification/sylph/` | The sketches (`sketches/{sample}.paired.sylsp`, kept), sylph-tax's `taxprof/{sample}.sylphmpa` files, and sylph's own log lines for each sample. |
| `benchmarks/sylph_profile.tsv` | Snakemake's runtime and memory measurement of the `sylph_profile` job. Its memory figure usually misses the peak, so do not size the job from it (see [Limits](../shotgun/sylph.md#limits)). |

How to read these numbers is explained on the [sylph](../shotgun/sylph.md) page.

### `04.extracted_reads/`

Only produced when `shotgun.extract_taxa` lists at least one taxon name. Files are
`{sample}_{taxon}_R1.fastq.gz` and `_R2`, where `{taxon}` is the configured name
lowercased with spaces turned into underscores — `Escherichia coli` becomes
`escherichia_coli`. Reads assigned to that taxon *and everything below it* are
pulled out of the classified reads. A taxon absent from a sample yields an empty
pair of files rather than a failure. See
[per-taxon read extraction](../shotgun/read-extraction.md).

### `stats/read_tracking.txt`, `samples.tsv` and `multiqc/`

`read_tracking.txt` is one row per sample, one column per stage:

```text
sample → raw → [nophix] → [no_host] → trimmed → classified → unclassified
```

`nophix` appears only when PhiX removal ran, `no_host` only when host removal ran.
**Every number is read pairs**, not reads: BBDuk and fastp count the two mates
separately and the script halves them, while Kraken2 already counts a pair once.
`classified` and `unclassified` come from the Kraken2 report's root and
unclassified rows. Under `shotgun.profiler: sylph`, Kraken2 does not run and the table
ends at `trimmed`.

`samples.tsv` is a small manifest with the columns `sample`, `source`,
`bioproject`, `r1`, `r2` — handy for a downstream R or Python script that should
not have to re-parse the config or re-glob the FASTQ directory. `source` is
`local` or `bioproject`.

`sra_runinfo.tsv` is written in BioProject mode only. It holds NCBI's run info for each
sample, one row per sample in the order of `samples.tsv`: the column `sample` (the run
accession), then every column of the run info, named and filled as NCBI writes them
(`Run`, `LibraryName`, `Platform`, `Model`, `BioSample`, `SampleName`, `CenterName` and
more). MetaFlux fetches that run info at start-up to pick the paired runs, and keeps it as
`{bioproject}_runinfo.csv` in `fastq_dir`; this table is its part for the samples of the
run. Use it to start a sample metadata table. NCBI's run info does not include the
BioSample attributes (habitat, host, place, collection date), so the table does not
either; they are on each sample's BioSample page.

`multiqc/multiqc_report.html` collects fastp, Kraken2, Bracken and — when PhiX
removal ran — the BBDuk statistics. BBMap host removal contributes nothing to the
report; its counts are in `stats/read_tracking.txt` and its mapping rate in
`logs/decontam_host/{sample}.log`. When sylph runs, the report also has a sylph table
section, built from `stats/sylph/sylph_summary_mqc.tsv`; under `profiler: sylph` it
has no Kraken2 or Bracken sections.

---

## Taxonomy strings in the final tables

Both modes write taxonomy the same way: ranks joined by `;` with no space, each rank
carrying its prefix. Which ranks a table has follows one rule, the same for every marker
and every profiler:

- **`d__` is always the domain slot and `k__` always the kingdom slot.** A table has a
  kingdom only where its reference defines one; MetaFlux never makes one up.
- **Kraken2 tables follow Kraken2's report codes**: always eight slots,
  `d__ k__ p__ c__ o__ f__ g__ s__`, on any database.
- **Amplicon tables and sylph tables follow their reference files.**

| Output | Slots | Count |
|---|---|--:|
| 16S, SILVA 144 | `d__ k__ p__ c__ o__ f__ g__ s__` (`s__` from `addSpecies`, so under `method: rdp` only) | 8 |
| 16S, SILVA 138.2 | `d__ p__ c__ o__ f__ g__ s__` | 7 |
| ITS, UNITE | `k__ p__ c__ o__ f__ g__ s__` (UNITE has no domain) | 7 |
| 18S, PR2, `method: rdp` | `d__ sg__ dv__ sbd__ c__ o__ f__ g__ s__` | 9 |
| 18S, PR2, `method: sintax` | `d__ sg__ dv__ c__ o__ f__ g__ s__` (`dv__` holds Division and Subdivision joined by `-`) | 8 |
| gyrB, DD7RZ8 | the gene tag (`gyrB` or `other`, no prefix), then `p__ c__ o__ f__ g__ s__` | 7 |
| rpoB, FROGS | `d__ p__ c__ o__ f__ g__ s__` | 7 |
| COI, MIDORI2 | `d__ k__ p__ c__ o__ f__ g__ s__` (`k__` holds Metazoa, Fungi or Viridiplantae; protists have no kingdom in NCBI, so their strings have no `k__`) | 8 |
| Kraken2 (`otu_table`), any database | `d__ k__ p__ c__ o__ f__ g__ s__` (`k__` empty on a GTDB database, which has no kingdom rank, and for taxa without a kingdom, most protists among them) | 8 |
| sylph (`sylph_table`) | `d__ p__ c__ o__ f__ g__ s__` (GTDB has no kingdom) | 7 |

In the amplicon tables, ranks the classifier could not resolve are simply left out, so a
string can end early (`d__Bacteria;k__Pseudomonadati;p__Pseudomonadota`). A COI string
can also skip a rank in the middle, where the converted MIDORI2 has no name for it: a
protist has no kingdom (`d__Eukaryota;p__Euglenozoa;…`), and a rank that NCBI leaves
unnamed is left out of the file (`…;o__Ustilaginales;g__Mycosarcoma;…`, no family). In
`taxon_seq_table.txt` that rank's column holds `NA`. The shotgun
tables always write every slot and leave empty any slot they have no name for, and every
slot below `shotgun.bracken.tax_lev` (`…;g__Bacteroides;s__` in a genus-level table).

**Values in `d__` that are not domains.** Three kinds:

- **A virus realm, in the Kraken2 table.** A virus has no domain. ICTV, which names virus
  taxa, made the realm the top rank of virus taxonomy, in place of the domain, and NCBI
  keeps domains and realms in one field of its taxonomy, so the realm sits where a
  cellular organism's domain sits, with the viral kingdom in `k__`:
  `d__Duplodnaviria;k__Heunggongvirae;p__Uroviricota;c__Caudoviricetes;o__;f__Peduoviridae;g__Peduovirus;s__Peduovirus P37`.
  A virus that NCBI places in no realm keeps an empty `d__`, and so does anything else
  without a domain, plasmids for example. Realm names follow the NCBI taxonomy the
  database was built with. `d__Viruses` never appears, also on a database built when
  NCBI still ranked Viruses a superkingdom.
- **`d__Unassigned`**, on the `unassigned` row of the sylph table.
- **PR2's organelle tags**, in 18S tables: `d__Eukaryota:plas` (plastid), `:mito`,
  `:nucl` (nucleomorph), `:apic` (apicoplast) and `:chro` (chromatophore).

**`k__` in ITS tables** holds whatever UNITE files at its top rank: kingdoms
(`k__Fungi`, `k__Viridiplantae`, `k__Metazoa`), protist groups (`k__Alveolata`,
`k__Stramenopila`, `k__Rhizaria`, …) and placeholders (`k__Protista`, `k__unidentified`,
`k__Eukaryota_kgd_Incertae_sedis`).

**With `shotgun.profiler: both`** the same organism reads differently in the two tables:
`otu_table.tsv` has eight slots and `sylph_table.tsv` seven, and the two databases can
name a taxon differently. *Methanobrevibacter smithii* in the D6331 run SRR29240428
(BioProject PRJNA1118346; see [Benchmark data](../about/test-datasets.md#benchmark-data)),
as Kraken2 names it with PlusPF `k2_pluspf_20260626` and as sylph names it with GTDB r232:

```text
otu_table.tsv    d__Archaea;k__Methanobacteriati;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;g__Methanobrevibacter;s__Methanobrevibacter smithii
sylph_table.tsv  d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;g__Methanocatella;s__Methanocatella smithii
```

No MetaFlux step joins the two tables. Compare them by rank name, not by column
position.

**Other tools** may write the same lineage another way: kraken-biom and MetaPhlAn, for
example, put the domain under `k__` (`k__Bacteria`). Filter tokens and scripts written
for their tables need the `d__` prefix in MetaFlux's.

With SILVA 144 and `silva_other: verbatim` (the default) a 16S rank name can end in
`--other` (`g__Bradyrhizobium--other`); the species slot is still written with the plain
genus (`g__Lactobacillus--other;s__Lactobacillus iners`). The kingdom never carries the
suffix. See
[16S rRNA](../amplicon/markers/16S.md#the-other-suffix-amplicontaxonomysilva_other).

The exact form of the species slot follows the reference database, not the
pipeline:

| Source | Species slot | Example |
|---|---|---|
| 16S, SILVA via `rdp` (`addSpecies`) | `s__Genus species` (a binomial, space-separated) | `s__Bacillus subtilis` |
| 16S via `sintax` | none: SILVA's SINTAX file stops at genus | — |
| ITS, UNITE, both methods | UNITE's own `s__Genus_species` (underscore) | `s__Agaricus_bisporus` |
| 18S, PR2 | PR2's own `s__Genus_species` | `s__Unruhdinium_kevei` |
| gyrB (DD7RZ8), rpoB (FROGS) | the reference's own `s__Genus_species` | `s__Staphylococcus_simiae` |
| COI, MIDORI2 | `s__Genus_species`, as the conversion writes MIDORI2's species (underscore; interim names such as `sp.` are left out) | `s__Sarcophaga_munronis` |
| Shotgun `otu_table` | the whole species name, as the Kraken2 database writes it | `s__Escherichia coli`, `s__Peduovirus P37`, `s__uncultured Martelella sp.` |
| Shotgun `sylph_table` | the GTDB species name exactly as GTDB writes it, placeholders included | `s__Escherichia coli_E`, `s__JABGUH01 sp018646675` |

In the amplicon tables the binomial is only assembled when the reference hands back a
bare, lowercase epithet (`subtilis`, from `addSpecies`; or, under `rdp`, the epithet
that DADA2 cuts out of UNITE's species, see [ITS](../amplicon/markers/its.md)). A
reference that already returns a complete name — PR2's `Unruhdinium_kevei`, for
instance — is passed through untouched, so the genus is never glued on twice.

This happens in the taxonomy string only. In `taxon_seq_table.txt`, the `Species` column
of 16S under `rdp` holds `addSpecies`' bare epithet (`subtilis`), and the binomial is
only in the string; [Reading the tables in R](#reading-the-tables-in-r) shows how to
build it from the table. For every other marker and method the `Species` cell holds the
same name as the `s__` slot.

In the sylph table, a lineage table that writes the domain as `k__` (FungiRefSeq's
`k__Eukaryota`) is rewritten to `d__`, so every row uses the same seven prefixes. See
[sylph](../shotgun/sylph.md#what-you-get).

## Reading the tables in R

The tables follow the ranks of their reference (above), so one rank can sit in a
different column from one marker, release or profiler to the next: `tax[, 2]` is the
kingdom on SILVA 144 and the phylum on SILVA 138.2. Pick ranks by name,
`tax[, "Phylum"]`, which is the same column in every table that has a phylum.

**Amplicon tables.** `taxon_seq_table.txt` has one column per rank, already named after
it, so it is the taxonomy table to hand to phyloseq, mia or any other package; there is
no need to parse the `taxonomy` strings. A rank column with no value in any row comes
into R as `logical` rather than as text, because `read.table` sees only `NA` in it;
`Species` on 16S under `sintax` is always such a column. `colClasses = "character"`
reads every column as text:

```r
tax <- read.table("06.taxonomy/taxon_seq_table.txt", sep = "\t", header = TRUE,
                  row.names = 1, colClasses = "character")
tax[, "Phylum"]
```

On 16S under `rdp`, `Species` holds only the epithet (`subtilis`). This line writes the
binomial of the taxonomy string into it, after dropping a trailing `--other` from the
genus (SILVA 144 with `silva_other: verbatim`, the default). Run it on 16S `rdp` tables
only: in the other tables the cell already holds the whole name.

```r
tax[, "Species"] <- ifelse(is.na(tax[, "Species"]), NA,
                           paste(sub("--other$", "", tax[, "Genus"]), tax[, "Species"]))
```

Do not parse the taxonomy strings with phyloseq's `parse_taxonomy_greengenes`. It knows
only the one-letter prefixes `k__` to `s__`, so it names the `d__` column `Rank1`, and it
misreads the longer 18S prefixes: `sg__TSAR` comes out as a column named `Species`
holding `sTSAR`.

**Shotgun BIOM files** (`otu_table.biom`, `sylph_table.biom`):

- phyloseq's `import_biom()` with `parse_taxonomy_greengenes` names the first column
  `Rank1`, for the same reason; rename it:

    ```r
    library(phyloseq)
    ps <- import_biom("03.abundance/otu_table.biom",
                      parseFunction = parse_taxonomy_greengenes)
    colnames(tax_table(ps))[1] <- "Domain"
    ```

- mia names the columns after the prefixes itself (`domain`, `kingdom`, `phylum`, …)
  when asked to:

    ```r
    tse <- mia::importBIOM("03.abundance/otu_table.biom",
                           rank.from.prefix = TRUE, prefix.rm = TRUE)
    ```

- ampvis2 accepts a `Domain` or a `Kingdom` column, but stops with "Cannot have both
  Domain and Kingdom columns at the same time in taxonomy." on a table that has both, as
  every Kraken2 table and every 16S table on SILVA 144 does. Drop one of the two columns
  before loading.

---

## See also

- [Configuration](configuration.md) — the keys referred to above.
- [Running MetaFlux](running.md) — what a re-run rebuilds, and what it leaves alone.
- [Troubleshooting](../troubleshooting.md) — what an empty or collapsing table usually means.
