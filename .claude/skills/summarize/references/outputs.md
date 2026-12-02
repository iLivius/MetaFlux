# MetaFlux outputs: formats, links between tables, caveats

Paths are relative to the output folder. The full list of files is in `docs/reference/output.md`. Numbers in brackets come from the v2.7.0 release examples and only show what normal values look like.

## Did the run finish?

- The run's state from `status.py` (skill `monitor`) comes first.
- Amplicon: `stats/read_tracking.txt` exists with one row per sample and no `NA`; `stats/dada2/error_model_check.txt` says `converged` or `accepted` for each model; `06.taxonomy/asv_table.txt` exists.
- Shotgun: `classified` + `unclassified` = `trimmed` in `stats/read_tracking.txt`; each column of `sylph_table.tsv` sums to `trimmed`.
- `multiqc/multiqc_report.html` is never proof: in amplicon mode it is built before denoising.

## Two table formats

| Format | Files | Read with |
|---|---|---|
| R `write.table` style: tab-separated, first header cell `""` (row names), text quoted, missing value `NA` | `06.taxonomy/asv_table.txt`, `asv_table_seqs.txt`, `taxon_seq_table.txt`, `asv_table_unfiltered.txt`, `bacterial_cox1_asvs.tsv`, `coi_asv_flags.tsv`; `05.dada2/read.counts` | R `read.table(f, sep = "\t", header = TRUE, row.names = 1)`; pandas `read_csv(f, sep = "\t", index_col = 0)` |
| plain TSV, named first column | `stats/read_tracking.txt`, `06.taxonomy/coi_screens.tsv`, `stats/dada2/quality_values.tsv`, `05.dada2/metaxa2_origin.tsv`, `05.dada2/itsx_collapse_map.tsv`, the shotgun TSV files | any TSV reader |
| BIOM-derived TSV: line 1 a comment, line 2 the header starting `#OTU ID` | `03.abundance/otu_table.tsv`, `sylph_table.tsv`, `sylph_table.genome_copies.tsv` | skip line 1 |

In `taxon_seq_table.txt` a rank column can be all `NA` (Species on 16S under sintax); read it with `colClasses = "character"` in R.

## Amplicon mode

### `stats/read_tracking.txt`

One row per sample; every value is read pairs. Columns in order: `sample`, `raw`, `nophix` (with PhiX removal), `stripped` (both primers found), `filtered` (`filterAndTrim`), `denoised`, `merged`, `non_chimeric`, `post_extraction` (16S, ITS with extraction), `post_length_filter`, `post_frame_check` and `post_bacterial_cox1` (COI), `post_taxonomy_filter` (= the column sums of `asv_table.txt`).

Where a large drop points:

- `stripped`: primers not found (wrong or already removed primers);
- `filtered`: quality and truncation;
- `merged`: too little overlap between R1 and R2;
- `non_chimeric`: chimeras;
- `post_taxonomy_filter`: off-target taxa removed by the keep/discard lists.

[Kept as % of raw: 16S 48-60 %, 18S 88-94 %, ITS 50-67 %, gyrB 81-91 %, rpoB 38-65 %, COI 82-86 %, NextSeq 16S 75 %.]

### `06.taxonomy/asv_table.txt` and its companions

- `asv_table.txt`: row = one ASV kept by every filter (`ASV_<n>`); one column per sample (merged read pairs); `taxonomy`.
- `asv_table_seqs.txt`: the same counts, the sequence as the row name.
- `taxon_seq_table.txt`: the same ASVs; one column per rank, named by the reference (16S SILVA 144: `Domain Kingdom Phylum Class Order Family Genus Species`; ITS starts at `Kingdom`; 18S has `Supergroup`, `Division_Subdivision`; gyrB starts with `Gene`), then `sequence`. Pick ranks by name.
- **Link tables by the ASV ID** (the row name), never by row position.
- `taxonomy` strings: ranks joined by `;`, each with its prefix, ending at the last rank that passed the confidence cut-off (`amplicon.taxonomy.sintax_cutoff` 0.8 or `min_boot` 80). The slots per marker are in `docs/reference/output.md` ("Taxonomy strings in the final tables"). SILVA 144 names can end in `--other` (`g__Bradyrhizobium--other`).
- ITS: ITSx trims the flanking rRNA, and ASVs that become identical are merged under one ID (`05.dada2/itsx_collapse_map.tsv`, column `representative`).

### `06.taxonomy/asv_table_unfiltered.txt`

Every ASV that reached the taxon filter: sample columns, `taxonomy`, `metaxa2_origin` (16S: `bacteria`, `archaea`, `mitochondria`, `chloroplast`, `eukaryota`, `uncertain`; `NA` without Metaxa2), `filter_status`, the first step that removed it:

- `kept`: in `asv_table.txt`;
- `removed_frame`: COI, failed the reading-frame or length check;
- `moved_bacterial_cox1`: COI, closer to a bacterial COI homologue than to MIDORI2; row in `bacterial_cox1_asvs.tsv`;
- `removed_keep`: matches no `filter.keep` token;
- `removed_discard`: matches a `filter.discard` token;
- `removed_best_hit`: the best hit at a discard token's rank matches it with support of at least `discard_min_support` (50), though the reported taxonomy stops above that rank;
- `removed_organelle`: 16S, Metaxa2 called it mitochondria or chloroplast.

Its sample columns sum to `post_length_filter`.

### COI tables

- `coi_screens.tsv`: per ASV, `frame_ok`, `length_ok`, `B` (% identity to the closest bacterial COI homologue), `E` (% identity to the closest MIDORI2 record), the best hits, `verdict` (`pass`, `frame`, `bacterial`). A `pass` ASV can still be removed by the keep list.
- `coi_asv_flags.tsv`: per final ASV, `species_flag`: `ok`, `low_identity` (E < 98 %), `shared_sequence` (another named species tied at E), `no_species` (no species called); `far_from_midori2` = 1 when E < 80 %. The flags remove nothing: they say how far a species call can be trusted. Report species with their flag. [38-46 % of the final ASVs were `ok` in two COI mock runs.]

### Run settings worth reporting

- `stats/trunclen.json`: `r1`, `r2` (cuts, bp), `expected_length` and its source, `overlap_slack`, `resolved_via`. ITS records the cuts but does not apply them (`truncLen = c(0, 0)`).
- `stats/dada2/error_model.json`: per direction `error_function` (`loess` for continuous, `binned` for binned quality values), `rounds`, `converged`, `stopped_by` (`dada2_repeat` = converged; `flat_rounds` or `cap` = not converged), `model_code`. An accepted model is reported as "not converged, accepted by the user".
- Phylogeny (16S, `amplicon.phylogeny.enabled: true`): `07.phylogeny/asv_16s.unrooted.nwk` (unrooted, tips `ASV_<n>`); `stats/phylogeny/phylogeny_qc.json` with `skipped` (below 4 ASVs) and `long_branches.n_flagged`.

## Shotgun mode

### `stats/read_tracking.txt`

`sample`, `raw` (BBDuk `Input:` / 2), `nophix`, `trimmed` (fastp passed pairs), and with Kraken2 `classified` and `unclassified` (Kraken2 report). Under `profiler: sylph` only the first four. [fastp kept 65-80 % in the examples; that step is the largest loss.]

### Kraken2 + Bracken (`profiler: kraken2` or `both`)

- `03.abundance/otu_table.tsv`: `#OTU ID` = NCBI taxid; one column per sample = Bracken `new_est_reads` (read pairs after redistribution, one decimal); `taxonomy` with eight slots `d__ k__ p__ c__ o__ f__ g__ s__` (empty slot where the lineage lacks the rank; `d__` can hold a virus realm). Rows in the order first met, not by abundance. A column sums a little below `classified`: Bracken drops species below its threshold and higher-rank pairs it cannot place (`logs/bracken/<sample>.log` gives both).
- `03.abundance/<sample>_output.txt`: per species `kraken_assigned_reads`, `added_reads`, `new_est_reads`, `fraction_total_reads` (share of the Bracken total, not of all pairs).
- `02.classification/kraken2/<sample>_report.txt`: 8 columns, no header (share of all pairs, clade pairs, pairs on the taxon, minimizer hits, distinct minimizers, rank code, taxid, name).
- `logs/bracken/<sample>.log`: the read-length distribution used and the threshold (`-t`); with `threshold: auto` it is max(10, 5e-05 × classified pairs).
- `02.classification/kraken2/<sample>_species_evidence.tsv` and `logs/kmer_evidence/<sample>.log`: which species the k-mer evidence would prune. With the gate off (default) nothing was changed: report it as a preview.
- The host genome is in PlusPF: with host removal off, *Homo sapiens* (taxid 9606) is a row.

### sylph (`profiler: sylph` or `both`)

- `03.abundance/sylph_table.tsv`: `#OTU ID` = genome accession, last row `unassigned`; values = estimated read pairs (`Sequence_abundance` / 100 × pairs after QC); `taxonomy` with seven GTDB slots, no kingdom. Each column sums to `trimmed`. Two genomes can be one organism (the table does not merge them).
- `03.abundance/sylph_table.genome_copies.tsv`: same rows without `unassigned`; % of genome copies among the detected genomes (sums to 100).
- `03.abundance/sylph_genomes.tsv`: per genome `species`, `name_status` (`named`, `placeholder genus`, `placeholder species`, `no species name`), `genome_label` (the submitter's name), `flag` (GTDB placeholder genus while the label names another genus), `samples_detected`, `max_true_cov`, `max_adjusted_ani`. Flags change no number.
- `stats/sylph/sylph_summary.tsv`: `read_pairs_after_qc`, `est_pairs_explained`, `est_pairs_unassigned`, `pct_explained`, `explained_capped` (`yes`: sylph capped the sample at 100 %, so the unknown share cannot be estimated and every genome is scaled down by an unreported amount), `read_accuracy` (compare explained shares only between samples with the same value), `genomes_detected`, `pct_pairs_unnamed_species`, `flagged_genomes`.
- `03.abundance/sylph_profile.tsv`: sylph's own output (`Taxonomic_abundance`, `Sequence_abundance`, `Adjusted_ANI`, `True_cov`, …).

### Comparing the two profilers

- They measure different things: Kraken2 + Bracken assigns read pairs by k-mers and redistributes them to species; sylph matches a sketch of the sample to whole genomes at 95 % ANI or more and estimates read pairs from coverage. Names and the split of a species into rows can differ (GTDB `Methanocatella smithii` for NCBI `Methanobrevibacter smithii`). Compare by rank name, organism by organism, and say that the tables come from different databases.
- Agreement is not guaranteed: on the release examples the same organism differed by 0.2-28 % between the tables, and in one wastewater sample sylph's largest genome was a minor row in the Kraken2 table.

## Caveats to add when they apply

- **Missing organisms are not unclassified** (Kraken2): reads of an organism absent from the index go confidently to a relative. A low unclassified share does not show that the database was adequate. Species calls from a sparse index are hypotheses (`docs/shotgun/databases.md`).
- **Read-pair shares grow with genome size**; cell-like shares are in `sylph_table.genome_copies.tsv` only.
- **Bracken threshold:** species below it are dropped, and their reads leave the table rather than moving to a relative (`docs/shotgun/confidence-and-threshold.md`).
- **Genus-level tables** (`shotgun.bracken.tax_lev: G`) have empty `s__` slots by design.
- **Counts are raw:** MetaFlux neither rarefies nor normalises, so samples of different depth are not comparable as counts.
- **Not analysed is not absent:** a stage that was off, skipped or failed gives no evidence that something is missing.
