---
name: summarize
description: "Summarizes MetaFlux results and answers questions about them from the files to read first, naming the file and columns behind each statement and the documented caveats; a stage that was off or degraded is reported as not analysed. Use it when a run has finished or the user asks about results."
---

# summarize

## When to use

- A run has finished and the user wants the results.
- The user asks a question about results, samples or a table.

## Steps

1. Find the output folder, and the run record if there is one. Run the `monitor` skill's status check first. If the run did not finish, say so before you summarize. Also say so when another run may be going in the output folder (`cannot_see` names it; step 5 of the `monitor` skill says which entries count): the files may then be changing.
2. Read the files listed under "Files to read first". Read tables, logs and reports only. Never read sequence files.
3. For each stage, decide whether it ran and finished. Use the config and the status output. A stage that was switched off, did not finish or ran degraded is "not analysed".
4. Answer the question. For every statement, name the file and the columns it comes from.
5. Add the documented caveats that apply to the numbers you report.
6. Keep it short: the answer first, then the evidence, then the caveats.

### Files to read first

All paths are relative to the output folder (`output.out_dir`). Formats, columns and caveats in `references/outputs.md`; the manual's page is `docs/reference/output.md`.

Amplicon mode, in this order:

1. `stats/read_tracking.txt`: read pairs per sample after each step. The largest drop names the step that cost reads.
2. `06.taxonomy/asv_table.txt`: the final table, one row per ASV, one column of read counts per sample, then `taxonomy`.
3. `06.taxonomy/taxon_seq_table.txt`: one column per rank (named by the reference), then `sequence`. Pick ranks by name.
4. `06.taxonomy/asv_table_unfiltered.txt`: every ASV before the taxon filter, with `filter_status` (which step removed it).
5. `stats/trunclen.json` and `stats/dada2/error_model_check.txt`: the cuts and the error-model outcome (`converged` or `accepted`).
6. COI only: `06.taxonomy/coi_screens.tsv`, `coi_asv_flags.tsv` (how far each species call can be trusted), `bacterial_cox1_asvs.tsv`.

Shotgun mode, in this order:

1. `stats/read_tracking.txt`: `raw`, `nophix`, `trimmed`, and with Kraken2 `classified` and `unclassified`.
2. `03.abundance/otu_table.tsv` (Kraken2 + Bracken): line 1 is a comment, line 2 the header; one row per species (NCBI taxid), Bracken read pairs per sample, `taxonomy` with eight slots.
3. `03.abundance/sylph_table.tsv` (sylph): line 1 is a comment, line 2 the header; one row per reference genome plus `unassigned`, estimated read pairs; `sylph_table.genome_copies.tsv` gives % of genome copies.
4. `stats/sylph/sylph_summary.tsv`: per sample, the share sylph explains (`pct_explained`, `explained_capped`) and the genomes detected; `03.abundance/sylph_genomes.tsv`: name status and flags per genome.

### Easy to get wrong

- **Which version of a table.** `05.dada2/seqs_lenfilt.fasta` holds more ASVs than the final table; the final sequences are in `taxon_seq_table.txt`. ASV IDs are given once, by abundance, and never renumbered, so the final table has gaps. Rows of 16S tables after Metaxa2 come in text order (`ASV_1`, `ASV_10`, …): sort by counts before naming "the top" ASVs.
- **Two profilers, two tables.** `otu_table.tsv` and `sylph_table.tsv` use different references and taxonomies (NCBI eight slots, GTDB seven slots) and are reported side by side, never added or joined by position. Bracken values are read pairs; sylph values are estimated from coverage.
- **Shares grow with genome size.** A read-pair share is not a cell share; `sylph_table.genome_copies.tsv` corrects for genome size.
- **What is not in a table:** unclassified pairs and species below the Bracken threshold (Kraken2); pairs no detected genome explains, in the `unassigned` row (sylph). A low unclassified share does not prove the database covered the community.
- **A finished run with an empty table** (`[finalize_otu_table] WARNING: … writing an empty table`, or a sample column of zeros in sylph) is a result to report, not a crash.
- **Off or skipped stages are "not analysed":** a profiler that did not run, extraction for 18S, gyrB, rpoB and COI, the tree (16S with phylogeny only, skipped below 4 ASVs), host removal when `host_genomes` is empty.
- **Species names:** 16S under `sintax` has no species (SILVA's SINTAX file stops at genus); COI species calls carry a `species_flag`; GTDB names in sylph keep suffixes and placeholders (`Escherichia coli_E`, `G047199095 sp047199095`).

## Confirm with the user

- Nothing: this skill only reads. Ask before writing a summary to a file, and say where it goes.

## Never

- Never state a result without naming the file and columns behind it.
- "Not analysed" is never a negative result. Do not write "none found" for a stage that was off, failed or degraded.
- Never join tables by row position when a file links them by name.
- Never print sequence or quality lines.
- Never go beyond what the files and the documented caveats support.

## References

- `.claude/skills/summarize/references/outputs.md`: where each result lives, its format and the caveats.
- `docs/reference/output.md`: every output file, the taxonomy strings of each marker and profiler, and reading the tables in R.
- `docs/shotgun/sylph.md` ("Reading the numbers") and `docs/shotgun/databases.md` (the warning on missing organisms): the shotgun caveats.
