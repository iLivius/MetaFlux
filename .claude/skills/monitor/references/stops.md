# MetaFlux stops, failures and the way on

`tools/monitor.yaml` holds the patterns `status.py` matches. This page explains them. Every way on that changes the config or resumes the run needs the user's yes first. A changed setting goes into a copy of the run's own config (skill `configure`, step 1, "For a resume"), and a resume goes through the `run` skill (`launch.py --resume`).

## How to read a run's end

- **Finished:** Snakemake exited 0 and the console ends with `N of N steps (100%) done` (or `Nothing to be done`). MetaFlux writes no outcome file.
- **Deliberate stop:** a non-zero exit and one of MetaFlux's texts on the console (below). Job stops come with Snakemake's `Error in rule <rule>:` block, which names the rule log. Start-up stops come before `Building DAG of jobs...`, with no `Error in rule` block and nothing written to the output folder.
- **Crash while the workflow is read:** Snakemake's own error report, naming an error type and `00_common.smk`, line `<n>`. Seen causes: a missing config block (for example the whole `shotgun:` block, after a block was written with every line commented out), a value that is not a number where one is needed, the placeholder `/path/to/fastq_dir` left in the config, an NCBI network failure in BioProject mode.
- **Tool failure:** `Error in rule` with the tool's own message in the rule log and none of MetaFlux's texts (BBDuk, fastp, Kraken2, Bracken, MultiQC, sra-tools and others can fail this way). Read the end of the rule log and say only what it shows.
- MetaFlux's own messages reach the console only, never `.snakemake/log/`. `launch.py` keeps the console in the run record (`console.log`).

## Start-up stops (before any job)

They run in a fixed order, and the first one that fails ends the run, so fixing one can reveal the next. The dry run (`snakemake -n --configfile <run config>`) shows the same stops. Each prints a `[MetaFlux]` line that names the setting or file; the one exception is `config.mode must be 'amplicon' or 'shotgun'`.

Common ones:

| Text begins | Cause | Way on |
|---|---|---|
| `[MetaFlux] <file>: the key '<key>' is written twice in the same block` | a key or block pasted twice in the run config | remove the duplicate, after the user agrees |
| `config.mode must be`; `amplicon.type must be`; `amplicon.taxonomy.method must be` | a value MetaFlux does not accept | correct the setting |
| `[MetaFlux] mode=amplicon requires {sample}_R1/_R2 naming` | amplicon reads named `_1/_2` | links named `_R1/_R2` in a new folder |
| `[MetaFlux] no *_1.* FASTQs found in` (or `*_R1.*`) | no read files under the expected names | check `input.fastq_dir` and the names |
| `[MetaFlux] mixed or unsupported FASTQ extensions:` | more than one extension, or another one | one of `fastq.gz`, `fq.gz`, `fastq`, `fq` for all files |
| `[MetaFlux] <n> sample(s) in <folder> have no _R2 file` | a mate missing | complete the pairs |
| `[MetaFlux] sample '<s>' has disallowed characters` | a space, `|` or one of `* # @ % ^ / ! ? & : ; < >` | rename through links |
| `[MetaFlux] mode: amplicon cannot use these sample names:`; `shotgun.profiler: <p> cannot use these sample names:` | names read as numbers or missing values (`001`, `NA`, `TRUE`) | rename through links |
| `[MetaFlux] mode=shotgun requires kraken_db but not found:` | `references.kraken_db` unset or wrong (the template placeholder ends here) | the index path (skill `get-databases`) |
| `[MetaFlux] <db>/taxo.k2d not found` / `is not a Kraken2 taxonomy file` | incomplete or damaged Kraken2 index | a complete index |
| `[MetaFlux] shotgun.bracken.tax_lev:` | `D` or `K`, or not one of `P C O F G S` | `S` (default) or `G` |
| `[MetaFlux] these shotgun.taxonomy_filter …` / amplicon filter tokens | a keep/discard token that cannot match this reference or database | correct the token |
| `[MetaFlux] shotgun.profiler: <p> needs at least one sylph database`; `references.sylph_databases entry <n> …`; `references.sylph_taxonomy_dir not found` | a sylph setting: missing file, wrong extension, c below 200, two databases of one family, GTDB with GlobDB, a taxonomy without its table, GlobDB r226, a viral taxonomy | correct the entry; the text names it |
| `[MetaFlux] shotgun.profiler is 'sylph', but <out_dir> already holds Kraken2 results`; `Kraken2 has already finished in <out_dir>` | a profiler change in a finished output folder | a new output folder |
| `[MetaFlux] no SRA records for <bioproject>`; `no samples after filtering accession_list` | BioProject mode: nothing to download (only paired runs are kept) | check the accession and the list |
| `[MetaFlux] This Snakemake does not keep the --config values` | an older Snakemake | Snakemake 9 (the launcher environment) |

## Job stops, amplicon mode

| Rule | Text | Cause | Way on |
|---|---|---|---|
| `check_error_model` | `[check_error_model] STOP:` (console; full text in `logs/check_error_model.log`) | a DADA2 error model did not converge (stopped by the round cap or by flat rounds), and its code, for example `R2:7d3e8e7c`, is not in `amplicon.dada2.learn_errors.accept_unconverged` | Show the user the stop text; it says what to check in the reads first. Only after the user agrees, add the line it prints under `amplicon: dada2: learn_errors:` in the config for the resume, and resume with that file: the model is not learned again. `error_model_check.txt` then reads `accepted (not converged: …)`. The code belongs to this output folder only. |
| `choose_error_model` | `[choose_error_model] STOP:` | the quality values do not suit one error model: fewer than 3 values above Q2 (files re-encoded by ENA or SRA Lite), samples from different instruments in one run, two different binned sets, an undetermined kind, or `error_model: binned` on continuous values | Read `logs/choose_error_model.log`. Re-encoded files: get the original FASTQ files. Mixed instruments: one output folder per instrument, or the `error_model` the text offers. Never change `error_model` without the user. |
| `learn_errors` | `[learn_errors] STOP:` | DADA2's error learning failed; the text gives the reason | follow the text in `logs/learn_errors.log` |
| `pick_trunclen` | `[pick_trunclen] ERROR:` | R1 and R2 cannot be cut so that they still overlap across the expected amplicon length + 12 bp | `logs/pick_trunclen.log` names the read length available and the length needed. Seen in release testing: 16S 341F/805R on 2 × 300 reads, where the probe sized the amplicon at 582 bp; `amplicon.probe_length_stat: {16S: q3}` fixed it. Change the config after the user agrees, then resume. |
| `dada_filter` | `[dada_filter] STOP:` | `filterAndTrim` kept no pair of a sample | `logs/dada_filter/<sample>.log` lists the settings that removed the reads; check that sample's raw count and primers |
| `check_taxonomy_reference` | `[check_taxonomy_reference] …` | the reference file lacks the ranks the marker pack declares | the reference is wrong for this marker; ask the user where it came from; do not edit it |
| `amplicon_probe` | `[amplicon_probe] ERROR:` (rule log only) | the in-silico PCR found no product: no reference sequence holds both primers, every product holds a second primer site, or the reference is empty | check the primer files (5' to 3' as ordered, reverse primer not reverse-complemented) against the marker |
| `target_extract` | `[metaxa2_extract] ERROR:` / `[itsx_extract] ERROR:` (rule log) | Metaxa2 (16S) or ITSx (ITS) failed or found no region | for ITS, check `amplicon.its_region` against the primers |
| `dada_length_filter` | `[dada_length_filter] ERROR:` | no ASV inside the length window | check the primers and `amplicon.expected_length`; `logs/amplicon_probe.log` shows the measured lengths |
| `coi_screens` | `[coi_screens] ERROR:` (rule log) | VSEARCH failed | `logs/coi_screens.log` |
| `assign_taxonomy` | `[assign_taxonomy] …`, `[assign_taxonomy/sintax] …` | the keep/discard filter or the COI screens removed every ASV, or the classifier output has the wrong number of ranks | check `amplicon.taxonomy.filter.keep` and `.discard` against the marker |
| `dada_seqtab`, `phylo_input`, `phylo_export` | `[<rule>] STOP:` / `ERROR:` | internal checks that should not fail | read the rule log and report it to the maintainer |

Not a stop: fewer than 4 ASVs for the tree. The tree is skipped, `stats/phylogeny/phylogeny_qc.json` records it, and the run finishes.

## Job stops, shotgun mode

| Rule | Text | Cause | Way on |
|---|---|---|---|
| `fetch_host_refs` | `host reference missing: <path>` | a local path in `shotgun.decontamination.host_genomes` does not exist; nothing after fastp can run | correct the path |
| `sylph_sketch` | `[MetaFlux] sylph_sketch:` | sylph could not sketch a sample, usually because fastp kept no pair of it, or sylph warned | `logs/sylph_sketch/<sample>.log` and that sample's `01.preprocessing/<sample>_fastp.json` |
| `sylph_profile` | `[MetaFlux] sylph_profile:` | sylph stopped or warned: an incomplete database file, a database sketched below c 200, the same genomes in two databases, or results missing for some samples | the end of `logs/sylph_profile.log`; check the database files (`check-setup`) |
| `sylph_taxprof` | `[MetaFlux] sylph_taxprof:` | sylph-tax stopped | `logs/sylph_taxprof.log` |
| `sylph_tables` | `[MetaFlux] sylph_tables:` | a detected genome has no lineage (a database paired with the wrong taxonomy), a lineage MetaFlux cannot use, two GTDB releases, or counts that disagree | `logs/sylph_tables.log`; check each database's `taxonomy:` |
| `kmer_evidence` | `[kmer_evidence] …` | a Kraken2 report has the wrong columns or is empty | the console lines above the error block |
| `finalize_otu_table` | `[finalize_otu_table] …` | a Bracken report with the wrong columns; D or K codes that disagree with `taxo.k2d` (reports of an older Kraken2, or a database replaced at the same path); one taxon with two lineages (two databases); the taxon filter removed every taxon | `logs/finalize_otu_table.log` |
| `extract_taxon_reads` | `[MetaFlux] extract_taxa:` | a name in `shotgun.extract_taxa` is on several rows of the Kraken2 report | make the name unambiguous |
| `sra_runinfo` | `[sra_runinfo] …` | BioProject mode: some samples have no row in the NCBI run information | start the run again, as the text says |

Under `profiler: both` the two chains run side by side, so when one stops, the other chain's files exist only if its jobs finished first (`launch.py` runs Snakemake with `--keep-going`, so independent jobs go on).

## Known failures (not deliberate)

| Sign | Cause | Fix |
|---|---|---|
| `pigz: skipping: …_1.fastq does not exist` (console) | Kraken2 got no pairs for a sample: fastp kept none (reads shorter than `shotgun.fastp.min_read_length`, or an empty sample) | check the sample's fastp JSON and the read length; lower the minimum below the read length, or leave the sample out |
| `no 'Input:' and 'Result:' lines in BBDuk log` (console) | the read tracking found an incomplete PhiX-removal log of a sample | show the user the log it names; delete nothing |
| `File name too long` in `logs/target_extract.log`, then `KeyError: 'min'` in `dada_length_filter` | MetaFlux before v2.7.0 with an output path over 210 bytes: Metaxa2 or ITSx extracted nothing and still exited 0 | a shorter absolute output path, or v2.7.0 |
| `LockException` | a lock left by a killed run (power cut, out of memory, `kill -9`) | `launch.py --resume` clears it after checking no Snakemake is running. If it refuses, the lock may be another run's: its message says where it can come from and what the user can do |
| `IncompleteFilesException` | files a killed run was writing are marked incomplete | `launch.py --resume` adds `--rerun-incomplete` |
| `OSError: Missing files after 5 seconds`, then `<converted reference> (missing locally, parent dir contents: …)` (console, under `WorkflowError in rule <rule>`, without an `Error in rule` block) | another MetaFlux folder with the same `references.refdb_root` is making this reference again, and the file is missing until it is done. It can happen to the 7-rank SILVA 144 training set, the SILVA, PR2 and MIDORI2 SINTAX files and the rpoB training set | wait until the file is back (20 s to 5 min), then `launch.py --resume`; if no other run is making it, the resume makes it. Nothing is damaged; copy, link or delete nothing in `refdb_root`. If the file goes missing just after the step has started, the step's own log names it instead (VSEARCH: `Unable to open input file for reading`); the fix is the same |

## Lines that look like problems and are not

- `[MetaFlux v<version>] mode=…, N sample(s) in …`: the banner. It can appear twice in shotgun runs, because `run:` jobs read the workflow again.
- `[MetaFlux] warning: …` and `[MetaFlux] NOTE …` at start-up, for example `mode=shotgun but amplicon.primers fields are set — they will be ignored` (every shotgun run whose primer keys are not `null`), `shotgun.bracken.tax_lev is <X>`, `<out_dir> holds sylph results from an earlier run`.
- `[MetaFlux] sylph databases: …; sylph_profile asks for X MB`, `[MetaFlux] organelle filter …`, `[MetaFlux] 16S reference …`, `[MetaFlux] COI screens …`, `[MetaFlux] reference check …`: notes.
- `[bracken] WARNING`, `[kmer_evidence] WARNING`, `[finalize_otu_table] WARNING: no sample has a taxon at rank <X>; writing an empty table`, `[check_error_model] NOTE`, `[choose_error_model] WARNING`: the job finishes. Report an empty table as a result, not as a crash.
- `Fontconfig warning`: from the plotting libraries.
- Falco FAIL flags: normal for amplicon reads, which all start with the same primer.
- In sylph tables, a sample with no detected genome gets a column of zeros with all its pairs `unassigned`.

## Following a long job

- Error learning: `logs/learn_errors.log`, one line per round (`[learn_errors] R2 round N: change X …`). Up to 200 rounds; the slowest release example took 32 rounds of about 40 s.
- Denoising: `logs/dada_seqtab.log` sub-step lines.
- Kraken2: its log is written only when classification ends; `02.classification/kraken2/<sample>_output.txt` grows by one line per read pair. The first sample on a cold index is the slow one.
- sylph: `logs/sylph_profile.log`; most of the time goes into loading the database (`Obtaining sketches...` → `Finished obtaining genome sketches.`).
- The tree (16S with phylogeny): IQ-TREE on one thread on purpose; minutes for a few hundred ASVs.
