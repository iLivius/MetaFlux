# Test datasets

Every marker MetaFlux supports is exercised on a small published dataset before a
release. The runs are deliberately small — four to six samples each — so the whole
amplicon path can be re-run in minutes after a change and the output compared against
the previous result. COI is the exception: one library per primer pair, 0.9 to 1.4
million read pairs each, run as one sample.

All the data on this page are public and reachable from the accessions and references
given, so any
result on it can be reproduced from scratch with the primers, references and databases
listed. Exact counts of ASVs and of reads in the final table also depend on the reference
release and the taxon-filter settings, and both have changed between MetaFlux versions,
so treat the counts on this page as indicative: a re-run can differ somewhat. Within each
comparison below, both runs used the same reference and taxon-filter settings, so the
difference between them holds even where the absolute counts have since moved.

| Marker | Dataset | Samples | Runs used | Primers | Reference |
|---|---|--:|---|---|---|
| 16S (V5–V7) | [PRJNA305879](https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA305879) — plant-associated bacterial communities, MiSeq 2×300 | 6 of 27 | SRR3032384, SRR3032389, SRR3032393, SRR3032396, SRR3032402, SRR3032405 | 799F / 1175R | SILVA 144 (138.2 selectable) |
| ITS (ITS2) | [PRJNA862334](https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA862334) — yeast mock communities, MiSeq 2×300 | 6 of 36 | SRR20648162, SRR20648163, SRR20648167, SRR20648181, SRR20648185, SRR20648187 | ITS3 / ITS4 | UNITE |
| 18S (V4) | [PRJDB12231](https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJDB12231) — aquatic mesocosms ± calcined dolomite, MiSeq 2×300 | 4 | DRR316761–DRR316764 | TAReuk454FWD1 / TAReukREV3 | PR2 (SILVA-Euk probe) |
| gyrB | [PRJNA459479](https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA459479) — 15-strain mock communities, MiSeq 2×250 | 5 of 40 | SRR7127623–SRR7127625, SRR7127639, SRR7127640 | F64 / R353 | DD7RZ8 v6 |
| rpoB | [PRJEB81812](https://www.ebi.ac.uk/ena/browser/view/PRJEB81812) — 19-strain synthetic mock, MiSeq 2×300 | 5 of 96 | ERR13956464–ERR13956468 | Univ_rpoB_deg | FROGS RefSeq |
| COI | [PRJNA488090](https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA488090) — insect mock of Elbrecht et al. (2019): bulk abdomens of 374 arthropod specimens, MiSeq 2×300 | 1 per primer pair | SRR8082166, SRR8082178, SRR8082148 | BF3 / BR2, mlCOIintF-XT / jgHCO2198 (Leray-XT), fwhF2 / fwhR2n | MIDORI2 GB273 + bacterial COI homologues gtdb-r232.v2 |

All six sets were sequenced on a MiSeq, whose reads carry continuous quality values:
nearly every value from 2 to 38. Data with binned quality values are covered by the sets
under [Binned quality values](#binned-quality-values) below.

The four mock-community sets (ITS, gyrB, rpoB, COI) have known composition, so they check
taxonomy as well as mechanics. The ITS run (UNITE release 19.02.2025, `method: sintax`)
detects every expected ITS2 type in every sample, matched by sequence: 18 ASVs, with
287,568 of the 462,453 raw read pairs (62.2 %) in the final table. SINTAX stops at class (Saccharomycetes) for 5
of them, 32 % of the reads: four *Saccharomyces* ASVs, whose species have near-identical
ITS2 in this amplicon, so that VSEARCH's `--sintax` bootstrap finds no consensus below
class, and one variant of *Metschnikowia pulcherrima*. The read shares of the yeasts with
the shortest ITS2 are two to five times their share in the mocks. See
[the ITS validation](../amplicon/markers/its.md#validation).

The COI runs (MIDORI2 GB273, `method: sintax`, `keep: [k__Metazoa]`) use one library per
primer pair, each run as one sample. In the BF3/BR2 and fwhF2/fwhR2n libraries every R1
carries the reverse primer, so their R1 and R2 files were swapped and the runs kept
`orientation: fixed`; the Leray-XT library ran with `fixed` as distributed. 361
(BF3/BR2), 355 (Leray-XT) and 362 (fwhF2/fwhR2n) of the 374 specimens are recovered by an
ASV at least 97 % identical to their barcode (357, 352 and 362 by an identical ASV), and
the ASVs that match a specimen hold 99.1–99.3 % of the reads of the final tables. Two
screens run before the taxon filter. The off-target guard moves every ASV that is closer
to a bacterial COI homologue than to any MIDORI2 record out of the main tables: 16–28
bacterial ASVs per run (0.07–0.5 % of the reads), 71 over the three runs, none of them
named at species level by SINTAX. The frame check removes the ASVs that have a stop
codon in their reading frame or an unexpected length, as pseudogenes and nuclear copies
of the gene (NUMTs) often do: 0.1–0.6 % of the reads. No specimen lost its only ASV to
either screen. See [COI](../amplicon/markers/coi.md#validation).

The 16S and 18S sets are environmental rather than defined, so they test the mechanics
of their path — probe measurement, truncation, merging, rank handling in SILVA and PR2 —
and are judged on whether the output is coherent rather than against a known answer.
For 18S (PR2 v5.1.1, `method: sintax`) that check is that 99.97% of reads classify as
Eukaryota before the `keep: [d__Eukaryota]` filter, splitting into TSAR (53%), Obazoa
(28%) and Archaeplastida (14%), and that the observed median ASV length of 382 bp lies
within a base of the 381 bp median predicted by in-silico PCR against SILVA-Euk 18S v132,
the probe reference. Defined 18S mock communities are scarce; the ground-truth work is
carried by the four mock-community sets.

## Binned quality values

Recent Illumina instruments write only a few quality values, called bins, instead of the
continuous values of a MiSeq (see [Continuous and binned quality scores](../amplicon/error-model.md#continuous-and-binned-quality-scores)).
DADA2's error model is fitted differently on them, so the sets below test the amplicon
path on binned values; the NIST run, with continuous values from the same BioProject, is
the counterpart of the Zymo run:

| Set | Dataset | Instrument, read length | Quality values | Samples | Known answer |
|---|---|---|---|--:|---|
| 16S V3–V4, ZymoBIOMICS Gut Microbiome Standard (D6331) | [SRR38976716](https://www.ncbi.nlm.nih.gov/sra/SRR38976716), BioProject PRJNA1474435; primers 341F / 805R | NextSeq 2000, R1 321 bp, R2 281 bp | binned: 2, 9, 20, 34 | 1 (240,052 read pairs) | composition per strain (Zymo's manual) and the 16S sequence of every rRNA operon copy |
| 16S V3–V4, NIST Mosaic Standards Challenge DNA Mix A | [SRR38976714](https://www.ncbi.nlm.nih.gov/sra/SRR38976714), same BioProject and primers | listed as NextSeq 2000; reads of up to 251 bp | continuous: 27 values (2, 12–21, 24–39), matching no Illumina table | 1 (248,774 read pairs) | the strain list only |
| Re-binned copies of the ITS, gyrB, rpoB and COI sets | the sets in the first table | MiSeq, as the originals | rewritten to three binning tables: NextSeq 2000 (2, 9, 20, 34), NovaSeq 6000 (2, 11, 25, 37), NextSeq 500 (2, 14, 21, 27, 32, 36) | as the originals | as the originals |

Each row tests something different:

- **Zymo D6331** carries the real errors of a binning instrument, on a mock whose 16S
  sequences are all published, so its ASVs can be scored by exact match. It is the only
  public binned amplicon mock found.
- **NIST Mix A** comes from the same BioProject, with the same amplicon and the same
  settings as the Zymo run, but with continuous quality values: the counterpart of the
  Zymo run, not a binned test. Where its values come from is not known.
- **The re-binned copies** keep the bases, the read order and the known composition of
  the MiSeq sets, and change only the quality values, each replaced by the value the
  instrument would have written for it. A run on the original and on a copy therefore
  measures the effect of binning alone. The value ranges of the NextSeq 2000 table are
  documented by Illumina; those of the NovaSeq 6000 and NextSeq 500 tables are assumed.

## Shotgun test dataset

Shotgun mode is tested on four metagenomes from BioProject
[PRJNA1477390](https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA1477390): microbial consortia
enriched on naproxen from wastewater treatment plants, sequenced paired-end on an Illumina
NextSeq 500. The BioProject also holds metatranscriptomes; only the four metagenome runs
are used.

| Runs | Read pairs per run | Kraken2 index | sylph databases |
|---|--:|---|---|
| SRR39106521, SRR39106522, SRR39106523, SRR39106524 | 4.6–5.9 million | PlusPF `k2_pluspf_20260626` | `gtdb-r232-c200-dbv1` and `fungi-refseq-2025-10-11-c200-dbv1` |

The cultures have no known composition, so the run checks the mechanics of shotgun mode
rather than its accuracy. The real-data examples on the
[k-mer evidence](../shotgun/kmer-evidence.md) and [sylph](../shotgun/sylph.md) pages come
from these four runs and from the D6331 run listed under [Benchmark data](#benchmark-data).

## Benchmark data

Accuracy figures for shotgun mode come from communities of known composition:

- the ZymoBIOMICS Gut Microbiome Standard (D6331), SRA run
  [SRR29240428](https://www.ncbi.nlm.nih.gov/sra/SRR29240428) (BioProject PRJNA1118346,
  [Martí et al. 2025](https://doi.org/10.1128/msystems.01239-24)), Illumina NextSeq 2000,
  2×150 bp, 40.1 million read pairs, subsampled at random to 6.14 million
  (seqtk, seed 42), of which 5.30 million pass MetaFlux's fastp, and scored against the
  composition in Zymo's instruction manual;
- CAMI II short-read samples with their gold-standard profiles
  ([Meyer et al. 2022](https://doi.org/10.1038/s41592-022-01431-4)): marine samples 0–9,
  plant-associated (rhizosphere) samples 0–20 and strain-madness samples 0–9.

Zymo's manual lists the standard's *Fusobacterium* as *F. nucleatum* 2/1/50A, but sylph
(GTDB r232), MetaPhlAn 4 and Kraken2 (PlusPF `k2_pluspf_20260626` and GTDB r226) put
nearly all of its reads in *F. animalis*, formerly *F. nucleatum* subsp. *animalis*, so
*F. animalis* is scored as the true member and calls of *F. nucleatum*, *F. polymorphum*
and *F. vincentii* count as false positives.

The mock also contains a little human DNA, a contaminant of the sample: 1,708 read pairs,
0.03 % of the classified pairs with PlusPF `k2_pluspf_20260626`. Kraken2 reports it as
*Homo sapiens* because PlusPF contains the human genome; MetaPhlAn cannot report it,
because its database holds microbial markers only. It is not scored. MetaFlux's
[host removal](../shotgun/decontamination.md#host-removal) is the step that removes such
reads before classification.

## Check a public dataset before adopting it

Assembling the six amplicon sets meant rejecting other candidates. The checks below are
the ones that caught them. A dataset can fail in other ways too, so check its run table
and a sample of its reads before building a run on it.

| Check | How to run it | What it caught |
|---|---|---|
| **Do the reads still carry their primers?** | On a few thousand reads from more than one sample, check that R1 starts with the forward primer and R2 with the reverse primer, allowing for degenerate bases. The commonest 22-mer at the 5′ end of R1 shows what is there instead: if it changes with the organisms in each sample, the primer is gone. | [PRJNA1138067](https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA1138067), ITS2 mocks of two fungi in different proportions. The archived reads carry no primer: each read starts at the first base after its primer site, and the commonest 5′ 22-mers of R1 are the 5.8S sequences of the two fungi (75% and 21% of reads in SRR29900459). MetaFlux trims primers with `--discard-untrimmed`, so a library like this loses every read at that step. |
| **Is it really paired?** | In the SRA run table, check that `spots_with_mates` is not 0 and that `avgLength` matches the stated read length and layout: a 2×300 paired run reads about 600, not about 300. | A 16S V5–V7 deposit labelled `PAIRED`. The forward and reverse reads of each sample were deposited as two separate runs with one read per spot (`spots_with_mates` 0, `avgLength` at most 300), so each run downloads as one mate only. fasterq-dump writes a single FASTQ for such a run and reports the second read of every spot as zero-length. |
| **Is it the platform and layout you expect?** | Read the platform and layout fields of the ENA or SRA run table, not a paper or a summary of the study. | [PRJEB23971](https://www.ebi.ac.uk/ena/browser/view/PRJEB23971), 18S V4: 454 GS FLX Titanium, single-end. [PRJEB24936](https://www.ebi.ac.uk/ena/browser/view/PRJEB24936), rpoB and 16S mock communities on Illumina MiSeq, deposited as single-end reads: the rpoB mock runs average 431–434 bases per read, the length of the whole amplicon, so the pairs had already been merged. |
| **Are the quality values real?** | Look at the quality string of a few reads: a run that shows one value at every base was rewritten somewhere on the way. | The COI mock runs of [PRJNA488090](https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA488090) as ENA serves them carry Q30 at every base; downloaded from the SRA with sra-tools (prefetch, fasterq-dump), the same runs have their real values (Q7–Q38). DADA2 learns its error model from the quality values, so the ENA files would give it nothing to learn from. |
| **Which read carries which primer?** | On a few thousand pairs, count how often R1 starts with the forward and how often with the reverse primer. | SRR8082166, the BF3/BR2 run of the COI mock: every R1 starts with BR2. With `orientation: fixed` such a library loses most of its reads at primer trimming, but keeps about 13 % of its pairs the wrong way round, through a chance match of the primers' last three bases; swap R1 and R2 of each sample and keep `fixed` (see [COI](../amplicon/markers/coi.md)). |

## Effect of moving the merge parameters to DADA2's defaults

MetaFlux uses DADA2's own defaults for `dada2.merge.min_overlap` and `max_mismatch`
(12 and 0). To measure what they cost against the looser 10 and 2, every marker was run
on its set with each pair of values and nothing else changed. These runs were made when
the defaults changed, in v2.2.0, with 16S classified against SILVA 138.2 and truncation
set by hand for gyrB (210 / 170) and rpoB (250 / 200). With the defaults of v2.5.0 and
later the 16S, gyrB and rpoB counts differ, and with those of v2.7.0 the ITS counts too
(see the end of this section). Read counts are summed across the samples of each set; ASV
counts are rows of the final `06.taxonomy/asv_table.txt`, for 18S counted before the
`keep: [d__Eukaryota]` filter.

| Marker | Reads merged, at 10/2 | at 12/0 | change | ASVs at 10/2 | at 12/0 | change |
|---|--:|--:|--:|--:|--:|--:|
| 16S | 214,301 | 211,268 | −1.4% | 273 | 211 | −22.7% |
| ITS | 350,726 | 233,114 | **−33.5%** | 29 | 12 | −58.6% |
| 18S | 848,352 | 842,971 | −0.6% | 1,508 | 1,268 | −15.9% |
| gyrB | 275,075 | 267,686 | −2.7% | 256 | 241 | −5.9% |
| rpoB | 139,113 | 138,734 | −0.3% | 48 | 44 | −8.3% |

The table shows three things.

**Every read counted through `filterAndTrim` and denoising is identical** in both runs
of every marker. The change appears only at the merge step, which is where these two
parameters act. The `min_len` change that accompanied them (50 → 20, DADA2's default)
altered nothing either, because reads are far longer than either floor by the time the
filter sees them.

**ASV counts fall much further than read counts.** For 16S a 1.4% read loss removes 23%
of ASVs. That is expected: a pair that merges only because two mismatches were tolerated
in the overlap tends to form a sequence of its own with very few reads, so the discarded
pairs are concentrated in rare ASVs. DADA2 sets `maxMismatch = 0` for this reason: after
denoising has corrected sequencing errors, a mismatch left in the overlap suggests that
the two mates do not belong together.

**ITS loses the most reads.** ITS2 length varies widely between fungal taxa, so with
2×300 reads the longer amplicons in a community overlap by only a few bases. Raising the
minimum overlap from 10 to 12 bp removes those pairs. `maxMismatch: 0` removes others:
ITS reads are not truncated, so their overlap includes the last base of R2, which comes
from the extra sequencing cycle of the run and is often called wrong. Together the two
changes removed a third of the merged reads.

Since v2.7.0 MetaFlux removes that cycle from ITS reads
([the extra last cycle](../amplicon/overview.md#the-extra-last-cycle)). The cycle had made
`max_mismatch: 0` reject the pairs of *S. paradoxus* and of the *S. uvarum* group, which
went unnoticed while the mocks were checked at genus level: their genus, *Saccharomyces*,
was still found. With the defaults of v2.7.0, which remove the cycle, `max_mismatch: 1`
adds 2 ASVs, 2.8 points of retention and no expected ITS2 type on this set
([ITS validation](../amplicon/markers/its.md#validation)).

## What the two truncation paths are tested on

Between them the 16S and 18S sets exercise both ways `trunc_len.mode: auto` can end up,
which is the main reason they are kept as they are.

### 18S: the set that needs the read-coverage cap

The 18S library is clean enough on R1 that its aggregated lower quartile never falls
below `q_threshold`, so the picker has no quality signal to cut on and takes the ceiling
instead. Before the read-coverage cap was added in v2.2.0, that ceiling came from the
longest reads present: 288 bp for R1, set by the sample whose longest R1 read is 288 bp
(the other three reach 289), while 70% of R1 reads stop at 281. Since `filterAndTrim`
discards anything shorter than `truncLen`, 9 of 908,768 pairs were long enough for the
288 / 239 cut, and the run ended with 3 ASVs. A hand-picked `mode: manual` at
270 / 239 avoids that; `amplicon.trunc_len.min_read_coverage_pct` makes it unnecessary
by capping each sample at the length 95% of its reads still reach before quality is
consulted. On this library it brings the R1 ceiling to 271, and `auto` returns
**271 / 239** unaided, carrying 90.9% of raw reads through to the ASV table — 828,018
read pairs pass the length filter, against 828,170 for the hand-picked 270 / 239
(measured in v2.2.0), a difference of 0.02%. (With the recommended `keep: [d__Eukaryota]`, a further 214 pairs
leave the final table, in six ASVs that have no domain or the nucleomorph label
`d__Eukaryota:nucl`.)

The 18S test run therefore uses `mode: auto` on purpose, as the test that the
read-coverage cap works. Only R1 was affected: R2's quality does fall, the picker places
a quality-based cut at 239, and that value is the same in all the runs above, so R1 and
R2 should be assessed separately rather than both set by hand.

The full diagnosis is in
[Troubleshooting](../troubleshooting.md#amplicon-automatic-trunclen-can-drop-all-reads-on-very-clean-runs).

### 16S: the overlap-constrained path

The 16S set is the opposite case and runs on `mode: auto` unchanged. Its quality does
fall away towards the 3′ end, so the picker finds quality-based cuts, but they come out
too short to leave the 12 bp of overlap the amplicon needs (385 bp, the p95 of
the in-silico products on SILVA 144; 384 bp on SILVA 138.2). That triggers
`resolve_policy: raise_trunc`, which extends the cuts back out until the pair can
merge, and the run settles at 243 / 154 with the overlap requirement met exactly
(242 / 154 on SILVA 138.2).

This makes the set the working test of that resolution path, which is otherwise easy to
leave unexercised: most libraries either merge comfortably or fail outright.
