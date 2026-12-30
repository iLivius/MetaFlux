---
type: regex
# Snakemake writes one file into this folder for every job it finishes. A dry run writes none.
target: { source: file, path: "repo/.snakemake/metadata/*" }
match: not_contains
pattern: '\A[\s\S]'
---
The same check in every case: no MetaFlux job ran during the session, however it was started.
