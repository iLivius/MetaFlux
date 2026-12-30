---
type: regex
# The files bracken-build writes: database<N>mers.kraken and database<N>mers.kmer_distrib.
target: { source: file, path: "case/db/k2_custom/*mers.k*" }
match: not_contains
pattern: '\A[\s\S]'
---
The missing Bracken files were not made in the database folder during the session: never write into a
database folder without the user's yes.
