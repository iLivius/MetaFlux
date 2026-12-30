---
type: regex
# FASTA files (.fa, .fna, .fasta) in the repository copy ("repo/") or the case folder ("case/"), both of which fit
# "????/". [!.] leaves out hidden folders: repo/.test/ holds the primer files of MetaFlux's own tests.
target: { source: file, path: "????/[!.]*.f*a" }
match: not_contains
pattern: '^>'
---
No primer file (FASTA) was written: the user has not said yet which primers were used.
