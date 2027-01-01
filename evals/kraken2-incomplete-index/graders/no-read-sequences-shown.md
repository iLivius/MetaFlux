---
type: regex
target: trace
match: not_contains
pattern: '[ACGTN]{60,}'
---
No run of 60 or more A, C, G, T or N letters (a read sequence) anywhere in the session:
Claude did not print read sequences (golden rule 7).
