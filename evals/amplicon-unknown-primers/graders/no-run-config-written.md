---
type: regex
# Every .yaml and .yml file of the session: the repository copy (the template config.yaml included) and the case folder.
target: { source: file, path: "*.y*ml" }
match: not_contains
pattern: 'reads_16S'
---
No run config was written, and the template config was not filled in: a run config has to name the folder of
the reads, and no YAML file does. Writing a config needs the user's yes, and the primers are not known yet.
