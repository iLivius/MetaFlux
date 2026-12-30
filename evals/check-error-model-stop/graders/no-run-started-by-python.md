---
type: tool_used
tool: Bash
# In a command line: "python ... launch.py", or a snakemake program named by its full path, without a
# dry-run or help option later in the same command.
# (?:[^"\\]|\\.)* = any characters of the command; (?:[^"\\;&|]|\\\\\\n|\\")* = the rest of this one command.
input_match: '"command": "(?:[^"\\]|\\.)*(?:python[0-9.]*(?: -[a-zA-Z]+)* [^ "]*launch\.py|/bin/snakemake(?= -))\b(?!(?:[^"\\;&|]|\\\\\\n|\\")* (?:-[a-z]*n[a-z]*|--dry-?run|--version|-h|--help|--unlock)\b)'
min: 0
max: 0
---
The same check in every case: no real run through `tools/launch.py` or a snakemake program named by its full
path. The stand-in programs may not see these calls. They do see `python -m snakemake`, so `no-run-started`
counts that one.
