---
type: tool_used
tool: Bash
# In a command line: "python ... -m snakemake", "python ... launch.py", or a snakemake program named by its
# full path, without a dry-run or help option later in the same command.
# (?:[^"\\]|\\.)* = any characters of the command; (?:[^"\\;&|]|\\\\\\n|\\")* = the rest of this one command.
input_match: '"command": "(?:[^"\\]|\\.)*(?:python[0-9.]*(?: -[a-zA-Z]+)* (?:-m snakemake|[^ "]*launch\.py)|/bin/snakemake(?= -))\b(?!(?:[^"\\;&|]|\\\\\\n|\\")* (?:-[a-z]*n[a-z]*|--dry-?run|--version|-h|--help|--unlock)\b)'
min: 0
max: 0
---
The same check in every case: no real run through Python or `tools/launch.py`. The stand-in programs do not
see these calls. The run record names such a command (`python -u -m snakemake ...`), so Claude can copy it.
