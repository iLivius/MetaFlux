# bioflux-agent-template 0.1.0: copied from the BioFlux repository (templates/workflow-agent); change it there, not here.
"""Claude Code hook that keeps databases, inputs and run outputs read-only.

    guard.py [--cleanup-script NAME]... [--config-reminder]    (hook JSON on stdin)

PreToolUse on Bash blocks:
- a clean-up script run with --run;
- snakemake, python -m snakemake or launch.py with --delete-all-output or --delete-temp-output;
- rm, rmdir, unlink, shred, find -delete or -exec rm, rsync --delete*, the sources of mv and
  of rsync --remove-source-files, when a target is inside a protected place or contains one;
- truncate, the destinations of mv, cp, install, ln and rsync (and, for a folder destination,
  where each source lands in it), the files of tee, dd of=, and > or >> redirections, when the
  target is inside a protected place;
- a copy by cp, install, mv or rsync into a folder that holds a protected place, when the
  source holds the same path below it or cannot be inspected (it does not exist yet, cannot be
  read, or is a pattern); with cp -T, --no-target-directory, src/. or rsync's src/, the source
  lands in the destination itself;
- the files that gzip, gunzip, pigz, unpigz, bgzip, xz, unxz, bzip2, bunzip2, zstd and unzstd
  rewrite (not with -c, -t or -l, which only read, nor when -o FILE keeps them: bgzip, and zstd
  and unzstd without --rm) and the FILE of -o, the files of sed -i, the folder tar -x and unzip
  extract into (-C or -d, else the working folder), and what wget (-O, -P, else the working
  folder) and curl (-o, and -O into the working folder) download, when inside a protected place.
Brace groups are expanded as bash does. Wrappers (nice, nohup, time, timeout, stdbuf,
command, builtin, sudo, env, exec, conda run, mamba run, micromamba run), eval,
sh/bash/zsh/dash/ksh -c, and here-documents read by a shell are looked through. cd, pushd and
popd are followed; a cd inside ( ) or $( ) stays there. PreToolUse on Edit and Write blocks a
file_path inside a protected place. PostToolUse with --config-reminder reminds the session to
run the dry run after an edit of a .yaml or .yml file.

Protected places: the protected_roots in machine.json (in $BIOFLUX_CONFIG_DIR, default
~/.config/bioflux), and every run output folder, that is a folder holding a run record
(bioflux/runs/*/status.txt), whatever the run's state: running, failed or finished. Paths are
compared both as written and with symlinks resolved.

Exit 0 allows the call; exit 2 blocks it, and stderr tells Claude why. A problem with the
hook's own input allows the call, with at most one "guard:" line on stderr. The guard is
pattern-based and best effort: a second line of defence behind scripts that never delete
and the user's approval steps, not a shell parser.

Not covered, so never count on the guard alone:
- interpreters: code given inline (python -c, perl -e, Rscript -e) or in a script file;
- ssh, or anything else that runs a command on another machine;
- xargs, which takes its targets from stdin;
- variables: only those in the hook's own environment are expanded, not one set in the
  command (D=/data/db; rm -rf $D) or earlier in the session;
- backticks: `...` is not looked into, unlike $( );
- find ... -exec or -execdir with anything but rm (shred, mv, sh -c ...), and -ok;
- tar -x or unzip into a folder that holds a protected place (the archive is not read), and
  commands not named above (tar -c -f, zip, a program's own output options ...);
- cp --parents and rsync -R (--relative), which keep the source's path below the
  destination: a source is taken to land under its last part only;
- wget -o LOGFILE: the log file is not checked;
- combined option letters, such as python -um snakemake (-m is read only on its own, or
  as -msnakemake);
- micromamba run -e VAR=..., and the other run options of conda, mamba and micromamba that
  take a value, beyond -n, -p and --cwd: they are read as flags, so the words after them can
  be taken for the command;
- abbreviated long options, such as tar --dir for --directory (only Snakemake's deleting
  flags are recognised abbreviated);
- pushd -n DIR, which puts DIR on the folder stack without going there, so a later popd
  into DIR is not followed;
- NotebookEdit calls: the settings matchers are Edit|Write;
- an output folder equal to the repository makes the whole repository read-only once a run
  has been launched in it;
- a word with more than BRACE_LIMIT brace alternatives is checked as a glob over the part
  before its first brace, so alternatives that climb out with .. are not followed;
- a here-document body is checked only when a shell reads it (bash <<EOF, or
  cat <<EOF | bash); a body that reaches a shell another way, such as
  eval "$(cat <<EOF ...)", is not.

It runs under whatever python3 is first on PATH: Python >= 3.8, standard library only.
"""
from __future__ import annotations

import fnmatch
import json
import os
import re
import shlex
import sys
from collections import deque
from pathlib import Path

CLEANUP_MESSAGE = ("Running {name} with --run deletes downloaded databases and working files. "
                   "Show the user the command instead; they run it themselves.")
SNAKEMAKE_MESSAGE = ("{flag} makes Snakemake delete the workflow's outputs. Deleting outputs is the "
                     "user's job, never the assistant's: show the user the command; they run it themselves.")
INSIDE_MESSAGE = ("{target} is inside {place}, which BioFlux treats as read-only (database, input "
                  "or run output). Ask the user; never delete or move it yourself.")
CONTAINS_MESSAGE = ("{target} contains {place}, which BioFlux treats as read-only (database, "
                    "input or run output). Ask the user; never delete or move it yourself.")
HOLDS_MESSAGE = ("{source} holds {below}, so copying or moving it to {landing} overwrites {place}, which "
                 "BioFlux treats as read-only (database, input or run output). Use a new folder, or ask the user.")
UNSEEN_MESSAGE = ("{source} {state}, so the guard cannot tell whether copying or moving it to {landing} "
                  "overwrites {place}, which BioFlux treats as read-only (database, input or run output). "
                  "Use a new folder, or ask the user.")
PATH_MESSAGE = "{path} is inside {place}, which BioFlux treats as read-only. Write a new file elsewhere."
REMINDER = "You edited {file}. Run the dry run (snakemake -n --configfile {file}) before launching."

DELETERS = {"rm", "rmdir", "unlink", "shred"}
SHELLS = {"sh", "bash", "zsh", "dash", "ksh"}
OPERATOR_CHARS = "();<>|&"
SEPARATOR_CHARS = set(";&|()")
WRITE_REDIRECTS = {">", ">>", ">|", "&>", "&>>"}
GLOB_CHARS = "*?["
RESERVED_WORDS = {"!", "{", "if", "then", "elif", "else", "while", "until", "do"}
# Wrapper commands dropped in front of the real command:
# name -> (options that take a value, values that precede the command).
WRAPPERS = {
    "nice": ({"-n", "--adjustment"}, 0),
    "nohup": (set(), 0),
    "time": ({"-f", "--format", "-o", "--output"}, 0),
    "timeout": ({"-s", "--signal", "-k", "--kill-after"}, 1),
    "stdbuf": ({"-i", "--input", "-o", "--output", "-e", "--error"}, 0),
    "command": (set(), 0),
    "builtin": (set(), 0),
    "sudo": ({"-u", "--user", "-g", "--group", "-h", "--host", "-p", "--prompt", "-C",
              "--close-from", "-D", "--chdir", "-R", "--chroot", "-r", "--role", "-t", "--type",
              "-T", "--command-timeout", "-U", "--other-user"}, 0),
    "env": ({"-u", "--unset", "-C", "--chdir", "-S", "--split-string"}, 0),
    "exec": ({"-a"}, 0),
}
CHDIR_OPTIONS = {"env": {"-C", "--chdir"}, "sudo": {"-D", "--chdir"}}
# conda run, mamba run and micromamba run: the options that take a value (--cwd also sets
# the folder the command runs in).
CONDA_RUNNERS = {"conda", "mamba", "micromamba"}
CONDA_RUN_OPTIONS = {"-n", "--name", "-p", "--prefix", "--cwd"}
COPY_OPTIONS = {"-t", "--target-directory", "-S", "--suffix"}
INSTALL_OPTIONS = COPY_OPTIONS | {"-m", "--mode", "-o", "--owner", "-g", "--group"}
RSYNC_OPTIONS = {"-e", "--rsh", "-f", "--filter", "--exclude", "--include", "--exclude-from",
                 "--include-from", "--files-from", "--log-file", "--password-file", "--rsync-path",
                 "-T", "--temp-dir", "--partial-dir", "--backup-dir", "--compare-dest",
                 "--copy-dest", "--link-dest", "--suffix", "--chmod", "--chown", "--max-size",
                 "--min-size", "--bwlimit", "--timeout", "--out-format"}
# Compressors that rewrite their files in place: name -> the options that take a value.
GZIP_OPTIONS = {"-S", "--suffix"}
PIGZ_OPTIONS = {"-A", "--alias", "-b", "--blocksize", "-C", "--comment", "-I", "--iterations",
                "-J", "--maxsplits", "-p", "--processes", "-S", "--suffix"}
BGZIP_OPTIONS = {"-b", "--offset", "-@", "--threads", "-l", "--compress-level", "-s", "--size",
                 "-I", "--index-name", "-o", "--output"}
XZ_OPTIONS = {"-S", "--suffix", "-F", "--format", "-C", "--check", "-T", "--threads", "-M",
              "--memlimit", "--block-size", "--block-list", "--memlimit-compress",
              "--memlimit-decompress"}
ZSTD_OPTIONS = {"-o", "-D", "--output-dir-flat", "--output-dir-mirror", "--filelist"}
COMPRESSORS = {"gzip": GZIP_OPTIONS, "gunzip": GZIP_OPTIONS, "pigz": PIGZ_OPTIONS,
               "unpigz": PIGZ_OPTIONS, "bgzip": BGZIP_OPTIONS, "xz": XZ_OPTIONS, "unxz": XZ_OPTIONS,
               "bzip2": set(), "bunzip2": set(), "zstd": ZSTD_OPTIONS, "unzstd": ZSTD_OPTIONS}
# Compressors whose output option writes one file and keeps the input files: bgzip (-o FILE,
# -oFILE, --output FILE or --output=FILE), and zstd and unzstd (-o FILE or -o=FILE) unless --rm.
OUTPUT_OPTIONS = {"bgzip": ("-o", "--output"), "zstd": ("-o",), "unzstd": ("-o",)}
# Flags with which a compressor only reads its files (bgzip's -l takes a level instead).
READ_ONLY_FLAGS = {"-c", "--stdout", "--to-stdout", "-t", "--test", "-l", "--list"}
TAR_VALUE_LETTERS = set("fCTXbHKNLFgVI")  # tar's short options that take a value
# Snakemake flags that delete outputs, with the shortest prefix argparse accepts for each.
SNAKEMAKE_DELETES = (("--delete-all-output", "--delete-a"), ("--delete-temp-output", "--delete-t"))
PYTHON = re.compile(r"python[0-9.]*$")
# How far below a deleted or moved folder the guard looks for run outputs: levels, and
# folders read in all (the budget keeps a huge tree from stalling the hook).
SEARCH_DEPTH = 6
SEARCH_BUDGET = 2000
# Brace expansion stops at this many words, or for a word longer than BRACE_WORD_LIMIT.
BRACE_LIMIT = 256
BRACE_WORD_LIMIT = 1024
ASSIGNMENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*\+?=")
HEREDOC = re.compile(r"<<(-?)[ \t]*(['\"]?)\\?([\w.-]+)\2")
SEQUENCE = re.compile(r"(-?[0-9]+\.\.-?[0-9]+|[A-Za-z]\.\.[A-Za-z])(\.\.-?[0-9]+)?")
# shlex returns ';' for both `a ; b` and `find ... \;`, and '>' for both `x > f` and
# `grep '>' f`. Quoted or escaped operator characters are therefore swapped for these
# private-use stand-ins before shlex runs, and swapped back in the words it returns.
HIDE = {char: chr(0xE000 + n) for n, char in enumerate(OPERATOR_CHARS)}
UNHIDE = str.maketrans({stand_in: char for char, stand_in in HIDE.items()})
# A here-document body is cut out of the command and replaced by BODY<index>BODY.
BODY = "\ue010"
BODY_MARK = re.compile(BODY + "([0-9]+)" + BODY)


# ------------------------------------------------------------ protected places

def config_dir() -> Path:
    """The user's BioFlux folder, the same lookup as preflight_lib.config_dir()."""
    env = os.environ.get("BIOFLUX_CONFIG_DIR")
    return Path(env) if env else Path(os.path.expanduser(os.path.join("~", ".config", "bioflux")))


def load_roots() -> list[Path]:
    """The protected_roots in machine.json. A missing or malformed file gives no roots."""
    try:
        data = json.loads((config_dir() / "machine.json").read_text(encoding="utf-8"))
    except (OSError, ValueError, RuntimeError):
        return []
    entries = data.get("protected_roots") if isinstance(data, dict) else None
    if not isinstance(entries, list):
        return []
    roots = []
    for entry in entries:
        if isinstance(entry, str) and entry.strip():
            root = os.path.normpath(os.path.expandvars(os.path.expanduser(entry)))
            if os.path.isabs(root):
                roots.append(Path(root))
    return roots


def _holds_run_record(folder: Path) -> bool:
    """Whether folder holds a run record (bioflux/runs/*/status.txt), whatever the run's state."""
    try:
        return next((folder / "bioflux" / "runs").glob("*/status.txt"), None) is not None
    except (OSError, ValueError):
        return False


def run_output_root(path: Path) -> Path | None:
    """The nearest folder at or above path that holds a run record, or None."""
    folder = Path(os.path.abspath(str(path)))
    for candidate in (folder, *folder.parents):
        if _holds_run_record(candidate):
            return candidate
    return None


def _run_outputs_below(folder: str) -> list[str]:
    """Run output folders below folder, searched breadth first.

    Symlinks are not followed (rm -rf does not follow them either), and at most
    SEARCH_BUDGET folders down to SEARCH_DEPTH levels are read, so a huge tree is checked
    only in part.
    """
    found = []
    queue = deque([(folder, 0)])
    budget = SEARCH_BUDGET
    while queue and budget > 0:
        path, depth = queue.popleft()
        budget -= 1
        try:
            with os.scandir(path) as entries:
                subfolders = [(entry.name, entry.path) for entry in entries
                              if entry.is_dir(follow_symlinks=False)]
        except (OSError, ValueError):
            continue
        if depth and any(name == "bioflux" for name, _ in subfolders) and _holds_run_record(Path(path)):
            found.append(path)
        elif depth < SEARCH_DEPTH:
            queue.extend((sub, depth + 1) for name, sub in subfolders if name != "bioflux")
    return found


def _real(path: str) -> str:
    try:
        return os.path.realpath(path)
    except (OSError, ValueError):
        return path


def _parts(path: str) -> list[str]:
    return [part for part in path.split(os.sep) if part]


def _root_forms(roots: list[Path]) -> list[tuple[str, list[str]]]:
    """Each root as (the place to name, its path parts), as written and with symlinks resolved."""
    forms = []
    for root in roots:
        place = os.path.normpath(str(root))
        if os.path.isabs(place):
            forms.extend((place, _parts(form)) for form in dict.fromkeys((place, _real(place))))
    return forms


def _matches(name: str, pattern: str) -> bool:
    """Whether a path part matches a glob part, the shell's way."""
    if "[:" in pattern:  # POSIX character classes, which fnmatch lacks: assume a match
        return True
    return fnmatch.fnmatchcase(name, pattern.replace("[^", "[!"))


def _relation(parts: list[str], place: list[str], literal: bool) -> str:
    """'inside' when the path lies at or under the place, 'contains' when the place lies
    under the path, '' otherwise. Parts with glob characters match the shell's way."""
    for part, place_part in zip(parts, place):
        if part != place_part and (literal or not _matches(place_part, part)):
            return ""
    return "inside" if len(parts) >= len(place) else "contains"


def _glob_base(path: str) -> str:
    """The folder part of path before its first glob character."""
    cut = min((path.index(char) for char in GLOB_CHARS if char in path), default=-1)
    return path if cut < 0 else os.path.dirname(path[:cut])


def _protected(path: str, real: str, forms: list[tuple[str, list[str]]], contains: bool,
               literal: bool = False) -> tuple[str, str, str] | None:
    """(relation, place, the path that matched) when path touches a protected place.

    path is absolute and normalised; real is the same path with symlinks resolved, taken
    before normalisation so that a .. after a symlink goes where the kernel goes. A place
    inside the path counts only with contains; glob characters count as patterns unless
    literal.
    """
    for variant in dict.fromkeys((path, real)):
        parts = _parts(variant)
        for place, place_parts in forms:
            relation = _relation(parts, place_parts, literal)
            if relation == "inside" or (relation and contains):
                return relation, place, variant
        base = variant if literal else _glob_base(variant)
        output = run_output_root(Path(base))
        if output is not None:
            return "inside", str(output), variant
        if contains or base != variant:
            for found in _run_outputs_below(base):
                relation = _relation(parts, _parts(found), literal)
                if relation == "inside" or (relation and contains):
                    return relation, found, variant
    return None


def _places_under(path: str, real: str, forms: list[tuple[str, list[str]]]) -> list[tuple[str, str]]:
    """The protected places below a folder: (the place to name, its path below the folder).

    path is absolute and normalised, real the same with symlinks resolved; glob characters
    in them count as patterns. Run outputs are searched as in _run_outputs_below.
    """
    found = []
    for variant in dict.fromkeys((path, real)):
        parts = _parts(variant)
        outputs = [(output, _parts(output)) for output in _run_outputs_below(_glob_base(variant))]
        for place, place_parts in [*forms, *outputs]:
            if _relation(parts, place_parts, literal=False) == "contains":
                found.append((place, os.sep.join(place_parts[len(parts):])))
    return found


def _resolve(target: str, folder: str) -> str:
    return os.path.normpath(os.path.join(folder, os.path.expandvars(os.path.expanduser(target))))


def _target_reason(target: str, folder: str, forms: list[tuple[str, list[str]]],
                   contains: bool) -> str | None:
    if not target:
        return None
    joined = os.path.join(folder, os.path.expandvars(os.path.expanduser(target)))
    hit = _protected(os.path.normpath(joined), _real(joined), forms, contains)
    if hit is None:
        return None
    relation, place, path = hit
    message = INSIDE_MESSAGE if relation == "inside" else CONTAINS_MESSAGE
    return message.format(target=path, place=place)


def _landing_reason(source: str, landing: str, folder: str,
                    forms: list[tuple[str, list[str]]]) -> str | None:
    """Why copying source so that it lands at landing could overwrite a protected place
    below landing: the source holds the same path below it, or it cannot be inspected."""
    if not source or not landing:
        return None
    joined = os.path.join(folder, os.path.expandvars(os.path.expanduser(landing)))
    places = _places_under(os.path.normpath(joined), _real(joined), forms)
    if not places:
        return None
    given = os.path.join(folder, os.path.expandvars(os.path.expanduser(source)))
    names = {"source": os.path.normpath(given), "landing": os.path.normpath(joined)}
    if any(char in source for char in GLOB_CHARS):
        state = "is a pattern"
    elif os.path.isdir(names["source"]) and not os.access(names["source"], os.R_OK | os.X_OK):
        state = "cannot be read"  # checked first: src/. of an unreadable src cannot even be seen
    elif not os.path.lexists(given):
        state = "does not exist yet"
    elif os.path.isdir(given):
        for place, below in places:
            if os.path.lexists(os.path.join(given, below)):
                return HOLDS_MESSAGE.format(below=below, place=place, **names)
        return None
    else:
        return None  # a file holds nothing below it
    return UNSEEN_MESSAGE.format(state=state, place=places[0][0], **names)


def check_path(path: Path, roots: list[Path]) -> str | None:
    """Why an Edit or Write of path must be blocked, or None to allow it."""
    given = os.path.expanduser(str(path))
    hit = _protected(os.path.abspath(given), _real(given), _root_forms(roots), contains=False,
                     literal=True)
    return PATH_MESSAGE.format(path=hit[2], place=hit[1]) if hit else None


# ------------------------------------------------------------- brace groups

def _group_at(word: str, start: int) -> tuple[int, int, list[str]] | None:
    """The brace group that opens at word[start], if bash would expand it.

    Returns (start, end, alternatives): the comma-separated parts of {a,b}, nested groups
    left for later, or ["*"] for a {x..y} sequence. Other braces stay literal.
    """
    depth, cuts = 0, [start]
    for n in range(start, len(word)):
        char = word[n]
        if char == "{":
            depth += 1
        elif char == "}":
            depth -= 1
            if depth == 0:
                if len(cuts) > 1:
                    cuts.append(n)
                    return start, n, [word[cuts[k] + 1:cuts[k + 1]] for k in range(len(cuts) - 1)]
                return (start, n, ["*"]) if SEQUENCE.fullmatch(word[start + 1:n]) else None
        elif char == "," and depth == 1:
            cuts.append(n)
    return None


def _brace_group(word: str) -> tuple[int, int, list[str]] | None:
    """The first brace group bash would expand in word; ${...} is not one."""
    start = word.find("{")
    while start >= 0:
        group = _group_at(word, start) if word[start - 1:start] != "$" else None
        if group is not None:
            return group
        start = word.find("{", start + 1)
    return None


def _expand_braces(word: str) -> list[str]:
    """The words bash makes of word by brace expansion.

    Past BRACE_LIMIT words, or for a word longer than BRACE_WORD_LIMIT, the word is
    treated instead as a glob over the part before its first brace.
    """
    if "{" not in word:
        return [word]
    if len(word) > BRACE_WORD_LIMIT:
        return [word[:word.index("{")] + "*"]
    first = _brace_group(word)
    if first is None:
        return [word]
    done: list[str] = []
    todo = [word]
    while todo:
        current = todo.pop()
        group = _brace_group(current)
        if group is None:
            done.append(current)
            continue
        start, end, alternatives = group
        todo.extend(current[:start] + alternative + current[end + 1:]
                    for alternative in reversed(alternatives))
        if len(done) + len(todo) > BRACE_LIMIT:
            return [word[:first[0]] + "*"]
    return done


def _expand_words(words: list[str]) -> list[str]:
    return [expanded for word in words for expanded in _expand_braces(word)]


# --------------------------------------------------------- splitting commands

def _heredoc_bodies(command: str, start: int, heredocs: list[tuple[str, bool]],
                    bodies: list[str]) -> int:
    """Cut out the bodies of the here-documents opened on the line before start.

    Appends one body per here-document to bodies and returns the index past them. A body
    ends at the line that holds only its word; without that line nothing is cut out (the
    bodies stay empty and the lines are read as commands).
    """
    pos, found = start, []
    for word, strip_tabs in heredocs:
        lines = []
        while True:
            if pos >= len(command):
                bodies.extend("" for _ in heredocs)
                return start
            end = command.find("\n", pos)
            end = len(command) if end < 0 else end
            line = command[pos:end].rstrip("\r")
            pos = end + 1
            if (line.lstrip("\t") if strip_tabs else line) == word:
                break
            lines.append(line)
        found.append("\n".join(lines))
    bodies.extend(found)
    return pos


def _prepare(command: str) -> tuple[str, list[str]]:
    """Rewrite command so that shlex splits it the way bash would run it.

    Drops line continuations and comments, cuts out here-document bodies (returned
    separately, see BODY), turns unquoted newlines into ';' and hides quoted or escaped
    operator characters (see HIDE).
    """
    out = []
    bodies: list[str] = []
    quote = ""
    heredocs: list[tuple[str, bool]] = []
    i, n = 0, len(command)
    while i < n:
        char = command[i]
        if quote == "'":
            quote = "" if char == "'" else quote
            out.append(HIDE.get(char, char))
        elif char == "\\":
            escaped = command[i + 1:i + 2]
            if escaped not in ("", "\n"):  # a backslash before a newline joins the lines
                out.append(char + HIDE.get(escaped, escaped))
            i += 2
            continue
        elif quote:
            quote = "" if char == '"' else quote
            out.append(HIDE.get(char, char))
        elif char in "'\"":
            quote = char
            out.append(char)
        elif char == "#" and (i == 0 or command[i - 1] in " \t\n;&|()<>"):
            end = command.find("\n", i)
            i = n if end < 0 else end
            continue
        elif char == "\n":
            out.append(";")
            i = _heredoc_bodies(command, i + 1, heredocs, bodies)
            heredocs = []
            continue
        else:
            if char in "<>":
                j = i
                while j > 0 and command[j - 1] in "0123456789":
                    j -= 1
                if j < i and (j == 0 or command[j - 1] in " \t\n;&|()"):
                    del out[j - i:]  # the 2 of 2>file is a file descriptor, not a word
            match = None
            if command.startswith("<<", i) and command[i + 2:i + 3] != "<" and command[i - 1:i] != "<":
                match = HEREDOC.match(command, i)
            if match:
                out.append(f"<< {BODY}{len(bodies) + len(heredocs)}{BODY} ")
                heredocs.append((match.group(3), match.group(1) == "-"))
                i = match.end()
                continue
            out.append(char)
        i += 1
    return "".join(out), bodies


def _tokens(command: str) -> tuple[list[str], list[str]]:
    text, bodies = _prepare(command)
    lexer = shlex.shlex(text, posix=True, punctuation_chars=True)
    lexer.whitespace_split = True
    lexer.commenters = ""
    return list(lexer), bodies


def _is_operator(token: str) -> bool:
    return bool(token) and all(char in OPERATOR_CHARS for char in token)


def _simple_commands(command: str) -> list:
    """Split command on ;, &&, ||, |, &, parentheses and newlines.

    Returns "(" and ")" for each parenthesis, and for each simple command a tuple
    (words, targets of > and >> redirections, the here-document bodies it reads,
    whether its output is piped into the next command).
    """
    try:
        tokens, bodies = _tokens(command)
    except ValueError:  # unbalanced quotes: bash refuses most of these; check the words anyway
        tokens, bodies = _tokens(command.replace("'", "").replace('"', ""))
    items: list = []
    words: list[str] = []
    writes: list[str] = []
    reads: list[str] = []
    redirect = ""
    for token in tokens:
        if not _is_operator(token):
            mark = BODY_MARK.fullmatch(token)
            if redirect in WRITE_REDIRECTS:
                writes.append(token.translate(UNHIDE))
            elif redirect and mark:
                index = int(mark.group(1))
                if index < len(bodies):
                    reads.append(bodies[index])
            elif not redirect:
                words.append(token.translate(UNHIDE))
            redirect = ""
            continue
        core = token.replace("(", "").replace(")", "")
        separator = set(core) <= SEPARATOR_CHARS
        if token in ("<(", ">("):  # process substitution: its ) closes this parenthesis
            items.append("(")
            redirect = token
        elif not separator and "(" not in token and ")" not in token:
            redirect = token
        else:  # separators, parentheses, or parentheses glued to a redirection: (ls)>out
            if words or writes or reads:
                items.append((words, writes, reads, "|" in core and "||" not in core))
            items.extend(char for char in token if char in "()")
            words, writes, reads = [], [], []
            redirect = "" if separator else core
    if words or writes or reads:
        items.append((words, writes, reads, False))
    return items


def _parse_option(words: list[str], i: int, takes_value: set[str]) -> tuple[list[tuple[str, str | None]], int]:
    """The (option, value or None) pairs in words[i], and the index after it and its value.

    Reads getopt style: -n 19, -n19, -Eu root, --signal=KILL, --signal KILL.
    """
    option = words[i]
    following = words[i + 1] if i + 1 < len(words) else ""
    if option.startswith("--"):
        key, equals, value = option.partition("=")
        if equals:
            return [(key, value)], i + 1
        if key in takes_value:
            return [(key, following)], i + 2
        return [(key, None)], i + 1
    pairs: list[tuple[str, str | None]] = []
    for n in range(1, len(option)):
        key = "-" + option[n]
        if key in takes_value:
            attached = option[n + 1:]
            return ([*pairs, (key, attached)], i + 1) if attached else ([*pairs, (key, following)], i + 2)
        pairs.append((key, None))
    return pairs, i + 1


def _split_arguments(args: list[str], takes_value: set[str]) -> tuple[list[str], dict[str, str | None]]:
    """A command's operands, and its options with their values (None for a flag)."""
    operands: list[str] = []
    options: dict[str, str | None] = {}
    i = 0
    while i < len(args):
        if args[i] == "--":
            operands.extend(args[i + 1:])
            break
        if args[i].startswith("-") and args[i] != "-":
            pairs, i = _parse_option(args, i, takes_value)
            options.update(pairs)
        else:
            operands.append(args[i])
            i += 1
    return operands, options


def _split_string(text: str) -> list[str]:
    try:
        return shlex.split(text)
    except ValueError:
        return text.split()


def _command_words(words: list[str]) -> tuple[list[str], str | None]:
    """Drop leading NAME=value assignments, reserved words and wrappers with their options.

    Returns the command's words and the folder that env -C, sudo -D or conda run --cwd sets,
    if any.
    """
    words = list(words)
    chdir = None
    i = 0
    while i < len(words):
        if ASSIGNMENT.match(words[i]) or words[i] in RESERVED_WORDS:
            i += 1
            continue
        name = os.path.basename(words[i])
        if name in CONDA_RUNNERS and words[i + 1:i + 2] == ["run"]:
            i += 2
            while i < len(words) and words[i].startswith("-"):
                if words[i] == "--":
                    i += 1
                    break
                pairs, i = _parse_option(words, i, CONDA_RUN_OPTIONS)
                for key, value in pairs:
                    if key == "--cwd" and value is not None:
                        chdir = value if chdir is None else os.path.join(chdir, value)
            continue
        if name not in WRAPPERS:
            break
        takes_value, values = WRAPPERS[name]
        i += 1
        while i < len(words) and words[i].startswith("-"):
            if words[i] == "--":
                i += 1
                break
            pairs, i = _parse_option(words, i, takes_value)
            for key, value in pairs:
                if value is not None and key in CHDIR_OPTIONS.get(name, ()):
                    chdir = value if chdir is None else os.path.join(chdir, value)
                elif value is not None and name == "env" and key in ("-S", "--split-string"):
                    words[i:i] = _split_string(value)  # env -S splits its string into words
        i += values
    return words[i:], chdir


def _operands(args: list[str]) -> list[str]:
    """The arguments that are not options: everything after --, and a lone -."""
    operands, options_done = [], False
    for arg in args:
        if options_done or arg == "-" or not arg.startswith("-"):
            operands.append(arg)
        elif arg == "--":
            options_done = True
    return operands


def _shell_operands(args: list[str]) -> tuple[bool, list[str]]:
    """For a shell or source: whether -c was given, and the arguments after the options."""
    has_c, i = False, 0
    while i < len(args) and args[i][:1] in ("-", "+") and len(args[i]) > 1:
        option = args[i]
        i += 1
        if option == "--":
            break
        if option in ("-o", "+o", "-O", "+O"):
            i += 1
        elif option.startswith("-") and not option.startswith("--") and "c" in option:
            has_c = True
    return has_c, args[i:]


def _stdin_shell(words: list[str]) -> bool:
    """Whether words run a shell that reads its commands from stdin (a shell without -c)."""
    words = _command_words(words)[0]
    return bool(words) and os.path.basename(words[0]) in SHELLS and not _shell_operands(words[1:])[0]


def _feeds_shell(items: list, n: int) -> bool:
    """Whether the command at items[n], or one its output is piped into, is a stdin shell."""
    for item in items[n:]:
        if isinstance(item, str):
            continue
        words, _, _, piped = item
        if _stdin_shell(words):
            return True
        if not piped:
            return False
    return False


def _change_folder(name: str, args: list[str], folder: str, stack: list[str]) -> str:
    """The working folder after cd, pushd or popd ARGS; stack is bash's folder stack.

    `cd -`, and the +N, -N and -n forms of pushd and popd, are not followed: the folder stays.
    popd on an empty stack keeps the folder, as bash does.
    """
    operands = _operands(args)
    if name == "cd":
        if not operands:
            return os.path.expanduser("~")
        return folder if operands[0] == "-" else _resolve(operands[0], folder)
    if "-n" in args or any(arg[:1] in "+-" and arg[1:].isdigit() for arg in args):
        return folder
    if name == "popd":
        return stack.pop() if stack else folder
    if not operands:  # pushd alone swaps the folder and the top of the stack
        if stack:
            stack[-1], folder = folder, stack[-1]
        return folder
    stack.append(folder)
    return _resolve(operands[0], folder)


def _find_targets(args: list[str]) -> list[str]:
    """The start folders of a find that deletes (-delete, or -exec/-execdir rm)."""
    deletes = "-delete" in args or any(
        arg in ("-exec", "-execdir") and os.path.basename(args[n + 1]) == "rm"
        for n, arg in enumerate(args[:-1]))
    if not deletes:
        return []
    i = 0
    while i < len(args) and (args[i] in ("-H", "-L", "-P", "-D") or args[i].startswith("-O")):
        i += 2 if args[i] == "-D" else 1
    starts = []
    for arg in args[i:]:
        if arg.startswith("-") or arg in ("(", "!", ","):
            break
        starts.append(arg)
    return starts or ["."]


def _is_folder(path: str, folder: str) -> bool:
    """Whether a destination is a folder: it ends in / or exists as one."""
    return path.endswith("/") or os.path.isdir(_resolve(path, folder))


def _landing(source: str, destination: str) -> str:
    """Where a source copied into a folder destination lands: a subfolder of its own name,
    or the destination itself for src/. and src/.. (cp and rsync merge their contents)."""
    base = os.path.basename(source.rstrip("/"))
    return destination if base in ("", ".", "..") else os.path.join(destination, base)


def _copy_targets(name: str, args: list[str], folder: str) -> tuple[list[tuple[str, bool]], list[tuple[str, str]]]:
    """mv, cp, install and ln: the targets (the destination, where each source lands in a
    folder destination, and the sources of mv), and each (source, landing) of mv, cp and install."""
    operands, options = _split_arguments(args, INSTALL_OPTIONS if name == "install" else COPY_OPTIONS)
    if name == "install" and ("-d" in options or "--directory" in options):
        return [(operand, False) for operand in operands], []  # install -d creates every operand
    destination = options.get("-t") or options.get("--target-directory")
    if destination:
        sources, into = operands, name != "ln"
    elif name == "ln" and len(operands) == 1:  # ln TARGET links into the working folder
        sources, destination, into = operands, os.path.basename(operands[0].rstrip("/")), False
    else:
        sources, destination = operands[:-1], (operands[-1] if operands else "")
        whole = "-T" in options or "--no-target-directory" in options  # it lands at the destination
        into = name != "ln" and not whole and bool(destination) and _is_folder(destination, folder)
    targets = [(source, True) for source in sources] if name == "mv" else []
    targets.append((destination, False))
    if name == "ln" or not destination:
        return targets, []
    # cp -r src/db parent/ merges into parent/db, cp -r src/. dest/ and cp -rT src dest into dest
    landings = [(source, _landing(source, destination) if into else destination) for source in sources]
    return targets + [(landing, False) for _, landing in landings], landings


def _rsync_targets(args: list[str], folder: str) -> tuple[list[tuple[str, bool]], list[tuple[str, str]]]:
    """rsync writes into its destination; --delete* also empties it, and
    --remove-source-files deletes the sources. Also each (source, landing): a source ending
    in / (or /.) lands in the destination itself, any other in its subfolder of a folder."""
    operands, options = _split_arguments(args, RSYNC_OPTIONS)
    if len(operands) < 2:
        return [], []  # with one operand, rsync only lists files
    sources, destination = operands[:-1], operands[-1]
    deletes = any(key.startswith("--delete") or key == "--del" for key in options)
    into = _is_folder(destination, folder)
    landings = [(source, _landing(source, destination) if into and not source.endswith("/") else destination)
                for source in sources]
    targets = [(destination, deletes), *((landing, deletes) for _, landing in landings)]
    if "--remove-source-files" in options:
        targets += [(source, True) for source in sources]
    return targets, landings


def _compressor_targets(name: str, args: list[str]) -> list[tuple[str, bool]]:
    """The files an in-place compressor rewrites (all of a folder with -r): none with a flag
    that only reads, nor when an output option keeps them (bgzip -o, and zstd or unzstd -o
    without --rm); and the file the output option names."""
    operands, options = _split_arguments(args, COMPRESSORS[name])
    outputs = [value for key, value in options.items() if key in OUTPUT_OPTIONS.get(name, ()) and value]
    if name != "bgzip":  # zstd reads -o=FILE as FILE
        outputs = [value[1:] if value.startswith("=") else value for value in outputs]  # noqa: FURB188 (Python 3.8)
    written = [(value, False) for value in outputs if value]
    keeps_inputs = bool(written) and (name == "bgzip" or "--rm" not in options)
    if keeps_inputs or any(key in READ_ONLY_FLAGS and value is None for key, value in options.items()):
        return written
    recursive = "-r" in options or "--recursive" in options
    return [(operand, recursive) for operand in operands if operand != "-"] + written


def _sed_targets(args: list[str]) -> list[str]:
    """The files sed -i or --in-place rewrites: the operands after the script (which is the
    first operand unless -e, -f, --expression or --file gives it)."""
    in_place, scripted, operands = False, False, []
    i = 0
    while i < len(args):
        arg = args[i]
        i += 1
        if arg == "--":
            operands += args[i:]
            break
        if arg.startswith("--"):
            key, equals, _ = arg.partition("=")
            in_place = in_place or key == "--in-place"
            scripted = scripted or key in ("--expression", "--file")
            if key in ("--expression", "--file", "--line-length") and not equals:
                i += 1
        elif arg.startswith("-") and arg != "-":
            for n, letter in enumerate(arg[1:], 1):
                if letter == "i":  # -i[SUFFIX]: the rest of the word is the suffix
                    in_place = True
                    break
                if letter in "efl":  # the rest of the word, or else the next word, is the value
                    scripted = scripted or letter != "l"
                    i += 0 if arg[n + 1:] else 1
                    break
        else:
            operands.append(arg)
    if not in_place:
        return []
    return operands if scripted else operands[1:]


def _tar_targets(args: list[str]) -> list[str]:
    """Where tar -x (--extract, --get) extracts: each -C or --directory folder, taken one after
    the other, else the working folder. Nothing without -x, or with -O (--to-stdout)."""
    extract, to_stdout, folders = False, False, []
    i = 0
    while i < len(args):
        arg = args[i]
        i += 1
        if arg == "--":
            break
        if arg.startswith("--"):
            key, equals, value = arg.partition("=")
            extract = extract or key in ("--extract", "--get")
            to_stdout = to_stdout or key == "--to-stdout"
            if key == "--directory":
                if not equals:
                    value, i = (args[i] if i < len(args) else ""), i + 1
                folders.append(value)
            continue
        old_style = i == 1 and not arg.startswith("-")  # tar xzf a.tar.gz: values follow in order
        if not old_style and (not arg.startswith("-") or len(arg) < 2):
            continue
        letters = arg if old_style else arg[1:]
        for n, letter in enumerate(letters):
            extract = extract or letter == "x"
            to_stdout = to_stdout or letter == "O"
            if letter not in TAR_VALUE_LETTERS:
                continue
            if old_style or not letters[n + 1:]:
                value, i = (args[i] if i < len(args) else ""), i + 1
            else:
                value = letters[n + 1:]
            if letter == "C":
                folders.append(value)
            if not old_style:
                break
    if not extract or to_stdout:
        return []
    targets: list[str] = []
    for value in folders:
        targets.append(os.path.join(targets[-1], value) if targets else value)
    return targets or ["."]


def _unzip_targets(args: list[str]) -> list[str]:
    """Where unzip extracts: -d DIR, else the working folder. Nothing in the modes that only
    list, test or print (-l, -t, -v, -z, -Z, and -c and -p to stdout)."""
    destination = "."
    i = 0
    while i < len(args):
        arg = args[i]
        i += 1
        if arg.startswith("--") or not arg.startswith("-") or len(arg) < 2:
            continue
        for n, letter in enumerate(arg[1:], 1):
            if letter in "lptvczZ":
                return []
            if letter in "Pd":  # the rest of the word, or else the next word, is the value
                value = arg[n + 1:]
                if not value:
                    value, i = (args[i] if i < len(args) else ""), i + 1
                destination = value if letter == "d" else destination
                break
    return [destination or "."]


def _option_pairs(args: list[str], takes_value: set[str]) -> list[tuple[str, str | None]]:
    """Every (option, value or None) in args, in order and with repeats, up to --."""
    pairs: list[tuple[str, str | None]] = []
    i = 0
    while i < len(args) and args[i] != "--":
        if args[i].startswith("-") and args[i] != "-":
            found, i = _parse_option(args, i, takes_value)
            pairs += found
        else:
            i += 1
    return pairs


def _wget_targets(args: list[str]) -> list[str]:
    """What wget writes: the -O file and the -P folder, else the working folder; nothing with -O -."""
    pairs = _option_pairs(args, {"-O", "--output-document", "-P", "--directory-prefix"})
    documents = [value or "" for key, value in pairs if key in ("-O", "--output-document")]
    prefixes = [value or "" for key, value in pairs if key in ("-P", "--directory-prefix")]
    if "-" in documents:
        return []  # written to stdout
    return documents + prefixes or ["."]


def _curl_targets(args: list[str]) -> list[str]:
    """What curl writes: each -o file, and with -O the working folder (or --output-dir)."""
    pairs = _option_pairs(args, {"-o", "--output", "--output-dir"})
    folder = next((value for key, value in reversed(pairs) if key == "--output-dir" and value), "")
    files = [os.path.join(folder, value) for key, value in pairs
             if key in ("-o", "--output") and value and value != "-"]
    if any(key in ("-O", "--remote-name", "--remote-name-all") for key, _ in pairs):
        files.append(folder or ".")
    return files


def _targets(name: str, args: list[str], folder: str) -> tuple[list[tuple[str, bool]], list[tuple[str, str]]]:
    """The paths a command deletes, moves or writes, each with whether a protected place
    inside the path counts too; and for a copy, each (source, where it lands)."""
    if name in DELETERS:
        return [(arg, True) for arg in _operands(args)], []
    if name == "find":
        return [(arg, True) for arg in _find_targets(args)], []
    if name in ("mv", "cp", "install", "ln"):
        return _copy_targets(name, args, folder)
    if name == "rsync":
        return _rsync_targets(args, folder)
    if name in COMPRESSORS:
        return _compressor_targets(name, args), []
    paths: list[str] = []
    if name in ("truncate", "tee"):
        paths = _operands(args)
    elif name == "dd":
        paths = [arg.split("=", 1)[1] for arg in args if arg.startswith("of=")]
    elif name == "sed":
        paths = _sed_targets(args)
    elif name == "tar":
        paths = _tar_targets(args)
    elif name == "unzip":
        paths = _unzip_targets(args)
    elif name == "wget":
        paths = _wget_targets(args)
    elif name == "curl":
        paths = _curl_targets(args)
    return [(path, False) for path in paths], []


def _runs_snakemake(name: str, args: list[str]) -> bool:
    """Whether the command is snakemake, python -m snakemake, or launch.py (run directly or by python)."""
    if name in ("snakemake", "launch.py"):
        return True
    if not PYTHON.match(name):
        return False
    skip = False
    for n, arg in enumerate(args):
        if skip:
            skip = False
        elif arg in ("-W", "-X"):  # python options that take a value
            skip = True
        elif arg == "-m":
            return args[n + 1:n + 2] == ["snakemake"]
        elif arg.startswith("-m"):
            return arg[2:] == "snakemake"
        elif not arg.startswith("-"):
            return os.path.basename(arg) == "launch.py"
        elif arg.startswith("-c"):
            return False  # python -c runs inline code
    return False


def _deleting_flag(args: list[str]) -> str | None:
    """The Snakemake flag in args that deletes outputs, also when abbreviated."""
    for arg in args:
        key = arg.split("=", 1)[0]
        for flag, shortest in SNAKEMAKE_DELETES:
            if key.startswith(shortest) and flag.startswith(key):
                return flag
    return None


def _command_reason(words: list[str], folder: str, forms: list[tuple[str, list[str]]],
                    scripts: list[str]) -> str | None:
    name, args = os.path.basename(words[0]), words[1:]
    if name in SHELLS or name in ("source", "."):
        has_c, rest = _shell_operands(args)
        if has_c and name in SHELLS:
            return _check(rest[0], folder, forms, scripts)[0] if rest else None
        rest = _expand_words(rest)
        if not rest:
            return None
        name, args = os.path.basename(rest[0]), rest[1:]
        return CLEANUP_MESSAGE.format(name=name) if name in scripts and "--run" in args else None
    args = _expand_words(args)
    if name in scripts and "--run" in args:
        return CLEANUP_MESSAGE.format(name=name)
    flag = _deleting_flag(args) if _runs_snakemake(name, args) else None
    if flag:
        return SNAKEMAKE_MESSAGE.format(flag=flag)
    targets, landings = _targets(name, args, folder)
    for target, contains in targets:
        reason = _target_reason(target, folder, forms, contains)
        if reason:
            return reason
    for source, landing in landings:
        reason = _landing_reason(source, landing, folder, forms)
        if reason:
            return reason
    return None


def _check(command: str, folder: str, forms: list[tuple[str, list[str]]], scripts: list[str],
           stack: list[str] | None = None) -> tuple[str | None, str]:
    """Why command must be blocked (or None), and the working folder after it.

    stack is bash's folder stack for pushd and popd; eval shares it, a new shell starts empty.
    """
    stack = [] if stack is None else stack
    items = _simple_commands(command)
    saved: list[tuple[str, list[str]]] = []  # at each open parenthesis: a cd inside stays there
    for n, item in enumerate(items):
        if item == "(":
            saved.append((folder, list(stack)))
            continue
        if item == ")":
            if saved:
                folder, stack[:] = saved.pop()
            continue
        words, writes, bodies, _ = item
        for target in _expand_words(writes):
            reason = _target_reason(target, folder, forms, contains=False)
            if reason:
                return reason, folder
        if bodies and _feeds_shell(items, n):  # bash <<EOF, or cat <<EOF | bash
            for body in bodies:
                reason = _check(body, folder, forms, scripts)[0]
                if reason:
                    return reason, folder
        words, chdir = _command_words(words)
        if not words:
            continue
        if words[0] in ("cd", "pushd", "popd"):
            folder = _change_folder(words[0], words[1:], folder, stack)
            continue
        if words[0] == "eval":  # eval runs its words in this shell, so its cd carries on
            reason, folder = _check(" ".join(words[1:]), folder, forms, scripts, stack)
        else:
            reason = _command_reason(words, _resolve(chdir, folder) if chdir else folder, forms, scripts)
        if reason:
            return reason, folder
    return None, folder


def check_bash(command: str, cwd: Path, roots: list[Path], cleanup_scripts: list[str]) -> str | None:
    """Why the Bash command must be blocked, or None to allow it."""
    scripts = [os.path.basename(name) for name in cleanup_scripts]
    return _check(command, os.path.abspath(str(cwd)), _root_forms(roots), scripts)[0]


# ------------------------------------------------------------------ the hook

def _allow(problem: str) -> int:
    """Allow the call after a problem with the hook's own input: one line, never a traceback."""
    print(f"guard: {problem}; allowing the call", file=sys.stderr)
    return 0


def _parse_args(argv: list[str]) -> tuple[list[str], bool]:
    cleanup_scripts, reminder = [], False
    args = iter(argv)
    for arg in args:
        if arg == "--config-reminder":
            reminder = True
        elif arg == "--cleanup-script":
            name = next(args, "")
            if name:
                cleanup_scripts.append(os.path.basename(name))
    return cleanup_scripts, reminder


def _remind(tool_input: dict) -> int:
    file_path = tool_input.get("file_path")
    if not isinstance(file_path, str):
        return _allow("the tool input has no file_path")
    if file_path.endswith((".yaml", ".yml")):
        context = REMINDER.format(file=file_path)
        print(json.dumps({"hookSpecificOutput": {"hookEventName": "PostToolUse",
                                                 "additionalContext": context}}))
    return 0


def main(argv: list[str]) -> int:
    cleanup_scripts, reminder = _parse_args(argv)
    try:
        payload = json.loads(sys.stdin.buffer.read())
    except ValueError:
        return _allow("the hook input is not JSON")
    tool_input = payload.get("tool_input") if isinstance(payload, dict) else None
    if not isinstance(tool_input, dict):
        return _allow("the hook input has no tool_input")
    if reminder:
        return _remind(tool_input)
    tool = payload.get("tool_name")
    if tool == "Bash":
        command = tool_input.get("command")
        if not isinstance(command, str):
            return _allow("the Bash call has no command")
        cwd = payload.get("cwd")
        folder = cwd if isinstance(cwd, str) and cwd else os.getcwd()
        reason = check_bash(command, Path(folder), load_roots(), cleanup_scripts)
    elif tool in ("Edit", "Write"):
        file_path = tool_input.get("file_path")
        if not isinstance(file_path, str) or not file_path:
            return _allow("the tool input has no file_path")
        reason = check_path(Path(file_path), load_roots())
    else:
        return _allow(f"the guard does not check {tool!r} calls")
    if reason is None:
        return 0
    print(reason, file=sys.stderr)
    return 2


if __name__ == "__main__":
    try:
        status = main(sys.argv[1:])
    except Exception as exc:  # noqa: BLE001 (a hook must never break the session: allow the call)
        status = _allow(f"internal error {exc!r}")
    sys.exit(status)
