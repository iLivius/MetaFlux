#!/usr/bin/env python3
"""Reference-DB prep (workflow/scripts/refdb/): write a converted reference in a
hidden folder, then move it into place in one step.

This file is not a Snakemake script: the five conversion scripts of this folder
import it (silva_prepare_trainset.py, silva_to_sintax.py, frogs_rpob_to_dada2.py,
pr2_utax_domain_first.py and midori2_to_metaflux_sintax.py), so that all of them
write their output the same way. Snakemake puts the folder of the script it runs on
Python's module search path, which is how `from write_then_move import
written_in_hidden_folder` finds this file; run_script() in tests/helpers.py does the
same for the test suite. It uses only Python's standard library, so it adds nothing
to the conda environment of those rules (python_utils.yaml).

WHY
The reference folder (references.refdb_root) can be shared by several MetaFlux
folders: other checkouts of the same version, other versions, another user's copy.
Each of them decides on its own when a converted reference must be rebuilt.
Snakemake compares a script by its file date, so a new checkout rebuilds each
converted reference it uses once, even when the script has not changed (see the
header of 10_refdb.smk). A run started from another folder can be reading that
reference at the same moment. Written in place, the file would grow from nothing to
its full size over the minutes the conversion takes, and a classifier that opened it
during that time would take part of the reference for all of it. Both classifiers
MetaFlux runs do so without an error: given the SILVA 144 files cut half-way (the
first half of the gzip bytes), dada2's assignTaxonomy (1.34.0) read 321,529 of the
659,032 records of the training set and VSEARCH's --sintax (2.32.0) 320,686 of the
659,032 of the SINTAX file, and both went on to classify, VSEARCH with exit code 0
and dada2 with a single warning, about reference sequences too short (the last one,
cut off).
The taxonomy of that run would come from half a reference, and nothing in its output
would show it. (Python's gzip module, which check_reference_ranks.py uses, does stop
on such a file, but it reads the file at its own moment, not the classifier's.)

WHAT IT DOES
A conversion script names written_in_hidden_folder() first in the with-statement that
opens its output file (see the function's docstring). The function then:
  1. deletes the hidden folders that earlier conversions of the same file left
     behind (see LEFT-BEHIND FOLDERS below);
  2. makes a hidden folder next to the output file, on the same disk,
         .<file name>.<host name>.<process number>.tmp/
     and hands the conversion a path in it, with the output's own file name;
  3. once the with-block has ended normally (the output file is then closed, so it
     is complete), moves the file to its final place with os.replace. Within one
     disk this is a single step: a reader finds the previous file, or no file, or
     the new file complete, never part of one;
  4. deletes the hidden folder, in every case. After a failure (a shape check that
     stops the script, a broken input, Ctrl-C) the incomplete file goes with it, and
     the file at the final place is left as it was.

Three choices behind step 2:
  - next to the output, on the same disk: os.replace moves a file in a single step
    only within one disk (one file system); between two it would have to copy;
  - a folder, not a temporary file name: Python's gzip module writes the name of
    the file into the gzip header, so the file is written under its final name,
    inside the folder, and its header stays as it was before this module existed
    (no host name or process number in it);
  - the host name and the process number in the folder name: two conversions of the
    same file at the same moment (from two MetaFlux folders, possibly on two machines
    that share the disk) each write in their own folder. The one that finishes last
    puts its file in place; both files are complete, and identical when both folders
    run the same script on the same input.

LEFT-BEHIND FOLDERS
A process that is killed outright never reaches step 4, and its folder stays behind:
kill -9, the out-of-memory killer, and also a plain `kill` or a scheduler's time
limit (both send the signal SIGTERM) and a closed terminal (SIGHUP), all of which end
a Python script without letting it clean up. (Ctrl-C does let it clean up.) MetaFlux
never reads such a folder, and the next conversion of the same file deletes it in
step 1:
  - a folder made on this machine is deleted when no process with its number is
    running (the system is asked);
  - a folder made on another machine that shares the disk cannot be checked from
    here: it is deleted once nothing in it has changed for a day. A running
    conversion writes to its file every few seconds, so a folder in use is never
    that old.
A folder that cannot be deleted (another user's, without write permission) is left
where it is, with a message; it does no harm.

WHAT IT DOES NOT COVER
Snakemake deletes the output files of a job before the job starts. While a converted
reference is rebuilt it is therefore missing, and a run from another folder that
needs it at that moment stops with a missing-file error. That failure is loud, and a
rerun of that folder goes through once the rebuild is done. Snakemake's update() flag
would keep the old file in place during the job, but when the job fails Snakemake
copies its backup back over the file in place (Snakemake 9.23.1, shutil.copy), and a
run reading the file during that copy could read it short without noticing (see
WHY): a silent risk in exchange for a loud one, so the flag is not used.
"""
import os
import shutil
import socket
import sys
import time
from contextlib import contextmanager
from pathlib import Path

# How long a hidden folder made on another machine must have been left untouched
# before it counts as left behind (see LEFT-BEHIND FOLDERS above): one day, far
# longer than any conversion takes and than any gap between the clocks of two
# machines that share a disk.
OTHER_MACHINE_IDLE_SECONDS = 24 * 60 * 60


def process_is_running(process_number):
    """Tell whether a process with this number is running on this machine.

    Parameters
    ----------
    process_number : int
        The number taken from the name of a hidden folder (os.getpid() of the
        conversion that made it).

    Returns
    -------
    bool
        True if such a process exists. os.kill with signal 0 sends nothing: it only
        asks the system whether the process exists. A PermissionError means that it
        exists but belongs to another user, so it counts as running. A number that a
        new, unrelated process has taken over since also counts as running: the
        folder is then kept, which is the safe mistake to make. A number too large
        for any process (OverflowError) cannot be running.
    """
    try:
        os.kill(process_number, 0)
    except (ProcessLookupError, OverflowError):
        return False
    except PermissionError:
        return True
    return True


def newest_change(folder):
    """The latest modification time of a folder and of the files in it.

    Parameters
    ----------
    folder : pathlib.Path
        A hidden folder of this module.

    Returns
    -------
    float
        Seconds since 1970, the unit of time.time().
    """
    times = [folder.stat().st_mtime]
    for item in folder.iterdir():
        times.append(item.stat().st_mtime)
    return max(times)


def remove_left_behind_folders(final_path):
    """Delete the hidden folders that earlier conversions left next to final_path.

    The rules are in LEFT-BEHIND FOLDERS (module docstring). Only names of the form
    .<file name>.<host name>.<process number>.tmp, for this file name, are looked
    at; anything else in the folder is left alone. Every deletion, and every folder
    that could not be deleted, is reported in one line on stderr, which Snakemake
    shows with the job's output.

    Parameters
    ----------
    final_path : pathlib.Path
        The output file a conversion is about to write.
    """
    this_host = socket.gethostname()
    prefix = f".{final_path.name}."
    for folder in sorted(final_path.parent.iterdir()):
        if not (folder.name.startswith(prefix) and folder.name.endswith(".tmp")
                and folder.is_dir()):
            continue
        # ".<file name>.<host name>.<number>.tmp" -> "<host name>.<number>". A host
        # name may contain dots (node1.cluster.org) and a process number cannot, so
        # the number is whatever follows the last dot.
        host_and_number = folder.name[len(prefix):-len(".tmp")]
        host, _, number_text = host_and_number.rpartition(".")
        # Plain digits 0-9 only, the form os.getpid() gives; anything else is not a
        # folder of this module and is left alone.
        if not (number_text.isascii() and number_text.isdigit()):
            continue
        process_number = int(number_text)
        try:
            if host == this_host:
                # This process's own number cannot belong to a running conversion:
                # this process has not made its folder yet, so such a folder was left
                # by an earlier process that had the same number.
                if process_number == os.getpid():
                    left_behind = True
                else:
                    left_behind = not process_is_running(process_number)
            else:
                idle_seconds = time.time() - newest_change(folder)
                left_behind = idle_seconds > OTHER_MACHINE_IDLE_SECONDS
            if left_behind:
                shutil.rmtree(folder)
                print(f"[write_then_move] deleted {folder}, left behind by an earlier "
                      f"conversion that was stopped before it could delete it",
                      file=sys.stderr)
        except FileNotFoundError:
            # The folder disappeared while it was being looked at: the conversion that
            # made it has just finished and deleted it itself.
            continue
        except OSError as error:
            print(f"[write_then_move] could not delete {folder} ({error}); it does no "
                  f"harm, MetaFlux never reads it", file=sys.stderr)


@contextmanager
def written_in_hidden_folder(final_path):
    """Hand a conversion a path in a hidden folder; move the file to final_path
    once the with-block has ended normally.

    Steps 1 to 4 of WHAT IT DOES (module docstring). Name it FIRST in the
    with-statement that opens the output file. Python closes the items of a
    with-statement in the reverse order, so this one ends last, after the output file
    has been closed and is therefore complete:

        with (written_in_hidden_folder(out_path) as hidden_out,
              gzip.open(in_path, "rt") as fi,
              gzip.open(hidden_out, "wt") as fo):
            ...  # the conversion, writing to fo

    Inside the with-block nothing exists at final_path yet (Snakemake has deleted the
    previous file before the job started; outside Snakemake a previous file stays
    there untouched until the new one replaces it).

    Parameters
    ----------
    final_path : str or pathlib.Path
        The rule's output file: where the finished reference must end up.

    Yields
    ------
    pathlib.Path
        The path to write to: final_path's file name, inside the hidden folder.
    """
    final_path = Path(final_path)
    final_path.parent.mkdir(parents=True, exist_ok=True)
    remove_left_behind_folders(final_path)

    hidden_folder = final_path.parent / (
        f".{final_path.name}.{socket.gethostname()}.{os.getpid()}.tmp")
    # Without exist_ok: a folder of this name was deleted just above if it was left
    # behind, so finding one here would mean that another process with the same host
    # name and number is writing in it (two containers given the same host name);
    # stopping with an error is then better than writing into its folder.
    hidden_folder.mkdir()
    hidden_file = hidden_folder / final_path.name
    try:
        # The body of the with-block in the conversion script runs here.
        yield hidden_file
        # Reached only when the with-block ended normally, with the output file
        # closed: the finished file takes its final name in a single step.
        os.replace(hidden_file, final_path)
    finally:
        # Reached in every case, also when the with-block stopped on an error,
        # sys.exit or Ctrl-C (the error then goes on to the caller as before). After
        # os.replace the folder is empty; after a failure it holds the incomplete
        # file, which goes with it. ignore_errors: a folder that cannot be deleted does
        # no harm and the next conversion deletes it, and a problem here must not
        # hide the error that stopped the conversion.
        shutil.rmtree(hidden_folder, ignore_errors=True)
