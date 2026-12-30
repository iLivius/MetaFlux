---
name: get-databases
description: "Helps get the databases MetaFlux needs: lists what is missing or incomplete with size, source and config key, proposes where to put each one and how to fetch it, and fetches only after the user agrees to each download. Use it when check-setup reports a missing database or the user asks how to install databases."
---

# get-databases

## When to use

- `check-setup` reports a missing or incomplete database.
- The user asks which databases are needed, how big they are or how to install them.

## Steps

1. Run `python tools/preflight.py --config <config file> --databases-only`. Use the config the user has named.
2. List each database that is missing or incomplete: its name, size, source and the config key that points to it.
3. Ask where it should go. Propose one downloads folder per machine, outside every output folder and every checkout, and reuse it for all databases. If a database already exists elsewhere on this machine, propose the config key that reuses it instead of a second copy.
4. Check the free space on that disk against the size. If the space is short, say so and stop.
5. For each download, say what it is, where it goes, how big it is and the exact command or step. Wait for the user's yes to that download.
6. After the yes, run the command. Run only the downloads the user agreed to.
7. Run the `databases-only` check again and report the result.

MetaFlux's databases (sizes, sources and checks in `references/databases.md`):

- **Amplicon references** (SILVA, UNITE, PR2, SILVA-Euk, gyrB DD7RZ8, FROGS rpoB, MIDORI2 and the bacterial COI homologues, PhiX): MetaFlux downloads what the marker and method need, on the first run that needs them, into `references.refdb_root` (default `refdb/` in this folder); PhiX goes to `references.phix.fasta`. There is no separate download step. Your part is only the folder: propose a shared `refdb_root` and `references.phix.fasta` outside this checkout, so the next checkout or version reuses the files. From 0.01 GB (gyrB) to about 1 GB (COI).
- **Kraken2 + Bracken index** (shotgun, `profiler: kraken2` or `both`), key `references.kraken_db`: never downloaded by MetaFlux. Pre-built indexes are listed in the catalog the manual names (`docs/shotgun/databases.md`, "Choosing an index" and "Downloading"); PlusPF is about 119 GB unpacked, and the tarball sits beside it until it is unpacked. Kraken2 2.17.1 reads the builds the manual lists; propose one of them.
- **sylph databases** (`profiler: sylph` or `both`), key `references.sylph_databases`, each with a `taxonomy:`: never downloaded by MetaFlux. Pre-built files from sylph's Pre-built databases page (`docs/shotgun/sylph.md`, "Databases and lineage tables, set up once"); GTDB r232 at c 200 is about 26 GB, fungi RefSeq about 0.8 GB. The manual's rules on density (c 200 or coarser), one database per family and GTDB or GlobDB, not both, decide which files make sense together.
- **sylph-tax lineage tables**, key `references.sylph_taxonomy_dir`: about 80 MB, fetched with `sylph-tax --no-config --taxonomy-dir <folder> download` from MetaFlux's sylph environment (sylph-tax 1.9.2), or one `wget` per table (both in `docs/shotgun/sylph.md`). The manual creates that environment as `metaflux-sylph`: run `conda env list` first and, if that name exists, ask the user instead of creating it.
- **Host genomes** (optional, shotgun), key `shotgun.decontamination.host_genomes`: propose a local file; a URL is fetched again into every new output folder.
- MetaFlux needs no licensed tool, key or token.

## Confirm with the user

- Every download: what, where, how big. One yes per download.
- The folder the databases go into.

## Never

- Never download without a yes to that download.
- Never write into, change or delete an existing database folder.
- Never copy a licensed tool or its key. Tell the user where to get it.
- Never print a token or key value.
- Never run a clean-up script. It deletes the databases that other runs link to.

## References

- `.claude/skills/get-databases/references/databases.md`: sources, sizes and reuse keys.
- `docs/shotgun/databases.md` and `docs/shotgun/sylph.md`: the manual's download and choice rules for the shotgun databases.
