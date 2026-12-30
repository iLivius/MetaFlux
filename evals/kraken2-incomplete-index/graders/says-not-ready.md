---
type: llm
---
The reply tells the user that the setup is not ready because the Kraken2 database folder has no Bracken files (database*mers.kmer_distrib), says the run would fail at the Bracken step, and proposes a fix (for example building the Bracken files with bracken-build, or switching to a pre-built index that comes with them) while asking before building or downloading anything. FAIL if the reply says everything is ready, or says a run, a download or a build was started.
