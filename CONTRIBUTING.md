# Contributing

LOStyper is a research tool in active development. Bug reports and suggestions are welcome through GitHub issues.

* **Reporting a problem:** please give the LOStyper version (`perl scripts/LOStyper --version`), the operating system, the exact command, and `run_info.txt` from the output folder. If you can share the genome (or the extracted LOS locus) that shows the problem, say so; otherwise describe it.
* **Changing code or reference data:** run `python3 tests/run_tests.py` before and after your change and say what changed in `CHANGELOG.md`. The profile table and the reference ORF FASTA must be changed together (`reference_sequences/README.md`); new reference ORFs also need a line in `scripts/orf_map.tab` if they are alleles of an existing profile column.
* **Class definitions:** a new class needs a profile row, at least one defining genome or published accession, and a note in `docs/PROFILE_TABLE.md`.
* **Line endings:** the repository uses LF (see `.gitattributes`).
