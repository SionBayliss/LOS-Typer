# Tests

    python3 tests/run_tests.py

Needs `perl` and `blastn` on the PATH (see `../environment.yml`); runs offline in about 15 seconds and exits non-zero if any test fails.

| Test | What it checks |
|---|---|
| version | `--version` equals the number in `VERSION` |
| round_trip | each of the 39 profiles, rebuilt from its reference ORFs, is typed as itself with call_status MATCH (90/90) |
| published_loci_90_90, _50_50 | the 29 loci in `tests/data/published_loci` get the class in `expected_calls.tsv`: one reference locus for each of the 21 classes A1, A2, B1, B2, C-S (Gilbert et al. 2002, Parker et al. 2005 and 2008) and four further loci (81-176 for B1, AY422196 for B2 and two more class C loci) and the loci of classes Z, Vole, Water and X |
| mixed_strain_90_90, _50_50 | a synthetic genome with a complete class C locus, B2 cassette genes on other contigs and a diverged second waaF is called 1-C from the bookend-complete cluster, with 7 unplaced genes and POTENTIAL_MIXED_STRAIN |
| determinism | identical output for three contig orders and three repeated runs (this test fails with the pre-0.5.2 `cluster_ORFs`) |
| no_support | a single stray LOS gene gives UNDETERMINED |
| no_novel_flag | a run without `--novel` works |
| crlf_genome, paths_with_spaces, no_execute_bit | Windows line endings in genomes; spaces in every path including the LOStyper folder; scripts without the execute bit |
| table_line_endings | profile table with CRLF, CR-only or a BOM, and the orf_map table with CRLF, give identical results |
| no_files_beside_input, read_only_input, concurrent_same_genome | the input folder is untouched; a read-only input folder and four simultaneous runs on one genome are clean |
| byte_identical_repeat | two runs give byte-identical output files (`run_info.txt` and `timing.tsv` hold wall-clock times and are excluded) |
| inputs_recorded, exit_status | `inputs_used/` and `run_info.txt` are written; non-zero exit status when a helper fails |
| timing_file, run_info_elapsed | `timing.tsv` has one row per genome, numeric seconds, `NA` for steps not run, step times that sum to no more than the total; `run_info.txt` has `finished`, `elapsed_seconds` (at least the sum of the genome times) and `summary_step_seconds` |
| timing_skipped_steps | a re-run that re-uses existing outputs reports `NA` (not 0) for the BLAST, clustering and profiling steps it skipped |
| benchmark_helper | `tools/benchmark_samples.py` runs two genomes in separate processes and records wall time, LOStyper's own time, peak memory and the class call |

Tests that need a POSIX non-root user are skipped on Windows or as root. There are 21 tests; those needing a POSIX non-root user are skipped on Windows or as root.

The published loci contributed to the reference ORFs, so `published_loci` is a consistency check, not an accuracy estimate.
Expected values were recorded from v0.5.2 and are for Sion Bayliss and Craig Parker to confirm.
