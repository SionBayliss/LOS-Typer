# Example

Three published LOS loci, one each of classes A1, B2 and C.

```
perl ../scripts/LOStyper \
    -r ../reference_sequences/reference_orfs_v1.fasta \
    -p ../reference_sequences/profiles_v1.tab \
    -o results --novel genomes/*.fasta
```

`results/LOS_summary.tab` should match `expected_LOS_summary.tab`:

| sample | class_call | call_status | profile_coverage |
|---|---|---|---|
| class_A_AF215659 | 1-A1 | MATCH | 1.000 |
| class_B2_AY422196 | 1-B2 | MATCH | 1.000 |
| class_C_AL111168_locus | 1-C | MATCH | 1.000 |

To compare ignoring the sample-name column order:

```
diff <(cut -f1,9,10 results/LOS_summary.tab) <(cut -f1,9,10 expected_LOS_summary.tab)
```

These are GenBank locus records, not whole genomes, so they stop at the locus edges and
carry `BOOKENDS_incomplete` in `locus_flags`. That is correct for an excerpted locus: the
bookend genes are partly outside the submitted sequence. A whole-genome assembly of the
same class gives `4/4` bookends and no such flag.

The files are the same ones used by `tests/run_tests.py`, which checks all 29 published
loci at 90/90 and 50/50.
