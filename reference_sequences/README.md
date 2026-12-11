# Reference sequences

Always use these two files together.

Current pair (reference-set revision 313, 2026-11-23):

| File | Content | MD5 |
|---|---|---|
| `reference_orfs_v1.fasta` | 115 reference ORFs (nucleotide, whole codons, ending in a stop): the 87 earlier ORFs unchanged plus 28 for classes Z, Vole, X and Water | c0cdd872abbc30ba1cc194a77b6249b4 |
| `profiles_v1.tab` | 39 class profiles x 115 ORF columns, 1 = gene in the profile (tab separated, no comment lines allowed): the 35 earlier rows unchanged plus 3-Z, 3-Vole, 3-X and 3-Water | ecdd7f11a337bdb7742abd63f9a01c07 |

The two files are a matched pair and must always be used together: the profile columns are ORF
numbers from this reference FASTA.

Every run records the MD5 of the pair it used in `inputs_used/` and `run_info.txt`, so a result
can always be traced back to the exact reference data behind it.

This release is the reference set previously developed as revision 313. How it was arrived at is
in `docs/PROFILE_CHANGES_301_to_312.md` and `docs/PROFILE_CHANGES_312_to_313.md`; the reasons for
each of the four most recent rows are in `profiles_v1_notes.txt`.

## FASTA headers

`>orfN:class:groups:annotation`, for example `>orf5:A1:ab1:cgtA_CDS_..._allele_A1B1`. `N` is the LOS ORF number (waaC = orf1, waaM = orf2, waaV = orf12, waaF = orf13); `class` is the class the sequence was taken from; `groups` lists the classes that carry it. Alleles of one gene that are scored in separate profile columns (orf3/303/302, orf4/403, orf5/502/522/510, orf6/602/603, orf7/703, orf8/803, orf9/903, orf38/382) have their own numbers.

## Profile table

Rows are named `group-class` (for example `1-A1`, `3-N`, `3-Dbird`); columns are ORF numbers. The leading integer of a reference ORF id is its profile column unless `scripts/orf_map.tab` says otherwise: orf70 is scored in column 16 and orf73 in column 68 (they are alleles of orf16 and orf68), which is why profile columns 70 and 73 are empty. Conventions and the list of profiles are in `docs/PROFILE_TABLE.md`; changes since `profiles301.tab` are in `docs/PROFILE_CHANGES_301_to_312.md` and `docs/PROFILE_CHANGES_312_to_313.md`.

## Provenance

Class sequences were taken from the published LOS loci cited in `tests/data/published_loci/expected_calls.tsv` and `docs/PROFILE_TABLE.md`; ORFs numbered 60 to 81 and 82 to 99 and 200 to 213 come from additional genomes characterised for this work (82-86 from CFSAN054107, 87-91 from strain 414, 92-99 from a US cattle genome, 200-213 from strain 1336; accessions are in `profiles_v1_notes.txt`). The provenance of some reference ORFs is not yet documented per sequence (to be completed before release). The class C reference ORFs are a composite of three class C loci and the subtype reference ORFs overlap with the published A2 and B2 loci, so the published loci test consistency, not accuracy.
