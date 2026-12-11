# Profile table conventions

* One row per class profile, named `<group>-<class>` (for example `1-B2`, `4-Gbird2`). Class names must not contain a hyphen (the parser splits on the first `-`).
* The first column header is `ORF#`; the other columns are ORF numbers (allele variants have their own columns, for example 5, 502, 510, 522) and values are 1 (present) or 0.
* **No comment lines** in the table. Notes go in a separate `*_notes.txt`.
* Save a changed table as a new numbered file (`profiles313.tab`); never overwrite the previous one. Use a profiles file and a reference ORF file of the same release.
* Naming: "bird" is used only for bird-associated classes; mosaic classes are named by the parent class of the genes nearest waaC/waaM (first letter) and nearest waaV/waaF (second letter), for example 1-DA, 1-DB, 1-GA.
* Keep a notes file next to each profile table recording why each row was added or changed.

## Profiles in `profiles313.tab`

| Profile | Genes | ORFs (outer core and bookends) |
|---|---|---|
| 1-A1 | 13 | 1 2 3 4 5 6 7 8 9 10 11 12 13 |
| 1-A2 | 13 | 1 2 3 4 7 8 9 10 11 12 13 502 602 |
| 1-B1 | 14 | 1 2 3 4 5 6 7 8 9 10 11 12 13 522 |
| 1-B2 | 14 | 1 2 3 4 7 8 9 10 11 12 13 502 522 602 |
| 1-M | 13 | 1 2 4 7 8 9 10 11 12 13 17 51 303 |
| 1-R | 12 | 1 2 3 4 5 6 7 8 9 12 13 16 |
| 1-GA | 13 | 1 2 7 8 9 10 12 13 16 35 36 69 302 |
| 1-C | 14 | 1 2 3 12 13 14 15 16 403 510 603 703 803 903 |
| 2-E | 19 | 1 2 12 13 21 22 23 24 25 26 27 28 29 30 31 32 33 34 302 |
| 2-H | 18 | 1 2 12 13 21 22 23 24 25 27 29 30 31 32 33 34 39 302 |
| 2-O | 18 | 1 2 12 13 21 22 23 24 25 26 27 29 30 31 32 33 34 302 |
| 2-P | 19 | 1 2 12 13 21 22 23 24 25 27 28 29 30 31 32 33 34 39 302 |
| 2-W | 20 | 1 2 12 13 21 22 23 24 25 27 28 29 30 31 32 33 34 52 53 302 |
| 3-D | 10 | 1 2 12 13 16 17 18 19 20 303 |
| 3-Dbird | 11 | 1 2 12 13 17 18 19 51 67 68 303 |
| 3-F | 9 | 1 2 3 12 13 16 18 19 20 |
| 3-Q | 11 | 1 2 12 13 16 17 18 19 20 46 303 |
| 3-I | 15 | 1 2 12 13 17 18 19 20 40 41 42 43 44 45 303 |
| 3-J | 13 | 1 2 3 12 13 18 19 20 40 42 43 44 45 |
| 3-S | 14 | 1 2 3 12 13 18 19 20 40 41 42 43 44 45 |
| 3-K | 10 | 1 2 12 13 17 18 19 49 50 303 |
| 3-N | 8 | 1 2 12 13 17 18 303 382 |
| 3-T | 7 | 1 2 3 12 13 18 382 |
| 4-G | 9 | 1 2 12 13 35 36 37 38 302 |
| 4-Gbird | 12 | 1 2 12 13 35 60 61 62 63 64 65 66 |
| 4-L | 10 | 1 2 12 13 35 36 37 47 48 302 |
| 4-U | 12 | 1 2 12 13 16 17 36 37 38 48 303 603 |
| 3-Dbird2 | 10 | 1 2 12 13 17 18 19 67 68 303 |
| 4-Gbird2 | 11 | 1 2 12 13 35 36 37 68 71 72 302 |
| 4-Gbird3 | 9 | 1 2 12 13 35 36 69 74 302 |
| 4-Gbird4 | 10 | 1 2 12 13 35 36 71 72 81 302 |
| 3-Fbird | 10 | 1 2 3 12 13 16 18 19 49 75 |
| 1-Cbird | 13 | 1 2 12 13 16 76 77 78 79 80 510 803 903 |
| 1-DA | 14 | 1 2 7 8 9 10 11 12 13 17 18 19 20 303 |
| 1-DB | 15 | 1 2 7 8 9 10 11 12 13 17 18 19 20 303 522 |
| 3-Z | 10 | 1 2 3 12 13 82 83 84 85 86 |
| 3-Vole | 10 | 1 2 3 12 13 87 88 89 90 91 |
| 3-X | 13 | 1 2 3 12 13 92 93 94 95 96 97 98 99 |
| 3-Water | 15 | 1 2 3 12 13 200 201 202 204 205 206 209 210 212 213 |

Status notes: 4-U is provisional (does not match strain 2008-979); there is no class V profile; 4-Gbird3 is provisional (one genome); 1-Cbird absences are unconfirmed.

Added in revision 313 (four classes, 28 new reference ORFs; the 35 earlier profiles and the 87 earlier ORFs are unchanged):

* `3-Z` is class Z of Hameed et al. 2022 (*C. jejuni* CFSAN054107, CP028185). It is also the LOS locus of 13 of 1,000 US chicken genomes (called UNDETERMINED before this revision). ORFs 82-86 are the five genes between orf3 and waaV (annotated C9J79_08700 to C9J79_08720). The name is Hameed's.
* `3-Vole` is class Y of Hameed et al. 2022 (*C. jejuni* 414, ADGM01000014, an isolate from a bank vole, ST-3704; ANI about 91% to *C. jejuni* reference genomes, so probably not *C. jejuni* in the strict sense). ORFs 87-91 are its five cassette genes (C414_000240112 to C414_000240116), 81-93% identical in protein to the class Z genes. The name replaces Hameed's Y: a class name here is meant to point to the source of the lineage, and a small-mammal isolate says little about transmission to humans.
* `3-Water` is class X of Hameed et al. 2022 (*C. jejuni* 1336, CM000854, ST-841, water/wildlife clade; ANI 96.5-97.1% to *C. jejuni* reference genomes). ORFs 200-202, 204-206, 209, 210, 212 and 213 are 10 of its 15 genes between the orf17-like gene and waaV. ORFs 203, 207, 208, 211 and 214 were left out because they also occur outside the LOS locus or in other classes: orf207, orf208, orf211 and orf214 match genes of the capsule region in typical *C. jejuni* (orf208 in 74 of 819 Peruvian class 1-C genomes, orf211 in 14 of the 21 genomes with the 3-X locus), consistent with Hameed et al.'s report that four genes of this locus are more than 99% identical to capsule genes of other *C. jejuni*; orf203 matched one 2-W genome and six *C. coli* genomes. The name replaces Hameed's X; it records the isolation source.
* `3-X` is the locus first found in US cattle genomes (called UNDETERMINED by 0.5.5 and "CcII" in the manuscript draft): *C. jejuni* waaC, waaM and orf3 with an 8-gene cassette that is 98-100% identical in protein to the cassette of *C. coli* class II. It was found in 17 US cattle genomes (7 sequence types, ANI 98.8-99.99%) and in four Peruvian *C. jejuni* genomes (human stool and chicken; ANI 97.2-97.9% to the cattle genome 161311), so it is a locus of several lineages and not of one strain. The letter X is used here for this locus because Hameed's X is a rare locus of an unusual water/wildlife lineage; Hameed's X is renamed 3-Water. In `profiles313.tab` the cassette is ORFs 92-99 (from cattle genome 161311). In the combined *C. jejuni* + *C. coli* tables (0.6.0-dev) 3-X reuses the *C. coli* class II ORF columns (118-125 and 145) and has no ORFs of its own.
* All four are provisional until more genomes are examined; 3-Water and 3-Vole rest on one genome each. The group prefix 3 was chosen because the loci have orf3 and no sialylation genes; it is a convention of this table and not evidence of relatedness to the other group 3 classes.
