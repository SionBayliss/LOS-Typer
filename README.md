# LOStyper

*In silico* typing of the *Campylobacter jejuni* lipooligosaccharide (LOS) biosynthesis locus from genome assemblies.

## Quick Start

```
% perl scripts/LOStyper \
    -r reference_sequences/reference_orfs_v1.fasta \
    -p reference_sequences/profiles_v1.tab \
    -o results/ \
    genomes/*.fasta

 - LOStyper v0.6.0-core
 - processing CAM000279

 MODULE: BLAST/Filter
 - 22 hits retained from 28 (6 filtered)
 - 22 unique LOS ORFs found on 2 contig(s)

 MODULE: Cluster ORFs
 - Cluster 1: bookend sequences (orfs 1/2/12/13) identified at edges of cluster
 - 2 cluster(s) of LOS ORFs identified

 MODULE: Profile Clusters
 - Assigned to cluster: H

 MODULE: Summarise set
 - summarised 1 samples
 - call status: MATCH=1

 COMPLETE

% cut -f1,9,10 results/LOS_summary.tab

cluster_name    class_call    call_status
CAM000279       2-H           MATCH
```

The locus of this genome is split over two contigs, which is reported in `locus_flags` as `LOCUS_ON_2_CONTIGS` rather than hidden: every profile gene was found (`profile_coverage` 1.000) with all four bookends, so the call stands.

## Installation

### Conda

```
conda env create -f environment.yml
conda activate lostyper
```

### Source

LOStyper is Perl 5 using core modules only — there is nothing to compile or install.

```
git clone https://github.com/<owner>/LOStyper.git
perl LOStyper/scripts/LOStyper --version
```

You need `blastn` (BLAST+ ≥ 2.12) on your `PATH`. Python 3 is needed only to run the tests.

The scripts are called through `perl`, so they do not need the execute bit, and paths may contain spaces.

## Input

One or more genome assemblies in FASTA format (`.fasta`, `.fna`, `.fas`, `.fa`), draft or complete. Each file is one genome; the sample name is the file name without its extension.

## Usage

```
Usage:
  LOStyper -r <reference ORFs> -p <profiles> -o <outdir> genome.fasta ...

Required:
  -r, --reference FILE   reference ORF nucleotide FASTA
  -p, --profiles  FILE   class profile table
  -o, --output    DIR    output directory

Thresholds:
  -i, --perID     N      % identity for a gene to count as present (default 90)
  -l, --perLen    N      % of the reference gene length it must cover (default 90)
      --bookendID N      relaxed threshold for the four bookend genes (default 80)
      --minCoverage F    profile coverage below which a call is UNDETERMINED (default 0.5)
      --lowIdFlag   N    flag loci whose waaC identity is below this (default 90)
      --mixedMinGenes N  genes outside the locus needed for POTENTIAL_MIXED_STRAIN (default 3)

Other:
  -f, --force            re-run every step
  -c, --cluster          re-run clustering and profiling, re-using existing BLAST results
      --novel            flag candidate novel and mosaic classes
      --orfMap FILE      ORF id to profile column map (default: scripts/orf_map.tab)
  -V, --version          print the version
  -h, --help             this help
```

Always pass `reference_orfs_v1.fasta` and `profiles_v1.tab` together — the profile columns are ORF numbers from that reference set.

Run at both `90/90` (the default) and `50/50` and compare. The strict setting is specific; the permissive setting recovers divergent alleles that the strict setting misses. A call that is stable at both is a confident call.

## How it works

Four steps, run per genome by `scripts/LOStyper`:

| Step | Script | What it does |
|------|--------|--------------|
| 1 | `blast_dedup_filter` | BLASTs the reference ORFs against the assembly and filters hits on identity and length, keeping one best hit per gene per locus. The four conserved bookend genes (*waaC*, *waaM*, *waaV*, *waaF*) are filtered at the relaxed `--bookendID`, so a divergent locus is still recognised as complete. |
| 2 | `cluster_ORFs` | Orders surviving hits along each contig and groups them into candidate loci. Determines bookend completeness in either orientation and locates capsule genes. |
| 3 | `match_clusters_to_profiles` | Converts each locus to a presence/absence vector over the profile columns and assigns the nearest class by Jaccard distance. Where exactly one cluster is bookend-complete, the call is made from that cluster alone and genes elsewhere are reported as unplaced. |
| 4 | `LOStyper` | Reviews each call (coverage, bookend identity, flags) and writes the run summary. |

## Output

```
results/
├── LOS_summary.tab          one row per genome — the main result
├── run_info.txt             version, command line, MD5 of every input
├── timing.tsv               wall-clock seconds per genome and per step
├── novel_classes_run.tab    candidate novel classes (with --novel)
├── inputs_used/             the tables as used, line endings normalised
└── <sample>/
    ├── blast_results.txt    raw BLAST output
    ├── filtered_blast.txt   hits that passed the thresholds
    ├── removed_blast_hits.txt  hits that did not, and why
    ├── cluster_info.txt     loci found, with bookend status
    ├── cluster_profiles.txt profile match per locus
    └── aggregate_profile.txt  the genome-level row
```

The columns of `LOS_summary.tab` that matter most:

| Column | Meaning |
|--------|---------|
| `class_call` | the LOS class, or `UNDETERMINED` where the evidence does not support one |
| `call_status` | `MATCH` (every profile gene found, none extra), `MATCH_EXTRA_GENES`, `PARTIAL` (profile genes missing), `UNDETERMINED` |
| `assigned_group`, `assigned_profile` | the nearest profile, shown even when the call is `UNDETERMINED` |
| `profile_coverage` | fraction of the assigned profile's genes that were found |
| `bookend_genes_found`, `waaC_identity` | evidence that a complete locus is present |
| `locus_flags` | missing or extra genes, contig count, `LOW_WAAC_IDENTITY`, `UNPLACED_LOS_GENES`, `POTENTIAL_MIXED_STRAIN`, `NOVEL_CANDIDATE(...)` |
| `locus_basis`, `unplaced_orfs`, `locus_contig` | how the locus was chosen when genes lie in several clusters |

Every column is described in [`docs/OUTPUT_COLUMNS.md`](docs/OUTPUT_COLUMNS.md).

`POTENTIAL_MIXED_STRAIN` and `LOW_WAAC_IDENTITY` are prompts to look, not findings. The first does not mean the culture is mixed; the second is a reason to check the species, not a species call.

Output is byte-identical between repeated runs, so results can be diffed across versions.

## LOS_summary.tab columns

One row per genome. Per-cluster rows are in `<sample>/cluster_profiles.txt`, which has the same leading columns. Columns that do not apply to a genome contain `NA`.

| Column | Meaning |
|---|---|
| cluster_name | Sample name (the FASTA file name without suffix). |
| cluster_orfs | ORFs found, in order along the contig(s); with several clusters the clusters are concatenated. |
| LOS_contig/contig_count | Contig carrying the locus (single cluster) or the number of contigs carrying LOS genes. |
| position_on_contig | Position of the locus on its contig where determined (`NA` or `TBD` otherwise). |
| #LOS_clusters | Number of clusters of LOS genes found. |
| bookend_status | `complete` (waaC-waaM pair and waaV-waaF pair both present, adjacent, in either order), `single_end_complete` (one pair), `incomplete` (single bookend genes only), `absent`. |
| capsular_genes, capsular_location | Capsule-region genes orf42-45: `absent`/`incomplete`/`complete`, and `none`, `within_bookends`, `outside_bookends` or `unknown`. These genes are excluded from classification. |
| assigned_group, assigned_profile | Nearest class profile (for example group 1, profile B2). |
| assignment evidence | How the profile was assigned: `closest profile match`, any definitive ORF override, and warnings such as cgtA/cgtB alleles disagreeing with the subtype. |
| distance_ratio | Smallest Jaccard distance divided by the second smallest; near 1 means the call is ambiguous between two profiles. |
| #ORFs_in_profile, #ORFs_in_sample, #ORFs_present_in_profile_in_sample, #ORFs_present_in_profile_absent_in_sample, #ORFs_in_sample_not_in_profile | Gene counts for the assigned profile versus the sample. |
| present_in_profile_absent_in_sample, ORFs_in_sample_not_in_profile | The corresponding gene lists (`NA` if none). |
| novel_class_flag | Output of the curated rule-based novel-class detector (`detect_novel_class` in `match_clusters_to_profiles`). One rule is currently active (`C-like_orf303`); three earlier rules were retired once their patterns became defined classes, and are kept as comments beside the rule list. |
| 1-A1 ... 3-Water (39 columns; 35 earlier profiles then 3-Z, 3-Vole, 3-X, 3-Water) | Jaccard distance between the sample gene set and each profile (0 = identical, 1 = no genes in common). |
| locus_basis | `cluster`/`single_cluster` (one cluster), `all_clusters` (pooled), `bookended_complete_cluster` (one complete cluster used), `multiple_complete_clusters` (pooled). |
| unplaced_orfs, unplaced_closest_profile, unplaced_contigs, locus_contig | When one complete cluster was used: the outer-core genes found elsewhere, the profile they most resemble (with its Jaccard distance), their contigs and the locus contig. |
| novel_flag | From `--novel`: `NOVEL_CANDIDATE(n)` or `no`. |
| n_outer_genes | Genes other than the four bookends and the capsule genes. |
| profile_coverage | Fraction of the assigned profile's genes present in the sample. |
| bookend_genes_found | How many of orf1, orf2, orf12, orf13 were found (for example `4/4`). |
| waaC_identity, bookend_mean_identity | Best BLAST identity of waaC (orf1) and mean identity of the bookend genes. waaC is about 82% in the *C. coli* genomes examined; a low value is a prompt to check species, not a species call. |
| call_status | `MATCH`, `MATCH_EXTRA_GENES`, `PARTIAL`, `UNDETERMINED` (see README). |
| class_call | The class, or `UNDETERMINED`. |
| locus_flags | Semicolon-separated flags: `NO_OUTER_CORE_GENES`, `LOW_PROFILE_COVERAGE(x)`, `NEAREST_PROFILE=...`, `MISSING_GENES(n:list)`, `EXTRA_GENES(n:list)`, `BOOKENDS_<status>`, `BOOKEND_GENES_NOT_FOUND(list)`, `LOCUS_ON_n_CONTIGS`, `LOW_WAAC_IDENTITY(x;...)`, `UNPLACED_LOS_GENES(n:list|on=contigs)`, `POTENTIAL_MIXED_STRAIN(...)` (inside a flag, items are separated by `|`), `BOOKEND_GENE_ON_MULTIPLE_CONTIGS(list)`, `NOVEL_CANDIDATE(id)`. |
| novel_candidate_id, novel_closest_profile, novel_extra_orfs, novel_missing_orfs, novel_confidence | Link to the candidate profile row written to `novel_classes_run.tab`; confidence is HIGH when the bookends are complete or single_end_complete, otherwise LOW. |

Run-level files: `LOS_summary.tab`, `novel_classes_run.tab` (with `--novel`), `run_info.txt` (version, command line, MD5 of each input; start and finish time, `elapsed_seconds` and `summary_step_seconds` for the whole run), `timing.tsv` (below) and `inputs_used/` (the normalised profile and ORF-map tables that were used).

# Profile table conventions

* One row per class profile, named `<group>-<class>` (for example `1-B2`, `4-Gbird2`). Class names must not contain a hyphen (the parser splits on the first `-`).
* The first column header is `ORF#`; the other columns are ORF numbers (allele variants have their own columns, for example 5, 502, 510, 522) and values are 1 (present) or 0.
* **No comment lines** in the table. Notes go in a separate `*_notes.txt`.
* Save a changed table as a new numbered file (`profiles_v1.tab`); never overwrite the previous one. Use a profiles file and a reference ORF file of the same release.
* Naming: "bird" is used only for bird-associated classes; mosaic classes are named by the parent class of the genes nearest waaC/waaM (first letter) and nearest waaV/waaF (second letter), for example 1-DA, 1-DB, 1-GA.
* Keep a notes file next to each profile table recording why each row was added or changed.

## Example

`example/genomes/` holds three published loci. Run them with:

```
% perl scripts/LOStyper \
      -r reference_sequences/reference_orfs_v1.fasta \
      -p reference_sequences/profiles_v1.tab \
      -o example/results --novel example/genomes/*.fasta
```

The result should match `example/expected_LOS_summary.tab`:

| sample | class_call | call_status | profile_coverage |
|---|---|---|---|
| class_A_AF215659 | 1-A1 | MATCH | 1.000 |
| class_B2_AY422196 | 1-B2 | MATCH | 1.000 |
| class_C_AL111168_locus | 1-C | MATCH | 1.000 |

These are GenBank locus records rather than whole genomes, so they are truncated at the locus edges and carry a `BOOKENDS_incomplete` flag — expected for an excerpted locus, and a useful illustration of a flag that is informative rather than alarming.

## Reference data

`reference_sequences/reference_orfs_v1.fasta` holds 115 reference ORFs and `profiles_v1.tab` holds 39 class profiles (rows named `group-class`, columns are ORF numbers, 1/0 for presence). The two are a matched pair and must be used together. Every run records their MD5 in `run_info.txt`, so any result can be traced to the reference data behind it.

* [`docs/PROFILE_TABLE.md`](docs/PROFILE_TABLE.md) — conventions and the list of profiles
* [`docs/PROFILE_CHANGES_301_to_312.md`](docs/PROFILE_CHANGES_301_to_312.md), [`docs/PROFILE_CHANGES_312_to_313.md`](docs/PROFILE_CHANGES_312_to_313.md) — what changed and why

To add a class, add a row to the profile table and its ORFs to the reference FASTA. The program never edits the profile table itself; with `--novel` it writes candidate rows to `novel_classes_run.tab` for you to curate.

## Tests

```
% python3 tests/run_tests.py

PASS  round_trip            39/39 profiles typed as themselves with MATCH
PASS  published_loci_90_90  29/29 as expected
PASS  published_loci_50_50  29/29 as expected
...
21/21 tests passed
```

Offline, Python standard library only. Every profile is rebuilt from its reference ORFs and must be typed as itself; 29 published loci must be called as designated at both thresholds; and the suite covers determinism, mixed strains, line endings, paths with spaces and concurrent runs. See [`tests/README.md`](tests/README.md).

## Caveats

* `--gap` currently has no effect, so a locus is built from every LOS-type gene on a contig. Genes far from the locus can be reported as extra. See [`docs/KNOWN_ISSUES.md`](docs/KNOWN_ISSUES.md).
* A genome in which no LOS gene passes the filter gets no row in `LOS_summary.tab`.
* Several profiles need review (4-L, 1-M, 3-Q, 1-R, 4-G); at 90/90 divergent alleles of *orf16* are missed.
* A class call describes the genomic potential of the locus. LOStyper does not determine species and does not predict Guillain-Barré syndrome.

## Etymology

**LOS** — lipooligosaccharide, the outer-membrane glycolipid whose biosynthesis locus this types. The sialylated outer-core structures made by some LOS classes mimic human gangliosides, which is why the class of a *C. jejuni* isolate is of interest.

## Issues

Please report problems to the [issue tracker](https://github.com/<owner>/LOStyper/issues), including the `run_info.txt` from the run.

