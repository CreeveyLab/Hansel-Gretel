# Hansel-Gretel

**Read demixing by haplotype reconstruction from short- or long-read sequencing data — no reference genome or VCF required.**

Hansel-Gretel de-mmixes reads and recovers strain-level haplotypes from environemtal sequencing data by reading a BAM
file directly. Variant sites are detected from pileup diversity alone, so neither a
pre-called VCF nor a reference FASTA is needed. All alleles at variable positions —
including the dominant (reference-like) allele — are treated equally, so the
most-abundant haplotype is captured alongside minority variants.

The package combines two previously separate tools with some new enhancements:

- **[Hansel](https://github.com/samstudio8/hansel)** — a probabilistically-weighted, graph-inspired data structure that counts
  pairwise co-occurrences of alleles across reads.
- **[Gretel](https://github.com/SamStudio8/gretel)** — an algorithm that traverses the Hansel graph to reconstruct the most
  likely haplotypes using an L'th-order Markov look-back.

---

## Contents

- [Citation](#citation)
- [Installation](#installation)
- [Typical workflow](#typical-workflow)
- [Pipeline workflow with crumbs](#pipeline-workflow-with-crumbs)
- [Command-line reference](#command-line-reference)
  - [hansel-build](#hansel-build)
  - [hansel-haplotype](#hansel-haplotype)
  - [hansel-crumbs](#hansel-crumbs)
- [GTF / GFF3 annotation-driven analysis](#gtf--gff3-annotation-driven-analysis)
  - [Feature filtering](#feature-filtering)
- [Strand-aware output](#strand-aware-output)
- [Haplotype support scores and filtering](#haplotype-support-scores-and-filtering)
- [Partial haplotypes and truncation](#partial-haplotypes-and-truncation)
- [Controlling sensitivity](#controlling-sensitivity)
- [Python API](#python-api)
- [How it works](#how-it-works)
- [Troubleshooting](#troubleshooting)
- [Development](#development)
- [License](#license)

---

## Citation

If you use this software please cite:

```
@article{10.1093/bioinformatics/btaa977,
    author  = {Nicholls, Samuel M and Aubrey, Wayne and De Grave, Kurt and
               Schietgat, Leander and Creevey, Christopher J and Clare, Amanda},
    title   = "{On the complexity of haplotyping a microbial community}",
    journal = {Bioinformatics},
    volume  = {37},
    number  = {10},
    pages   = {1360--1366},
    year    = {2021},
    doi     = {10.1093/bioinformatics/btaa977},
}
```

---

## Installation

**Requirements:** Python ≥ 3.8, numpy, pysam

```bash
pip install .
```

Editable (development) install:

```bash
pip install -e .
```

This installs three command-line entry points: `hansel-build`, `hansel-haplotype`, and `hansel-crumbs`.

---

## Typical workflow

The standard use case for microbial metagenomics:

```
raw reads → assembly → read mapping → annotation → haplotype recovery
```

### 1. Assemble and annotate

```bash
# Assemble with metaSPAdes, MEGAHIT, or similar
metaspades.py -1 reads_R1.fq.gz -2 reads_R2.fq.gz -o assembly/

# Annotate with Prokka (produces a .gff file in GFF3 format)
prokka --outdir prokka/ --prefix sample assembly/contigs.fasta
```

### 2. Map reads back to the assembly

```bash
bwa index assembly/contigs.fasta
bwa mem assembly/contigs.fasta reads_R1.fq.gz reads_R2.fq.gz \
  | samtools sort -o sample.bam
samtools index sample.bam
```

### 3. Inspect variant sites (optional but recommended)

```bash
# Whole-assembly summary
hansel-build sample.bam

# Per-gene table using the Prokka annotation
hansel-build sample.bam --gtf prokka/sample.gff
```

### 4. Recover haplotypes

```bash
# Recover haplotypes for every CDS — one FASTA file per gene in results/
hansel-haplotype sample.bam --gtf prokka/sample.gff --outdir results/ 2> run.log

# Filter low-confidence haplotypes using a p-value threshold
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --outdir results/ --permutations 1000 --max-p 0.05 2> run.log

# Inspect the summary table (also written to results/summary.tsv)
grep '\[summary\]' run.log
```

---

---

## Pipeline workflow with crumbs

For genome-wide analysis across all annotated features (the typical metagenomics use
case), building the Hansel graph repeatedly from the BAM for every CDS feature creates
significant I/O overhead. The **crumbs workflow** separates this into two steps:

1. **Build once** — scan the BAM a single time and write a compact, indexed observation
   store (the crumbs file).
2. **Query freely** — reconstruct haplotypes for any region or annotation without
   re-reading the BAM.

This is especially beneficial when the BAM lives on network or HPC scratch storage,
when you want to re-run haplotype recovery with different parameters (e.g. `--window`,
`--n-haplotypes`, `--max-p`), or when processing hundreds of CDS features in one run.

```bash
# Step 1 — build the crumbs file once (runs as part of your pipeline)
hansel-crumbs sample.bam sample.crumbs

# Step 2 — reconstruct haplotypes from the crumbs file (BAM not needed)
hansel-haplotype --crumbs sample.crumbs --gtf prokka/sample.gff --outdir results/

# Re-run with different parameters at no extra I/O cost
hansel-haplotype --crumbs sample.crumbs --gtf prokka/sample.gff \
    --outdir results_filtered/ --window 50 --permutations 1000 --max-p 0.05

# Query a single region interactively
hansel-haplotype --crumbs sample.crumbs --region contig_1:1000-5000
```

The crumbs file is a compact SQLite database. For typical datasets it is
substantially smaller than the BAM and compresses well. See
[NOTES_CRUMBS.md](NOTES_CRUMBS.md) for a full description of the file format,
size estimates, and design trade-offs.

---

## Command-line reference

### `hansel-build`

Scans a BAM, discovers variant sites from pileup diversity, and prints a summary.
Use this to assess data quality and tune filtering parameters before running haplotype recovery.

```
hansel-build <bam> [options]

Positional:
  bam               Sorted, indexed BAM file (.bai index must exist alongside)

Region selection (mutually exclusive):
  --region REGION   Restrict to a samtools-style region, e.g. contig_1:1000-5000
  --gtf FILE        GTF or GFF3 annotation; prints a per-feature table

GTF options:
  --feature STR     Feature type to extract from GTF/GFF3 (default: CDS)

Variant filtering:
  --min-depth INT   Minimum read depth to call a variant site (default: 5)
  --min-af FLOAT    Minimum per-allele frequency 0–1 (default: 0.01)
  --min-mapq INT    Minimum read mapping quality (default: 20)
  --min-baseq INT   Minimum base quality at the pileup column (default: 20)
  --window INT      Maximum site-index gap between paired sites (default: unlimited)

Output:
  --save PREFIX     Save the Hansel matrix to disk with this filename prefix

Feature filtering (requires --gtf; all filters are AND-ed):
  --id-list FILE              Plain-text file of feature identifiers, one per line
  --attr-filter EXPR          GFF attribute expression (repeatable); see below
  --annotation-table FILE     External TSV/CSV annotation table
  --annotation-id-col COL     Column in the table containing feature identifiers
  --annotation-filter EXPR    Expression applied to annotation table columns
  --annotation-sep CHAR       Table delimiter (default: tab)
```

**Whole-file output:**

```
[hansel-build] Loading BAM: sample.bam  region: whole file
[hansel-build] Variant sites : 42
[hansel-build] Reads used    : 1284
[hansel-build] Observations  : 8931

[hansel-build] First 10 variant sites:
     1  contig_1:1024       [A:210, C:74]
     2  contig_1:1187       [G:190, T:94]
     ...
```

**GTF mode output (`--gtf prokka/sample.gff`):**

```
[hansel-build] 3 CDS feature(s) found

label                      region                           sites   reads  observations
---------------------------------------------------------------------------------------
narG                       contig_1:100-900                    18    1284          8931
fdhA                       contig_1:1200-2000                   0       —             —
mcrA                       contig_2:50-500                     31     847          5102
```

---

### `hansel-haplotype`

Builds the Hansel graph and applies the Gretel greedy traversal algorithm repeatedly.
After each haplotype is recovered the evidence for that path is down-weighted ("peeled")
so successive traversals favour different sequences. Results are written to stdout as FASTA.

```
hansel-haplotype <bam> [options]
hansel-haplotype --crumbs <crumbs_file> [options]

Positional:
  bam               Sorted, indexed BAM file (.bai index must exist alongside).
                    Omit when using --crumbs.

Input (mutually exclusive with bam):
  --crumbs FILE     Pre-built crumbs observation store produced by hansel-crumbs.
                    When supplied, the BAM is not required. Requires --region or --gtf.

Region selection (mutually exclusive):
  --region REGION   Restrict to a samtools-style region, e.g. contig_1:1000-5000
  --gtf FILE        GTF or GFF3 annotation; reconstructs each feature independently

GTF options:
  --feature STR     Feature type to extract from GTF/GFF3 (default: CDS)
  --min-sites INT   Skip regions with fewer than N variant sites (default: 2)

Variant filtering:
  --min-depth INT   Minimum read depth to call a variant site (default: 5)
  --min-af FLOAT    Minimum per-allele frequency 0–1 (default: 0.01)
  --min-mapq INT    Minimum read mapping quality (default: 20)
  --min-baseq INT   Minimum base quality at the pileup column (default: 20)
  --window INT      Maximum site-index gap between paired sites (default: unlimited)

Reconstruction:
  --n-haplotypes INT        Maximum haplotypes to recover per region (default: 10).
                            Upper bound only — the algorithm stops earlier when the
                            graph is exhausted or --max-p rejects a path.

Support scoring and filtering:
  --permutations INT        Permutations for p-value estimation (default: 0 = analytical only)
  --max-p FLOAT             Discard haplotypes with p-value above this; stop recovering
                            further haplotypes for that region (default: no filter)
  --min-completeness FLOAT  Discard truncated haplotypes below this fraction of total
                            variant sites (0–1, default: no filter)

Output:
  --outdir DIR              Write FASTA files to this directory instead of stdout.
                            GTF mode: one file per feature, named:
                              {unique_id}__{contig}_{start}-{end}.fasta
                            or if a gene name is also available:
                              {unique_id}__{gene_name}__{contig}_{start}-{end}.fasta
                            unique_id is taken from the GFF3 ID / GTF gene_id
                            attribute; gene_name from Name/gene (GFF3) or
                            gene_name (GTF).  A summary.tsv is also written.
                            Single-region mode: one {region}.fasta file.
                            Directory is created if it does not exist.

Feature filtering (requires --gtf; all filters are AND-ed):
  --id-list FILE              Plain-text file of feature identifiers, one per line
  --attr-filter EXPR          GFF attribute expression (repeatable); see below
  --annotation-table FILE     External TSV/CSV annotation table
  --annotation-id-col COL     Column in the table containing feature identifiers
  --annotation-filter EXPR    Expression applied to annotation table columns
  --annotation-sep CHAR       Table delimiter (default: tab)
```

**Single-region output (stdout):**

```
>haplotype_1  region=contig_1:1000-5000  strand=+  sites=42/42  log10p=-18.432  log10p_original=-18.432  z=3.21  p_analytical=0.0007
ACGTACGT...
>haplotype_2  region=contig_1:1000-5000  strand=+  sites=42/42  log10p=-21.107  log10p_original=-19.884  z=1.84  p_analytical=0.0329
CGTAGCTA...
```

**GTF mode output (stdout):**

```
# region=contig_1:100-900 label=narG sites=18

>narG|haplotype_1  region=contig_1:100-900  strand=+  sites=18/18  log10p=-9.421  log10p_original=-9.421  z=2.95  p_analytical=0.0016
ACGTACGT...
>narG|haplotype_2  region=contig_1:100-900  strand=+  sites=18/18  log10p=-11.304  log10p_original=-10.177  z=1.52  p_analytical=0.0643
CGTAGCTA...

# region=contig_2:50-500 label=mcrA sites=31

>mcrA|haplotype_1  region=contig_2:50-500  strand=+  sites=31/31  log10p=-15.002  log10p_original=-15.002  z=3.10  p_analytical=0.0010
TGCATGCA...
```

When using `--permutations`:

```
>narG|haplotype_1  region=contig_1:100-900  strand=+  sites=18/18  log10p=-9.421  log10p_original=-9.421  z=2.95  p_analytical=0.0016  p_permutation=0.0020
```

Truncated paths are marked with `TRUNCATED` and `sites=M/N` where M < N:

```
>narG|haplotype_2  region=contig_1:100-900  strand=+  sites=12/18  log10p=-6.832  log10p_original=-7.104  z=1.12  p_analytical=0.1314  TRUNCATED
```

A per-region summary table is written to **stderr** at the end of a GTF run:

```
[summary] label                      region                        sites  haplotypes  best_log10p
[summary] -----------------------------------------------------------------------------------------
[summary] narG                       contig_1:100-900                 18           2       -9.421
[summary] fdhA                       contig_1:1200-2000                0           —            —
[summary] mcrA                       contig_2:50-500                  31           2      -15.002
```

**Header fields explained:**

| Field | Description |
|---|---|
| `strand` | `+` or `-` — the annotated strand of the feature (see [Strand-aware output](#strand-aware-output)) |
| `sites=M/N` | M sites traversed out of N total variant sites in the region |
| `log10p` | Joint log₁₀ probability under the current (reweighted) graph |
| `log10p_original` | Joint log₁₀ probability under the original (unweighted) graph |
| `z` | Z-score relative to the null distribution (higher = more supported) |
| `p_analytical` | One-tailed p-value from the analytical normal approximation |
| `p_permutation` | Permutation-based p-value (only when `--permutations > 0`) |
| `TRUNCATED` | Evidence ran out before the end of the region |

See [NOTES_STATISTICS.md](NOTES_STATISTICS.md) for a full explanation of the scoring method.

---

### `hansel-crumbs`

Scans a BAM file once and writes a compact, indexed SQLite observation store.
The resulting crumbs file can be queried by `hansel-haplotype --crumbs` for any
region without further BAM access. Build parameters (depth, allele frequency,
mapping quality) are stored in the crumbs file as metadata.

Note: the `--window` parameter is **not** applied at build time — it is applied
per-query so it can be changed freely between runs without rebuilding.

```
hansel-crumbs <bam> <output> [options]

Positional:
  bam               Sorted, indexed BAM file (.bai index must exist alongside)
  output            Destination path for the crumbs SQLite file (e.g. sample.crumbs)

Region selection:
  --region REGION   Restrict to a samtools-style region. Default: scan the entire file.

Variant filtering:
  --min-depth INT   Minimum read depth to call a variant site (default: 5)
  --min-af FLOAT    Minimum per-allele frequency 0–1 (default: 0.01)
  --min-mapq INT    Minimum read mapping quality (default: 20)
  --min-baseq INT   Minimum base quality at the pileup column (default: 20)
```

**Example output:**

```
[hansel-crumbs] Building crumbs from: sample.bam  region: whole file
[hansel-crumbs] Variant sites written : 4821
[hansel-crumbs] Crumbs file           : sample.crumbs
```

See [NOTES_CRUMBS.md](NOTES_CRUMBS.md) for file format details and size estimates.

---

## GTF / GFF3 annotation-driven analysis

When `--gtf` is supplied, each annotated feature is reconstructed independently.
This is the recommended mode for metagenomics because it:

- Constrains each reconstruction to a biologically meaningful region (one gene/CDS)
- Prevents long-range noise from unrelated parts of a contig influencing results
- Produces output labelled by gene name, making downstream analysis straightforward

**Supported formats** — both are detected automatically from the attribute syntax:

| Format | Typical source | Attribute style |
|---|---|---|
| GFF3 | Prokka (default), DRAM, NCBI RefSeq | `key=value;` |
| GTF | ENSEMBL, GENCODE | `key "value";` |

**Label extraction priority:**

| Format | Priority order |
|---|---|
| GTF | `gene_name` → `gene_id` → `transcript_id` → coordinates |
| GFF3 | `Name` → `gene` → `product` → `ID` → coordinates |

**Examples:**

```bash
# Prokka GFF3, default CDS features
hansel-haplotype sample.bam --gtf prokka/sample.gff

# Require more coverage and request 4 haplotypes per gene
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --min-depth 10 --min-sites 5 --n-haplotypes 20

# Filter low-support haplotypes with permutation testing
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --permutations 1000 --max-p 0.05

# Require recovered haplotypes to span at least 80 % of variant sites
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --min-completeness 0.8

# Write one FASTA per gene to a directory (recommended for GTF mode)
hansel-haplotype sample.bam --gtf prokka/sample.gff --outdir results/

# Capture the progress log separately
hansel-haplotype sample.bam --gtf prokka/sample.gff --outdir results/ 2> run.log

# Use gene-level features instead of CDS
hansel-haplotype sample.bam --gtf annotation.gtf --feature gene
```

Output files in `results/` are named by the feature's unique database ID with the
gene name appended when present:

```
results/
  PROKKA_00001__narG__contig_1_100-900.fasta   # ID + gene name
  PROKKA_00042__contig_1_5200-6100.fasta       # ID only (no Name/gene attr)
  summary.tsv
```

For GTF input (ENSEMBL/GENCODE) the `gene_id` is used as the unique ID and
`gene_name` as the optional suffix:

```
results/
  ENSG00000139618__BRCA2__chr13_32315086-32400266.fasta
  summary.tsv
```

---

## Feature filtering

When using `--gtf`, all three filters below can be combined freely. They are applied
in order (ID list → attribute expressions → annotation table) and AND-ed together.
Each filter logs how many features were kept to stderr.

### Filter by ID list

Supply a plain-text file with one feature identifier per line. A feature is kept
if its `label`, `ID`, `Name`, `gene`, `gene_id`, `gene_name`, or `product`
attribute matches any entry in the file.

```bash
hansel-haplotype sample.bam --gtf prokka/sample.gff --id-list targets.txt
```

`targets.txt`:
```
narG
mcrA
fdhA
```

### Filter by GFF attribute expression

Filter on any key-value pair in GFF column 9 using a concise expression syntax.
`--attr-filter` may be supplied multiple times; all expressions must match (AND logic).

**Expression syntax:**

| Expression | Meaning |
|---|---|
| `key` | Attribute must exist (any value) |
| `key=value` | Exact string match |
| `key!=value` | String inequality |
| `key~pattern` | Case-insensitive substring match |
| `key>N` | Numerical greater-than |
| `key<N` | Numerical less-than |
| `key>=N` | Numerical greater-than-or-equal |
| `key<=N` | Numerical less-than-or-equal |

For numerical operators (`>`, `<`, `>=`, `<=`), both sides are cast to `float`.
If either value is not numeric the comparison falls back to lexicographic ordering.

```bash
# Features assigned to COG functional category C (energy metabolism)
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --attr-filter "COG_category=C"

# Strong e-value (stored as an attribute by some annotation tools)
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --attr-filter "evalue<1e-5"

# Product name contains a substring (case-insensitive)
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --attr-filter "product~oxidoreductase"

# Attribute must exist at all
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --attr-filter "KEGG_ko"

# Multiple expressions — all must match
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --attr-filter "COG_category=C" \
    --attr-filter "evalue<1e-5" \
    --attr-filter "identity>=90"
```

### Filter by external annotation table

Join features against a separate TSV or CSV annotation file (e.g. from DRAM,
eggNOG-mapper, or an in-house pipeline). Only features whose identifier appears
in the table are processed. An optional column filter using the same expression
syntax as `--attr-filter` further restricts which table rows qualify.

```bash
# All features present in the DRAM annotations table
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --annotation-table dram/annotations.tsv \
    --annotation-id-col "fasta"

# Only features assigned to a specific CAZy family
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --annotation-table dram/annotations.tsv \
    --annotation-id-col "fasta" \
    --annotation-filter "cazy_id=GH13"

# eggNOG-mapper output: only features with a KEGG ortholog assigned
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --annotation-table eggnog.annotations \
    --annotation-id-col "#query" \
    --annotation-filter "KEGG_ko"

# CSV file, filter on percent identity
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --annotation-table hits.csv \
    --annotation-id-col "query_id" \
    --annotation-filter "pident>=90" \
    --annotation-sep ","

# Combine all three filter types
hansel-haplotype sample.bam --gtf prokka/sample.gff \
    --id-list priority_genes.txt \
    --attr-filter "COG_category=C" \
    --annotation-table dram/annotations.tsv \
    --annotation-id-col "fasta" \
    --annotation-filter "cazy_id~GH"
```

The same filtering flags are available in `hansel-build --gtf` for previewing
variant site counts before committing to haplotype reconstruction.

---

## Strand-aware output

Haplotype sequences are always returned in the 5'→3' direction of the annotated
feature, not necessarily the 5'→3' direction of the reference.

### GTF / GFF3 mode

When `--gtf` is used, the strand field of each feature is read directly from the
GFF. Features annotated on the `-` strand have their recovered haplotype sequences
automatically reverse-complemented before output. The `strand` field in the FASTA
header records this explicitly.

```
# + strand gene — sequence as assembled from the reference
>narG|haplotype_1  region=mock_contig:101-400  strand=+  sites=3/3  ...
ACGTACGT...

# - strand gene — sequence reverse-complemented to read 5'→3' on the coding strand
>nirK|haplotype_1  region=mock_contig:2951-3200  strand=-  sites=2/2  ...
TTACGGAT...
```

Using the example data:

```bash
cd example/
hansel-haplotype reads.bam --gtf annotation.gff --outdir results/
```

`nifH` (invariant, `-` strand) and `nirK` (2 haplotypes, `-` strand) will produce
sequences that are the reverse complement of the raw reference-orientation assembly.
The eight `+`-strand genes are unaffected.

### Single-region mode

In single-region mode there is no GFF to consult for strand. Supplying coordinates
in **reverse order** (start > end) signals that you want the minus-strand sequence:

```bash
# + strand: coordinates low → high, sequence in reference orientation
hansel-haplotype reads.bam --region mock_contig:2951-3200

# - strand: coordinates high → low, output is reverse-complemented
hansel-haplotype reads.bam --region mock_contig:3200-2951
```

When reversed coordinates are detected, hansel-haplotype normalises them internally
for the BAM query and logs a message to stderr:

```
[hansel-haplotype] Reversed coordinates detected: treating as minus strand,
                   normalised region to mock_contig:2951-3200
```

The output FASTA will carry `strand=-` in the header regardless of how the
region was specified.

---

## Haplotype support scores and filtering

Every recovered haplotype is automatically scored against a null distribution
constructed from the observed allele frequencies in the region. The null asks:
*"How likely is a randomly-assembled sequence to score this well by chance?"*

**Score fields in the FASTA header:**

- `z` — Z-score: how many standard deviations above the null mean the observed
  log-probability is. Higher is better supported.
- `p_analytical` — one-tailed p-value from a normal approximation (CLT). Always
  computed; no extra runtime cost.
- `p_permutation` — permutation-based p-value. More reliable for short regions
  or extreme allele imbalances. Enabled with `--permutations N`.

**Filtering haplotypes:**

Use `--max-p` to suppress haplotypes that are not significantly better than
random assembly. When a haplotype for a region fails this threshold, recovery
stops for that region (successive haplotypes will typically be worse).

```bash
# Only keep haplotypes with p < 0.05 (analytical)
hansel-haplotype sample.bam --gtf annotation.gff --max-p 0.05

# Use 1000 permutations and filter on permutation p-value
hansel-haplotype sample.bam --gtf annotation.gff \
    --permutations 1000 --max-p 0.05
```

**Comparing haplotypes across regions:**

The raw `log10p` values are not directly comparable between genes of different
lengths. Use `z` or `p_analytical` for cross-region comparisons — they are
normalised by the null distribution at each region's specific site count and
allele frequencies.

See [NOTES_STATISTICS.md](NOTES_STATISTICS.md) for full methodological details.

---

## Partial haplotypes and truncation

Occasionally the graph contains "holes" — positions where all evidence has been
peeled by earlier traversals, or where no reads span a particular pair of adjacent
sites. When `generate_path` hits such a hole it stops early and returns the partial
path rather than discarding it entirely.

Partial paths are marked `TRUNCATED` in the FASTA header and report `sites=M/N`
where M < N. Recovery for that region then stops, since subsequent traversals
would also hit the same hole.

Use `--min-completeness` to discard truncated haplotypes that are too short to
be useful:

```bash
# Require at least 90 % of the variant sites to be covered
hansel-haplotype sample.bam --gtf annotation.gff --min-completeness 0.9
```

---

## Controlling sensitivity

| Parameter | When to adjust |
|---|---|
| `--min-depth` | Lower for sparse data; raise to exclude low-confidence sites |
| `--min-af` | Lower to capture rare minority haplotypes; raise to filter sequencing errors (try 0.05) |
| `--min-mapq` | Lower to 0 when mapping quality scores are unreliable (e.g. short reads on a draft assembly) |
| `--min-baseq` | Lower to 0 if base quality scores are not calibrated |
| `--window` | Set to ~50 for short-read (Illumina) data; leave unlimited for long reads (PacBio/Nanopore) |
| `--min-sites` | Raise (e.g. 5) to skip very short or poorly-covered genes in GTF mode |
| `--n-haplotypes` | Upper bound on recoverable haplotypes (default 10). The algorithm stops naturally when evidence is exhausted; use `--max-p` for principled statistical stopping rather than relying on this ceiling. |
| `--permutations` | 0 for fast analytical p-values; 1000+ for more reliable estimates on small regions |
| `--max-p` | 0.05 is a reasonable starting point; raise if too many haplotypes are filtered |
| `--min-completeness` | 0.8–0.9 to retain only near-complete reconstructions |

---

## Python API

### Quick example

```python
from hansel_gretel import load_from_bam, generate_path, reweight_hansel_from_path, score_haplotype

# Build the Hansel graph from a BAM
hansel_obj, sites = load_from_bam(
    "sample.bam",
    min_depth=10,
    min_allele_freq=0.02,
    window=50,
)
print(f"{len(sites)} variant sites, {hansel_obj.n_slices} reads")

# Keep a pristine copy for unweighted probability reporting
original = hansel_obj.copy()
n_sites = len(sites)

for i in range(10):  # ceiling; algorithm stops earlier when graph is exhausted
    path, probs, min_marginal = generate_path(n_sites, hansel_obj, original)
    if path is None:
        break

    # Check for truncated paths
    if probs["truncated"]:
        print(f"Haplotype {i+1} truncated at site {probs['n_traversed']}/{n_sites}")

    # Score the path against the null distribution
    scores = score_haplotype(path, original, n_permutations=1000)

    seq = "".join(str(s) for s in path[1:])
    print(
        f">haplotype_{i+1}  sites={probs['n_traversed']}/{n_sites}"
        f"  z={scores['z_score']:.2f}  p={scores['p_analytical']:.4f}"
    )
    print(seq)

    if probs["truncated"]:
        break  # no point trying further haplotypes

    reweight_hansel_from_path(hansel_obj, path, min_marginal)
```

### Crumbs workflow example

```python
from hansel_gretel import build_crumbs, load_from_crumbs, generate_path, reweight_hansel_from_path, score_haplotype

# Build the crumbs file once
n_sites = build_crumbs("sample.bam", "sample.crumbs", min_depth=5, min_allele_freq=0.01)
print(f"{n_sites} variant sites indexed")

# Later: reconstruct haplotypes from the crumbs file for any region
hansel_obj, sites = load_from_crumbs("sample.crumbs", region="contig_1:100-900", window=50)
original = hansel_obj.copy()

path, probs, min_marginal = generate_path(len(sites), hansel_obj, original)
scores = score_haplotype(path, original)
seq = "".join(str(s) for s in path[1:])
print(f">haplotype_1  z={scores['z_score']:.2f}  p={scores['p_analytical']:.4f}")
print(seq)
```

### GTF-driven example

```python
import pysam
from hansel_gretel import parse_gtf, load_from_bam, generate_path, reweight_hansel_from_path, score_haplotype

with pysam.AlignmentFile("sample.bam", "rb") as bam:
    bam_contigs = set(bam.references)

regions = parse_gtf("prokka/sample.gff", feature_type="CDS", bam_contigs=bam_contigs)

for region in regions:
    try:
        h, sites = load_from_bam("sample.bam", region=region["region_str"],
                                  min_depth=5, min_allele_freq=0.01)
    except ValueError:
        continue  # no variant sites — skip this region

    original = h.copy()
    path, probs, min_marginal = generate_path(len(sites), h, original)
    if path is None:
        continue

    scores = score_haplotype(path, original)
    seq = "".join(str(s) for s in path[1:])
    print(
        f">{region['label']}|haplotype_1"
        f"  sites={probs['n_traversed']}/{len(sites)}"
        f"  z={scores['z_score']:.2f}  p={scores['p_analytical']:.4f}"
    )
    print(seq)
```

### API reference

#### `load_from_bam(bam_path, region=None, min_depth=5, min_allele_freq=0.01, min_mapq=20, min_baseq=20, window=None, L=1)`

Builds a Hansel co-occurrence graph directly from a sorted, indexed BAM file.

| Parameter | Type | Description |
|---|---|---|
| `bam_path` | str | Path to sorted, indexed BAM |
| `region` | str \| None | Samtools region string, e.g. `"contig_1:100-900"`. `None` = whole file |
| `min_depth` | int | Minimum total read depth to call a variant site |
| `min_allele_freq` | float | Minimum per-allele frequency (0–1) |
| `min_mapq` | int | Minimum read mapping quality |
| `min_baseq` | int | Minimum base quality at a pileup column |
| `window` | int \| None | Maximum site-index gap between paired observations |
| `L` | int | Markov look-back depth used during graph traversal (default 1) |

Returns `(hansel_obj, sites)` where `sites` is an ordered list of dicts:

```python
{
    "contig":  str,           # contig name
    "ref_pos": int,           # 0-based reference coordinate
    "alleles": dict[str,int], # allele → read count
}
```

Raises `ValueError` if no variant sites are found.

---

#### `generate_path(n_snps, hansel, original_hansel, debug_hpos=None)`

Greedily traverses the Hansel graph to recover the most likely haplotype.

| Parameter | Description |
|---|---|
| `n_snps` | Number of variant positions (`len(sites)`) |
| `hansel` | The (possibly reweighted) Hansel graph to traverse |
| `original_hansel` | Unmodified copy of the graph, used for `log10p_original` |
| `debug_hpos` | Optional list of 1-based site indices at which to print debug output |

Returns `(path, probs, min_marginal)`:

| Return value | Description |
|---|---|
| `path` | List of symbols with a leading sentinel at index 0. Use `path[1:]` for the variant sequence. May be shorter than `n_snps + 1` if truncated. |
| `probs` | Dict with keys described below |
| `min_marginal` | Minimum marginal probability across selected variants — pass as `ratio` to `reweight_hansel_from_path` |

`probs` keys:

| Key | Description |
|---|---|
| `hp_current` | Joint log₁₀ probability under the current (possibly reweighted) graph |
| `hp_original` | Joint log₁₀ probability under the original graph |
| `n_traversed` | Number of variant sites included in the returned path |
| `n_requested` | The `n_snps` argument |
| `truncated` | `True` when `n_traversed < n_requested` |

Returns `(None, None, None)` only when the very first site has no evidence.

---

#### `score_haplotype(path, original_hansel, n_permutations=0)`

Compute a statistical support score for a recovered haplotype path relative to a
null distribution constructed from observed allele frequencies.

| Parameter | Description |
|---|---|
| `path` | Path as returned by `generate_path` |
| `original_hansel` | Unmodified copy of the Hansel graph |
| `n_permutations` | Number of permutation null paths (default 0 = analytical only) |

Returns a dict:

| Key | Description |
|---|---|
| `hp_original` | Sum of log₁₀ marginal probabilities for the path alleles |
| `baseline` | Expected value of the null score distribution |
| `baseline_sd` | Standard deviation of the null score distribution |
| `z_score` | Z-score of the observed path relative to the null |
| `p_analytical` | One-tailed p-value from the normal approximation |
| `p_permutation` | Permutation-based p-value, or `None` if `n_permutations == 0` |
| `n_traversed` | Number of variant sites in the path |

See [NOTES_STATISTICS.md](NOTES_STATISTICS.md) for the statistical methodology.

---

#### `reweight_hansel_from_path(hansel, path, ratio)`

Down-weights the evidence in the Hansel graph for all pairwise observations that
supported `path`. Call between successive `generate_path` calls to steer each
traversal towards a different haplotype.

`ratio` should be the `min_marginal` returned by `generate_path`.

Returns the total number of observation-units removed (float).

---

#### `build_crumbs(bam_path, crumbs_path, region=None, min_depth=5, min_allele_freq=0.01, min_mapq=20, min_baseq=20)`

Scan a BAM file and write a crumbs SQLite observation store.

| Parameter | Type | Description |
|---|---|---|
| `bam_path` | str | Path to sorted, indexed BAM |
| `crumbs_path` | str | Destination path for the crumbs file |
| `region` | str \| None | Samtools region string, or `None` to scan the entire file |
| `min_depth` | int | Minimum read depth to call a variant site |
| `min_allele_freq` | float | Minimum per-allele frequency (0–1) |
| `min_mapq` | int | Minimum read mapping quality |
| `min_baseq` | int | Minimum base quality at a pileup column |

Returns the number of variant sites written (`int`). Raises `ValueError` if no variant sites are found.

Note: `window` is not a build parameter. It is applied per-query in `load_from_crumbs`.

---

#### `load_from_crumbs(crumbs_path, region, window=None, L=1)`

Build a Hansel co-occurrence graph from a crumbs file for a specific region.

| Parameter | Type | Description |
|---|---|---|
| `crumbs_path` | str | Path to a crumbs file produced by `build_crumbs` |
| `region` | str | Samtools region string, e.g. `"contig_1:100-900"`. Required. |
| `window` | int \| None | Maximum site-index gap between paired observations |
| `L` | int | Markov look-back depth (default 1) |

Returns `(hansel_obj, sites)` — the same contract as `load_from_bam`. Raises `ValueError` if no variant sites exist in the crumbs file for the requested region.

---

#### `filter_by_ids(regions, ids)`

Keep only features whose identifier matches any entry in `ids`.

| Parameter | Type | Description |
|---|---|---|
| `regions` | list of dict | Region list as returned by `parse_gtf` |
| `ids` | str, list, or set | Path to a plain-text file (one ID per line), or a collection of strings |

Matching is attempted against the feature `label` and the `ID`, `Name`, `gene`,
`gene_id`, `gene_name`, `transcript_id`, and `product` attributes.

---

#### `filter_by_attr(regions, expressions)`

Keep features that satisfy **all** of the given attribute expressions.

| Parameter | Type | Description |
|---|---|---|
| `regions` | list of dict | Region list as returned by `parse_gtf` |
| `expressions` | str or list of str | One or more expression strings (AND logic) |

**Expression syntax:** `key`, `key=value`, `key!=value`, `key~pattern`,
`key>N`, `key<N`, `key>=N`, `key<=N`. Numerical operators try `float` conversion
first and fall back to lexicographic comparison.

Raises `ValueError` for unparseable expression strings.

---

#### `filter_by_table(regions, table_path, id_col, annotation_filter=None, sep="\t")`

Keep features whose identifier appears in an external annotation table, with an
optional column-level filter.

| Parameter | Type | Description |
|---|---|---|
| `regions` | list of dict | Region list as returned by `parse_gtf` |
| `table_path` | str | Path to a delimited annotation file (TSV by default) |
| `id_col` | str | Column name containing feature identifiers |
| `annotation_filter` | str \| None | Optional expression applied to table columns (same syntax as `filter_by_attr`) |
| `sep` | str | Column delimiter (default `"\t"`; use `","` for CSV) |

Raises `ValueError` if `id_col` is not present in the table header.

---

#### `parse_gtf(gtf_path, feature_type="CDS", bam_contigs=None)`

Parse a GTF or GFF3 annotation file. Format is detected automatically.

| Parameter | Description |
|---|---|
| `gtf_path` | Path to GTF or GFF3 file |
| `feature_type` | Feature type to extract (default `"CDS"`) |
| `bam_contigs` | Optional set of BAM contig names; triggers a warning for missing contigs |

Returns a list of region dicts:

```python
{
    "contig":     str,   # reference sequence name
    "start":      int,   # 1-based inclusive start
    "end":        int,   # 1-based inclusive end
    "strand":     str,   # "+" / "-" / "."
    "feature":    str,   # feature type as written in the file
    "attrs":      dict,  # all key/value pairs from the attributes column
    "label":      str,   # best display name
    "region_str": str,   # ready for load_from_bam, e.g. "contig_1:100-900"
}
```

Raises `ValueError` if no features of `feature_type` are found, with a message
listing the feature types that are actually present.

---

## How it works

### Building the graph

Each read that spans at least two variant sites contributes a pairwise observation
to the Hansel matrix for every pair of sites it covers. The matrix `H[a, b, i, j]`
stores how often allele `a` at site `i` co-occurs with allele `b` at site `j` across
all reads. Variant sites are discovered from the pileup itself — any position where
at least two alleles each exceed `min_allele_freq` at depth ≥ `min_depth`.

### Traversing the graph (Gretel algorithm)

Starting from a sentinel position, Gretel greedily selects the allele at each
successive variant site with the highest conditional probability given the path
selected so far. The conditional uses an L'th-order Markov look-back: the
probability at site `j` is informed by the alleles chosen at sites `j-1, j-2, … j-L`.

After a complete haplotype is recovered, the evidence supporting every pairwise
observation in that path is reduced by the minimum marginal probability seen across
the selected alleles. This "peeling" steers the next traversal away from the
already-recovered haplotype, enabling successive recovery of minority variants.

If evidence runs out mid-traversal (a hole in the graph), the partial path is
returned with `truncated=True`. Recovery for that region then stops.

### Scoring

Each recovered path is scored against a null distribution in which alleles at
every site are drawn independently according to their observed frequencies. The
null expected score and variance are computed analytically using the formula for
the expected value of a log-transformed categorical random variable. A Z-score
and one-tailed p-value follow from the CLT normal approximation.

Optionally, the analytical result can be supplemented or replaced by a permutation
test that samples actual null paths. See [NOTES_STATISTICS.md](NOTES_STATISTICS.md).

The approach assumes no prior knowledge of haplotype count or allele frequency
distributions and is robust to sequencing error and misalignment noise.

---

## Troubleshooting

**`ValueError: No variant sites found`**

The pileup filters are too strict for this region. Try:
- `--min-depth 2` or `--min-depth 1` to lower the depth threshold
- `--min-af 0.005` to retain rarer alleles
- `--min-mapq 0 --min-baseq 0` to disable quality filtering
- Check that the BAM contig name matches what is in your GTF/region string (`samtools view -H sample.bam | grep ^@SQ`)

**GTF warning: `N contig(s) from the GTF are not present in the BAM`**

The contig names in your annotation file do not match those in the BAM. This commonly
happens when the assembly was annotated using differently-named sequences. Check that
both files use the same identifiers (`grep "^>" contigs.fasta | head` vs
`samtools view -H sample.bam | grep ^@SQ`).

**All haplotypes are identical**

Either there is only one true haplotype in the region, or the coverage is too low
for the Hansel graph to distinguish strains. Try raising `--min-depth` and reducing
`--min-af` to ensure only confident variant sites are used.

**`No further haplotypes recoverable after N`**

The graph has been exhausted — the evidence peeled from earlier paths has left no
unambiguous routes. This is expected behaviour and typically means `N` is the true
number of recoverable haplotypes for this region and coverage level.

**All haplotypes filtered by `--max-p`**

The allele frequencies at this region are too uniform for any path to score
significantly above the null. The region may be invariant in practice, or the
variant sites detected are mostly sequencing noise. Consider raising `--min-af`
to filter low-frequency alleles more aggressively, or increasing `--min-depth`.

**`TRUNCATED` in FASTA header**

The Hansel graph has a coverage gap — a pair of adjacent variant sites with no
reads spanning both. This can happen after aggressive reweighting (the first
haplotype has consumed most of the evidence) or due to genuine coverage drop-out
in the data. Use `--min-completeness` to filter these out automatically.

---

## Development

### Running the tests

```bash
pip install pytest
pytest tests/ -v
```

The test suite uses synthetic BAM data built entirely in memory (no external files required).

### Project layout

```
hansel_gretel/
    __init__.py          Public API exports
    hansel.py            Hansel data structure (numpy ndarray subclass)
    bam.py               BAM loading and variant-site discovery
    algorithm.py         Gretel path generation, reweighting, and scoring
    gtf.py               GTF/GFF3 parser and feature filters (filter_by_ids, filter_by_attr, filter_by_table)
    crumbs.py            Pre-built observation store (build and query)
    cli/
        bam_to_hansel.py     hansel-build entry point
        greedy_haplotype.py  hansel-haplotype entry point
        build_crumbs.py      hansel-crumbs entry point
tests/
    test_bam.py          Tests for load_from_bam, the full pipeline, and scoring
    test_gtf.py          Tests for the GTF/GFF3 parser
setup.py
NOTES_STATISTICS.md      Statistical methodology for haplotype scoring
NOTES_CRUMBS.md          Crumbs file format, design rationale, and size estimates
```

---

## License

Hansel & Gretel are distributed under the MIT licence. See `LICENSE`.

Original Hansel and Gretel implementations by Sam Nicholls ([@samstudio8](https://github.com/samstudio8)).  
Combined package maintained by [CreeveyLab](https://github.com/CreeveyLab).
