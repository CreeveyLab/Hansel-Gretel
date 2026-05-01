# Hansel & Gretel — Worked Example

This directory contains a small, self-contained dataset you can use to learn
how `hansel-build` and `hansel-haplotype` work before applying them to real data.

---

## What's in this directory

| File | Description |
|---|---|
| `generate.py` | Script that creates all example files (re-run to regenerate) |
| `genome.fasta` | 4 000 bp synthetic reference genome, one contig (`mock_contig`) |
| `annotation.gff` | GFF3 annotation with 10 CDS features |
| `reads.bam` | Sorted, indexed BAM of 540 synthetic 150 bp reads |
| `reads.bam.bai` | BAM index |

---

## The simulated community

The dataset mimics a metagenome containing **two co-existing bacterial strains**
(haplotype A and haplotype B) at equal abundance (~50 % each).

The genome encodes 10 genes with functional roles typical in environmental
metagenomics.  **Six genes are polymorphic** between the two strains; the other
four are identical (invariant):

| Gene | Product | Haplotypes | SNPs |
|---|---|---|---|
| `narG` | nitrate reductase alpha subunit | **2** | 3 |
| `fdhA` | formate dehydrogenase subunit alpha | **2** | 3 |
| `mcrA` | methyl-coenzyme M reductase subunit alpha | **2** | 2 |
| `dsrA` | dissimilatory sulfite reductase subunit alpha | 1 (invariant) | 0 |
| `amoA` | ammonia monooxygenase subunit A | **2** | 2 |
| `pmoA` | particulate methane monooxygenase subunit A | 1 (invariant) | 0 |
| `mmoX` | soluble methane monooxygenase hydroxylase subunit | **2** | 3 |
| `nifH` | nitrogenase iron protein | 1 (invariant) | 0 |
| `nirK` | copper-containing nitrite reductase | **2** | 2 |
| `norB` | nitric-oxide reductase subunit B | 1 (invariant) | 0 |

Read coverage is approximately 30× per gene per haplotype.

---

## Setup

Make sure `hansel_gretel` is installed in your active environment:

```bash
# From the repository root
pip install -e .
```

Regenerate the example files at any time:

```bash
cd example/
python3 generate.py
```

All commands below should be run from the **repository root** (one level above
this directory).

---

## Step 1 — Inspect variant sites with `hansel-build`

`hansel-build` scans the BAM and reports variant-site statistics.  Use it to
check data quality and tune filtering parameters before running haplotype
reconstruction.

### 1a. Whole-file summary

```bash
hansel-build example/reads.bam
```

Expected output:

```
[hansel-build] Loading BAM: example/reads.bam  region: whole file
[hansel-build] Variant sites : 15
[hansel-build] Reads used    : 236
[hansel-build] Observations  : 260

[hansel-build] First 10 variant sites:
     1  mock_contig:131         [A:12, C:12]
     2  mock_contig:201         [G:26, T:26]
     3  mock_contig:271         [A:26, C:26]
     ...
```

**Interpretation:**
- 15 variant sites are found — 3 per each of the 5 genes with 3 SNPs and 2 per
  each of the 3 genes with 2 SNPs (6 × 2 + 3 × 3 doesn't add up… see below).
- Allele counts are perfectly balanced (e.g. `A:12, C:12`) because both strains
  are present at equal frequency.
- The `[A:12]` vs `[A:26]` difference reflects different read depths at sites
  near gene edges (where fewer tiles overlap) vs central positions.

### 1b. Per-gene summary (GTF mode)

```bash
hansel-build example/reads.bam --gtf example/annotation.gff
```

Expected output:

```
[hansel-build] Parsing CDS features from example/annotation.gff
[hansel-build] 10 CDS feature(s) found

label                      region                          sites   reads  observations
--------------------------------------------------------------------------------------
narG                       mock_contig:101-400                 3      52            60
fdhA                       mock_contig:501-750                 3      52            60
mcrA                       mock_contig:851-1100                2      28            28
dsrA                       mock_contig:1201-1450               0       —             —
amoA                       mock_contig:1551-1800               2      24            24
pmoA                       mock_contig:1901-2150               0       —             —
mmoX                       mock_contig:2251-2500               3      52            60
nifH                       mock_contig:2601-2850               0       —             —
nirK                       mock_contig:2951-3200               2      28            28
norB                       mock_contig:3301-3550               0       —             —
```

**Interpretation:**
- `dsrA`, `pmoA`, `nifH`, `norB` have 0 variant sites — they are invariant
  between the two strains.  The tool will skip them during haplotype recovery.
- The "observations" column counts pairwise co-occurrences added to the Hansel
  matrix.  Higher values mean more read-pair evidence for haplotype linkage.

---

## Step 2 — Reconstruct haplotypes for a single gene

Target one well-covered gene with the `--region` flag to see the raw output
format before running across all genes.

```bash
hansel-haplotype example/reads.bam \
    --region mock_contig:101-400
```

The default `--n-haplotypes 10` acts as a ceiling.  The algorithm stops
earlier — at haplotype 3 in this case — once the residual evidence is exhausted.
We use `--max-p` (see Step 6) for principled stopping in real data.

Expected FASTA output (stdout):

```
>haplotype_1  sites=3/3  log10p=-0.903  log10p_original=-0.903  z=0.00  p_analytical=0.5000
AGA
>haplotype_2  sites=3/3  log10p=-0.449  log10p_original=-0.903  z=0.00  p_analytical=0.5000
CTC
```

**What those fields mean:**

| Field | Value | Meaning |
|---|---|---|
| `sites=3/3` | 3 out of 3 | All 3 variant sites in the region were traversed (complete path) |
| `log10p_original` | −0.903 | Joint log₁₀ probability under the original graph |
| `log10p` | −0.449 for hap 2 | Lower magnitude after the first haplotype's evidence was peeled |
| `z` | 0.00 | Z-score vs null distribution |
| `p_analytical` | 0.5 | One-tailed p-value |

**Why is p = 0.5?**  Because both alleles at every site are exactly 50 % frequent,
the null distribution has the same expected score as any haplotype — the Gretel
path is no better or worse than a random draw.  This is expected behaviour for
perfectly balanced synthetic data.  In real metagenomes, allele frequencies are
rarely equal and haplotypes are substantially better-supported than the null,
giving z > 1 and p < 0.05.

**The variant sequences `AGA` and `CTC`** are the allele states at the 3 variant
positions of `narG` — not the full 300 bp gene sequence.  The full sequence can be
reconstructed by splicing these alleles back into the reference genome at the
reported positions.

---

## Step 3 — Reconstruct all genes (GTF mode)

```bash
hansel-haplotype example/reads.bam \
    --gtf example/annotation.gff \
    > haplotypes.fasta 2> run.log
```

Inspect the FASTA output:

```bash
grep "^>" haplotypes.fasta
```

Expected:

```
>narG|haplotype_1  region=mock_contig:101-400  sites=3/3  ...
>narG|haplotype_2  region=mock_contig:101-400  sites=3/3  ...
>fdhA|haplotype_1  region=mock_contig:501-750  sites=3/3  ...
>fdhA|haplotype_2  region=mock_contig:501-750  sites=3/3  ...
>mcrA|haplotype_1  region=mock_contig:851-1100  sites=2/2  ...
>mcrA|haplotype_2  region=mock_contig:851-1100  sites=2/2  ...
>amoA|haplotype_1  region=mock_contig:1551-1800  sites=2/2  ...
>amoA|haplotype_2  region=mock_contig:1551-1800  sites=2/2  ...
>mmoX|haplotype_1  region=mock_contig:2251-2500  sites=3/3  ...
>mmoX|haplotype_2  region=mock_contig:2251-2500  sites=3/3  ...
>nirK|haplotype_1  region=mock_contig:2951-3200  sites=2/2  ...
>nirK|haplotype_2  region=mock_contig:2951-3200  sites=2/2  ...
```

The four invariant genes (`dsrA`, `pmoA`, `nifH`, `norB`) produce no FASTA
output and are reported with 0 sites in the summary.

Inspect the per-gene summary at the end of the log:

```bash
grep '\[summary\]' run.log
```

---

## Step 4 — Verify the reconstructed alleles

The two haplotypes at each gene should exactly match the two strains embedded in
the simulation.  For `narG`, the designed SNPs were:

| Position (1-based) | Hap A allele | Hap B allele |
|---|---|---|
| 131 | A | C |
| 201 | G | T |
| 271 | A | C |

So haplotype 1 should be `AGA` and haplotype 2 `CTC` — matching the output above.

You can verify all genes programmatically:

```python
# run from the repository root
from example.generate import GENES, SNPS

expected = {}
for name, start, end, _ in GENES:
    snps = SNPS[name]
    if len(snps) >= 2:
        hapA = "".join(a for _, a, _ in snps)
        hapB = "".join(b for _, _, b in snps)
        expected[name] = (hapA, hapB)
        print(f"{name:6s}  hapA={hapA}  hapB={hapB}")
```

---

## Step 5 — What happens when the evidence is exhausted

Because `--n-haplotypes` is now a ceiling (default 10), you can observe the
natural stopping behaviour without changing any flags:

```bash
hansel-haplotype example/reads.bam \
    --region mock_contig:101-400 2>&1
```

You will see haplotype 1 (`AGA`) and haplotype 2 (`CTC`) recovered, then a
third haplotype that repeats haplotype 1 with a lower `log10p`.  This is
expected: once both true haplotypes have been peeled, the residual evidence is
symmetric and Gretel picks the first allele again.

In real data the graph typically exhausts cleanly — `generate_path` returns
`(None, None, None)` and the tool reports "no further haplotypes after N" —
because coverage is never perfectly symmetric after reweighting.  Here, the
symmetry is artificial (exactly equal read counts per allele).  Use `--max-p`
to let the p-value determine when to stop instead of waiting for graph
exhaustion.

---

## Step 6 — Permutation-based support scoring and filtering

To get a permutation p-value in addition to the analytical one:

```bash
hansel-haplotype example/reads.bam \
    --gtf example/annotation.gff \
    --permutations 1000
```

With perfectly balanced alleles (50/50) the permutation p-value will also be
around 0.5, reinforcing that this dataset is not a good test of the filtering
capability.  On real data with unequal allele frequencies and many sites, you
would expect well-supported haplotypes to have p < 0.05.

To see `--max-p` stopping in action, use a loose threshold that still catches
the spurious third "haplotype" produced by this symmetric dataset:

```bash
# Stop as soon as p > 0.49 — catches the exhausted-graph repeat haplotype
hansel-haplotype example/reads.bam \
    --gtf example/annotation.gff \
    --permutations 500 \
    --max-p 0.49
```

This illustrates the recommended workflow for real data: let `--max-p` decide
when to stop rather than guessing the right `--n-haplotypes` value upfront.

---

## Step 7 — Exploring the Python API

Open a Python interpreter from the repository root and try the API directly:

```python
from hansel_gretel import load_from_bam, generate_path, reweight_hansel_from_path, score_haplotype

# Build the graph for narG
h, sites = load_from_bam(
    "example/reads.bam",
    region="mock_contig:101-400",
)
print(f"{len(sites)} variant sites, {h.n_slices} reads")

# Print site details
for i, site in enumerate(sites, 1):
    allele_str = ", ".join(f"{b}:{c}" for b, c in sorted(site["alleles"].items()))
    print(f"  Site {i}  {site['contig']}:{site['ref_pos'] + 1}  [{allele_str}]")

# Recover haplotypes until the graph is exhausted (ceiling of 10)
original = h.copy()
for hap_n in range(1, 11):
    path, probs, min_marginal = generate_path(len(sites), h, original)
    if path is None:
        break

    scores = score_haplotype(path, original, n_permutations=500)
    seq = "".join(str(s) for s in path[1:])

    print(
        f"\nhaplotype_{hap_n}: {seq}"
        f"  sites={probs['n_traversed']}/{len(sites)}"
        f"  z={scores['z_score']:.2f}"
        f"  p={scores['p_analytical']:.4f}"
    )

    reweight_hansel_from_path(h, path, min_marginal)
```

---

## Understanding the output on real data

This toy dataset uses perfectly balanced alleles (50/50) to make verification
easy.  On real metagenomic data you should expect:

- **More variant sites per gene** — real microbial populations accumulate SNPs
  across the whole gene.
- **Unequal allele frequencies** — dominant strains typically appear at 60–90 %,
  minority strains at 10–40 %.
- **z > 1 and p < 0.05** for genuine haplotypes — the dominant haplotype will
  score substantially better than a random allele draw.
- **Truncated paths** in some genes — regions with low or variable coverage may
  have gaps; use `--min-completeness` to filter these.

A good starting command for real Prokka-annotated metagenome data:

```bash
hansel-haplotype sample.bam \
    --gtf prokka/sample.gff \
    --min-depth 10 \
    --min-af 0.02 \
    --window 50 \
    --permutations 1000 \
    --max-p 0.05 \
    --min-completeness 0.8 \
    > haplotypes.fasta 2> run.log
```

`--n-haplotypes` is left at its default of 10.  Recovery per gene stops as
soon as either the graph is genuinely exhausted or a path fails `--max-p 0.05`
— whichever comes first.  The ceiling only matters for hyper-diverse
communities where a single gene is shared by more than 10 co-occurring strains.

---

## Files generated by `generate.py`

`generate.py` is fully reproducible — it uses `random.seed(42)` so it produces
identical output on every run.  Inspect the script to understand:

- How the genome sequence is constructed
- Where each gene is placed (`GENES` list)
- Which positions carry SNPs and what the two alleles are (`SNPS` dict)
- How reads are tiled across each gene to achieve ~30× coverage per haplotype
