# Statistical Notes: Haplotype Support Scoring

This document explains the statistical methodology behind the support scores
reported by `hansel-haplotype` and the `score_haplotype` Python function.

---

## Contents

- [Motivation](#motivation)
- [The null model](#the-null-model)
- [Analytical p-value (CLT approximation)](#analytical-p-value-clt-approximation)
- [Permutation p-value](#permutation-p-value)
- [Choosing between analytical and permutation](#choosing-between-analytical-and-permutation)
- [Cross-region comparison](#cross-region-comparison)
- [Interaction with truncated paths](#interaction-with-truncated-paths)
- [Assumptions and limitations](#assumptions-and-limitations)
- [Quick reference: score fields](#quick-reference-score-fields)

---

## Motivation

The Gretel algorithm returns a joint log-probability for each recovered haplotype.
This tells you *how well* that specific sequence fits the observed co-occurrence
data, but it is not directly interpretable because the scale depends on:

- **Region length** — longer regions always give more negative (worse) log-probabilities
  because each additional site multiplies the probability.
- **Allele diversity** — regions with many rare alleles will produce lower
  log-probabilities even for the "true" dominant haplotype.

To make scores meaningful — both within a region (is this haplotype well-supported?)
and across regions (which reconstructions can I trust?) — each path is compared to a
**null distribution** that asks:

> *If you assembled a sequence by drawing alleles at random, one site at a time,
> proportional to their observed frequencies, what score would you expect?*

The Gretel path's score is then reported as a Z-score and a p-value relative to
this null.

---

## The null model

At each variant site `i`, define the marginal allele frequency distribution:

```
p(a, i) = count(allele a at site i) / total observations at site i
```

These frequencies come directly from the Hansel co-occurrence matrix
(`original_hansel.get_counts_at(i)`).

The **null score** at a single site is a random variable `X_i`:

```
X_i = log10( p(A_i, i) )   where  A_i ~ Categorical(p(·, i))
```

The **null score for a full path** of length *n* is the sum:

```
S_null = X_1 + X_2 + ... + X_n
```

Under the null, each site is drawn **independently** (an approximation — in
reality the Gretel graph encodes pairwise dependencies, but the marginal
null gives a conservative baseline).

---

## Analytical p-value (CLT approximation)

Because `S_null` is a sum of independent random variables, the **Central Limit
Theorem** gives a normal approximation when *n* is not tiny.

**Site-level moments:**

For each site *i*, the expected value and variance of `X_i` are:

```
μ_i = Σ_a  p(a,i) · log10( p(a,i) )          (= −entropy in log10 units)

σ²_i = Σ_a  p(a,i) · [log10( p(a,i) )]²  −  μ_i²
```

These are computed exactly from the observed allele frequencies — no sampling
is required.

**Path-level moments:**

```
μ = Σ_i  μ_i

σ = sqrt( Σ_i  σ²_i )
```

**Z-score and p-value:**

Let `hp` be the observed log-probability of the recovered path:

```
hp = Σ_i  log10( p(path[i], i) )

z = (hp − μ) / σ

p_analytical = P(Z ≥ z)  = 0.5 · erfc( z / √2 )
```

The p-value is **one-tailed upper** (the probability that a random path would
score *at least as well* as the observed haplotype). A small p-value means the
recovered sequence is substantially better-supported than a random draw.

**Implementation:**

```python
import math

z = (hp_original - mu) / sigma
p_analytical = 0.5 * math.erfc(z / math.sqrt(2))
```

This uses only the Python standard library (`math.erfc`) — no scipy required.

**Degenerate case:**

When `σ = 0` (all sites are perfectly balanced, or only a single allele is
observed), every possible path has the same score. In this case `z = 0` and
`p_analytical = 0.5` — the haplotype is no better than random, which is the
correct interpretation.

---

## Permutation p-value

The analytical approximation rests on the CLT, which requires a reasonable number
of sites and roughly well-behaved per-site distributions. For **short regions**
(< ~10 variant sites) or **strongly skewed** allele frequencies the normal
approximation can be inaccurate.

The permutation test constructs a null distribution empirically:

1. For each permutation:
   - At every site *i*, draw one allele independently at random with probability
     proportional to the observed frequencies `p(·, i)`.
   - Compute the null score: `s = Σ_i log10( p(drawn allele, i) )`.

2. Count how many permutations score ≥ the observed path score `hp`.

3. Apply the **Laplace (add-one) correction** to avoid a p-value of exactly 0:

```
p_permutation = (n_extreme + 1) / (B + 1)
```

where *B* is the number of permutations and *n_extreme* is the count of
permutations that matched or exceeded the observed score.

**Practical guidance:**

| B (permutations) | Smallest reportable p | Notes |
|---|---|---|
| 100 | ~0.01 | Fast; rough estimates only |
| 1 000 | ~0.001 | Good for exploratory filtering (`--max-p 0.05`) |
| 10 000 | ~0.0001 | Recommended for publication-quality results |

Use `--permutations 1000` as a default starting point. The permutation test is
embarrassingly parallel per-site so runtime scales linearly with B.

---

## Choosing between analytical and permutation

| Situation | Recommendation |
|---|---|
| Quick exploratory run | Analytical (default, zero overhead) |
| Short regions (< 10 sites) | Permutation (CLT may not hold) |
| Strongly skewed frequencies (one allele > 95 %) | Permutation |
| Publishing / reporting filtered results | Permutation with B ≥ 10 000 |
| Large GTF runs with many genes | Analytical for initial filtering, permutation on hits |

When `--permutations > 0` is set, the CLI filters on `p_permutation` (not
`p_analytical`) when `--max-p` is applied. Both are always reported in the
FASTA header.

---

## Cross-region comparison

The raw `log10p` score is **not** comparable between regions of different lengths
or different allele frequency profiles — a longer gene will always produce a more
negative score simply because more sites are multiplied together.

The **Z-score** and **p-value** are normalised by the null distribution specific
to each region, making them suitable for cross-region comparison:

- **Z-score**: "How many standard deviations above the null mean is this haplotype?"
  Compare Z-scores directly across genes.
- **p-value**: The probability that a random sequence would score as well.
  Lower p = stronger evidence. Comparable across regions.

**Example:** A Z-score of 3.0 from a 5-site region and a Z-score of 2.0 from
a 50-site region both have the same meaning relative to their respective nulls.
The 5-site result is actually the stronger signal on the Z-scale.

---

## Interaction with truncated paths

When `generate_path` hits a coverage gap mid-traversal and returns a **truncated**
path, `score_haplotype` is called on however many sites were traversed.

The null distribution (`μ`, `σ`) is constructed **only over the traversed sites**,
not the full region. This means:

- The Z-score and p-value are valid *for the partial sequence that was recovered*.
- They do **not** reflect the probability that the complete haplotype would be
  well-supported.
- Truncated paths should be interpreted with extra caution regardless of their
  p-value: a partial path with a small p is a good match to the data *in the
  region it covers*, but the unobserved tail is unknown.

The `TRUNCATED` flag in the FASTA header and the `sites=M/N` field together make
the partial nature of the path explicit. Use `--min-completeness` to filter these
out automatically.

---

## Assumptions and limitations

| Assumption | Effect of violation |
|---|---|
| **Independence across sites** — the null treats each site as independent | Conservative (null is easier to beat): real haplotypes that respect linkage disequilibrium will score higher than the null predicts, giving smaller p-values. This is a *safe* direction for filtering. |
| **CLT normality** — the analytical p-value assumes `S_null` is approximately normal | May be inaccurate for < ~5 sites or very skewed distributions. Use permutation testing for short regions. |
| **Stationarity** — allele frequencies are estimated from the full read set | After reweighting (peeling), the effective frequencies for the second and subsequent haplotypes differ from the original. `score_haplotype` always uses `original_hansel` (the unweighted graph), so the null is constructed from the same baseline for all haplotypes. This is intentional: it measures absolute fit to the data, not fit to the residual graph. |
| **No multiple-testing correction** | When running many genes (e.g. all CDS in a metagenome), p-values should be interpreted in aggregate. Consider Bonferroni or FDR correction if reporting per-gene significance. |

---

## Quick reference: score fields

| Field | Symbol | Interpretation |
|---|---|---|
| `hp_original` | *hp* | Σ log₁₀ p(chosen allele at each site). More negative = lower probability. |
| `baseline` | *μ* | Expected null score. Depends on region length and allele frequencies. |
| `baseline_sd` | *σ* | Standard deviation of null score. |
| `z_score` | *z* | (hp − μ) / σ. Dimensionless. Higher = better supported. |
| `p_analytical` | *p* | P(random path scores ≥ hp). Small = unlikely by chance. |
| `p_permutation` | *p̂* | Empirical version of p_analytical. More reliable for short regions. |
| `n_traversed` | *M* | Number of variant sites included in the score (= full path length − 1). |
