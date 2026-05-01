# Crumbs File: Format, Design, and Usage

This document describes the crumbs file — a pre-built, indexed observation store
that decouples BAM scanning from haplotype reconstruction.

---

## Contents

- [Motivation](#motivation)
- [When to use crumbs vs. BAM directly](#when-to-use-crumbs-vs-bam-directly)
- [File format](#file-format)
  - [Schema](#schema)
  - [Blob encoding](#blob-encoding)
- [Size estimates](#size-estimates)
- [Build parameters](#build-parameters)
- [Query behaviour](#query-behaviour)
- [Design trade-offs](#design-trade-offs)

---

## Motivation

The standard `hansel-haplotype` workflow re-reads the BAM for every region it
processes. When running across all CDS features in a GFF annotation, this means
two BAM traversals (pileup + read fetch) per feature. For a BAM on network or HPC
scratch storage with thousands of annotated genes, this repeated random I/O
dominates runtime.

The crumbs file separates the two concerns:

- **Build** (`hansel-crumbs`) — one sequential scan of the entire BAM, writing all
  variant sites and read-level observations to a compact indexed SQLite database.
- **Query** (`hansel-haplotype --crumbs`) — fast indexed slice of the crumbs file
  for any region, building the Hansel matrix entirely in memory. The BAM is never
  read again.

This is analogous to the relationship between a BAM file and its BAI index: pay
the indexing cost once, then query cheaply and repeatedly.

---

## When to use crumbs vs. BAM directly

| Scenario | Recommendation |
|---|---|
| Targeted query of one or a few regions | BAM directly — BAI random access is fast, crumbs build overhead is unnecessary |
| Genome-wide run across all CDS features | Crumbs — one scan replaces N × 2 regional scans |
| Re-running with different `--window`, `--n-haplotypes`, or `--max-p` | Crumbs — the BAM is not re-read; parameters are applied at query time |
| BAM on fast local NVMe storage | Either; the I/O advantage of crumbs is smaller |
| BAM on network or HPC scratch storage | Crumbs — sequential scan is far faster than repeated random seeks |
| Exploratory analysis across many parameter combinations | Crumbs — build once, explore freely |

---

## File format

The crumbs file is a standard SQLite 3 database. No external libraries beyond the
Python standard library (`sqlite3`) are required to read or write it.

### Schema

```sql
-- Build-time parameters and statistics
CREATE TABLE meta (
    key   TEXT PRIMARY KEY,
    value TEXT
);

-- One row per variant site discovered by the pileup scan
CREATE TABLE sites (
    site_id  INTEGER PRIMARY KEY,   -- 0-based, genome-wide sequential index
    contig   TEXT    NOT NULL,      -- reference contig / chromosome name
    ref_pos  INTEGER NOT NULL,      -- 0-based reference coordinate
    alleles  TEXT    NOT NULL       -- JSON object: {"A": count, "G": count, ...}
);
CREATE INDEX idx_sites_region ON sites (contig, ref_pos);

-- One row per informative read (spans ≥2 variant sites)
CREATE TABLE read_obs (
    read_id     INTEGER PRIMARY KEY, -- internal sequential counter; not the read name
    min_site_id INTEGER NOT NULL,    -- smallest site_id this read overlaps
    max_site_id INTEGER NOT NULL,    -- largest site_id this read overlaps
    obs_blob    BLOB    NOT NULL     -- packed binary observations (see below)
);
CREATE INDEX idx_read_obs_range ON read_obs (min_site_id, max_site_id);
```

**`meta` keys written at build time:**

| Key | Description |
|---|---|
| `bam_path` | Path to the source BAM file |
| `region` | Region string used at build time, or empty string for whole-file |
| `min_depth` | Minimum pileup depth used to call variant sites |
| `min_allele_freq` | Minimum per-allele frequency used to call variant sites |
| `min_mapq` | Minimum mapping quality filter applied to reads |
| `min_baseq` | Minimum base quality filter applied at pileup columns |
| `n_sites` | Total number of variant sites written |
| `n_reads` | Total number of informative reads written |

### Blob encoding

Each row in `read_obs` stores all observations for one read in a single binary
blob rather than one row per observation. This reduces row count by a factor equal
to the average number of variant sites per read (~3–5× for typical short-read data)
and eliminates one of the two large indexes from the earlier design.

**Format:** each observation occupies exactly **5 bytes**:

```
Bytes 0–3  : site_id as a 4-byte big-endian unsigned integer (uint32)
Byte  4    : allele as a single ASCII byte (e.g. 0x41 = 'A', 0x47 = 'G')
```

All observations for a read are concatenated in ascending `site_id` order. A blob
for a read spanning 3 variant sites is therefore 15 bytes.

**Example** — a read carrying A at site 42, G at site 107, and C at site 203:

```
00 00 00 2A 41  (site_id=42,  allele='A')
00 00 00 6B 47  (site_id=107, allele='G')
00 00 00 CB 43  (site_id=203, allele='C')
```

The Python `struct` format for unpacking one observation is `">I"` (4-byte
big-endian uint32) followed by a single byte read as `chr(blob[i*5 + 4])`.

---

## Size estimates

The dominant factor is the number of rows in `read_obs`, which equals the number
of reads that span at least two variant sites. Each row stores a fixed overhead
(~50 bytes for the SQLite B-tree row plus index entry) plus 5 bytes per
observation in the blob.

| Dataset | BAM size | Variant sites | Informative reads | Crumbs file (approx.) |
|---|---|---|---|---|
| Single strain, high coverage | ~1 GB | ~20 K | ~1–2 M | ~100–200 MB |
| Small mixed metagenome | ~10 GB | ~200 K | ~10–20 M | ~700 MB – 1.5 GB |
| Large diverse metagenome | ~50 GB | ~1–5 M | ~50–200 M | ~4–15 GB |

The crumbs file is typically **5–15× smaller** than the source BAM because it
stores only the variant-site observations extracted from reads, not the full
aligned sequence data.

**Compression note:** the crumbs file compresses very well (sequential integer
`site_id` values, 4-character `allele` alphabet). Applying `zstd` or `gzip` after
building typically achieves an additional 5–8× reduction. However, compressing the
whole file removes the ability to do indexed region queries — you would need to
decompress to a temporary file before use. For most use cases the uncompressed
SQLite file is the right choice.

---

## Build parameters

Build-time parameters control which sites and reads are included in the crumbs
file. Once built, these cannot be changed without rebuilding.

| Parameter | Default | Effect |
|---|---|---|
| `--min-depth` | 5 | Lower → more variant sites; larger crumbs file |
| `--min-af` | 0.01 | Lower → more variant sites and more reads qualify |
| `--min-mapq` | 20 | Lower → more reads included; larger crumbs file |
| `--min-baseq` | 20 | Applied during pileup only; does not affect read_obs size directly |

**`--window` is not a build parameter.** It is applied at query time in
`load_from_crumbs`, so you can change it freely between runs without rebuilding.
Build with the most permissive settings you expect to need (or the defaults) and
filter at query time.

---

## Query behaviour

When `load_from_crumbs(crumbs_path, region, window, L)` is called:

1. **Site lookup** — a single indexed query fetches all rows from `sites` where
   `contig = ?` and `ref_pos` falls within the region. These become the local site
   catalogue (same structure as returned by `load_from_bam`).

2. **Read lookup** — a range query on the `idx_read_obs_range` index fetches all
   rows from `read_obs` where `min_site_id <= max_site_in_region` and
   `max_site_id >= min_site_in_region`. This is a superset of the reads that
   contribute to the region — it may include reads whose observations lie partly
   outside the region.

3. **Blob filtering** — each blob is unpacked in Python and observations are
   filtered to only those `site_id` values that appear in the region's site set.
   Reads that have fewer than 2 observations remaining after filtering are
   discarded.

4. **Matrix construction** — pairwise observations are emitted for every pair of
   sites spanned by each surviving read (subject to `window`), populating the
   Hansel matrix identically to `load_from_bam`.

The result is a `(hansel_obj, sites)` pair with the same interface as
`load_from_bam` — all downstream code (Gretel traversal, scoring, reweighting)
is unchanged.

**Region string requirement:** `load_from_crumbs` requires a full
`contig:start-stop` region string. Whole-genome queries are not supported through
the crumbs interface (use `load_from_bam` for that case).

---

## Design trade-offs

### Why SQLite?

SQLite is part of the Python standard library — no additional dependencies are
required. It provides:
- Indexed range queries on `(min_site_id, max_site_id)` and `(contig, ref_pos)`
- ACID writes during the build phase (batch commits every 10 000 reads)
- A single portable file that can be inspected with standard tools (`sqlite3` CLI,
  DB Browser for SQLite, pandas `read_sql`, etc.)

### Why packed blobs rather than one row per observation?

An earlier design stored one row per (read, site, allele) observation with two
indexes. The packed blob design reduces the row count by ~3–5× (one row per read
instead of per observation), eliminates one index entirely, and keeps the
range-query index small (three integer columns per row rather than three integer
columns per observation).

The trade-off is that blob filtering happens in Python rather than SQL. For typical
region queries this is negligible — the blob unpacking and filtering loop is fast,
and the dominant cost is the SQLite I/O, which is the same in both designs.

### Why not store the Hansel matrix directly?

The Hansel matrix uses local position indices (1 to N for N variant sites in a
region). A pre-built matrix is therefore inherently region-scoped — you would still
need one matrix file per region. Additionally, the matrix scales as O(A² × N²)
where A = number of symbols: a genome-wide matrix is impractical in memory, and
per-region matrices do not allow `window` or filtering parameters to be changed
without rebuilding.

The crumbs file stores the raw observations (the input to the matrix), which are
region-agnostic and parameter-agnostic. Any valid Hansel matrix for any sub-region
of the crumbs file can be constructed in seconds.
