#!/usr/bin/env python3
"""Generate toy example data for hansel_gretel.

This script creates a self-contained worked example:

  genome.fasta     – 4000 bp synthetic reference with 10 annotated genes
  annotation.gff   – GFF3 annotation (CDS features, Prokka-style)
                     Eight genes on the + strand, two (nifH, nirK) on the
                     - strand to demonstrate strand-aware haplotype output.
  reads.bam        – sorted, indexed BAM (~30x coverage, 2 co-existing
                     haplotypes in 6 of the 10 genes)

Run from the example/ directory:

    python3 generate.py

Then follow the walkthrough in README.md.
"""

import os
import random
import pysam

# ── Reproducibility ──────────────────────────────────────────────────────────
random.seed(42)

# ── Constants ────────────────────────────────────────────────────────────────
OUT_DIR   = os.path.dirname(os.path.abspath(__file__))
CONTIG    = "mock_contig"
GENOME_LEN = 4000
READ_LEN  = 150
MAPQ      = 60
BASEQ_CHR = "I"   # ASCII 73 → Phred 40

# ── 1. Genome ─────────────────────────────────────────────────────────────────
# Start with a random nucleotide sequence.
BASES = "ACGT"
genome = list("".join(random.choices(BASES, k=GENOME_LEN)))

# ── 2. Gene catalogue ────────────────────────────────────────────────────────
# (gene_name, start_0based, end_exclusive, product_description, strand)
# nifH and nirK are annotated on the - strand to demonstrate that
# hansel-haplotype reverse-complements their output sequences automatically.
GENES = [
    ("narG",  100,  400, "nitrate reductase alpha subunit",                "+"),
    ("fdhA",  500,  750, "formate dehydrogenase subunit alpha",             "+"),
    ("mcrA",  850, 1100, "methyl-coenzyme M reductase subunit alpha",       "+"),
    ("dsrA", 1200, 1450, "dissimilatory sulfite reductase subunit alpha",   "+"),
    ("amoA", 1550, 1800, "ammonia monooxygenase subunit A",                 "+"),
    ("pmoA", 1900, 2150, "particulate methane monooxygenase subunit A",     "+"),
    ("mmoX", 2250, 2500, "soluble methane monooxygenase hydroxylase subunit", "+"),
    ("nifH", 2600, 2850, "nitrogenase iron protein",                        "-"),
    ("nirK", 2950, 3200, "copper-containing nitrite reductase",              "-"),
    ("norB", 3300, 3550, "nitric-oxide reductase subunit B",                "+"),
]

# ── 3. Haplotype SNPs ────────────────────────────────────────────────────────
# Format: { gene_name: [(rel_pos_0based, hapA_allele, hapB_allele), ...] }
#
# Consecutive SNPs are spaced ≤ 110 bp apart so a 150 bp read can span
# any adjacent pair.  Genes with an empty list are invariant (one haplotype).
SNPS = {
    "narG": [(30, "A", "C"), (100, "G", "T"), (170, "A", "C")],  # 3 SNPs
    "fdhA": [(40, "C", "T"), (110, "A", "G"), (180, "G", "A")],  # 3 SNPs
    "mcrA": [(40, "T", "C"), (120, "A", "G")],                    # 2 SNPs
    "dsrA": [],                                                     # invariant
    "amoA": [(35, "G", "A"), (115, "C", "T")],                    # 2 SNPs
    "pmoA": [],                                                     # invariant
    "mmoX": [(30, "A", "T"), (100, "G", "C"), (170, "T", "A")],  # 3 SNPs
    "nifH": [],                                                     # invariant
    "nirK": [(40, "C", "G"), (110, "A", "T")],                    # 2 SNPs
    "norB": [],                                                     # invariant
}

# Bake haplotype-A alleles into the reference sequence.
# HapA is the "dominant" / reference-like strain.
for name, start, _, _, _ in GENES:
    for rel, a_allele, _ in SNPS[name]:
        genome[start + rel] = a_allele

genome_str = "".join(genome)

# ── 4. Write FASTA ───────────────────────────────────────────────────────────
fasta_path = os.path.join(OUT_DIR, "genome.fasta")
with open(fasta_path, "w") as fh:
    fh.write(f">{CONTIG}\n")
    for i in range(0, GENOME_LEN, 60):
        fh.write(genome_str[i : i + 60] + "\n")
print(f"[generate] Wrote {fasta_path}")

# ── 5. Write GFF3 ────────────────────────────────────────────────────────────
gff_path = os.path.join(OUT_DIR, "annotation.gff")
with open(gff_path, "w") as fh:
    fh.write("##gff-version 3\n")
    fh.write(f"##sequence-region {CONTIG} 1 {GENOME_LEN}\n")
    for name, start, end, product, strand in GENES:
        # GFF3 coordinates are 1-based, inclusive
        fh.write(
            f"{CONTIG}\texample\tCDS\t{start + 1}\t{end}\t.\t{strand}\t0\t"
            f"ID=cds_{name};Name={name};product={product}\n"
        )
print(f"[generate] Wrote {gff_path}")

# ── 6. Build synthetic reads ─────────────────────────────────────────────────

def hap_seq(base_genome, gene_name, gene_start, hap, read_start, rlen):
    """Return the read sequence for the given haplotype."""
    seq = list(base_genome[read_start : read_start + rlen])
    for rel, a_allele, b_allele in SNPS[gene_name]:
        abs_pos = gene_start + rel
        if read_start <= abs_pos < read_start + rlen:
            seq[abs_pos - read_start] = a_allele if hap == "A" else b_allele
    return "".join(seq)


bam_header = pysam.AlignmentHeader.from_dict({
    "HD": {"VN": "1.6", "SO": "unsorted"},
    "SQ": [{"SN": CONTIG, "LN": GENOME_LEN}],
})

all_reads = []
read_idx  = 0

for gene_name, gene_start, gene_end, _, _strand in GENES:
    gene_len      = gene_end - gene_start
    has_haplotypes = len(SNPS[gene_name]) >= 2

    # Tile read start positions so reads cover the whole gene.
    # We start slightly before the gene to ensure full coverage of the first SNP.
    tile_start = max(0, gene_start - 20)
    tile_end   = gene_start + gene_len - READ_LEN + 1  # last valid full-read start
    tile_step  = 10

    starts = list(range(tile_start, tile_end + 1, tile_step))
    if not starts:
        starts = [tile_start]

    haplotypes = ["A", "B"] if has_haplotypes else ["A"]
    # Use more copies for invariant genes to keep similar depth
    copies_per_tile = 2 if has_haplotypes else 4

    for hap in haplotypes:
        for rs in starts:
            rlen = min(READ_LEN, GENOME_LEN - rs)
            if rlen < 50:
                continue
            seq = hap_seq(genome_str, gene_name, gene_start, hap, rs, rlen)
            for cp in range(copies_per_tile):
                a = pysam.AlignedSegment(bam_header)
                a.query_name      = f"r{read_idx:06d}_{gene_name}_{hap}_{rs}"
                a.query_sequence  = seq
                a.flag            = 0
                a.reference_id    = 0
                a.reference_start = rs
                a.mapping_quality = MAPQ
                a.cigar           = [(0, rlen)]
                a.query_qualities = pysam.qualitystring_to_array(BASEQ_CHR * rlen)
                all_reads.append(a)
                read_idx += 1

print(f"[generate] Generated {read_idx} reads")

# ── 7. Write, sort, and index BAM ────────────────────────────────────────────
unsorted_path = os.path.join(OUT_DIR, "_unsorted.bam")
sorted_path   = os.path.join(OUT_DIR, "reads.bam")

with pysam.AlignmentFile(unsorted_path, "wb", header=bam_header) as fh:
    for r in all_reads:
        fh.write(r)

pysam.sort("-o", sorted_path, unsorted_path)
pysam.index(sorted_path)
os.remove(unsorted_path)

print(f"[generate] Wrote {sorted_path} (+ .bai index)")
print()
print("Example data ready.  See README.md for the walkthrough.")
