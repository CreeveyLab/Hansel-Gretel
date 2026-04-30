"""Tests for hansel.bam.load_from_bam.

Synthetic BAM files are built programmatically in-memory using pysam so
that no external data files are required.  Each test writes a temporary
BAM (+ index) to a temp directory and then exercises load_from_bam.
"""

import os
import tempfile

import pytest
import pysam

from hansel_gretel import load_from_bam


# ---------------------------------------------------------------------------
# Helpers to build synthetic BAM data
# ---------------------------------------------------------------------------

_CONTIG = "chr1"
_CONTIG_LEN = 1000


def _make_header():
    return pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": _CONTIG, "LN": _CONTIG_LEN}],
    })


def _make_read(name, seq, ref_start, header, mapq=60):
    """Create a simple fully-matched read at *ref_start*."""
    a = pysam.AlignedSegment(header)
    a.query_name = name
    a.query_sequence = seq
    a.flag = 0
    a.reference_id = 0
    a.reference_start = ref_start
    a.mapping_quality = mapq
    a.cigar = [(0, len(seq))]  # M only
    a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    return a


def _write_bam(reads, tmp_dir):
    """Write *reads* to a sorted, indexed BAM; return the path."""
    unsorted = os.path.join(tmp_dir, "unsorted.bam")
    sorted_bam = os.path.join(tmp_dir, "sorted.bam")

    header = _make_header()
    with pysam.AlignmentFile(unsorted, "wb", header=header) as fh:
        for r in reads:
            fh.write(r)

    pysam.sort("-o", sorted_bam, unsorted)
    pysam.index(sorted_bam)
    return sorted_bam


# ---------------------------------------------------------------------------
# Test fixtures
# ---------------------------------------------------------------------------

def _two_haplotype_reads(header):
    """
    Two haplotypes spanning two SNP sites at positions 100 and 200.

    Haplotype A: ref_pos 100 = 'A', ref_pos 200 = 'A'
    Haplotype B: ref_pos 100 = 'C', ref_pos 200 = 'C'

    All reads are 151 bp starting at reference position 50, so they cover
    reference positions 50–200 inclusive.  Index 50 within the read maps to
    ref_pos 100; index 150 maps to ref_pos 200.
    """
    reads = []
    # Haplotype A — all 'A', length 151
    for i in range(10):
        seq = "A" * 151
        reads.append(_make_read("hapA_{:02d}".format(i), seq, 50, header))
    # Haplotype B — 'C' at indices 50 and 150, 'A' elsewhere, length 151
    for i in range(10):
        seq = "A" * 50 + "C" + "A" * 99 + "C"
        reads.append(_make_read("hapB_{:02d}".format(i), seq, 50, header))
    return reads


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

class TestLoadFromBam:

    def test_two_haplotypes_finds_variant_sites(self):
        """Two haplotypes → two variant sites with correct alleles."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            hansel_obj, sites = load_from_bam(
                bam,
                min_depth=5,
                min_allele_freq=0.01,
                min_mapq=0,
                min_baseq=0,
            )

        assert len(sites) == 2, "Expected exactly 2 variant sites"

        ref_positions = {s["ref_pos"] for s in sites}
        assert 100 in ref_positions
        assert 200 in ref_positions

        for site in sites:
            assert "A" in site["alleles"]
            assert "C" in site["alleles"]

    def test_two_haplotypes_observations_recorded(self):
        """Pairwise co-occurrences are added to the Hansel matrix."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            hansel_obj, sites = load_from_bam(
                bam,
                min_depth=5,
                min_allele_freq=0.01,
                min_mapq=0,
                min_baseq=0,
            )

        # A-A co-occurrence (haplotype A reads)
        aa = hansel_obj.get_observation("A", "A", 1, 2)
        # C-C co-occurrence (haplotype B reads)
        cc = hansel_obj.get_observation("C", "C", 1, 2)
        # Cross-haplotype observations should be 0
        ac = hansel_obj.get_observation("A", "C", 1, 2)

        assert aa >= 1, "Expected A-A co-occurrences"
        assert cc >= 1, "Expected C-C co-occurrences"
        assert ac == 0, "Expected no A-C cross observations"

    def test_n_slices_incremented(self):
        """n_slices equals the number of reads that span at least 2 sites."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            hansel_obj, _ = load_from_bam(
                bam,
                min_depth=5,
                min_allele_freq=0.01,
                min_mapq=0,
                min_baseq=0,
            )

        # All 20 reads span both variant sites
        assert hansel_obj.n_slices == 20

    def test_single_haplotype_raises_no_sites(self):
        """All reads identical → no variant sites → ValueError."""
        header = _make_header()
        reads = [
            _make_read("read_{:02d}".format(i), "A" * 150, 50, header)
            for i in range(20)
        ]

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            with pytest.raises(ValueError, match="No variant sites"):
                load_from_bam(
                    bam,
                    min_depth=5,
                    min_allele_freq=0.01,
                    min_mapq=0,
                    min_baseq=0,
                )

    def test_min_allele_freq_filters_low_frequency_allele(self):
        """A rare allele below min_allele_freq does not make a site variant."""
        header = _make_header()
        reads = []
        # 19 reads with 'A' at position 100, 1 read with 'C' (5 % frequency)
        for i in range(19):
            reads.append(_make_read("A_{:02d}".format(i), "A" * 150, 50, header))
        reads.append(_make_read("C_00", "A" * 50 + "C" + "A" * 99, 50, header))

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)

            # With 10 % threshold the single-C read is filtered → no sites
            with pytest.raises(ValueError, match="No variant sites"):
                load_from_bam(
                    bam,
                    min_depth=5,
                    min_allele_freq=0.10,
                    min_mapq=0,
                    min_baseq=0,
                )

            # With 1 % threshold the C survives and a site is found,
            # but only one site exists → still no pairwise obs → no graph,
            # but load_from_bam should raise because only 1 variant site means
            # the Hansel graph is trivial (no pairs).  Actually the function
            # returns if len(sites) >= 1, so we just check sites is non-empty.
            # Re-read: the function raises only when len(sites)==0.
            hansel_obj, sites = load_from_bam(
                bam,
                min_depth=5,
                min_allele_freq=0.01,
                min_mapq=0,
                min_baseq=0,
            )
            assert len(sites) == 1

    def test_window_limits_pairs(self):
        """window=0 means only adjacent site pairs; no observations for gap>0."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)

            # window=0: only pairs where sj-si <= 0, i.e. no pairs at all
            hansel_obj, sites = load_from_bam(
                bam,
                min_depth=5,
                min_allele_freq=0.01,
                min_mapq=0,
                min_baseq=0,
                window=0,
            )

        assert hansel_obj.n_crumbs == 0

    def test_returns_contig_and_ref_pos(self):
        """Each site dict contains 'contig' and 'ref_pos' keys."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            _, sites = load_from_bam(
                bam,
                min_depth=5,
                min_allele_freq=0.01,
                min_mapq=0,
                min_baseq=0,
            )

        for site in sites:
            assert "contig" in site
            assert "ref_pos" in site
            assert "alleles" in site
            assert site["contig"] == _CONTIG
