"""Tests for hansel.bam.load_from_bam.

Synthetic BAM files are built programmatically in-memory using pysam so
that no external data files are required.  Each test writes a temporary
BAM (+ index) to a temp directory and then exercises load_from_bam.
"""

import os
import tempfile
from types import SimpleNamespace

import pytest
import pysam

from hansel_gretel import load_from_bam, generate_path, reweight_hansel_from_path, score_haplotype
from hansel_gretel import detect_breakpoints, extract_segment_hansel
from hansel_gretel.hansel import Hansel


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


def _make_mate_pair(name, seq1, start1, seq2, start2, header, mapq=60):
    """Create two properly-paired reads representing one DNA fragment.

    *seq1*/*start1* is mate 1 (forward strand, leftmost); *seq2*/*start2* is
    mate 2 (reverse strand). Both carry the same query name and correct
    paired-flag/mate-position fields so that ``_populate_hansel``'s
    QNAME-based mate matching (see ``bam.py``) recognises them as a pair.
    """
    a = _make_read(name, seq1, start1, header, mapq=mapq)
    a.is_paired = True
    a.is_proper_pair = True
    a.is_read1 = True
    a.next_reference_id = 0
    a.next_reference_start = start2
    a.mate_is_reverse = True

    b = _make_read(name, seq2, start2, header, mapq=mapq)
    b.is_paired = True
    b.is_proper_pair = True
    b.is_read2 = True
    b.is_reverse = True
    b.next_reference_id = 0
    b.next_reference_start = start1

    return [a, b]


def _write_bam(reads, tmp_dir, header=None):
    """Write *reads* to a sorted, indexed BAM; return the path.

    *header* defaults to the standard single-contig ``chr1`` header used by
    most tests in this module. Pass an explicit header (matching whatever
    header the *reads* were constructed against) for tests that need a
    different reference, e.g. a colon-containing contig name.
    """
    unsorted = os.path.join(tmp_dir, "unsorted.bam")
    sorted_bam = os.path.join(tmp_dir, "sorted.bam")

    if header is None:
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

def _backward_only_recoverable_reads(header):
    """Two haplotypes spanning four SNP sites, engineered so that the third
    site's FORWARD-adjacent pairing (with the fourth site) has zero jointly-
    spanning reads, while its BACKWARD-adjacent pairing (with the second
    site) has plenty -- the real-world failure mode this fix addresses
    (confirmed on a real 2026 WGS metagenomic dataset: a SNP 226bp from its
    neighbour, further apart than the read length, left a well-covered site
    completely unreachable because `get_counts_at` only ever checked the
    forward direction).

    Layout (haplotype A all 'A', haplotype B 'C' at every SNP position):
      site1 @ ref_pos 100
      site2 @ ref_pos 200
      site3 @ ref_pos 300
      site4 @ ref_pos 450

    Group 1 (ref 50-200):  jointly spans site1+site2.  Not site3 or site4.
    Group 2 (ref 150-300): jointly spans site2+site3.  Not site1 or site4.
    Group 3 (ref 375-525): covers site4 alone.  Not site1, site2 or site3.

    No read anywhere spans both site3 (ref 300) and site4 (ref 450) -- the
    (site3, site4) pairing that `get_counts_at`'s original, forward-only
    logic would need to recognise site3 as a candidate at all.
    """
    reads = []

    def _hap_pair(label, start, length, snp_offsets):
        """length-bp reads starting at *start*; 'A' reads all-A, 'C' reads
        'C' at each of *snp_offsets* (0-based offsets into the read)."""
        group = []
        for i in range(10):
            seq = "A" * length
            group.append(_make_read(f"{label}_A_{i:02d}", seq, start, header))
        for i in range(10):
            seq = list("A" * length)
            for off in snp_offsets:
                seq[off] = "C"
            group.append(_make_read(f"{label}_C_{i:02d}", "".join(seq), start, header))
        return group

    # Group 1: ref 50-200 (151bp), site1 at offset 50, site2 at offset 150
    reads += _hap_pair("g1", 50, 151, [50, 150])
    # Group 2: ref 150-300 (151bp), site2 at offset 50, site3 at offset 150
    reads += _hap_pair("g2", 150, 151, [50, 150])
    # Group 3: ref 375-525 (151bp), site4 at offset 75 -- standalone
    reads += _hap_pair("g3", 375, 151, [75])

    return reads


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
            hansel_obj, sites, _ = load_from_bam(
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
            hansel_obj, sites, _ = load_from_bam(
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
            hansel_obj, _, __ = load_from_bam(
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
            hansel_obj, sites, _ = load_from_bam(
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
            hansel_obj, sites, _ = load_from_bam(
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
            _, sites, __ = load_from_bam(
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


# ---------------------------------------------------------------------------
# Regression tests: region strings with a colon embedded in the contig name
# (e.g. "asm:bin@contig_1", a pattern produced by some assembly/binning
# tools). A naive left-to-right split on ":" truncates the contig name and
# either crashes or silently misparses the coordinates. See bam.py's
# _parse_region_to_fetch_kwargs, which splits from the right instead.
# ---------------------------------------------------------------------------

_COLON_CONTIG = "asm:bin_NA@contig_1"
_COLON_CONTIG_LEN = 1000


def _make_colon_header():
    return pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": _COLON_CONTIG, "LN": _COLON_CONTIG_LEN}],
    })


class TestRegionStringWithColonInContigName:

    def test_region_mode_finds_same_sites_as_whole_file_mode(self):
        """A region string built from a colon-containing contig name must
        parse to the same variant sites as scanning the whole file."""
        header = _make_colon_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp, header=header)

            _, whole_file_sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

            region = "{}:1-{}".format(_COLON_CONTIG, _COLON_CONTIG_LEN)
            _, region_sites, _ = load_from_bam(
                bam, region=region,
                min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        assert len(whole_file_sites) == 2
        assert len(region_sites) == 2, (
            "Region string with a colon-containing contig name lost or "
            "misparsed the variant sites found in whole-file mode"
        )

        whole_file_positions = {s["ref_pos"] for s in whole_file_sites}
        region_positions = {s["ref_pos"] for s in region_sites}
        assert region_positions == whole_file_positions

        for site in region_sites:
            assert site["contig"] == _COLON_CONTIG, (
                "Contig name was truncated by region-string parsing"
            )

    def test_region_mode_does_not_raise(self):
        """Loading with a colon-containing-contig region string must not
        raise (regression for the pysam.pileup(region=...) crash path)."""
        header = _make_colon_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp, header=header)
            region = "{}:1-{}".format(_COLON_CONTIG, _COLON_CONTIG_LEN)
            # Should not raise ValueError("too many values to unpack ...")
            load_from_bam(
                bam, region=region,
                min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

    def test_build_segment_seq_parses_colon_contig_region(self):
        """_build_segment_seq (the segmented-reconstruction CLI helper) must
        also rsplit on ":", not split -- it postdates the original fix (it
        was added by the segment-haplotypes feature, which was written
        before that fix existed) and was found, on rebasing the two
        together, to still use the old split(":", 1), silently falling
        back to an unpadded, un-N-masked short sequence instead of the
        full-region-length output with other positions masked.

        With the fix, the output must be the FULL region length (proving
        the region string parsed correctly), not just the length of the
        traversed path.
        """
        from hansel_gretel.cli.greedy_haplotype import _build_segment_seq

        header = _make_colon_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp, header=header)
            h, sites, consensus = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, probs, _ = generate_path(len(sites), h, original_h)
        assert path is not None

        region = "{}:1-{}".format(_COLON_CONTIG, _COLON_CONTIG_LEN)
        seq = _build_segment_seq(path, sites, sites, consensus, region)

        assert len(seq) == _COLON_CONTIG_LEN, (
            "expected the full region length (parsing succeeded); got a "
            f"length of {len(seq)}, consistent with the old split(':', 1) "
            "bug silently falling back to the bare traversed-path length"
        )

    def test_count_reads_handles_colon_contig_region(self):
        """_count_reads passes region_str straight to pysam's own
        bam.count(region=...), which does its own left-to-right colon split
        internally -- completely bypassing hansel-gretel's rsplit-based
        parsing, since this call never goes through load_from_bam at all.

        Found via a real pipeline run: every NoVariantSites region on a
        colon-containing contig crashed here with pysam's
        "ValueError: too many values to unpack (expected 2)", because
        _count_reads is called specifically inside the NoVariantSites
        handler to still report read depth for an otherwise-clean "no
        variants" result. This was never caught by earlier colon-fix tests
        because they all exercise load_from_bam, not this CLI-only helper.
        """
        from hansel_gretel.cli.greedy_haplotype import _count_reads

        header = _make_colon_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp, header=header)
            region = "{}:1-{}".format(_COLON_CONTIG, _COLON_CONTIG_LEN)
            args = SimpleNamespace(bam=bam)
            n_reads = _count_reads(args, region)

        assert n_reads == len(reads)


# ---------------------------------------------------------------------------
# Integration tests: load_from_bam → generate_path → reweight_hansel_from_path
# ---------------------------------------------------------------------------

class TestFullPipeline:

    def test_generate_path_recovers_a_haplotype(self):
        """generate_path returns a valid path of the correct length."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, probs, min_marginal = generate_path(len(sites), h, original_h)

        assert path is not None, "generate_path should return a path"
        # path[0] is the sentinel; variant symbols are path[1:]
        assert len(path) == len(sites) + 1
        seq = "".join(str(s) for s in path[1:])
        assert len(seq) == len(sites)
        assert all(b in "ACGT" for b in seq)

    def test_generate_path_returns_log_probabilities(self):
        """probs dict contains finite negative log10 values."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        _, probs, min_marginal = generate_path(len(sites), h, original_h)

        assert probs is not None
        assert "hp_current" in probs
        assert "hp_original" in probs
        assert probs["hp_current"] < 0   # log10 of a probability < 1
        assert probs["hp_original"] < 0
        assert 0.0 < min_marginal <= 1.0

    def test_two_haplotypes_are_different_after_reweighting(self):
        """Reweighting after the first path causes the second to differ."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        n = len(sites)

        path1, _, min_marginal1 = generate_path(n, h, original_h)
        assert path1 is not None
        reweight_hansel_from_path(h, path1, min_marginal1)

        path2, _, _ = generate_path(n, h, original_h)
        assert path2 is not None

        seq1 = "".join(str(s) for s in path1[1:])
        seq2 = "".join(str(s) for s in path2[1:])
        assert seq1 != seq2, "Second haplotype should differ after reweighting"

    def test_reweighting_reduces_observations(self):
        """reweight_hansel_from_path returns a positive number of spent observations."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, _, min_marginal = generate_path(len(sites), h, original_h)
        assert path is not None

        spent = reweight_hansel_from_path(h, path, min_marginal)
        assert spent > 0, "Reweighting should remove some observations"

    def test_probs_has_extended_fields(self):
        """probs dict from generate_path includes n_traversed, n_requested, truncated."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        _, probs, _ = generate_path(len(sites), h, original_h)

        assert "n_traversed" in probs
        assert "n_requested" in probs
        assert "truncated" in probs
        assert probs["n_traversed"] == len(sites)
        assert probs["n_requested"] == len(sites)
        assert probs["truncated"] is False


# ---------------------------------------------------------------------------
# Tests for score_haplotype
# ---------------------------------------------------------------------------

class TestScoreHaplotype:

    def test_returns_expected_keys(self):
        """score_haplotype dict contains all documented keys."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, _, _ = generate_path(len(sites), h, original_h)
        assert path is not None

        scores = score_haplotype(path, original_h)

        for key in ("hp_original", "baseline", "baseline_sd", "z_score",
                    "p_analytical", "p_permutation", "n_traversed"):
            assert key in scores, f"Missing key: {key}"

    def test_n_traversed_matches_path_length(self):
        """n_traversed equals the number of variant sites in the path."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, _, _ = generate_path(len(sites), h, original_h)

        scores = score_haplotype(path, original_h)
        assert scores["n_traversed"] == len(sites)
        assert scores["n_traversed"] == len(path) - 1

    def test_p_analytical_in_unit_interval(self):
        """p_analytical is a valid probability."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, _, _ = generate_path(len(sites), h, original_h)

        scores = score_haplotype(path, original_h)
        assert 0.0 <= scores["p_analytical"] <= 1.0

    def test_permutation_p_value_in_unit_interval(self):
        """p_permutation is in [0, 1] when n_permutations > 0."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, _, _ = generate_path(len(sites), h, original_h)

        scores = score_haplotype(path, original_h, n_permutations=200)
        assert scores["p_permutation"] is not None
        assert 0.0 <= scores["p_permutation"] <= 1.0

    def test_permutation_none_when_zero_permutations(self):
        """p_permutation is None when n_permutations=0 (default)."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, _, _ = generate_path(len(sites), h, original_h)

        scores = score_haplotype(path, original_h, n_permutations=0)
        assert scores["p_permutation"] is None

    def test_hp_original_matches_generate_path(self):
        """hp_original from score_haplotype matches hp_original from generate_path."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, probs, _ = generate_path(len(sites), h, original_h)

        scores = score_haplotype(path, original_h)
        assert abs(scores["hp_original"] - probs["hp_original"]) < 1e-6


# ---------------------------------------------------------------------------
# Tests for Hansel.get_counts_at's backward-pairing fallback
# ---------------------------------------------------------------------------

def _by_base(counts):
    """get_counts_at returns a dict keyed by HanselSymbol (an int subclass
    with no __eq__/__hash__ override), plus a 'total' key -- so counts["A"]
    raises KeyError even though str(key) == "A". Re-key by the display
    string for readable assertions."""
    return {str(k): v for k, v in counts.items() if k != "total"}


class TestBackwardPairingFallback:

    def test_get_counts_at_falls_back_when_forward_pairing_is_empty(self):
        """get_counts_at(site3) returns real data via the backward pairing,
        even though the forward pairing has none."""
        header = _make_header()
        reads = _backward_only_recoverable_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        assert len(sites) == 4, "expected exactly 4 discovered variant sites"

        # Confirm the engineered condition actually holds: zero reads jointly
        # span site3 and site4 (the forward pairing), so get_counts_at(3)
        # could only have found anything via the backward fallback.
        forward_obs = sum(
            h.get_observation(a, b, 3, 4)
            for a in ("A", "C", "G", "T") for b in ("A", "C", "G", "T")
        )
        assert forward_obs == 0, "test fixture assumption violated: (site3, site4) should be empty"

        counts = h.get_counts_at(3)
        assert counts["total"] > 0, (
            "get_counts_at(3) found nothing even via the backward-pairing "
            "fallback -- the forward pairing is empty by design, so this "
            "would mean site3 is unreachable, reproducing the original bug"
        )
        # Both haplotypes' alleles should be visible via the backward pairing.
        assert counts["total"] == 20
        by_base = _by_base(counts)
        assert by_base["A"] == 10
        assert by_base["C"] == 10

    def test_get_counts_at_still_uses_forward_pairing_when_present(self):
        """get_counts_at(site1) is unchanged when the forward pairing has
        data -- the fallback must never override a working forward lookup."""
        header = _make_header()
        reads = _backward_only_recoverable_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        # site1's forward pairing is (site1, site2), which Group 1 reads
        # jointly span -- real forward data exists, so nothing should
        # change here relative to the original, unpatched behaviour.
        counts = h.get_counts_at(1)
        assert counts["total"] == 20
        by_base = _by_base(counts)
        assert by_base["A"] == 10
        assert by_base["C"] == 10

    def test_site_unreachable_via_forward_alone_is_recovered(self):
        """End-to-end: generate_path reaches site3, which the original
        forward-only get_counts_at could never have selected as a
        candidate (its forward pairing with site4 has zero observations)."""
        header = _make_header()
        reads = _backward_only_recoverable_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        original_h = h.copy()
        path, probs, _ = generate_path(len(sites), h, original_h)

        assert path is not None
        assert probs["n_traversed"] >= 3, (
            "path should reach at least site3 -- without the backward-pairing "
            "fallback this would truncate at site2 (n_traversed == 2)"
        )
        # The recovered allele at site3 should be a real, haplotype-consistent
        # base (A or C, matching one of the two engineered haplotypes), not
        # an artefact of Laplace smoothing with no real evidence behind it.
        assert str(path[3]) in ("A", "C")


# ---------------------------------------------------------------------------
# Tests for get_marginal_of_at's own backward-pairing fallback
# ---------------------------------------------------------------------------

def _make_cross_pairing_matrix():
    """A hand-built 3-position matrix where position 2's FORWARD pairing
    (2,3) has data but is missing symbol 'T', while its BACKWARD pairing
    (1,2) has 'T' but not 'A' or 'C'.

    Reproduces the exact real-world crash this fixes: generate_path can
    select a candidate at a position via its BACKWARD pairing (when that
    position's forward pairing is empty -- see get_counts_at), but when
    get_marginal_of_at(candidate, position) is later called against a
    DIFFERENT matrix (as generate_path does, scoring original_hansel
    against a symbol chosen via the working, reweighted hansel) whose own
    forward pairing happens to have SOME data, the original (unfixed)
    get_marginal_of_at would KeyError: the candidate is genuinely absent
    from that pairing's own dict, even though it's observed elsewhere in
    the same matrix.
    """
    symbols = ["A", "C", "G", "T", "N", "_"]
    unsymbols = ["N", "_"]
    h = Hansel.init_matrix(symbols, unsymbols, 3)
    # pair (1,2): position 2's BACKWARD pairing -- has 'T', not 'A'/'C'
    h.add_observation("A", "T", 1, 2)
    h.add_observation("G", "T", 1, 2)
    # pair (2,3): position 2's FORWARD pairing -- has 'A'/'C', not 'T'
    h.add_observation("A", "G", 2, 3)
    h.add_observation("C", "G", 2, 3)
    return h


class TestMarginalOfAtCrossMatrixFallback:

    def test_forward_present_symbols_unaffected(self):
        """Symbols already found via the forward pairing are unchanged.

        get_marginal_of_at's `of_symbol` is documented as a HanselSymbol
        (an int under the hood, with no __eq__/__hash__ override), not a
        plain string -- `h.symbols_d[base]` gives the matching int.
        """
        h = _make_cross_pairing_matrix()
        assert h.get_marginal_of_at(h.symbols_d["A"], 2) == 1 / 2
        assert h.get_marginal_of_at(h.symbols_d["C"], 2) == 1 / 2

    def test_backward_only_symbol_does_not_raise(self):
        """A symbol absent from the forward pairing but present in the
        backward pairing is found via the backward fallback, not a
        KeyError -- this is the exact crash this fix addresses."""
        h = _make_cross_pairing_matrix()
        value = h.get_marginal_of_at(h.symbols_d["T"], 2)
        assert value == 2 / 2, (
            "T is observed twice via the backward pairing (1,2) and should "
            "be found there once the forward pairing (2,3) -- which has "
            "real data but not T -- is checked and found not to contain it"
        )

    def test_symbol_absent_from_both_pairings_returns_smoothed_value(self):
        """A symbol in neither pairing gets a smoothed, non-zero estimate
        instead of a KeyError or a literal 0.0 (which would break any
        log10(...) caller)."""
        h = _make_cross_pairing_matrix()
        value = h.get_marginal_of_at(h.symbols_d["G"], 2)
        assert 0.0 < value < 1.0


# ---------------------------------------------------------------------------
# Tests for detect_breakpoints / extract_segment_hansel (segmented
# reconstruction across true coverage gaps)
# ---------------------------------------------------------------------------

class TestDetectBreakpoints:

    def test_finds_the_one_true_gap(self):
        """_backward_only_recoverable_reads has sites 1-2-3 linked and site 4
        isolated (gap between site3 and site4) -- detect_breakpoints should
        report exactly two segments: (1,3) and (4,4)."""
        header = _make_header()
        reads = _backward_only_recoverable_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        assert len(sites) == 4
        segments = detect_breakpoints(h, len(sites))
        assert segments == [(1, 3), (4, 4)]

    def test_gap_free_region_is_one_segment(self):
        """A region with no true gaps (both sites linked by real reads)
        reports a single segment spanning the whole region -- no regression
        for the ordinary, non-segmented case."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        segments = detect_breakpoints(h, len(sites))
        assert segments == [(1, len(sites))]


class TestExtractSegmentHansel:

    def test_non_terminal_segment_preserves_pairwise_counts(self):
        """Slicing out segment (1,3) from _backward_only_recoverable_reads
        must preserve the real (1,2) and (2,3) pairwise observations
        unchanged -- extract_segment_hansel must not lose or alter evidence
        for the positions it actually covers."""
        header = _make_header()
        reads = _backward_only_recoverable_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        seg_h = extract_segment_hansel(h, 1, 3, len(sites))

        for a in ("A", "C", "G", "T"):
            for b in ("A", "C", "G", "T"):
                assert seg_h.get_observation(a, b, 1, 2) == h.get_observation(a, b, 1, 2)
                assert seg_h.get_observation(a, b, 2, 3) == h.get_observation(a, b, 2, 3)

    def test_non_terminal_segment_can_complete_a_full_traversal(self):
        """generate_path on the extracted non-terminal segment (1,3) should
        reach all 3 of its own sites -- the synthetic sentinel at the
        segment's own last position must let the path complete, not
        truncate, even though site 3 has no real forward link beyond the
        segment (there is no site 4 inside it)."""
        header = _make_header()
        reads = _backward_only_recoverable_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        seg_h = extract_segment_hansel(h, 1, 3, len(sites))
        original_seg_h = seg_h.copy()
        path, probs, _ = generate_path(3, seg_h, original_seg_h)

        assert path is not None
        assert probs["n_traversed"] == 3
        assert probs["truncated"] is False

    def test_terminal_segment_matches_full_region_behaviour(self):
        """The terminal segment (4,4) of a 4-site region behaves exactly
        like loading that same single site as its own full region.

        In this fixture, site4 is deliberately isolated (Group 3's reads
        span only that one site), and _populate_hansel discards any read
        that spans fewer than 2 variant sites -- the matrix therefore has
        zero pairwise data for site4 either way, so BOTH routes correctly
        return no haplotype. This is not a bug in extract_segment_hansel:
        a genuinely isolated single site has no co-occurrence evidence for
        Gretel's algorithm to use, however it's reached. Confirmed by
        directly querying site4's own narrow coordinate range (ref
        400-500) as a fresh, independent region load: it returns the
        identical (None, None) result.
        """
        header = _make_header()
        reads = _backward_only_recoverable_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            h, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )
            seg_h = extract_segment_hansel(h, 4, 4, len(sites))
            original_seg_h = seg_h.copy()
            seg_path, seg_probs, _ = generate_path(1, seg_h, original_seg_h)

            # Equivalent direct query: site4's own narrow region, loaded
            # completely independently of the 4-site region/segmentation.
            direct_h, direct_sites, _ = load_from_bam(
                bam, region=f"{_CONTIG}:400-500",
                min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )
            direct_original_h = direct_h.copy()
            direct_path, direct_probs, _ = generate_path(
                len(direct_sites), direct_h, direct_original_h
            )

        assert seg_path is None and seg_probs is None
        assert direct_path is None and direct_probs is None


# ---------------------------------------------------------------------------
# Tests for paired-read linkage (_populate_hansel combining both mates'
# spanned sites instead of scoring each read independently)
# ---------------------------------------------------------------------------

def _distant_sites_paired_reads(header):
    """Two haplotypes at two sites 300bp apart -- too far for a single
    100bp read to span both, but well within one fragment's insert size
    when the two mates of a pair are placed one at each site.

    site1 @ ref_pos 100 (covered only by each pair's mate 1, ref 60-160)
    site2 @ ref_pos 400 (covered only by each pair's mate 2, ref 360-460)

    Haplotype A: 'A' at both sites. Haplotype B: 'C' at both sites.
    No single mate ever spans both sites -- only the combined pair does.
    """
    reads = []
    for i in range(10):
        reads += _make_mate_pair(
            f"hapA_{i:02d}",
            "A" * 100, 60,
            "A" * 100, 360,
            header,
        )
    for i in range(10):
        seq1 = "A" * 40 + "C" + "A" * 59   # 'C' at offset 40 -> ref_pos 100
        seq2 = "A" * 40 + "C" + "A" * 59   # 'C' at offset 40 -> ref_pos 400
        reads += _make_mate_pair(
            f"hapB_{i:02d}",
            seq1, 60,
            seq2, 360,
            header,
        )
    return reads


class TestPairedReadLinkage:

    def test_distant_sites_linked_via_mate_pairing(self):
        """Two sites 300bp apart, each covered by only one mate, are
        correctly linked once both mates' spans are combined."""
        header = _make_header()
        reads = _distant_sites_paired_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            hansel_obj, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        assert len(sites) == 2
        ref_positions = {s["ref_pos"] for s in sites}
        assert ref_positions == {100, 400}

        aa = hansel_obj.get_observation("A", "A", 1, 2)
        cc = hansel_obj.get_observation("C", "C", 1, 2)
        ac = hansel_obj.get_observation("A", "C", 1, 2)

        assert aa == 10, "all 10 hapA pairs should be linked across the two mates"
        assert cc == 10, "all 10 hapB pairs should be linked across the two mates"
        assert ac == 0, "no cross-haplotype linkage should appear"

    def test_no_linkage_without_fix_on_same_data(self):
        """Sanity check on the fixture itself: no single read in this BAM
        spans both sites -- confirms the result above genuinely comes from
        mate-pairing, not from some read individually spanning both."""
        header = _make_header()
        reads = _distant_sites_paired_reads(header)

        for r in reads:
            spanned_site1 = r.reference_start <= 100 < r.reference_end
            spanned_site2 = r.reference_start <= 400 < r.reference_end
            assert not (spanned_site1 and spanned_site2), (
                "fixture invariant violated: a single read spans both sites, "
                "which would make this test meaningless"
            )

    def test_unpaired_reads_unaffected(self):
        """Ordinary unpaired reads (is_paired=False, the existing fixtures'
        shape) behave exactly as before -- no regression for the common
        amplicon-style case this tool was originally written against."""
        header = _make_header()
        reads = _two_haplotype_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            hansel_obj, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        assert hansel_obj.n_slices == 20
        assert hansel_obj.get_observation("A", "A", 1, 2) >= 1
        assert hansel_obj.get_observation("C", "C", 1, 2) >= 1

    def test_is_waitable_mate_rejects_unmapped_mate(self):
        """`_is_waitable_mate` must say no for a read whose mate is
        flagged unmapped, so such a read is never buffered waiting for a
        partner that cannot usefully arrive -- it falls back to
        contributing its own single-read-only observations.

        Unit-tested directly against `_is_waitable_mate` rather than via
        the full `load_from_bam` -> pileup path: pysam's pileup engine
        (confirmed empirically in this environment, pysam 0.24.1) silently
        returns zero columns for an *entire* file if any read claims
        is_paired with a mate that cannot actually be resolved on disk,
        which is a pysam/htslib test-fixture-construction quirk unrelated
        to the logic under test here.
        """
        from hansel_gretel.bam import _is_waitable_mate

        header = _make_header()
        r = _make_read("A_00", "A" * 151, 50, header)
        r.is_paired = True
        r.mate_is_unmapped = True
        r.next_reference_id = 0

        assert _is_waitable_mate(r) is False

    def test_is_waitable_mate_rejects_different_contig(self):
        """`_is_waitable_mate` must say no for a read whose mate maps to a
        different contig -- it falls back to single-read-only behaviour
        rather than waiting for a same-contig partner that will never
        arrive."""
        from hansel_gretel.bam import _is_waitable_mate

        header = pysam.AlignmentHeader.from_dict({
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [
                {"SN": _CONTIG, "LN": _CONTIG_LEN},
                {"SN": "chr2", "LN": 1000},
            ],
        })
        r = _make_read("A_00", "A" * 151, 50, header)
        r.is_paired = True
        r.next_reference_id = 1  # chr2, a different contig
        r.next_reference_start = 10

        assert _is_waitable_mate(r) is False

    def test_is_waitable_mate_accepts_same_contig_mapped_mate(self):
        """`_is_waitable_mate` says yes for the ordinary case: paired,
        mate mapped, same contig -- the positive control for the two
        rejection tests above."""
        from hansel_gretel.bam import _is_waitable_mate

        header = _make_header()
        r = _make_read("A_00", "A" * 151, 50, header)
        r.is_paired = True
        r.next_reference_id = 0
        r.next_reference_start = 300

        assert _is_waitable_mate(r) is True

    def test_unpaired_read_rejected_by_is_waitable_mate(self):
        """A plain, unpaired read (is_paired=False, the original amplicon
        -style fixtures' shape) is correctly treated as having no mate to
        wait for."""
        from hansel_gretel.bam import _is_waitable_mate

        header = _make_header()
        r = _make_read("A_00", "A" * 151, 50, header)
        # is_paired left at its default False

        assert _is_waitable_mate(r) is False

    def test_conflicting_overlapping_mates_drop_the_disputed_site(self):
        """When both mates of a pair happen to overlap the same variant
        site and disagree on the allele there (simulating a sequencing
        error in one mate), that site is dropped from the merged
        observation rather than arbitrarily trusting one mate over the
        other.

        Two real haplotypes (A/C at both site1=100 and site2=120, both
        mates of every pair overlapping both sites: mate1 ref 60-160,
        mate2 ref 80-180) establish two genuinely discovered variant
        sites. One extra pair disagrees between its own two mates at
        site1 only (mate1 says 'C', mate2 says 'A'), while its mates
        agree with each other at site2 (both 'A').
        """
        header = _make_header()
        reads = []
        _SITE1_REF, _SITE2_REF = 100, 120
        _MATE1_START, _MATE2_START = 60, 80

        def _pair(label, allele, i):
            # Each mate's offsets are computed relative to its own start,
            # so both mates land on the *same* two reference positions
            # (100 and 120) despite starting 20bp apart.
            seq1 = list("A" * 100)
            seq1[_SITE1_REF - _MATE1_START] = allele
            seq1[_SITE2_REF - _MATE1_START] = allele
            seq2 = list("A" * 100)
            seq2[_SITE1_REF - _MATE2_START] = allele
            seq2[_SITE2_REF - _MATE2_START] = allele
            return _make_mate_pair(
                f"{label}_{i:02d}",
                "".join(seq1), _MATE1_START,
                "".join(seq2), _MATE2_START,
                header,
            )

        for i in range(10):
            reads += _pair("hapA", "A", i)
        for i in range(10):
            reads += _pair("hapB", "C", i)

        # Conflicting pair: mate1 'C' at site1 only (site2 stays 'A');
        # mate2 'A' at site1 (disagreement) and site2 (agrees with mate1).
        a = _make_read("bad_00", "A" * 40 + "C" + "A" * 59, 60, header)
        a.is_paired = True
        a.is_proper_pair = True
        a.is_read1 = True
        a.next_reference_id = 0
        a.next_reference_start = 80
        a.mate_is_reverse = True
        b = _make_read("bad_00", "A" * 100, 80, header)  # 'A' at both ref_pos 100 and 120
        b.is_paired = True
        b.is_proper_pair = True
        b.is_read2 = True
        b.is_reverse = True
        b.next_reference_id = 0
        b.next_reference_start = 60
        reads += [a, b]

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            hansel_obj, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
            )

        assert len(sites) == 2, "expected both site1 (100) and site2 (120) to be discovered"

        # The conflicting pair's disputed site1 must be dropped entirely
        # from its own merged observation -- total (site1, site2)
        # observations should match only the 20 clean hapA/hapB pairs,
        # not 21 (which would happen if the conflict were resolved by
        # arbitrarily keeping one mate's call instead of dropping it).
        total_obs = sum(
            hansel_obj.get_observation(x, y, 1, 2)
            for x in ("A", "C") for y in ("A", "C")
        )
        assert total_obs == 20, (
            f"expected exactly 20 (the unconflicted hapA/hapB pairs), got {total_obs}; "
            "the conflicting pair's disputed site should have been dropped "
            "from the merge, not counted under either allele"
        )

    def test_max_pair_distance_zero_disables_merging(self):
        """max_pair_distance=0 reproduces the pre-fix, single-read-only
        behaviour exactly, even for well-formed, properly-paired reads."""
        header = _make_header()
        reads = _distant_sites_paired_reads(header)

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            hansel_obj, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
                max_pair_distance=0,
            )

        # No single read spans both sites (confirmed by the sanity test
        # above), so with merging disabled there should be zero pairwise
        # observations between them at all.
        total_obs = sum(
            hansel_obj.get_observation(a, b, 1, 2)
            for a in ("A", "C") for b in ("A", "C")
        )
        assert total_obs == 0, (
            "max_pair_distance=0 should disable pair-merging entirely"
        )

    def test_mate_beyond_max_pair_distance_not_merged(self):
        """A mate placed further apart than max_pair_distance is evicted
        and emitted alone, not merged -- the distance cap is respected.

        Same two-haplotype shape as test_distant_sites_linked_via_mate_pairing,
        but with mate 2 ~2940bp from mate 1 and the cap set to 1000bp:
        both sites are still discovered (each mate individually has
        sufficient depth), but no pairwise observation should link them,
        since no source's combined span ever gets merged.
        """
        header = pysam.AlignmentHeader.from_dict({
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": _CONTIG, "LN": 5000}],
        })
        reads = []
        for i in range(10):
            reads += _make_mate_pair(
                f"farA_{i:02d}",
                "A" * 100, 60,
                "A" * 100, 3000,  # ~2940bp apart, beyond a 1000bp cap
                header,
            )
        for i in range(10):
            reads += _make_mate_pair(
                f"farB_{i:02d}",
                "A" * 40 + "C" + "A" * 59, 60,
                "A" * 40 + "C" + "A" * 59, 3000,
                header,
            )

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp, header=header)
            hansel_obj, sites, _ = load_from_bam(
                bam, min_depth=5, min_allele_freq=0.01, min_mapq=0, min_baseq=0,
                max_pair_distance=1000,
            )

        assert len(sites) == 2, "both sites should still be discovered individually"
        total_obs = sum(
            hansel_obj.get_observation(a, b, 1, 2)
            for a in ("A", "C") for b in ("A", "C")
        )
        assert total_obs == 0, (
            "mates ~2940bp apart should not be merged under a 1000bp cap"
        )

    def test_secondary_alignment_not_merged_as_a_mate(self):
        """A secondary alignment sharing a query name with a genuine primary
        read must never be treated as that read's mate.

        Exercises `_populate_hansel` directly with a pre-built `sites` list
        (bypassing `_discover_variant_sites`/pileup, which -- confirmed
        empirically in this pysam 0.24.1 environment -- silently returns
        zero columns for a whole file given certain ambiguous paired-read
        constructions unrelated to the logic actually under test here,
        such as three same-QNAME records as this fixture needs).
        """
        from hansel_gretel.bam import _populate_hansel
        from hansel_gretel.hansel import Hansel

        header = _make_header()
        reads = []
        for i in range(10):
            reads += _make_mate_pair(
                f"p_{i:02d}",
                "A" * 100, 60,
                "A" * 100, 360,
                header,
            )
        # A secondary alignment, same query name as "p_00" mate 1, placed
        # at site2's position with a *different* allele ('C') -- if
        # wrongly treated as a mate it would corrupt "p_00"'s combined
        # haplotype to A (site1) + C (site2), a combination no genuine
        # source in this fixture has.
        sec = _make_read("p_00", "C" * 100, 360, header)
        sec.is_paired = True
        sec.is_secondary = True
        reads.append(sec)

        sites = [
            {"contig": _CONTIG, "ref_pos": 100, "alleles": {"A": 10}},
            {"contig": _CONTIG, "ref_pos": 400, "alleles": {"A": 10, "C": 10}},
        ]

        with tempfile.TemporaryDirectory() as tmp:
            bam = _write_bam(reads, tmp)
            hansel_obj = Hansel.init_matrix(["A", "C", "G", "T", "N", "_"], ["N", "_"], len(sites))
            _populate_hansel(hansel_obj, sites, bam, None, min_mapq=0, window=None)

        # If the secondary alignment had been wrongly merged as "p_00"'s
        # mate, it would corrupt the site2 allele for that source to 'C'
        # while site1 (from the genuine mate 1) remains 'A', producing a
        # spurious A/C cross-observation that no real source supports.
        ac = hansel_obj.get_observation("A", "C", 1, 2)
        assert ac == 0, (
            "secondary alignment was incorrectly treated as a mate, "
            "corrupting one source's combined haplotype"
        )
        # The 10 genuine pairs should still be linked normally.
        assert hansel_obj.get_observation("A", "A", 1, 2) == 10
