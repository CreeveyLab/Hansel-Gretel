"""Tests for hansel.bam.load_from_bam.

Synthetic BAM files are built programmatically in-memory using pysam so
that no external data files are required.  Each test writes a temporary
BAM (+ index) to a temp directory and then exercises load_from_bam.
"""

import os
import tempfile

import pytest
import pysam

from hansel_gretel import load_from_bam, generate_path, reweight_hansel_from_path, score_haplotype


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
