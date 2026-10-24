"""BAM-based graph construction for Hansel.

Builds a Hansel pairwise co-occurrence graph directly from a BAM file,
without requiring a reference FASTA or a VCF.  All alleles observed in
the pileup — including the allele that matches the mapping reference — are
treated as equal symbols, so the most-common (reference-like) haplotype is
captured alongside any minority variants.

Typical usage::

    from hansel_gretel import load_from_bam
    hansel_obj, sites, consensus = load_from_bam("sample.bam")

The returned *sites* list maps each Hansel position index back to the
original ``(contig, reference_position)`` coordinates so that results can
be interpreted in genomic space.
"""

import pysam

from .hansel import Hansel


class NoVariantSites(ValueError):
    """Raised when a region has reads but no detectable variant sites.

    Unlike a plain ValueError, this exception carries the consensus sequence
    so callers can still emit the single invariant haplotype rather than
    silently skipping the region.

    Attributes
    ----------
    consensus : dict
        The majority-base consensus in the same format as returned by
        ``load_from_bam`` — either ``{contig: {ref_pos: base}}`` (BAM mode)
        or ``{ref_pos: base}`` (crumbs mode).
    """

    def __init__(self, message, consensus):
        super().__init__(message)
        self.consensus = consensus


# The fixed DNA alphabet used for BAM-derived observations.
# "_" is the sentinel required by generate_path / reweight_hansel_from_path;
# it is never emitted from pileup but must exist in symbols_d.
_DNA_SYMBOLS = ["A", "C", "G", "T", "N", "_"]
_DNA_UNSYMBOLS = ["N", "_"]


def _parse_region_to_fetch_kwargs(region):
    """Parse a samtools-style ``"contig:start-stop"`` region string.

    Splits from the right (``rsplit(":", 1)``) rather than the left, so
    contig names that themselves contain a colon (e.g. ``"asm:bin@contig_1"``,
    a naming convention some assembly/binning tools produce) are not
    truncated. Only the trailing ``start-stop`` segment is treated as
    coordinates; everything before the last colon is the contig name.

    Returns a dict suitable for ``pysam.AlignmentFile.pileup(**kwargs)`` or
    ``.fetch(**kwargs)`` — i.e. separate ``contig``/``start``/``stop`` keys,
    never a combined ``region=`` string, since pysam's own region-string
    parsing has the same left-to-right ambiguity this function avoids.
    """
    if region is None:
        return {}
    if ":" not in region:
        return {"contig": region}
    contig, coords = region.rsplit(":", 1)
    start_str, stop_str = coords.split("-", 1)
    return {"contig": contig, "start": int(start_str) - 1, "stop": int(stop_str)}


def _discover_variant_sites(bam_path, region, min_depth, min_allele_freq,
                             min_mapq, min_baseq):
    """Phase 1 — pileup scan to find variant sites and build a consensus.

    Streams every pileup column in *bam_path* (optionally restricted to
    *region*) and returns those positions where at least two distinct bases
    each exceed *min_allele_freq* and the total depth exceeds *min_depth*.

    A consensus (majority base at every covered position, regardless of depth
    filter) is collected in the same pass and returned alongside the sites.

    Parameters
    ----------
    bam_path : str
        Path to a sorted, indexed BAM file.
    region : str or None
        Samtools-style region string (e.g. ``"chr1:1000-2000"``), or ``None``
        to scan the entire file.
    min_depth : int
        Minimum total read depth for a site to be considered.
    min_allele_freq : float
        Minimum per-allele frequency (0–1) for an allele to be retained.
    min_mapq : int
        Minimum mapping quality; reads below this threshold are ignored.
    min_baseq : int
        Minimum base quality at the pileup position; bases below this are
        ignored.

    Returns
    -------
    sites : list of dict
        Ordered list where each element describes one variant site::

            {
                "contig":   str,           # reference contig/chromosome name
                "ref_pos":  int,           # 0-based reference coordinate
                "alleles":  dict[str,int], # allele → observed count
            }

    consensus : dict
        Mapping ``{contig: {ref_pos: base}}`` — the majority base at every
        pileup column that had at least one read.  Positions with no coverage
        are absent (callers should default to ``'N'``).  This is used to
        reconstruct full-length haplotype sequences by filling non-variant
        positions with the consensus base and substituting variant positions
        with the path-chosen allele.
    """
    sites = []
    consensus = {}  # contig → {ref_pos: majority_base}

    bam = pysam.AlignmentFile(bam_path, "rb")
    try:
        kwargs = _parse_region_to_fetch_kwargs(region)

        for col in bam.pileup(
            min_mapping_quality=min_mapq,
            min_base_quality=min_baseq,
            ignore_overlaps=False,
            **kwargs
        ):
            counts = {}
            for read in col.pileups:
                if read.is_del or read.is_refskip:
                    continue
                base = read.alignment.query_sequence[read.query_position].upper()
                if base == "N":
                    continue
                counts[base] = counts.get(base, 0) + 1

            # Record consensus at every covered position (before depth filter)
            if counts:
                ctg = col.reference_name
                if ctg not in consensus:
                    consensus[ctg] = {}
                consensus[ctg][col.reference_pos] = max(counts, key=counts.get)

            total = sum(counts.values())
            if total < min_depth:
                continue

            # Retain only alleles that meet the frequency threshold
            kept = {b: c for b, c in counts.items()
                    if c / total >= min_allele_freq}

            # A site is "variant" when at least two alleles survive filtering
            if len(kept) < 2:
                continue

            sites.append({
                "contig":  col.reference_name,
                "ref_pos": col.reference_pos,
                "alleles": kept,
            })
    finally:
        bam.close()

    return sites, consensus


def _get_allele_at(read, ref_pos):
    """Return the base a *read* carries at *ref_pos* (0-based), or ``None``.

    Returns ``None`` when the read does not span *ref_pos* or the position
    falls in a deletion / reference skip.
    """
    for qpos, rpos in read.get_aligned_pairs(matches_only=False):
        if rpos == ref_pos:
            if qpos is None:
                return None  # deletion
            base = read.query_sequence[qpos].upper()
            return base if base != "N" else None
    return None


def _populate_hansel(hansel_obj, sites, bam_path, region, min_mapq, window):
    """Phase 2 — read walk to fill the Hansel co-occurrence matrix.

    For each read, finds the subset of *sites* it spans and emits a pairwise
    observation for every pair of variant sites within that subset (optionally
    restricted to pairs whose site-list indices differ by at most *window*).

    Parameters
    ----------
    hansel_obj : hansel_gretel.Hansel
        An already-initialised (empty) Hansel matrix.
    sites : list of dict
        Variant site catalogue returned by :func:`_discover_variant_sites`.
    bam_path : str
        Path to the BAM file.
    region : str or None
        Region restriction (passed to ``pysam.AlignmentFile.fetch``).
    min_mapq : int
        Reads with mapping quality below this value are skipped.
    window : int or None
        Maximum distance (in site-list indices) between two sites in a pair.
        ``None`` means unlimited.
    """
    # Build a fast lookup: ref_pos → (site_index, allele_set)
    pos_to_site = {s["ref_pos"]: (idx, s["alleles"]) for idx, s in enumerate(sites)}

    bam = pysam.AlignmentFile(bam_path, "rb")
    try:
        fetch_kwargs = _parse_region_to_fetch_kwargs(region)

        for read in bam.fetch(**fetch_kwargs):
            if read.is_unmapped or read.mapping_quality < min_mapq:
                continue
            if read.query_sequence is None:
                continue

            read_start = read.reference_start
            read_end = read.reference_end  # exclusive

            # Collect (site_index, allele) for every variant site spanned
            spanned = []
            for ref_pos, (site_idx, alleles) in pos_to_site.items():
                if ref_pos < read_start or ref_pos >= read_end:
                    continue
                allele = _get_allele_at(read, ref_pos)
                if allele is not None and allele in alleles:
                    spanned.append((site_idx, allele))

            if len(spanned) < 2:
                continue

            spanned.sort(key=lambda x: x[0])

            # Emit pairwise observations
            for i in range(len(spanned)):
                for j in range(i + 1, len(spanned)):
                    si, allele_i = spanned[i]
                    sj, allele_j = spanned[j]
                    if window is not None and (sj - si) > window:
                        break
                    # site indices are 1-based inside Hansel (0 is sentinel)
                    hansel_obj.add_observation(allele_i, allele_j, si + 1, sj + 1)
                    hansel_obj.n_crumbs += 1

            # Add end-sentinel observation for reads that reach the last variant site.
            # This is required so that generate_path can complete a full path:
            # get_counts_at(N) looks at self[a, b, N, N+1], which is only populated
            # by these sentinel observations.
            if spanned[-1][0] == len(sites) - 1:
                last_allele = spanned[-1][1]
                N = len(sites)
                hansel_obj.add_observation(last_allele, '_', N, N + 1)

            hansel_obj.n_slices += 1
    finally:
        bam.close()


def load_from_bam(bam_path, region=None, min_depth=5, min_allele_freq=0.01,
                  min_mapq=20, min_baseq=20, window=None, L=1):
    """Build a Hansel graph from a BAM file without a reference or VCF.

    Variant sites are discovered by pileup diversity alone: every position
    where at least two bases each appear in at least *min_allele_freq* of
    reads (and at minimum *min_depth* total reads) is treated as a variable
    position.  Every allele observed at those sites — including the allele
    that matches the mapping reference — is recorded as an equal symbol, so
    the "reference haplotype" is never invisible.

    Parameters
    ----------
    bam_path : str
        Path to a sorted, indexed BAM file (a ``.bai`` index must exist
        alongside it or be loadable by pysam).
    region : str, optional
        Samtools-style region string, e.g. ``"chr1:10000-20000"``.  When
        ``None`` the entire file is scanned.
    min_depth : int, optional
        Minimum total read depth required to call a variant site.  Default 5.
    min_allele_freq : float, optional
        Minimum per-allele frequency (0–1) for an allele to be retained at a
        variant site.  Alleles below this threshold are discarded.  Default
        0.01 (1 %).
    min_mapq : int, optional
        Minimum mapping quality for a read to contribute.  Default 20.
    min_baseq : int, optional
        Minimum base quality at a pileup column for a base call to count.
        Default 20.
    window : int or None, optional
        Maximum number of variant-site positions (in site-list order) between
        two sites in a pairwise observation.  ``None`` means no limit.
        Setting a small value (e.g. 50) keeps memory and run-time manageable
        for long chromosomes.  Default ``None``.
    L : int, optional
        Hansel look-back parameter: the number of preceding positions used
        when calculating conditional probabilities during graph traversal.
        Default 1.

    Returns
    -------
    hansel_obj : hansel_gretel.Hansel
        A populated Hansel co-occurrence graph.  Position index ``k`` (1-based)
        in the graph corresponds to ``sites[k-1]``.
    sites : list of dict
        Ordered variant-site catalogue.  Each element is::

            {
                "contig":   str,           # contig / chromosome name
                "ref_pos":  int,           # 0-based reference coordinate
                "alleles":  dict[str,int], # allele → read count from pileup
            }

    consensus : dict
        Mapping ``{contig: {ref_pos: base}}`` — the majority base at every
        pileup column that had at least one read.  Used by callers to
        reconstruct full-length haplotype sequences.

    Raises
    ------
    ValueError
        When no variant sites are found in the BAM (or the specified region).
    """
    # --- Phase 1: discover variant sites and build consensus ---
    sites, consensus = _discover_variant_sites(
        bam_path, region, min_depth, min_allele_freq, min_mapq, min_baseq
    )
    if not sites:
        raise NoVariantSites(
            "No variant sites found in '{}' (region={!r}) with the given "
            "filters.  Try lowering min_depth or min_allele_freq.".format(
                bam_path, region
            ),
            consensus=consensus,
        )

    # --- Initialise Hansel matrix ---
    hansel_obj = Hansel.init_matrix(_DNA_SYMBOLS, _DNA_UNSYMBOLS, len(sites))
    hansel_obj.L = L

    # --- Phase 2: populate graph ---
    _populate_hansel(hansel_obj, sites, bam_path, region, min_mapq, window)

    return hansel_obj, sites, consensus
