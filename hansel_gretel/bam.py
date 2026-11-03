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


def _spanned_sites(read, pos_to_site):
    """Return the list of ``(site_index, allele)`` pairs *read* spans.

    Scans only the variant-site positions (not every aligned base), via
    the already-built ``ref_pos -> (site_index, allele_set)`` lookup.
    """
    read_start = read.reference_start
    read_end = read.reference_end  # exclusive
    spanned = []
    for ref_pos, (site_idx, alleles) in pos_to_site.items():
        if ref_pos < read_start or ref_pos >= read_end:
            continue
        allele = _get_allele_at(read, ref_pos)
        if allele is not None and allele in alleles:
            spanned.append((site_idx, allele))
    return spanned


def _merge_spanned(spanned_a, spanned_b):
    """Merge two mates' ``(site_index, allele)`` lists into one, by union.

    Where both mates happen to span the same site (overlapping fragments
    shorter than 2x read length), the allele must agree between them to be
    kept -- a disagreement means at least one mate mis-called a base at
    that position (sequencing error), so the site is dropped from the
    merged observation entirely rather than arbitrarily preferring one
    mate's call over the other's.
    """
    merged = dict(spanned_a)
    conflicting = set()
    for site_idx, allele in spanned_b:
        if site_idx in merged:
            if merged[site_idx] != allele:
                conflicting.add(site_idx)
        else:
            merged[site_idx] = allele
    for site_idx in conflicting:
        del merged[site_idx]
    return sorted(merged.items(), key=lambda x: x[0])


def _emit_observations(hansel_obj, spanned, window, n_sites):
    """Emit pairwise observations (and the end-sentinel, if reached) for one
    combined ``spanned`` list -- the shared tail end of both the
    single-read and merged-pair code paths in :func:`_populate_hansel`.

    Returns ``True`` if at least one observation was emitted (i.e. the
    caller should count this as a contributing source via ``n_slices``).
    """
    if len(spanned) < 2:
        return False

    for i in range(len(spanned)):
        for j in range(i + 1, len(spanned)):
            si, allele_i = spanned[i]
            sj, allele_j = spanned[j]
            if window is not None and (sj - si) > window:
                break
            # site indices are 1-based inside Hansel (0 is sentinel)
            hansel_obj.add_observation(allele_i, allele_j, si + 1, sj + 1)
            hansel_obj.n_crumbs += 1

    # Add end-sentinel observation for sources that reach the last variant
    # site. Required so generate_path can complete a full path:
    # get_counts_at(N) looks at self[a, b, N, N+1], only populated here.
    if spanned[-1][0] == n_sites - 1:
        last_allele = spanned[-1][1]
        hansel_obj.add_observation(last_allele, '_', n_sites, n_sites + 1)

    return True


# Upper bound, in reference bp, on how far apart two mates of a proper pair
# can be before we give up waiting for the second one. Set from the real
# insert-size distribution of the 2026 Lough Neagh shotgun library this was
# built against (samtools stats: mean 319.3bp, sd 78.6bp) -- 1000bp is mean +
# ~8.7 sd, a generous margin for other libraries with a somewhat larger or
# more variable insert size, without buffering reads indefinitely on a
# genuinely distant or missing mate.
_DEFAULT_MAX_PAIR_DISTANCE = 1000


def _is_waitable_mate(read):
    """Whether *read* has a mate worth buffering for (mapped, same contig).

    Does NOT check the mate's own mapping quality -- that can only be
    judged when/if we actually encounter the mate's own record later in
    the fetch loop and re-check it against ``min_mapq`` like any other
    read. If the mate fails that check it is simply never buffered, and
    this read's entry is evicted and emitted alone once the distance
    threshold passes -- identical to the pre-fix, single-read-only result
    for this read specifically.
    """
    return (
        read.is_paired
        and not read.mate_is_unmapped
        and read.next_reference_id == read.reference_id
    )


def _populate_hansel(hansel_obj, sites, bam_path, region, min_mapq, window,
                      max_pair_distance=_DEFAULT_MAX_PAIR_DISTANCE):
    """Phase 2 — read walk to fill the Hansel co-occurrence matrix.

    For each properly-paired read whose mate is also mapped to the same
    contig, both mates' spanned variant sites are combined (by union)
    before pairwise observations are emitted, so that two sites each
    covered by only one mate -- but both covered by the same physical DNA
    fragment -- are correctly linked. This extends effective phasing range
    from one read's own length out to the fragment/insert size. Reads with
    no usable mate (unpaired, mate unmapped, mate on a different contig, or
    a mate that fails ``min_mapq`` when/if it is itself encountered) fall
    back to the original single-read-only behaviour, unchanged.

    Secondary and supplementary alignments are skipped outright: letting a
    split/multi-mapped alignment's extra records enter the mate-pairing
    buffer under the same query name as the true primary alignment risks
    merging two unrelated loci's evidence together. The pre-fix code never
    checked this flag at all (each alignment record was scored completely
    independently, so a secondary/supplementary record could only ever
    contribute harmless, self-contained single-read observations); this
    fix introduces the first mechanism (QNAME-keyed matching) for which
    that distinction actually matters, so it is checked here.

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
    max_pair_distance : int, optional
        Maximum reference-coordinate distance to buffer a read while
        waiting for its mate before giving up and emitting it alone.
        Default 1000 (see :data:`_DEFAULT_MAX_PAIR_DISTANCE`).
    """
    # Build a fast lookup: ref_pos → (site_index, allele_set)
    pos_to_site = {s["ref_pos"]: (idx, s["alleles"]) for idx, s in enumerate(sites)}
    n_sites = len(sites)

    # qname -> (spanned_list, reference_start) for a first mate seen whose
    # partner has not yet been encountered. `eviction_order` tracks the
    # same qnames in (approximately, since a coordinate-sorted BAM is not
    # perfectly monotonic for read pairs) arrival order, so the eviction
    # check below is amortised O(1) per read rather than a full dict scan.
    pending = {}
    eviction_order = []

    def _evict_up_to(current_pos):
        while eviction_order:
            qname = eviction_order[0]
            entry = pending.get(qname)
            if entry is None:
                # Already matched and popped out of pending; just drop the
                # stale eviction-order entry.
                eviction_order.pop(0)
                continue
            spanned, pos = entry
            if current_pos - pos <= max_pair_distance:
                break
            eviction_order.pop(0)
            del pending[qname]
            if _emit_observations(hansel_obj, spanned, window, n_sites):
                hansel_obj.n_slices += 1

    bam = pysam.AlignmentFile(bam_path, "rb")
    try:
        fetch_kwargs = _parse_region_to_fetch_kwargs(region)

        for read in bam.fetch(**fetch_kwargs):
            if read.is_unmapped or read.mapping_quality < min_mapq:
                continue
            if read.is_secondary or read.is_supplementary:
                continue
            if read.query_sequence is None:
                continue

            spanned = _spanned_sites(read, pos_to_site)

            if max_pair_distance <= 0:
                # Pair-merging disabled: reproduce the pre-fix, single-read
                # -only behaviour exactly, bypassing the buffer entirely.
                if _emit_observations(hansel_obj, spanned, window, n_sites):
                    hansel_obj.n_slices += 1
                continue

            _evict_up_to(read.reference_start)
            qname = read.query_name

            if qname in pending:
                # Second mate encountered: merge and emit as one combined source.
                first_spanned, _ = pending.pop(qname)
                # eviction_order still holds qname; _evict_up_to's "stale
                # entry" branch above cleans it up lazily, no need to
                # remove it here.
                merged = _merge_spanned(first_spanned, spanned)
                if _emit_observations(hansel_obj, merged, window, n_sites):
                    hansel_obj.n_slices += 1
                continue

            if _is_waitable_mate(read):
                # First mate encountered: buffer it, do not emit yet.
                pending[qname] = (spanned, read.reference_start)
                eviction_order.append(qname)
                continue

            # No usable mate (unpaired, mate unmapped, or mate on a
            # different contig) -- original single-read behaviour.
            if _emit_observations(hansel_obj, spanned, window, n_sites):
                hansel_obj.n_slices += 1

        # End of file: flush anything still waiting for a mate that never
        # arrived within the window (filtered out, or genuinely absent).
        for qname, (spanned, _pos) in pending.items():
            if _emit_observations(hansel_obj, spanned, window, n_sites):
                hansel_obj.n_slices += 1
    finally:
        bam.close()


def load_from_bam(bam_path, region=None, min_depth=5, min_allele_freq=0.01,
                  min_mapq=20, min_baseq=20, window=None, L=1,
                  max_pair_distance=_DEFAULT_MAX_PAIR_DISTANCE):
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
    max_pair_distance : int, optional
        Both mates of a properly-paired, same-contig read are combined
        (their spanned variant sites unioned) before pairwise observations
        are emitted, extending effective phasing range from one read's own
        length out to the fragment/insert size. This is the maximum
        reference-coordinate distance to buffer a read while waiting for
        its mate before giving up and emitting it alone, using only its own
        span -- the original, single-read-only behaviour. Default 1000bp
        (see :data:`_DEFAULT_MAX_PAIR_DISTANCE`); raise it for libraries
        with unusually large inserts, or set to 0 to disable pair-merging
        entirely and reproduce the pre-fix behaviour exactly.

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
    _populate_hansel(hansel_obj, sites, bam_path, region, min_mapq, window,
                      max_pair_distance=max_pair_distance)

    return hansel_obj, sites, consensus
