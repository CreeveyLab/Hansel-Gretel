import math
import random
import sys
from math import log10

from .hansel import Hansel


def reweight_hansel_from_path(hansel, path, ratio):
    """
    Given a completed path, reweight the applicable pairwise observations in the Hansel structure.

    Parameters
    ----------
    hansel : :py:class:`hansel_gretel.hansel.Hansel`
        The Hansel structure currently being explored by Gretel.

    path : list{str}
        The ordered sequence of selected variants, including the leading sentinel symbol
        at index 0 as returned by :func:`generate_path`.

    ratio : float
        The proportion of evidence to remove from each paired observation that
        was considered to recover the provided path.

        It is recommended this be the smallest marginal distribution observed across selected variants.

        *i.e.* For each selected variant in the path, note the value of the
        marginal distribution for the probability of observing that particular
        variant at that genomic position. Parameterise the minimum value of
        those marginals.

    Returns
    -------
    Spent Observations : float
        The sum of removed observations from the Hansel structure.
    """
    size = 0
    for i in range(0, len(path)):
        for j in range(0, i+1+1):
            if i >= len(path)-1:
                size += hansel.reweight_observation(path[i], path[j], i, i+1, ratio)
                break
            else:
                # j < i means the SNP pair is reversed; switch before calling
                t_i, t_j = (j, i) if j < i else (i, j)
                size += hansel.reweight_observation(path[t_i], path[t_j], t_i, t_j, ratio)
    sys.stderr.write("[RWGT] Ratio %.3f, Removed %.1f\n" % (ratio, size))
    return size


def generate_path(n_snps, hansel, original_hansel, debug_hpos=None):
    """
    Explore and generate the most likely path (haplotype) through the observed Hansel structure.

    Parameters
    ----------
    n_snps : int
        The number of variants.

    hansel : :py:class:`hansel_gretel.hansel.Hansel`
        The Hansel structure currently being explored by Gretel.

    original_hansel : :py:class:`hansel_gretel.hansel.Hansel`
        A copy of the Hansel structure created by Gretel, before any reweighting.

    debug_hpos : list{int}, optional
        A list of SNP positions at which to print extra debugging output.

    Returns
    -------
    Path : list{str} or None
        The sequence of variants that represent the completed (or partial) path,
        beginning with the sentinel symbol at index 0.  Returns ``None`` only
        when the very first site has no evidence (zero traversal).

    Path Probabilities : dict or None
        Dictionary with keys:

        ``hp_original``
            Joint log10 probability of the path under the original (unweighted) graph.
        ``hp_current``
            Joint log10 probability under the current (possibly reweighted) graph.
        ``n_traversed``
            Number of variant sites actually included in the returned path.
        ``n_requested``
            The ``n_snps`` argument — the total number of sites requested.
        ``truncated``
            ``True`` when ``n_traversed < n_requested`` (evidence ran out mid-path).

    Minimum Marginal : float or None
        The smallest marginal distribution observed across selected variants.
        Used as the ``ratio`` argument to :func:`reweight_hansel_from_path`.
    """
    running_prob = 0.0
    running_prob_uw = 0.0
    current_path = [hansel.symbols_d['_']]  # start with sentinel
    marginals = []
    n_traversed = 0

    sys.stderr.write("[NOTE] *Establishing next path\n")
    for snp in range(1, n_snps + 1):
        dh_flag = debug_hpos and snp in debug_hpos

        curr_branches = hansel.get_edge_weights_at(snp, current_path, debug=dh_flag)

        if dh_flag:
            print(curr_branches)

        next_v = 0.0
        next_m = None
        for symbol in curr_branches:
            if str(symbol) == "total":
                continue
            if next_m is None or curr_branches[symbol] > next_v:
                next_v = curr_branches[symbol]
                next_m = symbol

        if next_m is None:
            sys.stderr.write(
                "[NOTE] Unable to select next branch from SNP %d to %d\n"
                "       By design, Gretel will attempt to recover haplotypes until a hole in the graph has been found.\n"
                "       Recovery will intentionally terminate now.\n" % (snp - 1, snp)
            )
            break

        selected_edge_weight = hansel.get_marginal_of_at(next_m, snp)
        marginals.append(selected_edge_weight)

        running_prob += log10(selected_edge_weight)
        running_prob_uw += log10(original_hansel.get_marginal_of_at(next_m, snp))
        current_path.append(next_m)
        n_traversed += 1

    if n_traversed == 0:
        return None, None, None

    truncated = n_traversed < n_snps
    probs = {
        "hp_original": running_prob_uw,
        "hp_current":  running_prob,
        "n_traversed": n_traversed,
        "n_requested": n_snps,
        "truncated":   truncated,
    }
    return current_path, probs, min(marginals)


def count_decisive_reads(path, original_hansel):
    """Count a lower bound on reads that directly support a haplotype path.

    For each consecutive pair of variant sites (i, i+1) in the path, reads
    the raw co-occurrence count from the *original* (unweighted) Hansel matrix.
    Returns the minimum across all such pairs.

    This minimum is a conservative lower bound on the number of reads that
    spanned every consecutive step of this haplotype carrying the correct allele
    at both sites.  It is reported in the FASTA header as ``decisive_reads`` to
    give a rough indication of per-haplotype abundance.

    Parameters
    ----------
    path : list
        Path as returned by ``generate_path``; sentinel at index 0, alleles
        at indices 1..n_traversed.
    original_hansel : hansel_gretel.Hansel
        Unmodified copy of the Hansel graph (before any reweighting).

    Returns
    -------
    int
        Minimum pairwise read count across consecutive site pairs, or 0 when
        the path covers fewer than 2 variant sites.
    """
    n_traversed = len(path) - 1  # exclude sentinel
    if n_traversed < 2:
        return 0

    min_count = None
    for i in range(1, n_traversed):
        count = int(original_hansel[path[i], path[i + 1], i, i + 1])
        if min_count is None or count < min_count:
            min_count = count

    return min_count if min_count is not None else 0


def score_haplotype(path, original_hansel, n_permutations=0):
    """Compute a statistical support score for a recovered haplotype path.

    Uses an analytical normal approximation (CLT) to assign a one-tailed
    p-value to the joint log-probability of the observed path relative to a
    null distribution constructed by sampling alleles independently at each
    site proportional to their marginal frequencies.

    Parameters
    ----------
    path : list
        A path as returned by :func:`generate_path`, with the sentinel at
        index 0 and variant alleles at indices 1..n_traversed.
    original_hansel : :py:class:`hansel_gretel.hansel.Hansel`
        Unmodified copy of the Hansel graph (before any reweighting).
    n_permutations : int, optional
        If > 0, supplement the analytical p-value with a permutation-based
        estimate using this many random null paths.  Default 0 (analytical only).

    Returns
    -------
    dict
        ``hp_original``
            Sum of log10 marginal probabilities for the observed path alleles.
        ``baseline``
            Expected value of the null score distribution (analytical).
        ``baseline_sd``
            Standard deviation of the null score distribution (analytical).
        ``z_score``
            Z-score of the observed path relative to the null.
        ``p_analytical``
            One-tailed p-value from the normal approximation.
        ``p_permutation``
            Permutation-based p-value, or ``None`` if ``n_permutations == 0``.
        ``n_traversed``
            Number of variant sites in the path (``len(path) - 1``).
    """
    n_traversed = len(path) - 1  # exclude sentinel at index 0

    hp_original = 0.0
    mu = 0.0
    var = 0.0
    site_dists = []

    for pos in range(1, n_traversed + 1):
        counts = original_hansel.get_counts_at(pos)
        total = counts.get("total", 0)
        if total == 0:
            continue

        # Build string-keyed distribution
        dist = {
            str(allele): count / total
            for allele, count in counts.items()
            if allele != "total" and count > 0
        }

        allele_str = str(path[pos])
        p_allele = dist.get(allele_str, 0.0)
        if p_allele <= 0:
            continue

        hp_original += log10(p_allele)

        # Analytical null moments at this site
        mu_i = sum(p * log10(p) for p in dist.values() if p > 0)
        var_i = sum(p * (log10(p) ** 2) for p in dist.values() if p > 0) - mu_i ** 2
        mu += mu_i
        var += max(var_i, 0.0)
        site_dists.append(dist)

    sigma = math.sqrt(var) if var > 0 else 0.0

    if sigma > 0:
        z = (hp_original - mu) / sigma
        p_analytical = 0.5 * math.erfc(z / math.sqrt(2))
    else:
        z = 0.0
        p_analytical = 0.5

    result = {
        "hp_original":   hp_original,
        "baseline":      mu,
        "baseline_sd":   sigma,
        "z_score":       z,
        "p_analytical":  p_analytical,
        "p_permutation": None,
        "n_traversed":   n_traversed,
    }

    if n_permutations > 0 and site_dists:
        allele_pools = [list(dist.keys()) for dist in site_dists]
        weight_pools = [list(dist.values()) for dist in site_dists]

        n_extreme = 0
        for _ in range(n_permutations):
            perm_score = 0.0
            for alleles, weights in zip(allele_pools, weight_pools):
                idx = random.choices(range(len(alleles)), weights=weights, k=1)[0]
                perm_score += log10(weights[idx])
            if perm_score >= hp_original:
                n_extreme += 1
        result["p_permutation"] = (n_extreme + 1) / (n_permutations + 1)

    return result


def detect_breakpoints(hansel, n_sites):
    """Find connected segments separated by gaps in read coverage.

    A breakpoint exists between consecutive 1-based positions i and i+1 when
    no pairwise observations link those positions (i.e. no read spanned both).

    Parameters
    ----------
    hansel : Hansel
        The (possibly reweighted) Hansel graph to inspect.
    n_sites : int
        Total number of variant sites in the region.

    Returns
    -------
    list of (int, int)
        Ordered list of ``(seg_start, seg_end)`` tuples in 1-based Hansel
        position coordinates (inclusive).  Always contains at least one entry.
    """
    segments = []
    seg_start = 1

    for i in range(1, n_sites):
        if hansel[:, :, i, i + 1].sum() < 0.5:
            segments.append((seg_start, i))
            seg_start = i + 1

    segments.append((seg_start, n_sites))
    return segments


def extract_segment_hansel(full_hansel, seg_start, seg_end, n_total_sites):
    """Extract a sub-Hansel matrix for one connected segment.

    Copies all pairwise observations from *full_hansel* that fall within the
    half-open position range [seg_start, seg_end] (1-based, inclusive) into a
    freshly allocated Hansel of size ``seg_end - seg_start + 1``.

    For non-terminal segments (``seg_end < n_total_sites``), synthetic sentinel
    observations are added at the segment's last position, proportional to the
    marginal allele counts at that position in the full graph.  Without these,
    ``generate_path`` cannot complete a traversal to the end of the segment.

    Parameters
    ----------
    full_hansel : Hansel
        The full-region Hansel graph (unmodified copy recommended).
    seg_start : int
        First site of the segment (1-based Hansel position).
    seg_end : int
        Last site of the segment (1-based Hansel position, inclusive).
    n_total_sites : int
        Total number of variant sites in the full region.

    Returns
    -------
    Hansel
        New Hansel matrix sized for this segment only.
    """
    n_seg = seg_end - seg_start + 1
    sub_h = Hansel.init_matrix(full_hansel.symbols, full_hansel.unsymbols, n_seg)
    sub_h.L = full_hansel.L

    # For the terminal segment include the sentinel column (seg_end+1 in full
    # matrix → n_seg+1 in sub_h) so that generate_path can complete a path.
    j_limit = seg_end + 1 if seg_end == n_total_sites else seg_end

    for i in range(seg_start, seg_end + 1):
        for j in range(i, j_limit + 1):
            li = i - seg_start + 1
            lj = j - seg_start + 1
            sub_h[:, :, li, lj] = full_hansel[:, :, i, j]

    # Non-terminal segment: synthesise sentinels so generate_path can finish.
    # We cannot use get_counts_at(seg_end) because that checks forward edges
    # (seg_end → seg_end+1) which don't exist at a coverage gap.  Instead,
    # derive the allele counts at the segment's last position from incoming
    # edges already copied into sub_h (the Hansel matrix is upper-triangular
    # so allele_b is the column index in sub_h[:, b, :n_seg, n_seg]).
    if seg_end < n_total_sites:
        n_pos = n_seg  # 1-based last local position in sub_h
        sentinel_idx = sub_h.symbols_d['_']
        for b_str, b_idx in sub_h.symbols_d.items():
            if b_str in sub_h.unsymbols:
                continue
            # Sum of all observations where allele b appears at position n_pos
            # (arriving from any earlier position in this segment)
            count = float(sub_h[:, b_idx, :n_pos, n_pos].sum())
            if count < 0.5:
                continue
            sub_h[b_idx, sentinel_idx, n_pos, n_pos + 1] += count

    return sub_h
