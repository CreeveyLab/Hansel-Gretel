#!/usr/bin/env python3
"""Reconstruct haplotypes from a BAM file using the Gretel algorithm.

The graph is built from the BAM using pileup-driven variant-site discovery.
After each traversal the evidence for the recovered path is down-weighted
("peeled") so that successive traversals favour different haplotypes.
Results are printed as FASTA records to standard output.

Usage::

    hansel-haplotype sample.bam
    hansel-haplotype sample.bam --n-haplotypes 3
    hansel-haplotype sample.bam --region chr1:10000-50000 --min-depth 10 --window 50
    hansel-haplotype sample.bam --gtf annotation.gff --feature CDS
    hansel-haplotype sample.bam --gtf annotation.gff --feature CDS --n-haplotypes 4
    hansel-haplotype sample.bam --gtf annotation.gff --permutations 1000 --max-p 0.05
"""

import argparse
import os
import re
import sys

import pysam

from hansel_gretel import (
    load_from_bam, load_from_crumbs, generate_path, reweight_hansel_from_path,
    parse_gtf, filter_by_ids, filter_by_attr, filter_by_table, score_haplotype,
    count_decisive_reads, detect_breakpoints, extract_segment_hansel, NoVariantSites,
)
from hansel_gretel.bam import _parse_region_to_fetch_kwargs


# ---------------------------------------------------------------------------
# Per-region reconstruction
# ---------------------------------------------------------------------------

def _load_region(args, region_str):
    """Load a Hansel matrix and consensus for one region from BAM or crumbs.

    Returns
    -------
    hansel_obj : Hansel
    sites : list of dict
    consensus : dict
        ``{contig: {ref_pos: base}}`` (BAM mode) or ``{ref_pos: base}``
        (crumbs mode, already scoped to the queried region).
        Empty dict if consensus is unavailable.
    """
    if args.crumbs:
        return load_from_crumbs(
            args.crumbs,
            region=region_str,
            window=args.window,
        )
    return load_from_bam(
        args.bam,
        region=region_str,
        min_depth=args.min_depth,
        min_allele_freq=args.min_af,
        min_mapq=args.min_mapq,
        min_baseq=args.min_baseq,
        window=args.window,
    )


def _count_reads(args, region_str):
    """Return the number of mapped reads covering *region_str*.

    Uses a direct BAM fetch in BAM mode.  In crumbs mode the BAM is not
    available, so 0 is returned.
    """
    if not args.bam:
        return 0
    # Must not pass region_str directly as region=... : pysam's own region-
    # string parsing does a left-to-right split on ":", which truncates a
    # contig name that itself contains a colon -- the same failure mode the
    # colon-in-contig-name fix addresses elsewhere, but this call site was
    # missed because it goes straight to pysam rather than through any of
    # hansel-gretel's own parsing. Use the same rsplit-based kwargs here too.
    fetch_kwargs = _parse_region_to_fetch_kwargs(region_str)
    with pysam.AlignmentFile(args.bam, "rb") as bam:
        return bam.count(read_callback="nofilter", **fetch_kwargs)


_COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def _revcomp(seq):
    """Return the reverse complement of a nucleotide string."""
    return seq.translate(_COMP)[::-1]


def _parse_region_strand(region_str):
    """Return (normalised_region_str, strand) for a samtools-style region.

    If the user supplies reversed coordinates (start > end), the coordinates
    are swapped to produce a valid forward query and strand is set to ``'-'``.
    Otherwise the region_str is returned unchanged and strand is ``'+'``.
    """
    if not region_str or ":" not in region_str:
        return region_str, "+"
    # rsplit, not split: contig names may themselves contain a colon.
    contig, coords = region_str.rsplit(":", 1)
    if "-" not in coords:
        return region_str, "+"
    try:
        s_str, e_str = coords.split("-", 1)
        s, e = int(s_str), int(e_str)
    except ValueError:
        return region_str, "+"
    if s > e:
        return f"{contig}:{e}-{s}", "-"
    return region_str, "+"


def _sanitize(s):
    """Replace filesystem-unsafe characters and collapse runs of underscores."""
    s = re.sub(r'[^\w\-]', '_', s)
    return re.sub(r'_+', '_', s).strip('_')


def _make_filename(region):
    """Build a safe FASTA filename from a GFF region dict.

    Format (with gene name):    ``{unique_id}__{gene_name}__{contig}_{start}-{end}.fasta``
    Format (without gene name): ``{unique_id}__{contig}_{start}-{end}.fasta``

    The unique ID is taken from the ``ID`` attribute (GFF3) or ``gene_id``
    (GTF) — fields that are always present.  The gene name is appended when
    available from ``Name`` / ``gene`` (GFF3) or ``gene_name`` (GTF).
    All components are sanitised so the filename is safe on all platforms.
    """
    attrs = region.get("attrs", {})
    region_str = region["region_str"]

    # --- unique ID ---
    uid = (
        attrs.get("gene_id")        # GTF
        or attrs.get("transcript_id")  # GTF fallback
        or attrs.get("ID")          # GFF3
        or region["label"]          # last resort
    )
    # Strip tool-added prefixes (e.g. Prokka writes "cds_PROKKA_00001")
    for prefix in ("cds_", "gene_", "rna_", "CDS:", "gene:"):
        if uid.lower().startswith(prefix.lower()):
            uid = uid[len(prefix):]
            break

    # --- gene name (optional) ---
    gene_name = (
        attrs.get("gene_name")   # GTF
        or attrs.get("Name")     # GFF3
        or attrs.get("gene")     # GFF3 alternative
    )
    # Suppress if it duplicates the ID (some tools echo the ID as the name)
    if gene_name and gene_name == uid:
        gene_name = None

    # --- assemble ---
    safe_region = region_str.replace(":", "_")
    parts = [_sanitize(uid)]
    if gene_name:
        parts.append(_sanitize(gene_name))
    parts.append(safe_region)
    return "__".join(parts) + ".fasta"


def _make_filename_simple(label, region_str):
    """Filename for single-region mode where no GFF attrs are available."""
    safe_label = _sanitize(label)
    safe_region = region_str.replace(":", "_")
    return f"{safe_label}__{safe_region}.fasta"


def _build_full_seq(path, sites, consensus, region_str):
    """Reconstruct the full-length haplotype sequence for a region.

    Fills a byte array with consensus bases for every position in the region,
    then substitutes the path-chosen allele at each variant site.  Positions
    with no read coverage are left as ``'N'``.

    Parameters
    ----------
    path : list
        Path as returned by ``generate_path``; sentinel at index 0, alleles
        at indices 1..n_traversed.
    sites : list of dict
        Variant-site catalogue for the region (same order as path indices).
    consensus : dict
        Either ``{contig: {ref_pos: base}}`` (BAM mode) or
        ``{ref_pos: base}`` (crumbs mode, already scoped to the region).
    region_str : str or None
        Samtools-style region string ``"contig:start-end"`` (1-based, inclusive).
        When ``None`` or unparseable, falls back to variant-sites-only output.

    Returns
    -------
    str
        Full-length nucleotide sequence for the region.
    """
    # Fall back to variant-only if we can't determine the region span
    if not consensus or not region_str or ":" not in region_str:
        return "".join(str(s) for s in path[1:])
    try:
        # rsplit, not split: contig names may themselves contain a colon.
        contig, coords = region_str.rsplit(":", 1)
        start_str, end_str = coords.split("-", 1)
        r_start = int(start_str) - 1   # 0-based, inclusive
        r_end   = int(end_str)          # 0-based, exclusive
    except (ValueError, AttributeError):
        return "".join(str(s) for s in path[1:])

    region_len = r_end - r_start
    if region_len <= 0:
        return "".join(str(s) for s in path[1:])

    # Resolve the per-position lookup, handling both dict shapes
    if contig in consensus and isinstance(consensus[contig], dict):
        # BAM mode: {contig: {ref_pos: base}}
        pos_to_base = consensus[contig]
    else:
        # Crumbs mode: {ref_pos: base} already scoped to this region
        pos_to_base = consensus

    # Build sequence: start with all-N, fill consensus, then overlay path alleles
    seq = bytearray(b'N' * region_len)
    for ref_pos, base in pos_to_base.items():
        i = ref_pos - r_start
        if 0 <= i < region_len:
            seq[i] = ord(base)

    for site_idx in range(len(path) - 1):   # path[0] is the sentinel
        if site_idx >= len(sites):
            break
        ref_pos = sites[site_idx]["ref_pos"]
        allele  = str(path[site_idx + 1])
        i = ref_pos - r_start
        if 0 <= i < region_len:
            seq[i] = ord(allele)

    return seq.decode("ascii")


def _build_segment_seq(path, seg_sites, all_sites, consensus, region_str):
    """Build a full-region sequence for one segment of a multi-segment reconstruction.

    Identical to ``_build_full_seq`` for non-variant positions (consensus fill,
    uncovered positions stay ``'N'``).  At variant positions the logic differs:

    * Sites belonging to **this** segment that were traversed → path allele.
    * All other variant positions (other segments, or untraversed tail of this
      segment) → ``'N'``, indicating no phasing information from this path.

    Parameters
    ----------
    path : list
        Path as returned by ``generate_path`` for this segment's sub-Hansel;
        sentinel at index 0, alleles at indices 1..n_traversed.
    seg_sites : list of dict
        Variant-site catalogue for this segment only (subset of *all_sites*).
    all_sites : list of dict
        Full variant-site catalogue for the entire region.
    consensus : dict
        Per-position consensus — same format as ``_build_full_seq``.
    region_str : str or None
        Samtools-style region string for the full region.

    Returns
    -------
    str
        Full-length nucleotide sequence with segment alleles and Ns elsewhere.
    """
    if not consensus or not region_str or ":" not in region_str:
        return "".join(str(s) for s in path[1:])
    try:
        # rsplit, not split: contig names may themselves contain a colon.
        contig, coords = region_str.rsplit(":", 1)
        start_str, end_str = coords.split("-", 1)
        r_start = int(start_str) - 1
        r_end   = int(end_str)
    except (ValueError, AttributeError):
        return "".join(str(s) for s in path[1:])

    region_len = r_end - r_start
    if region_len <= 0:
        return "".join(str(s) for s in path[1:])

    if contig in consensus and isinstance(consensus[contig], dict):
        pos_to_base = consensus[contig]
    else:
        pos_to_base = consensus

    # Fill consensus at non-variant positions
    seq = bytearray(b'N' * region_len)
    for ref_pos, base in pos_to_base.items():
        i = ref_pos - r_start
        if 0 <= i < region_len:
            seq[i] = ord(base)

    # Overwrite ALL variant positions with N (other segments unknown)
    for site in all_sites:
        i = site["ref_pos"] - r_start
        if 0 <= i < region_len:
            seq[i] = ord('N')

    # Fill this segment's traversed alleles
    for site_idx in range(len(path) - 1):
        if site_idx >= len(seg_sites):
            break
        ref_pos = seg_sites[site_idx]["ref_pos"]
        allele  = str(path[site_idx + 1])
        i = ref_pos - r_start
        if 0 <= i < region_len:
            seq[i] = ord(allele)

    return seq.decode("ascii")


def _reconstruct_region(region_str, label, args, output_fh=None, strand="+"):
    """Run the full Gretel pipeline for one region.

    Returns a summary dict:
        label, region_str, n_sites, n_haplotypes, best_log10p
    Prints FASTA records to stdout.
    Writes progress to stderr.

    Parameters
    ----------
    strand : str
        ``'+'`` (default) or ``'-'``.  When ``'-'``, each recovered sequence
        is reverse-complemented before output so that it reads 5'→3' on the
        annotated strand.
    """
    try:
        h, sites, consensus = _load_region(args, region_str)
    except NoVariantSites as exc:
        # Region has coverage but no detectable variation — the consensus IS
        # the single haplotype.  Output it rather than silently skipping.
        out = output_fh or sys.stdout
        seq = _build_full_seq(["_"], [], exc.consensus, region_str)
        all_n = not seq or all(b == "N" for b in seq)
        if not all_n:
            n_reads = _count_reads(args, region_str)
            if strand == "-":
                seq = _revcomp(seq)
            sys.stderr.write(
                f"[hansel-haplotype] {label} ({region_str}): "
                f"no variant sites — emitting consensus as single haplotype "
                f"({n_reads} reads)\n"
            )
            print(f"\n# region={region_str} label={label} sites=0", file=out)
            print(
                f">{label}|haplotype_1  region={region_str}  strand={strand}"
                f"  sites=0/0  consensus_only",
                file=out,
            )
            print(seq, file=out)
            return {"label": label, "region_str": region_str,
                    "n_sites": 0, "n_haplotypes": 1, "n_reads": n_reads,
                    "best_log10p": None}
        sys.stderr.write(
            f"[hansel-haplotype] SKIP {label} ({region_str}): no variant sites, no coverage\n"
        )
        return {"label": label, "region_str": region_str,
                "n_sites": 0, "n_haplotypes": 0, "n_reads": 0, "best_log10p": None}
    except ValueError:
        sys.stderr.write(f"[hansel-haplotype] SKIP {label} ({region_str}): no variant sites\n")
        return {"label": label, "region_str": region_str,
                "n_sites": 0, "n_haplotypes": 0, "n_reads": 0, "best_log10p": None}

    n_sites = len(sites)
    if n_sites < args.min_sites:
        sys.stderr.write(
            f"[hansel-haplotype] SKIP {label} ({region_str}): "
            f"only {n_sites} variant site(s) (--min-sites={args.min_sites})\n"
        )
        return {"label": label, "region_str": region_str,
                "n_sites": n_sites, "n_haplotypes": 0, "n_reads": h.n_slices,
                "best_log10p": None}

    segments = detect_breakpoints(h, n_sites)
    n_segs = len(segments)
    is_multi = n_segs > 1

    sys.stderr.write(
        f"[hansel-haplotype] {label} ({region_str}): "
        f"{n_sites} sites, {h.n_slices} reads"
        + (f", {n_segs} disconnected segments" if is_multi else "")
        + "\n"
    )

    original_h = h.copy()
    n_total_recovered = 0
    best_log10p = None
    out = output_fh or sys.stdout

    print(
        f"\n# region={region_str} label={label} sites={n_sites}"
        + (f" segments={n_segs}" if is_multi else ""),
        file=out,
    )

    for seg_idx, (seg_start, seg_end) in enumerate(segments):
        n_seg_sites = seg_end - seg_start + 1
        seg_sites = sites[seg_start - 1 : seg_end]   # 0-indexed slice

        if is_multi:
            work_h = extract_segment_hansel(original_h, seg_start, seg_end, n_sites)
            orig_h = work_h.copy()
        else:
            work_h = h
            orig_h = original_h

        seg_n_recovered = 0

        for hap_n in range(1, args.n_haplotypes + 1):
            path, probs, min_marginal = generate_path(n_seg_sites, work_h, orig_h)

            if path is None:
                sys.stderr.write(
                    f"[hansel-haplotype] {label}"
                    + (f" seg {seg_idx+1}/{n_segs}" if is_multi else "")
                    + f": no further haplotypes after {seg_n_recovered}\n"
                )
                break

            n_traversed = probs["n_traversed"]
            truncated = probs["truncated"]
            completeness = n_traversed / n_seg_sites

            if args.min_completeness is not None and completeness < args.min_completeness:
                sys.stderr.write(
                    f"[hansel-haplotype] {label} hap {hap_n}"
                    + (f" seg {seg_idx+1}/{n_segs}" if is_multi else "")
                    + f": completeness={completeness:.2f} < --min-completeness={args.min_completeness}; stopping\n"
                )
                break

            scores = score_haplotype(path, orig_h, n_permutations=args.permutations)
            hp    = probs["hp_current"]
            hp_uw = scores["hp_original"]

            p_filter = (
                scores["p_permutation"] if scores["p_permutation"] is not None
                else scores["p_analytical"]
            )

            if args.max_p is not None and p_filter > args.max_p:
                sys.stderr.write(
                    f"[hansel-haplotype] {label} hap {hap_n}"
                    + (f" seg {seg_idx+1}/{n_segs}" if is_multi else "")
                    + f": p={p_filter:.4f} > --max-p={args.max_p}; stopping\n"
                )
                break

            if best_log10p is None or hp_uw > best_log10p:
                best_log10p = hp_uw

            if is_multi:
                seq = _build_segment_seq(path, seg_sites, sites, consensus, region_str)
            else:
                seq = _build_full_seq(path, sites, consensus, region_str)

            if strand == "-":
                seq = _revcomp(seq)

            decisive = count_decisive_reads(path, orig_h)

            p_perm_str = (
                f"  p_permutation={scores['p_permutation']:.4f}"
                if scores["p_permutation"] is not None else ""
            )
            trunc_str  = "  TRUNCATED" if truncated else ""
            strand_str = f"  strand={strand}"
            seg_str    = f"  segment={seg_idx+1}/{n_segs}" if is_multi else ""

            print(
                f">{label}|haplotype_{hap_n}  region={region_str}{strand_str}"
                f"{seg_str}"
                f"  sites={n_traversed}/{n_seg_sites}"
                f"  decisive_reads={decisive}"
                f"  log10p={hp:.3f}  log10p_original={hp_uw:.3f}"
                f"  z={scores['z_score']:.2f}  p_analytical={scores['p_analytical']:.4f}"
                f"{p_perm_str}{trunc_str}",
                file=out,
            )
            print(seq, file=out)
            n_total_recovered += 1
            seg_n_recovered += 1

            if truncated:
                sys.stderr.write(
                    f"[hansel-haplotype] {label}"
                    + (f" seg {seg_idx+1}/{n_segs}" if is_multi else "")
                    + f": haplotype {hap_n} truncated at site {n_traversed}/{n_seg_sites}; stopping segment\n"
                )
                break

            if hap_n < args.n_haplotypes:
                reweight_hansel_from_path(work_h, path, min_marginal)

    return {
        "label":        label,
        "region_str":   region_str,
        "n_sites":      n_sites,
        "n_haplotypes": n_total_recovered,
        "n_reads":      h.n_slices,
        "best_log10p":  best_log10p,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _build_parser():
    p = argparse.ArgumentParser(
        prog="hansel-haplotype",
        description=(
            "Reconstruct haplotypes from a sorted, indexed BAM file using "
            "repeated greedy traversal of a Hansel co-occurrence graph (Gretel algorithm). "
            "Each traversal recovers one haplotype sequence; evidence for "
            "that path is then peeled away before the next traversal. "
            "Optionally, supply a GTF/GFF3 annotation to reconstruct haplotypes "
            "for each annotated feature independently."
        ),
    )
    p.add_argument(
        "bam",
        nargs="?",
        default=None,
        help="Sorted, indexed BAM file (.bai index must exist). "
             "Omit when using --crumbs.",
    )
    p.add_argument(
        "--crumbs",
        default=None,
        metavar="FILE",
        help="Crumbs SQLite file produced by hansel-crumbs.  When supplied, "
             "the BAM argument is not required and haplotype reconstruction "
             "reads observations directly from the crumbs file.",
    )

    region_group = p.add_mutually_exclusive_group()
    region_group.add_argument(
        "--region",
        default=None,
        metavar="REGION",
        help="Restrict to a samtools-style region (e.g. chr1:10000-20000). "
             "Cannot be used with --gtf.",
    )
    region_group.add_argument(
        "--gtf",
        default=None,
        metavar="FILE",
        help="GTF or GFF3 annotation file.  Haplotypes are reconstructed "
             "independently for each annotated feature.  Cannot be used with --region.",
    )

    p.add_argument(
        "--feature",
        default="CDS",
        metavar="STR",
        help="Feature type to extract from the GTF/GFF3 (default: CDS). "
             "Common values: CDS, gene, exon.  Ignored unless --gtf is set.",
    )
    p.add_argument(
        "--min-depth",
        type=int,
        default=5,
        metavar="INT",
        help="Minimum total read depth to call a variant site (default: 5).",
    )
    p.add_argument(
        "--min-af",
        type=float,
        default=0.01,
        metavar="FLOAT",
        help="Minimum per-allele frequency (0–1) to retain an allele (default: 0.01).",
    )
    p.add_argument(
        "--min-mapq",
        type=int,
        default=20,
        metavar="INT",
        help="Minimum mapping quality; reads below this are ignored (default: 20).",
    )
    p.add_argument(
        "--min-baseq",
        type=int,
        default=20,
        metavar="INT",
        help="Minimum base quality at the pileup column (default: 20).",
    )
    p.add_argument(
        "--window",
        type=int,
        default=None,
        metavar="INT",
        help="Maximum site-index distance between paired sites. "
             "Recommended: ~50 for short reads. Default: unlimited.",
    )
    p.add_argument(
        "--n-haplotypes",
        type=int,
        default=10,
        metavar="INT",
        help="Maximum number of haplotypes to recover per region (default: 10). "
             "This is an upper bound — the algorithm stops earlier when the graph "
             "is exhausted or when --max-p filtering rejects a path. "
             "Raise for hyper-diverse communities; lower to limit output.",
    )
    p.add_argument(
        "--min-sites",
        type=int,
        default=2,
        metavar="INT",
        help="Skip regions with fewer than this many variant sites (default: 2). "
             "Relevant primarily when --gtf is used.",
    )
    p.add_argument(
        "--permutations",
        type=int,
        default=0,
        metavar="INT",
        help="Number of permutations for haplotype support p-value (default: 0 = analytical only). "
             "Values ≥ 1000 are recommended for reliable estimates.",
    )
    p.add_argument(
        "--max-p",
        type=float,
        default=None,
        metavar="FLOAT",
        help="Discard haplotypes with p-value above this threshold and stop recovering "
             "further haplotypes for that region (default: no filter). "
             "Uses permutation p-value when --permutations > 0, otherwise analytical.",
    )
    p.add_argument(
        "--min-completeness",
        type=float,
        default=None,
        metavar="FLOAT",
        help="Discard truncated haplotypes whose recovered length is below this fraction "
             "of the total variant sites in the region (0–1, default: no filter). "
             "Recovery for that region stops when this threshold is not met.",
    )

    p.add_argument(
        "--outdir",
        default=None,
        metavar="DIR",
        help="Write FASTA output to files in this directory instead of stdout. "
             "In GTF mode each feature is written to its own file named "
             "{label}__{contig}_{start}-{end}.fasta; a summary.tsv is also written. "
             "In single-region mode a single {region}.fasta is written. "
             "The directory is created if it does not exist.",
    )

    # --- Feature filtering (requires --gtf) ---
    fg = p.add_argument_group(
        "feature filtering",
        "Restrict which GFF features are processed. Requires --gtf. "
        "All supplied filters are applied in order (AND logic).",
    )
    fg.add_argument(
        "--id-list",
        default=None,
        metavar="FILE",
        help="Path to a plain-text file of feature identifiers (one per line). "
             "Only features whose label, ID, Name, gene, or product attribute "
             "matches an entry in the file are processed.",
    )
    fg.add_argument(
        "--attr-filter",
        action="append",
        default=None,
        metavar="EXPR",
        help="Filter features by a GFF attribute expression. "
             "May be supplied multiple times (all must match). "
             "Syntax: key  |  key=value  |  key!=value  |  key~substring  |  "
             "key>N  |  key<N  |  key>=N  |  key<=N. "
             "Example: --attr-filter 'COG_category=C' --attr-filter 'evalue<1e-5'",
    )
    fg.add_argument(
        "--annotation-table",
        default=None,
        metavar="FILE",
        help="Path to a TSV/CSV annotation table (e.g. from DRAM or eggNOG-mapper). "
             "Only features whose identifier appears in the table are processed. "
             "Requires --annotation-id-col.",
    )
    fg.add_argument(
        "--annotation-id-col",
        default=None,
        metavar="COL",
        help="Column name in the annotation table that contains feature identifiers "
             "(must match the GFF label, ID, Name, gene, or product attribute).",
    )
    fg.add_argument(
        "--annotation-filter",
        default=None,
        metavar="EXPR",
        help="Filter expression applied to columns of the annotation table "
             "(not the GFF attributes). Same syntax as --attr-filter. "
             "Example: --annotation-filter 'cazy_id=GH13'",
    )
    fg.add_argument(
        "--annotation-sep",
        default="\t",
        metavar="CHAR",
        help="Column delimiter for the annotation table (default: tab). "
             "Use ',' for CSV.",
    )
    return p


def _write_summary_tsv(summaries, path):
    """Write the per-region summary as a TSV file."""
    with open(path, "w") as fh:
        fh.write("label\tregion\tn_sites\tn_reads\tn_haplotypes\tbest_log10p\n")
        for s in summaries:
            log10p = f"{s['best_log10p']:.3f}" if s["best_log10p"] is not None else ""
            fh.write(f"{s['label']}\t{s['region_str']}\t{s['n_sites']}\t"
                     f"{s.get('n_reads', 0)}\t{s['n_haplotypes']}\t{log10p}\n")


def _print_summary(summaries):
    """Write a per-region summary table to stderr."""
    sys.stderr.write("\n")
    sys.stderr.write(
        f"[summary] {'label':<25}  {'region':<30}  {'sites':>5}  {'reads':>6}  {'haplotypes':>10}  {'best_log10p':>11}\n"
    )
    sys.stderr.write("[summary] " + "-" * 100 + "\n")
    for s in summaries:
        log10p_str = f"{s['best_log10p']:>11.3f}" if s["best_log10p"] is not None else f"{'—':>11}"
        hap_str    = f"{s['n_haplotypes']:>10}" if s["n_haplotypes"] > 0 else f"{'—':>10}"
        reads_str  = f"{s.get('n_reads', 0):>6}"
        sys.stderr.write(
            f"[summary] {s['label']:<25}  {s['region_str']:<30}  "
            f"{s['n_sites']:>5}  {reads_str}  {hap_str}  {log10p_str}\n"
        )


def _apply_feature_filters(regions, args):
    """Apply any requested feature filters to *regions* and return the subset."""
    if args.id_list:
        before = len(regions)
        regions = filter_by_ids(regions, args.id_list)
        sys.stderr.write(
            f"[hansel-haplotype] --id-list: {len(regions)}/{before} features kept\n"
        )

    if args.attr_filter:
        before = len(regions)
        try:
            regions = filter_by_attr(regions, args.attr_filter)
        except ValueError as exc:
            sys.stderr.write(f"[hansel-haplotype] ERROR in --attr-filter: {exc}\n")
            sys.exit(1)
        sys.stderr.write(
            f"[hansel-haplotype] --attr-filter: {len(regions)}/{before} features kept\n"
        )

    if args.annotation_table:
        if not args.annotation_id_col:
            sys.stderr.write(
                "[hansel-haplotype] ERROR: --annotation-table requires --annotation-id-col.\n"
            )
            sys.exit(1)
        before = len(regions)
        try:
            regions = filter_by_table(
                regions,
                args.annotation_table,
                args.annotation_id_col,
                annotation_filter=args.annotation_filter,
                sep=args.annotation_sep,
            )
        except ValueError as exc:
            sys.stderr.write(f"[hansel-haplotype] ERROR in --annotation-table: {exc}\n")
            sys.exit(1)
        sys.stderr.write(
            f"[hansel-haplotype] --annotation-table: {len(regions)}/{before} features kept\n"
        )

    return regions


def main(argv=None):
    args = _build_parser().parse_args(argv)

    if args.crumbs and args.bam:
        sys.stderr.write("[hansel-haplotype] ERROR: supply either a BAM or --crumbs, not both.\n")
        sys.exit(1)
    if not args.crumbs and not args.bam:
        sys.stderr.write("[hansel-haplotype] ERROR: supply a BAM file or --crumbs.\n")
        sys.exit(1)

    if args.gtf:
        # --- GTF mode: one reconstruction per annotated feature ---
        sys.stderr.write(
            f"[hansel-haplotype] Parsing {args.feature} features from {args.gtf}\n"
        )

        # Collect contig names for GFF validation
        if args.bam:
            with pysam.AlignmentFile(args.bam, "rb") as bam_fh:
                bam_contigs = set(bam_fh.references)
        else:
            import sqlite3
            with sqlite3.connect(args.crumbs) as _con:
                bam_contigs = {r[0] for r in _con.execute("SELECT DISTINCT contig FROM sites")}

        try:
            regions = parse_gtf(args.gtf, feature_type=args.feature,
                                bam_contigs=bam_contigs)
        except ValueError as exc:
            sys.stderr.write(f"[hansel-haplotype] ERROR: {exc}\n")
            sys.exit(1)

        regions = _apply_feature_filters(regions, args)

        if not regions:
            sys.stderr.write("[hansel-haplotype] No features remain after filtering.\n")
            sys.exit(0)

        sys.stderr.write(
            f"[hansel-haplotype] {len(regions)} {args.feature} feature(s) to process\n"
        )

        if args.outdir:
            os.makedirs(args.outdir, exist_ok=True)

        summaries = []
        for region in regions:
            strand = region.get("strand", "+") or "+"
            if args.outdir:
                fname = _make_filename(region)
                fpath = os.path.join(args.outdir, fname)
                with open(fpath, "w") as fh:
                    summary = _reconstruct_region(
                        region["region_str"], region["label"], args,
                        output_fh=fh, strand=strand,
                    )
                if summary["n_haplotypes"] > 0:
                    sys.stderr.write(f"[hansel-haplotype] Written: {fpath}\n")
            else:
                summary = _reconstruct_region(
                    region["region_str"], region["label"], args, strand=strand,
                )
            summaries.append(summary)

        _print_summary(summaries)

        if args.outdir:
            _write_summary_tsv(summaries, os.path.join(args.outdir, "summary.tsv"))
            sys.stderr.write(
                f"[hansel-haplotype] Summary table: {os.path.join(args.outdir, 'summary.tsv')}\n"
            )

    else:
        # --- Single-region mode ---
        region_str = args.region  # None means whole file (BAM only)
        source = args.crumbs or args.bam

        if args.crumbs and region_str is None:
            sys.stderr.write("[hansel-haplotype] ERROR: --crumbs requires --region.\n")
            sys.exit(1)

        # Detect reversed coordinates (start > end) as a minus-strand signal.
        region_str, strand = _parse_region_strand(region_str)
        if strand == "-":
            sys.stderr.write(
                f"[hansel-haplotype] Reversed coordinates detected: "
                f"treating as minus strand, normalised region to {region_str}\n"
            )

        label = region_str or source

        sys.stderr.write(f"[hansel-haplotype] Loading {source} ...\n")

        if args.outdir:
            os.makedirs(args.outdir, exist_ok=True)
            fname = _make_filename_simple(label, region_str) if region_str else "haplotypes.fasta"
            fpath = os.path.join(args.outdir, fname)
            with open(fpath, "w") as fh:
                _reconstruct_region(region_str, label, args, output_fh=fh, strand=strand)
            sys.stderr.write(f"[hansel-haplotype] Written: {fpath}\n")
        else:
            _reconstruct_region(region_str, label, args, strand=strand)


if __name__ == "__main__":
    main()
