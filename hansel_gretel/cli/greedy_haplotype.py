#!/usr/bin/env python3
"""Reconstruct haplotypes from a BAM file using greedy Hansel graph traversal.

The graph is built from the BAM using pileup-driven variant-site discovery.
After each traversal the evidence for the recovered path is down-weighted
("peeled") so that successive traversals favour different haplotypes.
Results are printed as FASTA-like records to standard output.

Usage::

    hansel-haplotype sample.bam
    hansel-haplotype sample.bam --n-haplotypes 3
    hansel-haplotype sample.bam --region chr1:10000-50000 --min-depth 10 --window 50
"""

import argparse
import sys

from hansel_gretel import load_from_bam
from hansel_gretel.hansel import HanselSymbol


# ---------------------------------------------------------------------------
# Core traversal helpers
# ---------------------------------------------------------------------------

def _greedy_traverse(h, n_positions):
    """Walk through all positions, always picking the highest-weight symbol.

    Parameters
    ----------
    h : hansel_gretel.Hansel
        A populated Hansel co-occurrence graph.
    n_positions : int
        Number of variable positions in the graph.

    Returns
    -------
    path : list of HanselSymbol
        Ordered symbols (the start sentinel is excluded).
    """
    sentinel_idx = 0
    path = [HanselSymbol(h.symbols_i, sentinel_idx)]
    for pos in range(1, n_positions + 1):
        weights = h.get_edge_weights_at(pos, path)
        if not weights:
            break
        best = max(weights, key=weights.get)
        path.append(best)
    return path[1:]  # drop sentinel


def _peel(h, path, ratio):
    """Down-weight evidence for *path* so the next traversal diverges.

    Parameters
    ----------
    h : hansel_gretel.Hansel
        The graph to update in-place.
    path : list of HanselSymbol
        The path whose evidence should be reduced.
    ratio : float
        Fraction of evidence to remove (e.g. 0.5 removes 50 %).
    """
    for i in range(len(path) - 1):
        h.reweight_observation(
            str(path[i]), str(path[i + 1]),
            i + 1, i + 2,
            ratio,
        )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _build_parser():
    p = argparse.ArgumentParser(
        prog="hansel-haplotype",
        description=(
            "Reconstruct haplotypes from a sorted, indexed BAM file using "
            "repeated greedy traversal of a Hansel co-occurrence graph. "
            "Each traversal recovers one haplotype sequence; evidence for "
            "that path is then peeled away before the next traversal."
        ),
    )
    p.add_argument("bam", help="Sorted, indexed BAM file (.bai index must exist)")
    p.add_argument(
        "--region",
        default=None,
        metavar="REGION",
        help="Restrict to a samtools-style region (e.g. chr1:10000-20000). "
             "Default: scan the whole file.",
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
             "Recommended: set to ~50 for short reads. Default: unlimited.",
    )
    p.add_argument(
        "--n-haplotypes",
        type=int,
        default=2,
        metavar="INT",
        help="Number of haplotypes to recover (default: 2).",
    )
    p.add_argument(
        "--peel-ratio",
        type=float,
        default=0.5,
        metavar="FLOAT",
        help="Fraction of evidence removed from the graph after each "
             "traversal (default: 0.5).",
    )
    return p


def main(argv=None):
    args = _build_parser().parse_args(argv)

    print(f"[hansel-haplotype] Loading {args.bam} ...", flush=True)
    try:
        h, sites = load_from_bam(
            args.bam,
            region=args.region,
            min_depth=args.min_depth,
            min_allele_freq=args.min_af,
            min_mapq=args.min_mapq,
            min_baseq=args.min_baseq,
            window=args.window,
        )
    except ValueError as exc:
        print(f"[hansel-haplotype] ERROR: {exc}", file=sys.stderr)
        sys.exit(1)

    print(
        f"[hansel-haplotype] {len(sites)} variant sites, "
        f"{h.n_slices} reads\n",
        flush=True,
    )

    for hap_n in range(1, args.n_haplotypes + 1):
        path = _greedy_traverse(h, len(sites))
        seq = "".join(str(s) for s in path)

        print(f">haplotype_{hap_n}  sites={len(path)}")
        print(seq)

        if hap_n < args.n_haplotypes:
            _peel(h, path, ratio=args.peel_ratio)


if __name__ == "__main__":
    main()
