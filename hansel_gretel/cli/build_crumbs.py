#!/usr/bin/env python3
"""Build a crumbs observation store from a BAM file.

The crumbs file is a compressed, indexed SQLite database containing all
variant sites and read-level observations for a BAM.  It is built once
and then used by hansel-haplotype --crumbs in place of the BAM, avoiding
repeated BAM I/O when reconstructing haplotypes across many genomic regions.

Usage::

    hansel-crumbs sample.bam sample.crumbs
    hansel-crumbs sample.bam sample.crumbs --region chr1:10000-50000
    hansel-crumbs sample.bam sample.crumbs --min-depth 10 --min-af 0.05
"""

import argparse
import sys

from hansel_gretel.crumbs import build_crumbs


def _build_parser():
    p = argparse.ArgumentParser(
        prog="hansel-crumbs",
        description=(
            "Build a crumbs observation store from a sorted, indexed BAM file. "
            "The resulting SQLite file encodes all variant sites and read-level "
            "co-occurrence observations genome-wide (or for a specified region). "
            "Pass it to hansel-haplotype --crumbs to reconstruct haplotypes for "
            "any sub-region without re-reading the BAM."
        ),
    )
    p.add_argument("bam",    help="Sorted, indexed BAM file (.bai index must exist)")
    p.add_argument("output", help="Destination path for the crumbs SQLite file")

    p.add_argument(
        "--region",
        default=None,
        metavar="REGION",
        help="Restrict to a samtools-style region (e.g. chr1:10000-20000). "
             "Default: scan the entire file.",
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
    return p


def main(argv=None):
    args = _build_parser().parse_args(argv)

    region_label = args.region or "whole file"
    print(
        "[hansel-crumbs] Building crumbs from: {}  region: {}".format(
            args.bam, region_label
        ),
        flush=True,
    )

    try:
        n_sites = build_crumbs(
            args.bam,
            args.output,
            region=args.region,
            min_depth=args.min_depth,
            min_allele_freq=args.min_af,
            min_mapq=args.min_mapq,
            min_baseq=args.min_baseq,
        )
    except ValueError as exc:
        print("[hansel-crumbs] ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)

    print("[hansel-crumbs] Variant sites written : {}".format(n_sites))
    print("[hansel-crumbs] Crumbs file           : {}".format(args.output))


if __name__ == "__main__":
    main()
