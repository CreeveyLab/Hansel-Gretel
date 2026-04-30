#!/usr/bin/env python3
"""Build a Hansel co-occurrence graph from a BAM file and print a summary.

Variant sites are discovered from pileup diversity alone — no reference
FASTA or VCF is required.  When a GTF/GFF3 annotation is supplied, a
per-feature site-count table is printed — useful for exploratory analysis
before running hansel-haplotype.

Usage::

    hansel-build sample.bam
    hansel-build sample.bam --region chr1:10000-20000
    hansel-build sample.bam --gtf annotation.gff --feature CDS
    hansel-build sample.bam --min-depth 10 --min-af 0.05 --window 50 --save my_run
"""

import argparse
import sys

import pysam

from hansel_gretel import load_from_bam, parse_gtf


def _build_parser():
    p = argparse.ArgumentParser(
        prog="hansel-build",
        description=(
            "Build a Hansel co-occurrence graph from a sorted, indexed BAM file. "
            "Variant sites are discovered automatically from pileup diversity — "
            "no reference FASTA or VCF is required.  Supply a GTF/GFF3 file to "
            "summarise variant site counts across annotated features."
        ),
    )
    p.add_argument("bam", help="Sorted, indexed BAM file (.bai index must exist)")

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
        help="GTF or GFF3 annotation file.  Prints a per-feature summary table "
             "instead of a single graph summary.  Cannot be used with --region.",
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
        "--save",
        default=None,
        metavar="PREFIX",
        help="Save the Hansel matrix to disk using this filename prefix. "
             "Ignored when --gtf is used.",
    )
    return p


def _summarise_single(bam_path, region, args):
    """Load and print a summary for one region."""
    try:
        hansel_obj, sites = load_from_bam(
            bam_path,
            region=region,
            min_depth=args.min_depth,
            min_allele_freq=args.min_af,
            min_mapq=args.min_mapq,
            min_baseq=args.min_baseq,
            window=args.window,
        )
    except ValueError as exc:
        print(f"[hansel-build] ERROR: {exc}", file=sys.stderr)
        return None, None

    print(f"[hansel-build] Variant sites : {len(sites)}")
    print(f"[hansel-build] Reads used    : {hansel_obj.n_slices}")
    print(f"[hansel-build] Observations  : {hansel_obj.n_crumbs}")

    print("\n[hansel-build] First 10 variant sites:")
    for idx, site in enumerate(sites[:10], start=1):
        allele_str = ", ".join(
            f"{b}:{c}" for b, c in sorted(site["alleles"].items())
        )
        print(f"  {idx:4d}  {site['contig']}:{site['ref_pos'] + 1:<10}  [{allele_str}]")

    return hansel_obj, sites


def main(argv=None):
    args = _build_parser().parse_args(argv)

    if args.gtf:
        # --- GTF mode: per-feature site-count table ---
        print(f"[hansel-build] Parsing {args.feature} features from {args.gtf}", flush=True)

        with pysam.AlignmentFile(args.bam, "rb") as bam_fh:
            bam_contigs = set(bam_fh.references)

        try:
            regions = parse_gtf(args.gtf, feature_type=args.feature,
                                bam_contigs=bam_contigs)
        except ValueError as exc:
            print(f"[hansel-build] ERROR: {exc}", file=sys.stderr)
            sys.exit(1)

        print(f"[hansel-build] {len(regions)} {args.feature} feature(s) found\n")

        header = f"{'label':<25}  {'region':<30}  {'sites':>5}  {'reads':>6}  {'observations':>12}"
        print(header)
        print("-" * len(header))

        for region in regions:
            try:
                hansel_obj, sites = load_from_bam(
                    args.bam,
                    region=region["region_str"],
                    min_depth=args.min_depth,
                    min_allele_freq=args.min_af,
                    min_mapq=args.min_mapq,
                    min_baseq=args.min_baseq,
                    window=args.window,
                )
                print(
                    f"{region['label']:<25}  {region['region_str']:<30}  "
                    f"{len(sites):>5}  {hansel_obj.n_slices:>6}  {hansel_obj.n_crumbs:>12}"
                )
            except ValueError:
                print(
                    f"{region['label']:<25}  {region['region_str']:<30}  "
                    f"{'0':>5}  {'—':>6}  {'—':>12}"
                )

    else:
        # --- Single-region mode (original behaviour) ---
        region_label = args.region or "whole file"
        print(f"[hansel-build] Loading BAM: {args.bam}  region: {region_label}", flush=True)

        hansel_obj, sites = _summarise_single(args.bam, args.region, args)

        if hansel_obj is not None and args.save:
            hansel_obj.save_hansel_dump(args.save)
            print(f"\n[hansel-build] Matrix saved to prefix: {args.save}")


if __name__ == "__main__":
    main()
