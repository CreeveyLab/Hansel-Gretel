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

from hansel_gretel import load_from_bam, parse_gtf, filter_by_ids, filter_by_attr, filter_by_table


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

    # --- Feature filtering (requires --gtf) ---
    fg = p.add_argument_group(
        "feature filtering",
        "Restrict which GFF features are summarised. Requires --gtf. "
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
             "key>N  |  key<N  |  key>=N  |  key<=N.",
    )
    fg.add_argument(
        "--annotation-table",
        default=None,
        metavar="FILE",
        help="Path to a TSV/CSV annotation table. "
             "Only features whose identifier appears in the table are processed. "
             "Requires --annotation-id-col.",
    )
    fg.add_argument(
        "--annotation-id-col",
        default=None,
        metavar="COL",
        help="Column name in the annotation table that contains feature identifiers.",
    )
    fg.add_argument(
        "--annotation-filter",
        default=None,
        metavar="EXPR",
        help="Filter expression applied to columns of the annotation table. "
             "Same syntax as --attr-filter.",
    )
    fg.add_argument(
        "--annotation-sep",
        default="\t",
        metavar="CHAR",
        help="Column delimiter for the annotation table (default: tab). "
             "Use ',' for CSV.",
    )
    return p


def _summarise_single(bam_path, region, args):
    """Load and print a summary for one region."""
    try:
        hansel_obj, sites, _consensus = load_from_bam(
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


def _apply_feature_filters(regions, args):
    """Apply any requested feature filters to *regions* and return the subset."""
    if args.id_list:
        before = len(regions)
        regions = filter_by_ids(regions, args.id_list)
        print(f"[hansel-build] --id-list: {len(regions)}/{before} features kept")

    if args.attr_filter:
        before = len(regions)
        try:
            regions = filter_by_attr(regions, args.attr_filter)
        except ValueError as exc:
            print(f"[hansel-build] ERROR in --attr-filter: {exc}", file=sys.stderr)
            sys.exit(1)
        print(f"[hansel-build] --attr-filter: {len(regions)}/{before} features kept")

    if args.annotation_table:
        if not args.annotation_id_col:
            print("[hansel-build] ERROR: --annotation-table requires --annotation-id-col.",
                  file=sys.stderr)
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
            print(f"[hansel-build] ERROR in --annotation-table: {exc}", file=sys.stderr)
            sys.exit(1)
        print(f"[hansel-build] --annotation-table: {len(regions)}/{before} features kept")

    return regions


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

        regions = _apply_feature_filters(regions, args)
        if not regions:
            print("[hansel-build] No features remain after filtering.", file=sys.stderr)
            sys.exit(0)

        print(f"[hansel-build] {len(regions)} {args.feature} feature(s) found\n")

        header = f"{'label':<25}  {'region':<30}  {'sites':>5}  {'reads':>6}  {'observations':>12}"
        print(header)
        print("-" * len(header))

        for region in regions:
            try:
                hansel_obj, sites, _consensus = load_from_bam(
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
