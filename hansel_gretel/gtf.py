"""GTF / GFF3 region parser for Hansel & Gretel.

Reads an annotation file, filters to a requested feature type, and returns
region descriptors that can be fed directly to :func:`hansel_gretel.load_from_bam`.

Both GTF (ENSEMBL / Prokka ``--kingdom eukaryota``) and GFF3 (Prokka default,
DRAM, NCBI RefSeq) attribute styles are supported and detected automatically.
"""

import sys
import warnings


# ---------------------------------------------------------------------------
# Attribute parsers
# ---------------------------------------------------------------------------

def _parse_attrs_gtf(attr_str):
    """Parse a GTF attribute string: ``key "value"; key "value";``"""
    attrs = {}
    for part in attr_str.split(";"):
        part = part.strip()
        if not part:
            continue
        if ' "' in part:
            key, _, rest = part.partition(' "')
            attrs[key.strip()] = rest.rstrip('"')
        elif " " in part:
            key, _, val = part.partition(" ")
            attrs[key.strip()] = val.strip()
    return attrs


def _parse_attrs_gff3(attr_str):
    """Parse a GFF3 attribute string: ``key=value;key=value``"""
    attrs = {}
    for part in attr_str.split(";"):
        part = part.strip()
        if not part or "=" not in part:
            continue
        key, _, val = part.partition("=")
        # GFF3 percent-encodes some characters; decode the common ones
        attrs[key.strip()] = val.strip().replace("%2C", ",").replace("%3B", ";").replace("%3D", "=")
    return attrs


def _detect_attr_style(attr_str):
    """Return ``'gtf'`` or ``'gff3'`` based on the attributes field content.

    GTF always quotes values; GFF3 never does.  The presence of a double-quote
    character is therefore a reliable discriminator.
    """
    return "gtf" if '"' in attr_str else "gff3"


def _best_label(attrs, style):
    """Extract the most human-readable label from an attribute dict."""
    if style == "gtf":
        for key in ("gene_name", "gene_id", "transcript_id", "protein_id"):
            if key in attrs:
                return attrs[key]
    else:
        for key in ("Name", "gene", "product", "ID"):
            if key in attrs:
                # Prokka prefixes CDS IDs with the locus tag; strip common prefixes
                val = attrs[key]
                for prefix in ("cds_", "gene_", "rna_"):
                    if val.lower().startswith(prefix):
                        val = val[len(prefix):]
                return val
    return None


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def parse_gtf(gtf_path, feature_type="CDS", bam_contigs=None):
    """Parse a GTF or GFF3 annotation file and return candidate regions.

    Parameters
    ----------
    gtf_path : str
        Path to a GTF or GFF3 annotation file.  The format is detected
        automatically from the attribute column syntax.
    feature_type : str, optional
        Only return features whose third column matches this value.  Case-
        sensitive.  Default ``"CDS"``, which is appropriate for Prokka /
        microbial data.  Common alternatives: ``"gene"``, ``"exon"``.
    bam_contigs : set or None, optional
        Set of contig names present in the BAM file.  When provided, any GTF
        contig not in this set is flagged with a warning.  Features on those
        contigs are still returned — the caller can decide what to do.

    Returns
    -------
    regions : list of dict
        One entry per matching feature, in file order.  Each dict contains:

        ``contig`` : str
            Reference sequence name (column 1 of the GTF/GFF3 line).
        ``start`` : int
            1-based inclusive start coordinate.
        ``end`` : int
            1-based inclusive end coordinate.
        ``strand`` : str
            ``"+"`` or ``"-"`` (or ``"."`` if unstranded).
        ``feature`` : str
            The feature type as written in the file (e.g. ``"CDS"``).
        ``attrs`` : dict
            All key/value pairs from the attributes column.
        ``label`` : str
            Best available display name (gene_name > gene_id > Name > gene >
            ID > coordinate string).
        ``region_str`` : str
            Samtools-style region string ready for
            :func:`hansel_gretel.load_from_bam`, e.g. ``"contig_1:100-500"``.

    Raises
    ------
    ValueError
        If no features of ``feature_type`` are found in the file.  The error
        message lists the feature types that *are* present to help diagnose
        typos.
    """
    regions = []
    seen_feature_types = set()
    style = None  # detected lazily from first data line

    with open(gtf_path) as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\n")

            # Skip comments and GFF3 pragma lines
            if line.startswith("#"):
                # The GFF3 ##FASTA directive means we've hit embedded sequence
                if line.startswith("##FASTA"):
                    break
                continue

            fields = line.split("\t")
            if len(fields) < 9:
                continue  # malformed line — skip silently

            contig, _source, feat, start_str, end_str, _score, strand, _frame, attr_str = fields[:9]

            seen_feature_types.add(feat)

            if feat != feature_type:
                continue

            # Detect attribute style from the first matching line
            if style is None:
                style = _detect_attr_style(attr_str)

            attrs = (_parse_attrs_gtf if style == "gtf" else _parse_attrs_gff3)(attr_str)

            try:
                start = int(start_str)
                end = int(end_str)
            except ValueError:
                continue

            label = _best_label(attrs, style) or f"{contig}:{start}-{end}"
            region_str = f"{contig}:{start}-{end}"

            regions.append({
                "contig":     contig,
                "start":      start,
                "end":        end,
                "strand":     strand,
                "feature":    feat,
                "attrs":      attrs,
                "label":      label,
                "region_str": region_str,
            })

    if not regions:
        types_found = ", ".join(sorted(seen_feature_types)) or "none"
        raise ValueError(
            f"No '{feature_type}' features found in '{gtf_path}'. "
            f"Feature types present: {types_found}. "
            f"Try --feature with one of those values."
        )

    if bam_contigs is not None:
        gtf_contigs = {r["contig"] for r in regions}
        missing = gtf_contigs - set(bam_contigs)
        if missing:
            warnings.warn(
                f"{len(missing)} contig(s) from the GTF are not present in the BAM "
                f"and will yield no reads: {', '.join(sorted(missing))}",
                UserWarning,
                stacklevel=2,
            )

    return regions
