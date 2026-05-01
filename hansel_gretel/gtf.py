"""GTF / GFF3 region parser for Hansel & Gretel.

Reads an annotation file, filters to a requested feature type, and returns
region descriptors that can be fed directly to :func:`hansel_gretel.load_from_bam`.

Both GTF (ENSEMBL / Prokka ``--kingdom eukaryota``) and GFF3 (Prokka default,
DRAM, NCBI RefSeq) attribute styles are supported and detected automatically.

Post-parsing filters
--------------------
Three standalone filter functions operate on the list returned by
:func:`parse_gtf` and can be stacked in any combination:

- :func:`filter_by_ids`   — keep only features whose ID/label is in a supplied set
- :func:`filter_by_attr`  — keep features matching one or more attribute expressions
- :func:`filter_by_table` — join against an external annotation TSV and filter

Attribute filter expression syntax (used by both :func:`filter_by_attr` and
the ``annotation_filter`` parameter of :func:`filter_by_table`)::

    key              feature must have this attribute (any value)
    key=value        exact string match
    key!=value       string inequality
    key~pattern      case-insensitive substring match
    key>N            numerical greater-than  (falls back to lexicographic)
    key<N            numerical less-than
    key>=N           numerical greater-than-or-equal
    key<=N           numerical less-than-or-equal
"""

import csv
import re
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


# ---------------------------------------------------------------------------
# Post-parsing filters
# ---------------------------------------------------------------------------

def filter_by_ids(regions, ids):
    """Keep only features whose identifier matches any entry in *ids*.

    The match is attempted against the feature's ``label`` and against the
    values of the ``ID``, ``Name``, ``gene``, ``gene_id``, ``gene_name``,
    ``transcript_id``, and ``product`` attributes (whichever are present).

    Parameters
    ----------
    regions : list of dict
        Region list as returned by :func:`parse_gtf`.
    ids : str, list, or set
        A path to a plain-text file (one identifier per line), or a
        collection of identifier strings.

    Returns
    -------
    list of dict
        Filtered subset of *regions*, preserving order.
    """
    if isinstance(ids, str):
        with open(ids) as fh:
            id_set = {line.strip() for line in fh if line.strip() and not line.startswith("#")}
    else:
        id_set = set(ids)

    _ID_KEYS = ("ID", "Name", "gene", "gene_id", "gene_name", "transcript_id", "product")

    def _matches(region):
        if region["label"] in id_set:
            return True
        for key in _ID_KEYS:
            if region["attrs"].get(key) in id_set:
                return True
        return False

    return [r for r in regions if _matches(r)]


# ---------------------------------------------------------------------------
# Attribute expression filter
# ---------------------------------------------------------------------------

_EXPR_RE = re.compile(r'^([^><=!~\s]+)\s*(>=|<=|!=|>|<|=|~)?\s*(.*)$')


def _parse_expr(expr):
    """Parse a filter expression string into (key, operator, value).

    Returns ``(key, None, None)`` for a bare key (existence check).
    Raises ``ValueError`` for unparseable expressions.
    """
    m = _EXPR_RE.match(expr.strip())
    if not m:
        raise ValueError(f"Cannot parse filter expression: {expr!r}")
    key, op, val = m.group(1), m.group(2) or None, m.group(3)
    return key, op, val if op else None


def _apply_expr(attrs, key, op, val):
    """Return True if *attrs* satisfies the expression (key, op, val)."""
    if key not in attrs:
        return False
    if op is None:
        return True  # bare key — existence check

    attr_val = attrs[key]

    if op == "=":
        return attr_val == val
    if op == "!=":
        return attr_val != val
    if op == "~":
        return val.lower() in attr_val.lower()

    # Numerical comparisons — try float first, fall back to lexicographic
    try:
        a, b = float(attr_val), float(val)
    except (ValueError, TypeError):
        a, b = attr_val, val

    if op == ">":  return a > b
    if op == "<":  return a < b
    if op == ">=": return a >= b
    if op == "<=": return a <= b
    return False


def filter_by_attr(regions, expressions):
    """Keep features that satisfy **all** of the given attribute expressions.

    Parameters
    ----------
    regions : list of dict
        Region list as returned by :func:`parse_gtf`.
    expressions : str or list of str
        One or more filter expression strings.  All must be satisfied
        (AND logic).  See module docstring for expression syntax.

    Returns
    -------
    list of dict
    """
    if isinstance(expressions, str):
        expressions = [expressions]

    parsed = [_parse_expr(e) for e in expressions]

    return [
        r for r in regions
        if all(_apply_expr(r["attrs"], key, op, val) for key, op, val in parsed)
    ]


# ---------------------------------------------------------------------------
# External annotation table filter
# ---------------------------------------------------------------------------

def filter_by_table(regions, table_path, id_col, annotation_filter=None, sep="\t"):
    """Keep features whose ID appears in an external annotation table.

    Optionally, a column in the table can be filtered using the same
    expression syntax as :func:`filter_by_attr`.

    Parameters
    ----------
    regions : list of dict
        Region list as returned by :func:`parse_gtf`.
    table_path : str
        Path to a delimited annotation file (TSV by default).  The first
        row must be a header.
    id_col : str
        Name of the column in the table that contains feature identifiers
        matching the ``label`` or attribute IDs of the GFF features.
    annotation_filter : str or None
        An optional filter expression applied to columns of the annotation
        table (not the GFF attributes).  Uses the same syntax as
        :func:`filter_by_attr`, e.g. ``"cazy_id=GH13"`` or
        ``"identity>=90"``.
    sep : str
        Column delimiter.  Default ``"\\t"`` (TSV).  Use ``","`` for CSV.

    Returns
    -------
    list of dict
    """
    # Load the table and build a set of qualifying IDs
    qualifying_ids = set()
    parsed_filter = _parse_expr(annotation_filter) if annotation_filter else None

    with open(table_path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter=sep)
        if id_col not in (reader.fieldnames or []):
            available = ", ".join(reader.fieldnames or [])
            raise ValueError(
                f"Column {id_col!r} not found in {table_path!r}. "
                f"Available columns: {available}"
            )
        for row in reader:
            feature_id = row.get(id_col, "").strip()
            if not feature_id:
                continue
            if parsed_filter is not None:
                key, op, val = parsed_filter
                if not _apply_expr(row, key, op, val):
                    continue
            qualifying_ids.add(feature_id)

    # Reuse filter_by_ids logic to match qualifying IDs against regions
    return filter_by_ids(regions, qualifying_ids)
