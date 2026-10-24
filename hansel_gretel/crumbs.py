"""Pre-built observation store (crumbs file) for Hansel.

Builds a genome-wide, indexed SQLite database from a BAM file once, then
serves fast per-region Hansel matrices without touching the BAM again.

Schema
------
meta      — key/value build parameters
sites     — one row per variant site (contig, ref_pos, alleles JSON)
read_obs  — one row per informative read, observations packed as a binary blob

Blob format
-----------
Each observation is 5 bytes: a 4-byte big-endian uint32 site_id followed by
one ASCII byte for the allele character.  All observations for a single read
are concatenated into one blob, keeping row count proportional to reads rather
than (reads × sites_per_read).

The range index on (min_site_id, max_site_id) makes region queries efficient:
a single range scan finds candidate reads, then obs_blob is unpacked and
filtered in Python to the exact sites in the target region.

The window parameter is intentionally NOT applied at build time so that
load_from_crumbs can use any window value without rebuilding.
"""

import bisect
import json
import struct
import sqlite3
from collections import defaultdict

import pysam

from .bam import (_discover_variant_sites, _get_allele_at,
                  _DNA_SYMBOLS, _DNA_UNSYMBOLS, NoVariantSites)
from .hansel import Hansel


_SCHEMA = """
CREATE TABLE IF NOT EXISTS meta (
    key   TEXT PRIMARY KEY,
    value TEXT
);
CREATE TABLE IF NOT EXISTS sites (
    site_id  INTEGER PRIMARY KEY,
    contig   TEXT    NOT NULL,
    ref_pos  INTEGER NOT NULL,
    alleles  TEXT    NOT NULL
);
CREATE INDEX IF NOT EXISTS idx_sites_region ON sites (contig, ref_pos);
CREATE TABLE IF NOT EXISTS read_obs (
    read_id     INTEGER PRIMARY KEY,
    min_site_id INTEGER NOT NULL,
    max_site_id INTEGER NOT NULL,
    obs_blob    BLOB    NOT NULL
);
CREATE INDEX IF NOT EXISTS idx_read_obs_range ON read_obs (min_site_id, max_site_id);
CREATE TABLE IF NOT EXISTS consensus_seq (
    contig TEXT PRIMARY KEY,
    seq    BLOB NOT NULL
);
"""

_BATCH = 10_000
_SITE_ID_STRUCT = struct.Struct(">I")  # 4-byte big-endian uint32


def build_crumbs(bam_path, crumbs_path, region=None,
                 min_depth=5, min_allele_freq=0.01,
                 min_mapq=20, min_baseq=20):
    """Scan a BAM file and write a crumbs SQLite store.

    Parameters
    ----------
    bam_path : str
        Path to a sorted, indexed BAM file.
    crumbs_path : str
        Destination path for the SQLite crumbs file.
    region : str or None
        Samtools-style region string, or None to scan the entire file.
    min_depth, min_allele_freq, min_mapq, min_baseq
        Same filtering parameters as load_from_bam.

    Returns
    -------
    int
        Number of variant sites written.
    """
    sites, consensus = _discover_variant_sites(
        bam_path, region, min_depth, min_allele_freq, min_mapq, min_baseq
    )
    if not sites:
        raise ValueError(
            "No variant sites found in {!r} (region={!r}).".format(bam_path, region)
        )

    con = sqlite3.connect(crumbs_path)
    try:
        con.executescript(_SCHEMA)
        _write_sites(con, sites)
        _write_consensus(con, bam_path, consensus)
        n_reads = _write_observations(con, bam_path, region, min_mapq, sites)
        con.executemany("INSERT OR REPLACE INTO meta VALUES (?, ?)", [
            ("bam_path",        bam_path),
            ("region",          region or ""),
            ("min_depth",       str(min_depth)),
            ("min_allele_freq", str(min_allele_freq)),
            ("min_mapq",        str(min_mapq)),
            ("min_baseq",       str(min_baseq)),
            ("n_sites",         str(len(sites))),
            ("n_reads",         str(n_reads)),
        ])
        con.commit()
    finally:
        con.close()

    return len(sites)


def load_from_crumbs(crumbs_path, region, window=None, L=1):
    """Build a Hansel graph from a crumbs file for the given region.

    Parameters
    ----------
    crumbs_path : str
        Path to a crumbs SQLite file produced by build_crumbs.
    region : str
        Samtools-style region string, e.g. ``"chr1:10000-20000"``.
    window : int or None
        Maximum site-index distance for pairwise observations.  None = no limit.
        Can differ freely from the value used at build time.
    L : int
        Hansel look-back parameter.  Default 1.

    Returns
    -------
    hansel_obj : Hansel
    sites : list of dict
        Same contract as load_from_bam.
    consensus : dict
        Mapping ``{ref_pos: base}`` for the queried region, built from the
        per-contig consensus BLOB stored at build time.  Empty dict if the
        crumbs file pre-dates consensus storage.
    """
    contig, start, stop = _parse_region(region)

    con = sqlite3.connect("file:{}?mode=ro".format(crumbs_path), uri=True)
    try:
        rows = con.execute(
            "SELECT site_id, ref_pos, alleles FROM sites "
            "WHERE contig = ? AND ref_pos >= ? AND ref_pos < ? "
            "ORDER BY ref_pos",
            (contig, start, stop),
        ).fetchall()

        if not rows:
            # Fetch consensus for the region so callers can emit the invariant sequence.
            consensus = {}
            try:
                seq_row = con.execute(
                    "SELECT seq FROM consensus_seq WHERE contig = ?", (contig,)
                ).fetchone()
                if seq_row:
                    region_bytes = seq_row[0][start:stop]
                    consensus = {
                        start + i: chr(b)
                        for i, b in enumerate(region_bytes)
                        if b != ord('N')
                    }
            except sqlite3.OperationalError:
                pass  # old crumbs file without consensus_seq table
            raise NoVariantSites(
                "No variant sites in crumbs file for region {!r}.".format(region),
                consensus=consensus,
            )

        global_ids = [r[0] for r in rows]
        sites = [
            {"contig": contig, "ref_pos": r[1], "alleles": json.loads(r[2])}
            for r in rows
        ]
        global_to_local = {gid: li for li, gid in enumerate(global_ids)}
        region_site_set = set(global_ids)

        lo_site_id = global_ids[0]
        hi_site_id = global_ids[-1]

        read_rows = con.execute(
            "SELECT obs_blob FROM read_obs "
            "WHERE max_site_id >= ? AND min_site_id <= ?",
            (lo_site_id, hi_site_id),
        ).fetchall()

        # Load consensus for this region (table may not exist in older files)
        consensus = {}
        try:
            seq_row = con.execute(
                "SELECT seq FROM consensus_seq WHERE contig = ?", (contig,)
            ).fetchone()
            if seq_row:
                seq_bytes = seq_row[0]
                # Slice to the requested region and convert to {ref_pos: base}
                region_bytes = seq_bytes[start:stop]
                consensus = {
                    start + i: chr(b)
                    for i, b in enumerate(region_bytes)
                    if b != ord('N')
                }
        except sqlite3.OperationalError:
            pass  # old crumbs file without consensus_seq table
    finally:
        con.close()

    n_sites = len(sites)
    hansel_obj = Hansel.init_matrix(_DNA_SYMBOLS, _DNA_UNSYMBOLS, n_sites)
    hansel_obj.L = L

    for (blob,) in read_rows:
        obs = _unpack_obs(blob)

        in_region = [
            (global_to_local[sid], allele)
            for sid, allele in obs
            if sid in region_site_set
        ]
        if len(in_region) < 2:
            continue

        in_region.sort(key=lambda x: x[0])

        for i in range(len(in_region)):
            for j in range(i + 1, len(in_region)):
                li, allele_i = in_region[i]
                lj, allele_j = in_region[j]
                if window is not None and (lj - li) > window:
                    break
                hansel_obj.add_observation(allele_i, allele_j, li + 1, lj + 1)
                hansel_obj.n_crumbs += 1

        if in_region[-1][0] == n_sites - 1:
            hansel_obj.add_observation(in_region[-1][1], '_', n_sites, n_sites + 1)

        hansel_obj.n_slices += 1

    return hansel_obj, sites, consensus


# ---------------------------------------------------------------------------
# Blob packing / unpacking
# ---------------------------------------------------------------------------

def _pack_obs(spanned):
    """Pack list of (site_id, allele) into a binary blob. 5 bytes per observation."""
    buf = bytearray(len(spanned) * 5)
    for i, (site_id, allele) in enumerate(spanned):
        _SITE_ID_STRUCT.pack_into(buf, i * 5, site_id)
        buf[i * 5 + 4] = ord(allele)
    return bytes(buf)


def _unpack_obs(blob):
    """Unpack a binary blob into a list of (site_id, allele) tuples."""
    n = len(blob) // 5
    return [
        (_SITE_ID_STRUCT.unpack_from(blob, i * 5)[0], chr(blob[i * 5 + 4]))
        for i in range(n)
    ]


# ---------------------------------------------------------------------------
# Internal build helpers
# ---------------------------------------------------------------------------

def _write_sites(con, sites):
    con.executemany(
        "INSERT INTO sites (site_id, contig, ref_pos, alleles) VALUES (?, ?, ?, ?)",
        [(i, s["contig"], s["ref_pos"], json.dumps(s["alleles"]))
         for i, s in enumerate(sites)],
    )


def _write_consensus(con, bam_path, consensus):
    """Store per-contig consensus sequences as compact BLOBs.

    Each contig's consensus is serialised as a ``bytes`` object of length
    equal to the contig's reference length (obtained from the BAM header).
    Position ``i`` holds the ASCII code of the majority base at 0-based
    reference position ``i``, or ``ord('N')`` for uncovered positions.

    Parameters
    ----------
    con : sqlite3.Connection
        Open database connection with the schema already applied.
    bam_path : str
        Path to the BAM file — used only to read contig lengths from the header.
    consensus : dict
        ``{contig: {ref_pos: base}}`` as returned by ``_discover_variant_sites``.
    """
    if not consensus:
        return

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        contig_lengths = dict(zip(bam.references, bam.lengths))

    rows = []
    for contig, pos_base in consensus.items():
        length = contig_lengths.get(contig)
        if length is None:
            # Fallback: use the highest covered position + 1
            length = max(pos_base.keys()) + 1 if pos_base else 0
        arr = bytearray(b'N' * length)
        for ref_pos, base in pos_base.items():
            if 0 <= ref_pos < length:
                arr[ref_pos] = ord(base)
        rows.append((contig, bytes(arr)))

    con.executemany(
        "INSERT OR REPLACE INTO consensus_seq (contig, seq) VALUES (?, ?)", rows
    )


def _write_observations(con, bam_path, region, min_mapq, sites):
    """Walk reads and insert one packed row per informative read.

    Sites are grouped by contig and sorted by position so each read only
    needs a bisect-based range lookup rather than a full scan of all sites.
    Returns the number of informative reads written.
    """
    contig_sites = defaultdict(list)
    for i, s in enumerate(sites):
        contig_sites[s["contig"]].append((s["ref_pos"], i, s["alleles"]))
    for lst in contig_sites.values():
        lst.sort(key=lambda x: x[0])

    bam = pysam.AlignmentFile(bam_path, "rb")
    batch = []
    read_counter = 0

    def flush():
        if batch:
            con.executemany(
                "INSERT INTO read_obs (read_id, min_site_id, max_site_id, obs_blob) "
                "VALUES (?, ?, ?, ?)",
                batch,
            )
            batch.clear()

    try:
        fetch_kwargs = _region_to_fetch_kwargs(region)
        contigs_to_scan = (
            [fetch_kwargs["contig"]] if "contig" in fetch_kwargs
            else list(contig_sites.keys())
        )

        for contig in contigs_to_scan:
            site_list = contig_sites.get(contig, [])
            if not site_list:
                continue
            sorted_pos = [x[0] for x in site_list]

            kw = {"contig": contig}
            if "start" in fetch_kwargs:
                kw["start"] = fetch_kwargs["start"]
                kw["stop"] = fetch_kwargs["stop"]

            for read in bam.fetch(**kw):
                if read.is_unmapped or read.mapping_quality < min_mapq:
                    continue
                if read.query_sequence is None:
                    continue

                r_start = read.reference_start
                r_end = read.reference_end

                lo = bisect.bisect_left(sorted_pos, r_start)
                hi = bisect.bisect_left(sorted_pos, r_end)
                candidates = site_list[lo:hi]

                spanned = []
                for ref_pos, site_id, alleles in candidates:
                    allele = _get_allele_at(read, ref_pos)
                    if allele is not None and allele in alleles:
                        spanned.append((site_id, allele))

                if len(spanned) < 2:
                    continue

                batch.append((
                    read_counter,
                    min(s for s, _ in spanned),
                    max(s for s, _ in spanned),
                    _pack_obs(spanned),
                ))
                read_counter += 1

                if len(batch) >= _BATCH:
                    flush()
                    con.commit()

        flush()
        con.commit()
    finally:
        bam.close()

    return read_counter


def _region_to_fetch_kwargs(region):
    if region is None:
        return {}
    if ":" in region:
        # rsplit, not split: contig names may themselves contain a colon
        # (e.g. "asm:bin@contig_1"), so only the trailing start-stop segment
        # after the *last* colon should be treated as coordinates.
        contig, coords = region.rsplit(":", 1)
        start, stop = coords.split("-", 1)
        return {"contig": contig, "start": int(start) - 1, "stop": int(stop)}
    return {"contig": region}


def _parse_region(region):
    """Parse ``"contig:start-stop"`` → ``(contig, start_0based, stop_exclusive)``.

    Splits from the right so contig names containing their own colon are
    not truncated -- see ``_region_to_fetch_kwargs``.
    """
    if ":" not in region:
        raise ValueError(
            "Crumbs region queries require contig:start-stop format, got {!r}.".format(region)
        )
    contig, coords = region.rsplit(":", 1)
    start_str, stop_str = coords.split("-", 1)
    return contig, int(start_str) - 1, int(stop_str)
