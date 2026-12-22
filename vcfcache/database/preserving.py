"""Input-preserving annotation with exact biallelic cache matches.

The sample is the immutable backbone. Cache construction may still split
alleles; sample annotation never does. The cache answers only the records it
can answer exactly; every other record reaches the recipe unchanged, as direct
annotation would see it. An unusual input therefore costs hits, not correctness.

The cached path runs coordinate-disjoint shards concurrently and publishes
their outputs by BGZF block copy, so no record is decoded or recompressed after
it has been annotated. Cache access is restricted to windows around the input
when the cache is much larger than the input, and to whole contigs otherwise.
"""

import errno
import gzip
import hashlib
import os
import re
import shlex
import shutil
import signal
import struct
import subprocess
import sys
import tempfile
import threading
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

HIT = "VCFCACHE_INTERNAL_HIT"
KEY = "%CHROM\t%POS\t%REF\t%ALT\n"
WINDOW = 16384
# Window lookups pay per-window index seeks; they win once the cache holds far
# more records than the input (measured: wins at 250x, loses at 4x).
WINDOW_RATIO = 20
# The input is cut into one shard per core, of equal record count. Measured on
# a genome and an exome (vep-rs core, 8 cores): 8 shards were as fast as or
# faster than 16 or 24, and faster than 4. Small inputs use fewer, larger shards.
SHARDS_PER_THREAD = 1
MIN_SHARD = 5000
# Compression of each shard's intermediate file of cache hits.
HITS_LEVEL = 1
# Every SAMPLE-th record's position is kept to place the cuts.
SAMPLE = 1024
UNBOUNDED = 2**31 - 1
IDENTITY = "%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%FORMAT\n"


def count(bcftools, path):
    """Fail closed instead of treating an unreadable index as zero misses."""
    value = subprocess.check_output([bcftools, "index", "-n", str(path)], text=True)
    try:
        result = int(value.strip())
    except ValueError as error:
        raise RuntimeError(f"Cannot count indexed records in {path}") from error
    if result < 0:
        raise RuntimeError(f"Invalid record count in {path}")
    return result


def region(contig):
    """A whole contig as a region; braces keep names such as HLA-A*01:01:01:01 intact."""
    return f"{{{contig}}}"


def file_order(bcftools, source):
    """Contigs in the order their records appear in the file (one full pass)."""
    seen: list = []
    with subprocess.Popen(
        [bcftools, "query", "-f", "%CHROM\n", str(source)],
        stdout=subprocess.PIPE,
        text=True,
    ) as process:
        assert process.stdout is not None
        for line in process.stdout:
            contig = line.rstrip("\n")
            if seen and seen[-1] == contig:
                continue
            if contig in seen:
                process.kill()
                raise ValueError(f"Records of {contig} are not contiguous in {source}")
            seen.append(contig)
    if process.returncode:
        raise subprocess.CalledProcessError(process.returncode, "bcftools query")
    return seen


def identity(bcftools, path, *, ordered=False):
    """Hash unchanged columns and all FORMAT data without transferring INFO text.

    Visit contigs in name order so different numeric header IDs cannot create
    false differences. No normalization, allele reordering or field exclusions.
    """
    samples = subprocess.check_output([bcftools, "query", "-l", str(path)])
    index = subprocess.check_output(
        [bcftools, "index", "--stats", str(path)], text=True
    )
    contigs = sorted(line.split("\t")[0] for line in index.splitlines() if line)
    command = [bcftools, "query", "-f", IDENTITY]
    if contigs and not ordered:
        command += ["-r", ",".join(region(c) for c in contigs)]
    command.append(str(path))
    # A file-backed stderr avoids a pipe deadlock on malformed inputs.
    with tempfile.TemporaryFile() as errors:
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=errors)
        assert process.stdout is not None
        with process.stdout:
            digest = hashlib.file_digest(process.stdout, "sha256").hexdigest()
        if process.wait():
            errors.seek(0)
            raise RuntimeError(errors.read().decode(errors="replace"))
    return samples, digest


def validate_recipe(bcftools, source, output):
    """Reject truncation and altered keys/genotypes before output is published."""
    expected, actual = count(bcftools, source), count(bcftools, output)
    if actual != expected:
        raise RuntimeError(
            f"Annotation record count changed: {expected} input, {actual} output; "
            "recipes must retain all records, including unannotated records"
        )
    with ThreadPoolExecutor(max_workers=2) as pool:
        before = pool.submit(identity, bcftools, source)
        after = pool.submit(identity, bcftools, output)
        if before.result() != after.result():
            raise RuntimeError(
                "Annotation recipe changed variant identity, record order, "
                "samples or FORMAT data; refusing to publish"
            )
    return actual


def index_stats(bcftools, path):
    """Return (contig, length, records) of occupied contigs from the index alone."""
    listing = subprocess.check_output(
        [bcftools, "index", "--stats", str(path)], text=True
    )
    occupied = []
    for line in listing.splitlines():
        fields = line.split("\t")
        if len(fields) >= 3 and fields[2].isdigit() and int(fields[2]):
            length = int(fields[1]) if fields[1].isdigit() else UNBOUNDED
            occupied.append((fields[0], length, int(fields[2])))
    return occupied


def check_contig_overlap(sample: set[str], cache: set[str], logger) -> str | None:
    """Diagnose naming differences on occupied contigs, never rewrite them."""
    overlap = sorted(sample & cache)
    logger.info(
        f"Contig overlap: cache={len(cache)} input={len(sample)} overlap={len(overlap)}"
    )
    if not sample or not cache:
        return None  # Empty inputs and caches are valid.

    # These are suggestions, not evidence that the references are identical.
    pairs = []
    for name in sorted(sample - cache):
        alt = name[3:] if name.startswith("chr") else f"chr{name}"
        if alt not in cache:
            alt = {"chrM": "MT", "MT": "chrM"}.get(name, "")
        if alt in cache:
            pairs.append((name, alt))
    examples = ", ".join(f"{a} vs {b}" for a, b in pairs[:5])
    advice = (
        "Check the reference assembly first. For a naming difference on the "
        "same assembly, use 'bcftools annotate --rename-chrs' on a copy."
    )
    if not overlap:
        hint = "Check that both use the same reference genome and contig naming."
        if pairs:
            hint = f"Possible contig naming mismatch (input vs cache: {examples}). {advice}"
        raise RuntimeError("No contigs in common between cache and input. " + hint)

    logger.info(f"Overlapping contigs (first 10): {', '.join(overlap[:10])}")
    if not pairs:
        return None
    affected = (
        "the affected contig"
        if len(pairs) == 1
        else f"all {len(pairs)} affected contigs"
    )
    warning = (
        f"Possible contig naming mismatch (input vs cache: {examples}). "
        f"Records on {affected} will be cache misses; "
        f"no names were changed. {advice}"
    )
    logger.warning(f"WARNING: {warning}")
    return warning


# One awk process per contig does the per-record work at C speed and in
# parallel; Python only reads its few result lines. Within a locus, a key seen
# twice marks the position. Keys compare without case, as bcftools compares
# alleles.
SCAN = r"""
{
  if ($1 "\t" $2 != locus) { delete seen; locus = $1 "\t" $2; n = 0 }
  if (++n == 2) print "M\t" $2 "\t" $1
  key = toupper($3 "\t" $4)
  if ((key in seen) && !(locus in dup)) { dup[locus] = 1; print "D\t" $2 "\t" $1 }
  seen[key] = 1
  if ((NR - 1) % sample == 0) print "S\t" (NR - 1) "\t" $2
  if (windowed) { b = int(($2 - 1) / window); if (!(b in block)) { block[b] = 1; print "B\t" b } }
}
END { print "N\t" NR }
"""


def scan_contig(bcftools, source, contig, windowed):
    """Read one contig's variant keys once.

    bcftools pairs records one-to-one: of two identical input keys only the
    first would take a cached annotation, and the recipe result of the second
    would later be paired with the first. Every record at such a position is
    therefore annotated by the recipe; all other records still use the cache.

    Returns:
        dict with the record count, (index, POS) of every SAMPLE-th record,
        positions holding duplicate keys, positions holding more than one
        record, and occupied windows when windowed.
    """
    query = shlex.join(
        [bcftools, "query", "-f", KEY, "-r", region(contig), str(source)]
    )
    awk = shlex.join(
        ["awk", "-F", "\t", "-v", f"sample={SAMPLE}", "-v", f"window={WINDOW}"]
        + ["-v", f"windowed={int(windowed)}", SCAN]
    )
    result = subprocess.run(
        ["bash", "-c", f"set -o pipefail; {query} | {awk}"],
        capture_output=True,
        check=False,
    )
    if result.returncode:
        raise RuntimeError(result.stderr.decode(errors="replace"))
    samples, duplicates, shared, blocks, records = [], [], [], set(), None
    for line in result.stdout.split(b"\n"):
        fields = line.split(b"\t")
        if fields[0] == b"S":
            samples.append((int(fields[1]), int(fields[2])))
        elif fields[0] == b"D":
            duplicates.append(int(fields[1]))
        elif fields[0] == b"M":
            shared.append(int(fields[1]))
        elif fields[0] == b"B":
            blocks.add(int(fields[1]))
        elif fields[0] == b"N":
            records = int(fields[1])
    if records is None:
        raise RuntimeError(f"Key scan of {contig} in {source} returned no count")
    return dict(
        records=records,
        samples=samples,
        duplicates=duplicates,
        shared=shared,
        blocks=blocks if windowed else None,
    )


def plan_ranges(order, scans, parts, span=True):
    """Cut the input into about equal record counts, between positions.

    A cut falls before a sampled record's POS, so records sharing a position
    always stay in one shard. With ``span`` a shard may cover several contigs,
    read in the order listed; without it every contig starts a new shard.

    Returns:
        Shards, each a list of (contig, first POS, last POS) in file order.
    """
    total = sum(scans[c]["records"] for c in order)
    if not total:
        return []
    parts = max(1, min(parts, total))
    cuts = set()
    offset = 0
    targets = [round(k * total / parts) for k in range(1, parts)]
    for contig in order:
        records = scans[contig]["records"]
        for target in targets:
            if offset <= target < offset + records:
                local = target - offset
                chosen = None
                for index, position in scans[contig]["samples"]:
                    if index > local:
                        break
                    chosen = (index, position)
                if chosen is None or chosen[0] == 0:
                    cuts.add((contig, 1))
                else:
                    cuts.add((contig, chosen[1]))
        offset += records
    shards: list = [[]]
    for contig in order:
        starts = sorted(p for c, p in cuts if c == contig)
        # bcftools concat -a, used at duplicate positions, orders contigs by
        # header; a file in another order keeps each contig in its own shard.
        if shards[-1] and (not span or (starts and starts[0] == 1)):
            shards.append([])
        bounds = [p for p in starts if p > 1]
        first = 1
        for position in bounds:
            shards[-1].append((contig, first, position - 1))
            shards.append([])
            first = position
        shards[-1].append((contig, first, UNBOUNDED))
    return [shard for shard in shards if shard]


def shard_rows(shard, scans):
    """BED rows of one shard: whole ranges, or its windows clipped to them."""
    rows = []
    for contig, first, last in shard:
        blocks = scans[contig]["blocks"]
        if blocks is None:
            rows.append(f"{contig}\t{first - 1}\t{last}")
            continue
        previous = None
        for block in sorted(blocks):
            start = max(block * WINDOW, first - 1)
            end = min((block + 1) * WINDOW, last)
            if start >= end:
                continue
            if previous and start <= previous[1]:
                previous[1] = max(previous[1], end)
                continue
            if previous:
                rows.append(f"{contig}\t{previous[0]}\t{previous[1]}")
            previous = [start, end]
        if previous:
            rows.append(f"{contig}\t{previous[0]}\t{previous[1]}")
    return rows


def shard_duplicates(shard, scans, kind="duplicates"):
    """Return CHROM-tab-POS lines of the duplicate positions in one shard.

    With kind="shared": of the positions that hold more than one record.
    """
    return [
        f"{contig}\t{position}"
        for contig, first, last in shard
        for position in scans[contig][kind]
        if first <= position <= last
    ]


def dictionary(bcftools, path):
    """The header lines that number a BCF's contigs, filters and tags."""
    header = subprocess.check_output(
        [bcftools, "view", "--no-version", "-h", str(path)], text=True
    )
    return tuple(
        re.sub(r"^##(\w+)=<ID=([^,>]+).*", r"\1 \2", line)
        for line in header.splitlines()
        if line.startswith(("##contig=", "##FILTER=", "##INFO=", "##FORMAT="))
    )


def contig_order(bcftools, source, stats):
    """Occupied contigs in the order of the header's contig lines.

    This is the order bcftools uses when it merges by position, and the
    fallback output order. The index's own order is not used: tabix numbers
    contigs in file order.
    """
    occupied = {contig for contig, _, _ in stats}
    header = subprocess.check_output([bcftools, "view", "-h", str(source)], text=True)
    declared = [
        line.split("ID=", 1)[1].split(",")[0].rstrip(">")
        for line in header.splitlines()
        if line.startswith("##contig=<")
    ]
    order = [contig for contig in declared if contig in occupied]
    # Contigs used but not declared follow in index order.
    order += [c for c, _, _ in stats if c not in set(order)]
    return order


def read_index(bcftools, source, stats):
    """Contigs in file order with the file offsets of their 16 kb windows.

    Reads the input's CSI or TBI index only, no record. Each reference's
    pseudo-bin gives where its records start in the file and how many there
    are; the deepest bins give where each window's records start. The counts
    must agree with `bcftools index --stats`, otherwise None is returned and
    the caller falls back to header order and a key scan.

    Returns:
        [(contig, records, first offset, end offset, {window: offset})] in
        file order, offsets in compressed bytes; or None.
    """
    path = next(
        (
            Path(f"{source}{s}")
            for s in (".csi", ".tbi")
            if Path(f"{source}{s}").exists()
        ),
        None,
    )
    if path is None:
        return None
    try:
        data = gzip.open(path).read()
        offset = 4

        def take(fmt):
            nonlocal offset
            values = struct.unpack_from(fmt, data, offset)
            offset += struct.calcsize(fmt)
            return values

        names = None
        tbi = data[:4] == b"TBI\x01"
        if tbi:
            (n_ref,) = take("<i")
            *_, l_nm = take("<7i")
            names = data[offset : offset + l_nm].split(b"\0")[:-1]
            offset += l_nm
            min_shift, depth = 14, 5
        elif data[:4] == b"CSI\x01":
            min_shift, depth, l_aux = take("<3i")
            if l_aux >= 28:
                l_nm = struct.unpack_from("<i", data, offset + 24)[0]
                names = data[offset + 28 : offset + 28 + l_nm].split(b"\0")[:-1]
            offset += l_aux
            (n_ref,) = take("<i")
        else:
            return None
        if names is None:
            header = subprocess.check_output(
                [bcftools, "view", "-h", str(source)], text=True
            )
            names = [
                line.split("ID=", 1)[1].split(",")[0].rstrip(">").encode()
                for line in header.splitlines()
                if line.startswith("##contig=<")
            ]
        meta_bin = ((1 << ((depth + 1) * 3)) - 1) // 7 + 1
        first_leaf = ((1 << (depth * 3)) - 1) // 7
        head = struct.Struct("<Ii" if tbi else "<IQi")
        pair = struct.Struct("<QQ")
        refs = []
        for tid in range(n_ref):
            (n_bin,) = take("<i")
            meta, windows = None, {}
            for _ in range(n_bin):
                fields = head.unpack_from(data, offset)
                offset += head.size
                bin_, n_chunk = fields[0], fields[-1]
                if bin_ == meta_bin:
                    meta = [
                        pair.unpack_from(data, offset + 16 * i) for i in range(n_chunk)
                    ]
                elif bin_ >= first_leaf and n_chunk:
                    # Chunks are sorted, so the first starts the window.
                    windows[bin_ - first_leaf] = pair.unpack_from(data, offset)[0] >> 16
                offset += 16 * n_chunk
            if tbi:
                (n_intv,) = take("<i")
                offset += 8 * n_intv
            if meta and len(meta) == 2 and meta[1][0]:
                refs.append(
                    (
                        names[tid].decode(),
                        meta[1][0],
                        meta[0][0] >> 16,
                        meta[0][1] >> 16,
                        windows,
                    )
                )
    except (OSError, struct.error, IndexError, EOFError):
        return None
    expected = {c: n for c, _, n in stats}
    if min_shift != 14 or {c: n for c, n, *_ in refs} != expected:
        return None
    return sorted(refs, key=lambda ref: ref[2])


def plan_from_index(refs, parts, span=True):
    """Cut the input at window starts into parts of about equal file bytes.

    Records are compressed alike, so equal bytes are about equal records. A cut
    falls before a window's first position, never inside a position.
    """
    if not refs:
        return []
    start, end = refs[0][2], max(r[3] for r in refs)
    marks = [
        (offset, contig, window)
        for contig, _, _, _, windows in refs
        for window, offset in sorted(windows.items())
    ]
    cuts = set()
    for k in range(1, parts):
        target = start + k * (end - start) / parts
        hit = next((m for m in marks if m[0] >= target), None)
        if hit:
            cuts.add((hit[1], hit[2] * WINDOW + 1))
    order = [r[0] for r in refs]
    first_window = {c: min(w) * WINDOW + 1 if w else 1 for c, _, _, _, w in refs}
    cuts = {(c, 1 if p <= first_window[c] else p) for c, p in cuts}
    shards: list = [[]]
    for contig in order:
        starts = sorted(p for c, p in cuts if c == contig)
        # bcftools concat -a, used at duplicate positions, orders contigs by
        # header; a file in another order keeps each contig in its own shard.
        if shards[-1] and (not span or (starts and starts[0] == 1)):
            shards.append([])
        first = 1
        for position in (p for p in starts if p > 1):
            shards[-1].append((contig, first, position - 1))
            shards.append([])
            first = position
        shards[-1].append((contig, first, UNBOUNDED))
    return [shard for shard in shards if shard]


def parse_scan(out):
    """Duplicate positions, shared positions and record count of scan output."""
    rows, shared, records = [], [], None
    for line in out.split(b"\n"):
        fields = line.split(b"\t")
        if fields[0] == b"D":
            rows.append(f"{fields[2].decode()}\t{fields[1].decode()}")
        elif fields[0] == b"M":
            shared.append(f"{fields[2].decode()}\t{fields[1].decode()}")
        elif fields[0] == b"N":
            records = int(fields[1])
    if records is None:
        raise RuntimeError("Shard key scan returned no count")
    return rows, shared, records


BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def bgzf_blocks(data):
    """(offset, compressed size, uncompressed size) of every complete block."""
    blocks, offset = [], 0
    while offset + 18 <= len(data):
        size = struct.unpack_from("<H", data, offset + 16)[0] + 1
        if offset + size > len(data):
            break
        blocks.append(
            (offset, size, struct.unpack_from("<I", data, offset + size - 4)[0])
        )
        offset += size
    return blocks


def bgzf_compress(data, level=6, threads=1):
    """BGZF-compress bytes, ending with the EOF block, as htslib expects."""

    def block(start):
        chunk = data[start : start + 0xFF00]
        deflate = zlib.compressobj(level, zlib.DEFLATED, -15)
        body = deflate.compress(chunk) + deflate.flush()
        return b"".join(
            (
                b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00",
                struct.pack("<H", len(body) + 25),
                body,
                struct.pack("<II", zlib.crc32(chunk), len(chunk)),
            )
        )

    starts = range(0, len(data), 0xFF00)
    # zlib releases the GIL, so blocks compress in parallel.
    with ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
        return b"".join(pool.map(block, starts)) + BGZF_EOF


# Errors that make a joined index unusable; bcftools then indexes instead.
INDEX_ERRORS = (OSError, EOFError, ValueError, OverflowError, struct.error, zlib.error)

# One virtual-offset field moved by one compressed byte, as a little-endian
# 64-bit lane: (1 << 16) is the compressed-offset unit of a virtual offset.
LANE = (1 << 16).to_bytes(8, "little")


class Csi:
    """A CSI index kept as raw bytes, with every virtual-offset field marked.

    refs[tid] = (start, end, bins): the byte range of that reference's bin
    records and {bin: (record offset, n_chunk)}. mask has LANE at every bin
    loffset and chunk offset (never at the meta bin), so moving all offsets
    of a byte range by delta compressed bytes is a single integer addition.
    """

    def __init__(self, path):
        data = gzip.open(path).read()
        if data[:4] != b"CSI\x01":
            raise ValueError(f"Not a CSI index: {path}")
        self.min_shift, self.depth, l_aux = struct.unpack_from("<3i", data, 4)
        self.aux = data[16 : 16 + l_aux]
        self.meta = ((1 << ((self.depth + 1) * 3)) - 1) // 7 + 1
        offset = 16 + l_aux
        (n_ref,) = struct.unpack_from("<i", data, offset)
        offset += 4
        mask = bytearray(len(data))
        unpack = struct.Struct("<IQi").unpack_from
        self.refs = []
        for _ in range(n_ref):
            (n_bin,) = struct.unpack_from("<i", data, offset)
            offset += 4
            start = offset
            bins = {}
            for _ in range(n_bin):
                bin_, _, n_chunk = unpack(data, offset)
                bins[bin_] = (offset, n_chunk)
                if bin_ != self.meta:
                    mask[offset + 4 : offset + 12] = LANE
                    mask[offset + 16 : offset + 16 + 16 * n_chunk] = LANE * (
                        2 * n_chunk
                    )
                offset += 16 + 16 * n_chunk
            self.refs.append((start, offset, bins))
        if offset > len(data):
            raise ValueError(f"Truncated CSI index: {path}")
        self.n_no_coor = (
            struct.unpack_from("<Q", data, offset)[0]
            if offset + 8 <= len(data)
            else None
        )
        self.data, self.mask = data, bytes(mask)

    def moved(self, start, end, delta):
        """Bytes [start, end) with every virtual offset moved by delta bytes."""
        value = int.from_bytes(self.data[start:end], "little")
        lanes = int.from_bytes(self.mask[start:end], "little")
        # Each lane holds a value below 2**64 before and after the move, so
        # no carry or borrow crosses a lane boundary.
        return (value + delta * lanes).to_bytes(end - start, "little")

    def record(self, bin_):
        """(loffset, [(beg, end), ...]) of one bin of a reference's bins."""
        offset, n_chunk = bin_
        loffset = struct.unpack_from("<Q", self.data, offset + 4)[0]
        chunks = list(
            struct.iter_unpack(
                "<QQ", self.data[offset + 16 : offset + 16 + 16 * n_chunk]
            )
        )
        return loffset, chunks


def copy_range(source, target, start, length):
    """Append bytes [start, start + length) of one open file to another."""
    while length > 0:
        try:
            copied = os.copy_file_range(source.fileno(), target.fileno(), length, start)
        except (AttributeError, OSError):
            copied = None
        if copied is None:
            # No kernel copy here: copy through a buffer instead.
            source.seek(start)
            while length:
                block = source.read(min(length, 1 << 24))
                if not block:
                    raise RuntimeError("Shard ended early")
                target.write(block)
                length -= len(block)
            target.flush()
            return
        if copied == 0:
            raise RuntimeError("Shard ended early")
        start += copied
        length -= copied


def bcf_header(path):
    """Header blocks of a bcftools BCF and its decompressed text, or None.

    bcftools writes the header into its own BGZF blocks, so records start on
    a block boundary; anything else is reported as None.
    """
    with open(path, "rb") as stream:
        data = stream.read(1 << 20)
        while True:
            text, seen, end, length = b"", 0, 0, None
            complete = False
            for offset, size, usize in bgzf_blocks(data):
                if offset + size > len(data):
                    break
                text += zlib.decompress(data[offset + 18 : offset + size - 8], -15)
                seen += usize
                end = offset + size
                if length is None and len(text) >= 9:
                    length = 9 + struct.unpack_from("<I", text, 5)[0]
                if length is not None and seen >= length:
                    complete = True
                    break
            if complete:
                break
            more = stream.read(1 << 22)
            if not more:
                return None
            data += more
    if text[:5] != b"BCF\x02\x02" or seen != length:
        return None
    return data[:end], text


def gather(parts, staged, threads=1, indexes=None):
    """Join shard BCFs by block copy and join their CSI indexes arithmetically.

    Each shard was written with its own index; the joined index moves every
    file offset by where that shard's records land in the joined file, so the
    output is never read again. Returns False, writing nothing, whenever the
    shards do not have the expected shape; the caller then uses bcftools.
    indexes may hold already parsed shard indexes (None where not parsed).
    """
    headers, parsed = [], indexes or [None] * len(parts)
    indexes = []
    for part, csi in zip(parts, parsed, strict=True):
        with open(part, "rb") as stream:
            stream.seek(-len(BGZF_EOF), os.SEEK_END)
            if stream.read() != BGZF_EOF:
                return False
        header = bcf_header(part)
        if header is None or (headers and header[1] != headers[0][1]):
            return False
        headers.append(header)
        indexes.append(csi or Csi(Path(f"{part}.csi")))
    first = indexes[0]
    if len({(i.min_shift, i.depth, i.aux, len(i.refs)) for i in indexes}) != 1:
        return False
    spans, deltas = [], []
    base = len(headers[0][0])
    for part, (raw, _) in zip(parts, headers, strict=True):
        end = len(raw)
        length = part.stat().st_size - end - len(BGZF_EOF)
        if length < 0:
            return False
        spans.append((end, length))
        # Moving a block by delta bytes adds delta to the compressed part of
        # every virtual offset in it.
        deltas.append(base - end)
        base += length

    def copy():
        with open(staged, "wb") as out:
            out.write(headers[0][0])
            out.flush()
            for part, (end, length) in zip(parts, spans, strict=True):
                with open(part, "rb") as source:
                    copy_range(source, out, end, length)
            out.write(BGZF_EOF)

    pack = struct.Struct("<IQi").pack
    index = [
        b"CSI\x01",
        struct.pack("<3i", first.min_shift, first.depth, len(first.aux)),
        first.aux,
        struct.pack("<i", len(first.refs)),
    ]
    with ThreadPoolExecutor(max_workers=1) as pool:
        copying = pool.submit(copy)
        for tid in range(len(first.refs)):
            holders = [
                (i, d) for i, d in zip(indexes, deltas, strict=True) if i.refs[tid][2]
            ]
            # A reference split between shards shares only the bins around
            # each cut, one per level at most, plus the meta bin. Those are
            # merged here; all other bin records are moved as raw bytes.
            shared, seen = {first.meta}, set()
            if len(holders) > 1:
                for i, _ in holders:
                    keys = i.refs[tid][2].keys()
                    shared.update(keys & seen)
                    seen.update(keys)
            pieces, merged, n_bin = [], {}, 0
            for i, delta in holders:
                start, end, bins = i.refs[tid]
                cuts = sorted((bins[b], b) for b in shared if b in bins)
                n_bin += len(bins) - len(cuts)
                position = start
                for (offset, n_chunk), bin_ in cuts:
                    if offset > position:
                        pieces.append(i.moved(position, offset, delta))
                    position = offset + 16 + 16 * n_chunk
                    loffset, chunks = i.record((offset, n_chunk))
                    shift = delta << 16
                    target = merged.get(bin_)
                    if bin_ == first.meta:
                        (beg, fin), counts = chunks
                        if target is None:
                            merged[bin_] = [
                                loffset,
                                [(beg + shift, fin + shift), counts],
                            ]
                        else:
                            (begin, _), (mapped, unmapped) = target[1]
                            target[1] = [
                                (begin, fin + shift),
                                (mapped + counts[0], unmapped + counts[1]),
                            ]
                        continue
                    moved = [(a + shift, b + shift) for a, b in chunks]
                    if target is None:
                        merged[bin_] = [loffset + shift, moved]
                    else:
                        target[0] = min(target[0], loffset + shift)
                        target[1].extend(moved)
                if end > position:
                    pieces.append(i.moved(position, end, delta))
            index.append(struct.pack("<i", n_bin + len(merged)))
            index += pieces
            for bin_, (loffset, chunks) in merged.items():
                index.append(pack(bin_, loffset, len(chunks)))
                index += [struct.pack("<QQ", a, b) for a, b in chunks]
        if any(i.n_no_coor is not None for i in indexes):
            index.append(struct.pack("<Q", sum(i.n_no_coor or 0 for i in indexes)))
        compressed = bgzf_compress(b"".join(index), threads=threads)
        copying.result()
    # Written after the data, so the index is never older than the file.
    Path(f"{staged}.csi").write_bytes(compressed)
    return True


# A recipe that reads its input once, as `bcftools view ${INPUT_BCF}`, can
# take the misses from a pipe; it then starts while the cache lookup runs.
STREAM = re.compile(r"view\s+\\?\$\{INPUT_BCF\}")


def streamable(recipe):
    """Whether the recipe reads ${INPUT_BCF} exactly once, through bcftools view."""
    return recipe.count("INPUT_BCF") == 1 and bool(STREAM.search(recipe))


def start_recipe(manager, work, recipe_input, annotated):
    """Start the recipe in the background, reading from ``recipe_input``."""
    auxiliary = manager.output_dir / "auxiliary"
    auxiliary.mkdir(exist_ok=True)
    recipe = manager._substitute_variables(
        manager.nfa_config_content["annotation_cmd"],
        extra_vars={
            "INPUT_BCF": str(recipe_input),
            "OUTPUT_BCF": str(annotated),
            "AUXILIARY_DIR": str(auxiliary),
        },
    )
    (work / "recipe.sh").write_text(f"#!/bin/bash\nset -euo pipefail\n\n{recipe}\n")
    manager.logger.debug(f"Command (started early): {recipe}")
    # Its own log files: commands run in the same folder meanwhile rewrite
    # stdout.txt and stderr.txt. Its own process group, so that stopping it
    # also stops the annotator and the readers it started.
    logs = [
        (work / "recipe_stdout.txt").open("wb"),
        (work / "recipe_stderr.txt").open("wb"),
    ]
    process = subprocess.Popen(
        ["bash", "-c", "set -euo pipefail\n" + recipe],
        cwd=work,
        stdout=logs[0],
        stderr=logs[1],
        start_new_session=True,
    )
    return dict(
        process=process,
        recipe=recipe,
        logs=logs,
        auxiliary=auxiliary,
        started=time.monotonic(),
    )


def finish_recipe(manager, work, started):
    """Wait for a recipe started by start_recipe; return its exit status."""
    status = started["process"].wait()
    for log in started["logs"]:
        log.close()
    manager.logger.info(
        f"Recipe finished {time.monotonic() - started['started']:.3f}s after its "
        f"early start, exit status {status}"
    )
    for filename, output in (
        ("recipe_stdout.txt", "annotation_tool.log"),
        ("recipe_stderr.txt", "annotation_tool_err.log"),
    ):
        path = work / filename
        if path.exists() and path.stat().st_size:
            shutil.copyfile(path, manager.output_dir / output)
    auxiliary = started["auxiliary"]
    if auxiliary.exists() and not any(auxiliary.iterdir()):
        auxiliary.rmdir()
    return status


def stop_recipe(manager, work, started):
    """Stop a recipe started by start_recipe, with every process it started."""
    try:
        os.killpg(started["process"].pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    finish_recipe(manager, work, started)


def run_recipe(manager, work, command, recipe_input, annotated):
    """Run the annotation recipe once; its output is checked by check_recipe."""
    auxiliary = manager.output_dir / "auxiliary"
    auxiliary.mkdir(exist_ok=True)
    recipe = manager._substitute_variables(
        manager.nfa_config_content["annotation_cmd"],
        extra_vars={
            "INPUT_BCF": str(recipe_input),
            "OUTPUT_BCF": str(annotated),
            "AUXILIARY_DIR": str(auxiliary),
        },
    )
    result = command(recipe)
    for filename, output in (
        ("stdout.txt", "annotation_tool.log"),
        ("stderr.txt", "annotation_tool_err.log"),
    ):
        path = work / filename
        if path.exists() and path.stat().st_size:
            shutil.copyfile(path, manager.output_dir / output)
    if not any(auxiliary.iterdir()):
        auxiliary.rmdir()
    return result


def check_recipe(manager, work, recipe_input, annotated, tag, bcftools):
    """Refuse recipe output that lacks the tag or altered any record."""
    try:
        validation_start = time.monotonic()
        manager._validate_info_tag(annotated, tag)
        validate_recipe(bcftools, recipe_input, annotated)
        manager.logger.info(
            f"Recipe identity/FORMAT validation completed in {time.monotonic() - validation_start:.3f}s"
        )
    except Exception:
        if annotated.exists():
            shutil.copyfile(annotated, work / "failed_recipe.bcf")
            if Path(str(annotated) + ".csi").exists():
                shutil.copyfile(
                    Path(str(annotated) + ".csi"), work / "failed_recipe.bcf.csi"
                )
        raise


@dataclass
class Shards:
    """Files and site flags needed to reconstruct an ordered sample."""

    folders: list[Path]
    exposed: list
    shared: list
    missing: int
    prepared: list | None = None


def partition(bcftools, threads, work, source, cache, total, tag, logger, manager=None):
    """Route records once. Only standalone annotation can start a recipe early."""
    from vcfcache.database.workflow_manager import BcftoolsCommand

    tool = shlex.quote(bcftools)

    def command(text, folder=work):
        return BcftoolsCommand(text, logger, folder).run()

    def quoted(path):
        return shlex.quote(str(path))

    headers = [
        subprocess.check_output([bcftools, "view", "-h", str(path)], text=True)
        for path in (source, cache)
    ]
    for path, header in zip((source, cache), headers, strict=True):
        if f"##INFO=<ID={HIT}," in header:
            raise ValueError(f"Reserved INFO/{HIT} already exists in {path}")
    # An input that already declares the tag may carry annotation the
    # cache did not supply; only then must hits be marked explicitly.
    # Otherwise an empty tag identifies a miss, which saves the marker
    # and its removal on every record. A VCF record that carries the
    # tag without a header line cannot slip through as a hit: the
    # lookup's bcftools annotate stops at undeclared INFO tags.
    marked = f"##INFO=<ID={tag}," in headers[0]
    # Both standalone annotation and split lookup must check before any
    # routing or recipe startup. Header declarations may include unused names.
    stats_ = index_stats(bcftools, source)
    cache_stats = index_stats(bcftools, cache)
    cache_total = count(bcftools, cache)
    if (total and not stats_) or (cache_total and not cache_stats):
        raise RuntimeError("Cannot determine occupied contigs from the index")
    contig_warning = check_contig_overlap(
        {row[0] for row in stats_}, {row[0] for row in cache_stats}, logger
    )
    windowed = bool(total) and cache_total > WINDOW_RATIO * total
    # One parallel pass over the input's keys places equal-record cuts
    # and finds duplicate positions and, for small inputs, windows.
    parts = max(1, min(int(SHARDS_PER_THREAD * threads), -(-total // MIN_SHARD)))
    plan_start = time.monotonic()
    # Large inputs are cut from the index alone, in file order, and
    # each shard's duplicate scan runs beside its cache lookup. Small
    # inputs need their windows first, so they are scanned up front.
    refs = read_index(bcftools, source, stats_) if total else None
    header = contig_order(bcftools, source, stats_)
    # File order, from the index; from the records when it cannot be
    # read (header order may differ from file order).
    if refs:
        order = [r[0] for r in refs]
    elif total and len(header) > 1:
        order = file_order(bcftools, source)
    else:
        order = header
    span = order == header
    scans = None
    if refs and not windowed and parts > 1:
        shards = plan_from_index(refs, parts, span)
        planning = "index"
    else:
        with ThreadPoolExecutor(max_workers=threads) as pool:
            scans = dict(
                zip(
                    order,
                    pool.map(
                        lambda c: scan_contig(bcftools, source, c, windowed),
                        order,
                    ),
                    strict=True,
                )
            )
        if sum(s["records"] for s in scans.values()) != total:
            raise RuntimeError("Key scan read a different number of records")
        shards = plan_ranges(order, scans, parts, span)
        planning = "scan"
    logger.info(
        f"Planned {len(shards)} shard(s) from the {planning} in "
        f"{time.monotonic() - plan_start:.3f}s"
    )
    # Shards share the cores; a lone shard gets all of them.
    shard_threads = max(1, threads // max(1, len(shards)))
    folders = []
    for number in range(max(1, len(shards))):
        folder = work / f"shard-{number}"
        folder.mkdir(exist_ok=True)
        folders.append(folder)
    # Positions with duplicate keys, per shard; see scan_contig.
    duplicates: list = (
        [shard_duplicates(shard, scans) for shard in shards]
        if scans is not None
        else [[] for _ in shards]
    ) or [[]]
    # Positions that hold more than one record, and of those the ones
    # with a miss: bcftools writes the records of a position that
    # match an annotation file before those that do not, so a hit and
    # a miss sharing a position could change places. Such positions
    # are rebuilt from the input's own records; see merge.
    shared: list = (
        [shard_duplicates(shard, scans, "shared") for shard in shards]
        if scans is not None
        else [[] for _ in shards]
    ) or [[]]
    exposed: list = [[] for _ in folders]
    scanned = [0] * len(folders)
    mark = f"-m +{HIT} " if marked else ""
    strip = f"-x INFO/{HIT} " if marked else ""
    annotated = work / "recipe.bcf"
    # A recipe that streams its input starts now: it loads its own
    # data while the cache lookup runs, then reads each shard's misses
    # from a pipe as soon as that shard and those before it are done.
    stream = (
        manager is not None
        and bool(shards)
        and streamable(manager.nfa_config_content["annotation_cmd"])
    )
    ready = [threading.Event() for _ in folders]
    failed = threading.Event()
    feed_errors: list = []
    started = None
    fifo = work / "misses.fifo"

    def feed():
        """Write every shard's misses, in order, into the recipe's pipe."""
        try:
            descriptor = None
            while descriptor is None:
                try:
                    descriptor = os.open(fifo, os.O_WRONLY | os.O_NONBLOCK)
                except OSError as error:
                    if error.errno != errno.ENXIO:
                        raise
                    if started["process"].poll() is not None or failed.is_set():
                        return
                    time.sleep(0.02)
            os.set_blocking(descriptor, True)
            with os.fdopen(descriptor, "wb") as pipe:
                for number, folder in enumerate(folders):
                    ready[number].wait()
                    if failed.is_set():
                        return
                    subprocess.run(
                        [bcftools, "view", "--no-version"]
                        + (["-H"] if number else [])
                        + [str(folder / "misses.bcf")],
                        stdout=pipe,
                        check=True,
                    )
        except BaseException as error:  # reported after the lookup
            feed_errors.append(error)

    if stream:
        fifo.unlink(missing_ok=True)
        os.mkfifo(fifo)
        started = start_recipe(manager, work, fifo, annotated)
        feeder = threading.Thread(target=feed, daemon=True)
        feeder.start()

    def lookup(number):
        """Overlay exact cache hits on one shard; signal its misses."""
        try:
            select(number)
            # Queued behind the lookups still waiting for a core.
            prepared[number] = pool.submit(prepare, number)
        except BaseException:
            failed.set()
            raise
        finally:
            ready[number].set()

    def prepare(number):
        """Write what merge needs that the recipe does not produce."""
        folder = folders[number]
        if not exposed[number]:
            return
        at = "-R exposed.tsv --regions-overlap 0 "
        used = "-T ^duplicates.tsv " if duplicates[number] else ""
        command(
            f"{tool} view --no-version -T ^exposed.tsv near.bcf "
            "-o rest.bcf -Ob -W && "
            f"{tool} view --no-version {at}{quoted(source)} "
            "-o own.bcf -Ob -W && "
            f"{tool} view --no-version {at}{used}near.bcf "
            "-o cached.bcf -Ob -W",
            folder,
        )

    def select(number):
        """Overlay exact cache hits on one shard and select its misses."""
        folder = folders[number]
        selection = ""
        if shards:
            bed = folder / "regions.bed"
            if scans is None:
                rows = [f"{c}\t{a - 1}\t{b}" for c, a, b in shards[number]]
            else:
                rows = shard_rows(shards[number], scans)
            bed.write_text("".join(f"{row}\n" for row in rows))
            selection = f"-R {quoted(bed)} --regions-overlap 0 "
        # The VCF missing sentinel works for numeric as well as string INFO.
        miss = f'INFO/{tag}="."'
        if marked:
            miss = f"INFO/{HIT}!=1 || {miss}"

        def leg(chosen, origin, out):
            """One reader of the lookup's records; drops the marker."""
            if marked:
                return (
                    f"{tool} view --no-version {chosen} {origin} -Ou | "
                    f"{tool} annotate --no-version {strip}-o {out}"
                )
            return f"{tool} view --no-version {chosen} {origin} -o {out}"

        # Positions with more than one record are kept apart from the
        # other hits: which of them hold a miss is known only later.
        if scans is None and shards:
            query = shlex.join(
                [bcftools, "query", "-f", KEY, "-R", str(bed)]
                + ["--regions-overlap", "0", str(source)]
            )
            awk = shlex.join(
                ["awk", "-F", "\t", "-v", f"sample={UNBOUNDED}"]
                + ["-v", f"window={WINDOW}", "-v", "windowed=0", SCAN]
            )
            duplicates[number], shared[number], scanned[number] = parse_scan(
                subprocess.run(
                    ["bash", "-c", f"set -o pipefail; {query} | {awk}"],
                    check=True,
                    capture_output=True,
                ).stdout
            )
        near = bool(shared[number])
        if near:
            (folder / "shared.tsv").write_text(
                "".join(f"{row}\n" for row in shared[number])
            )
        pipes = "m.fifo n.fifo" if near else "m.fifo"
        # Exact compares allele SETS, not ALT order. Route every
        # multiallelic record to the recipe rather than reusing
        # allele-indexed annotation values. The lookup is read once,
        # by one reader for the misses and one or two for the hits.
        missed = leg(f"-i '{miss}'", "m.fifo", "misses.bcf -Ob")
        beside = leg(f"-T shared.tsv -e '{miss}'", "n.fifo", "near.bcf -Ob -W")
        alone = leg(
            f"{'-T ^shared.tsv ' if near else ''}-e '{miss}'",
            "-",
            f"hits.bcf -Ob{HITS_LEVEL} -W --threads {shard_threads}",
        )
        command(
            f"rm -f {pipes} && mkfifo {pipes}\n"
            f"{{ {missed}; }} & M=$!\n"
            + (f"{{ {beside}; }} & N=$!\n" if near else "")
            + f"{tool} annotate --no-version {selection}--pair-logic exact "
            f"-i 'N_ALT=1' -k {mark}-a {quoted(cache)} "
            f"{quoted(source)} -c INFO -Ou | tee {pipes} | {alone}\n"
            "wait $M" + ("; wait $N" if near else "") + f"\nrm -f {pipes}",
            folder,
        )
        # With duplicates, the misses elsewhere and every record at a
        # duplicate position (taken from the input, never from the
        # lookup) are merged by position.
        if duplicates[number]:
            dups = folder / "duplicates.tsv"
            dups.write_text("".join(f"{row}\n" for row in duplicates[number]))
            command(
                "mv misses.bcf missed.bcf && "
                f"{tool} view --no-version -T ^{quoted(dups)} missed.bcf "
                "-o elsewhere.bcf -Ob -W && "
                f"{tool} view --no-version -R {quoted(dups)} --regions-overlap 0 "
                f"{quoted(source)} -o duplicated.bcf -Ob -W --threads 1 && "
                f"{tool} concat --no-version -a elsewhere.bcf duplicated.bcf "
                "-o misses.bcf -Ob --threads 1",
                folder,
            )
        if shared[number]:
            missed = set(
                subprocess.check_output(
                    [bcftools, "query", "-f", "%CHROM\t%POS\n"]
                    + [str(folder / "misses.bcf")],
                    text=True,
                ).splitlines()
            )
            exposed[number] = [r for r in shared[number] if r in missed]
        if exposed[number]:
            (folder / "exposed.tsv").write_text(
                "".join(f"{row}\n" for row in exposed[number])
            )

    logger.info(
        f"Step 1/4: Exact biallelic cache overlay in {len(folders)} shard(s), "
        f"cache access by {'windows' if windowed else 'contigs'}; input unchanged"
    )
    prepared: list = [None] * len(folders)
    pool = ThreadPoolExecutor(max_workers=threads)

    def abort():
        """Release the feeder and stop an early-started recipe."""
        failed.set()
        for event in ready:
            event.set()
        if started and started["process"].poll() is None:
            stop_recipe(manager, work, started)

    try:
        list(pool.map(lookup, range(len(folders))))
    except BaseException:
        failed.set()
        pool.shutdown(wait=True, cancel_futures=True)
        abort()
        raise
    # Merge inputs are still being prepared; merge waits for each.
    pool.shutdown(wait=False)
    recipe_input = work / "misses.bcf"
    try:
        if scans is None and shards and sum(scanned) != total:
            raise RuntimeError("Shard key scans read a different number of records")
        sites = sum(len(d) for d in duplicates)
        if sites:
            logger.warning(
                f"Duplicate variant keys at {sites} position(s): every record "
                "there is annotated by the recipe"
            )
        logger.info("Step 2/4: Select actual misses, not pre-existing tags")
        parts = " ".join(quoted(folder / "misses.bcf") for folder in folders)
        command(
            f"{tool} concat --no-version --naive {parts} -o {quoted(recipe_input)} && "
            f"{tool} index -f {quoted(recipe_input)}"
        )
        missing = count(bcftools, recipe_input)
    except BaseException:
        abort()
        raise

    layout = Shards(folders, exposed, shared, missing, prepared)
    stats = {
        "shards": len(folders),
        "duplicate_sites": sites,
        "recipe_streamed": stream,
        "planning": planning if shards else None,
        "exposed_sites": sum(len(e) for e in exposed),
        "cache_access": "windows" if windowed else "contigs",
        "hit_marker": marked,
    }
    if contig_warning:
        stats["contig_warning"] = contig_warning

    if manager is None:
        for future in prepared:
            future.result()
        return layout, stats

    # Finish the streaming recipe or run it on the combined misses.
    if started:
        logger.info(f"Step 3/4: Annotating {missing} unchanged records (started early)")
        feeder.join()
        status = finish_recipe(manager, work, started)
        fifo.unlink(missing_ok=True)
        if feed_errors:
            raise RuntimeError(
                f"Streaming misses to the recipe failed: {feed_errors[0]}"
            )
        if missing and status:
            raise subprocess.CalledProcessError(status, started["recipe"])
    elif missing:
        logger.info(f"Step 3/4: Annotating {missing} unchanged records")
        run_recipe(manager, work, command, recipe_input, annotated)

    return layout, stats


def merge_shards(
    layout,
    bcftools,
    threads,
    work,
    staged,
    logger,
    level=1,
    *,
    checker=None,
    checked=None,
):
    """Reassemble either a live lookup or read-only shards from a split job."""
    from vcfcache.database.workflow_manager import BcftoolsCommand

    tool = shlex.quote(bcftools)

    def command(text, folder=work):
        return BcftoolsCommand(text, logger, folder).run()

    def quoted(path):
        return shlex.quote(str(path))

    folders, exposed, shared = layout.folders, layout.exposed, layout.shared
    annotated = work / "recipe.bcf"
    missing = layout.missing
    shard_threads = max(1, threads // len(folders))
    logger.info("Step 4/4: Overlay annotations; retain every record")

    parsed: list = [None] * len(folders)
    dictionaries: list = [None] * len(folders)

    def merge(number):
        """Merge one shard's hits and recipe results by position.

        Hits, recipe results and exposed positions never share a
        position, so every position is read from one file and keeps
        that file's record order. Every record at an exposed position
        is taken from the input, in input order, and annotated from a
        file that holds all of them (cache hits and recipe results),
        so none changes place. A hit at a duplicate position is not
        used: the recipe annotated every record there.
        """
        folder = folders[number]
        if layout.prepared is not None:
            layout.prepared[number].result()
        selection = (
            "-R regions.bed --regions-overlap 0 "
            if (folder / "regions.bed").exists()
            else ""
        )
        files = ["hits.bcf"]
        skip = "-T ^exposed.tsv " if exposed[number] else ""
        if exposed[number]:
            files.append("rest.bcf")
        elif shared[number]:
            files.append("near.bcf")
        if missing:
            command(
                f"{tool} view --no-version {selection}{skip}"
                f"{quoted(annotated)} -o slice.bcf -Ob0 -W",
                folder,
            )
            files.append("slice.bcf")
        if exposed[number]:
            at = "-R exposed.tsv --regions-overlap 0 "
            command(
                f"{tool} view --no-version {at}{quoted(annotated)} "
                "-o fresh.bcf -Ob -W && "
                f"{tool} concat --no-version -a cached.bcf fresh.bcf "
                "-o both.bcf -Ob -W && "
                f"{tool} annotate --no-version --pair-logic exact -a both.bcf "
                "-c INFO own.bcf -o exposed.bcf -Ob -W",
                folder,
            )
            files.append("exposed.bcf")
        if len(files) > 1:
            command(
                f"{tool} concat --no-version -a {' '.join(files)} "
                f"-o final.bcf -Ob{level} -W --threads {shard_threads}",
                folder,
            )
        else:
            command(
                f"{tool} view --no-version hits.bcf -o final.bcf "
                f"-Ob{level} -W --threads {shard_threads}",
                folder,
            )
        dictionaries[number] = dictionary(bcftools, folder / "final.bcf")
        # Read while other shards still run; gathering then only joins.
        try:
            parsed[number] = Csi(folders[number] / "final.bcf.csi")
        except INDEX_ERRORS:
            parsed[number] = None

    try:
        with ThreadPoolExecutor(max_workers=threads) as pool:
            list(pool.map(merge, range(len(folders))))
    finally:
        # A recipe that altered records explains a failed merge best.
        if checker is not None:
            checker.shutdown(wait=True)
        if checked:
            checked.result()
    # Gather by BGZF block copy: shards are coordinate-disjoint and in
    # file order, so nothing is decoded or recompressed here. Their
    # indexes, written while each shard was compressed, are joined too.
    gather_start = time.monotonic()
    # Copied blocks are decoded with the first shard's header, so
    # every shard must number its contigs and tags the same way.
    uniform = len(set(dictionaries)) == 1
    joined = False
    if uniform:
        try:
            joined = gather(
                [folder / "final.bcf" for folder in folders],
                staged,
                threads,
                parsed,
            )
        except INDEX_ERRORS as error:
            logger.warning(f"Joining shard indexes failed ({error}); indexing")
    else:
        logger.warning("Shard headers differ; recoding the shards")
    if joined:
        result = subprocess.CompletedProcess(["gather"], 0)
    else:
        parts = " ".join(quoted(folder / "final.bcf") for folder in folders)
        how = "--naive " if uniform else f"-Ob{level} --threads {threads} "
        result = command(
            f"{tool} concat --no-version {how}{parts} -o {quoted(staged)} && "
            f"{tool} index -f --threads {threads} {quoted(staged)}"
        )
    logger.info(
        f"Gathered {len(folders)} shard(s) "
        f"{'with joined indexes' if joined else 'and indexed the output'} "
        f"in {time.monotonic() - gather_start:.3f}s"
    )

    return result, joined


def run(manager, cache=None):
    """Run the recipe once, on the full input or the union of cache misses."""
    from vcfcache.database.workflow_manager import BcftoolsCommand

    work = manager.work_dir / ("annotate" if cache else "annotate-nocache")
    work.mkdir(parents=True, exist_ok=True)
    bcftools = str(manager.params_file_content["bcftools_cmd"])
    threads = manager.params_file_content.get("threads", 1)
    if threads < 1:
        raise ValueError("threads must be positive")
    level = getattr(manager, "output_level", 1)
    if level not in range(10):
        raise ValueError("Output compression level must be between 0 and 9")
    source = Path(manager.input_file)
    requested_output = manager._resolve_output_bcf(source.stem)
    if requested_output != "-":
        destination = Path(requested_output)
        if destination.resolve() == source.resolve() or (
            destination.exists() and destination.samefile(source)
        ):
            raise ValueError("Output must not overwrite the input file")
    total = count(bcftools, source)
    tag = manager.nfa_config_content["must_contain_info_tag"]

    def command(text, folder=work):
        return BcftoolsCommand(text, manager.logger, folder).run()

    # Stage on the destination filesystem so failed validation leaves an old
    # deliverable untouched. The original input is never opened for writing.
    stdout = requested_output == "-"
    target = work / "stdout.bcf" if stdout else Path(requested_output)
    target.parent.mkdir(parents=True, exist_ok=True)
    stats = {}
    missing = total
    with tempfile.TemporaryDirectory(
        prefix=".vcfcache-publish-", dir=target.parent
    ) as temporary:
        staged = Path(temporary) / "output.bcf"
        if not cache:
            manager.logger.info(f"Annotating {total} unchanged records")
            result = run_recipe(manager, work, command, source, staged)
            check_recipe(manager, work, source, staged, tag, bcftools)
        else:
            layout, stats = partition(
                bcftools,
                threads,
                work,
                source,
                cache,
                total,
                tag,
                manager.logger,
                manager,
            )
            missing = layout.missing
            recipe_input = work / "misses.bcf"
            annotated = work / "recipe.bcf"
            # The recipe output is checked while the shards are merged; nothing
            # is published before that check has passed.
            checker = ThreadPoolExecutor(max_workers=1)
            checked = None
            if missing:
                checked = checker.submit(
                    check_recipe, manager, work, recipe_input, annotated, tag, bcftools
                )
            result, joined = merge_shards(
                layout,
                bcftools,
                threads,
                work,
                staged,
                manager.logger,
                level,
                checker=checker,
                checked=checked,
            )
            stats.update(joined_index=joined, output_level=level)
        if count(bcftools, staged) != total:
            raise RuntimeError("Final output record count differs from input")
        if stdout:
            with staged.open("rb") as stream:
                shutil.copyfileobj(stream, sys.stdout.buffer)
        else:
            os.replace(staged, target)
            os.replace(Path(str(staged) + ".csi"), Path(str(target) + ".csi"))
    manager.last_run_stats = {
        "input_variants": total,
        "output_variants": total,
        "missing_variants": missing if cache else None,
        "missing_annotated": missing if cache else None,
        "dropped_variants": 0,
        "input_preprocessing": "none",
        "cache_matching": "biallelic-exact" if cache else None,
        **stats,
    }
    return result
