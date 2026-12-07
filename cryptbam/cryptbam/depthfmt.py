"""Fixed-width binary depth format (the plaintext of PREFIX.depth.c4gh).

Why: a bedGraph's size depends on its content (a deletion = fewer, shorter lines), so the
ciphertext size of a region leaks CNVs to anyone who sees the file. Here a region's size
depends only on its coordinates and bin width, never on the depths.

A file is a stream of records  tag(4) + length(uint32 LE) + payload:
  CBD1  file header (public run): JSON {"format", "version", "contigs": [[name, length], ...]}
  DEPB  one block: name_len(uint16) name start(uint32) end(uint32) bin(uint32) scale(uint16)
        then ceil((end - start) / bin) uint16 values; value / scale = depth (bin == 1) or mean
        depth of the bin (bin > 1; the last bin of a block may be shorter). Saturates at 65535.
  PAD0  filler (any length >= 8 bytes), ignored
  CEND  end of file
Any subset of runs (blocks + fillers) is still a readable file, as with the BAM.
"""
import json
import struct

import numpy as np

MAGIC, BLOCK, PAD, END = b"CBD1", b"DEPB", b"PAD0", b"CEND"
MIN_GAP = 8
CHUNK = 1_000_000                       # bp per block: a multiple of every bin width used


def _rec(tag, payload):
    return tag + struct.pack("<I", len(payload)) + payload


def header(contigs):
    return _rec(MAGIC, json.dumps({"format": "cryptbam-depth", "version": 1,
                                   "contigs": [[c, n] for c, n in contigs]}).encode())


def eof():
    return _rec(END, b"")


def fill(n):
    """Exactly n bytes of filler (n == 0 or n >= 8)."""
    if not n:
        return b""
    assert n >= MIN_GAP, n
    return PAD + struct.pack("<I", n - 8) + bytes(n - 8)


def scale_of(bin_w):
    return 1 if bin_w == 1 else 10


def block(contig, start, depth, bin_w):
    """One DEPB record for per-base depths `depth` starting at `start`."""
    n = len(depth)
    sc = scale_of(bin_w)
    if bin_w == 1:
        vals = np.minimum(depth, 65535)
    else:
        cuts = np.arange(0, n, bin_w)
        sums = np.add.reduceat(np.asarray(depth, np.float64), cuts) if n else np.zeros(0)
        lens = np.diff(np.r_[cuts, n])
        vals = np.minimum(np.rint(sums / lens * sc), 65535)
    name = contig.encode()
    head = struct.pack("<H", len(name)) + name + struct.pack("<IIIH", start, start + n, bin_w, sc)
    return _rec(BLOCK, head + vals.astype("<u2").tobytes())


def block_size(contig, length, bin_w):
    """Bytes of block(contig, s, depth[:length], bin_w): depends on coordinates only."""
    return 8 + 2 + len(contig.encode()) + 14 + 2 * -(-length // bin_w)


def read(f):
    """Yield ("header", dict) then (contig, start, end, bin, values as float depth) per block."""
    while True:
        h = f.read(8)
        if len(h) < 8:
            return
        tag, n = h[:4], struct.unpack("<I", h[4:])[0]
        payload = f.read(n)
        if tag == END:
            return
        if tag == MAGIC:
            yield "header", json.loads(payload)
        elif tag == BLOCK:
            ln = struct.unpack("<H", payload[:2])[0]
            contig = payload[2:2 + ln].decode()
            s, e, b, sc = struct.unpack("<IIIH", payload[2 + ln:16 + ln])
            yield contig, s, e, b, np.frombuffer(payload[16 + ln:], "<u2").astype(np.float64) / sc
        elif tag != PAD:
            raise ValueError(f"not a cryptbam depth file (record {tag!r})")


def is_depth(path):
    with open(path, "rb") as f:
        return f.read(4) in (MAGIC, BLOCK, PAD, END)


def intervals(contig, s, e, b, vals):
    """(start, end, value) runs of one block, adjacent equal values merged."""
    ends = np.minimum(np.arange(s + b, s + b * len(vals) + 1, b), e)
    starts = np.r_[s, ends[:-1]]
    if not len(vals):
        return []
    keep = np.r_[np.flatnonzero(np.diff(vals)) , len(vals) - 1]
    first = np.r_[0, keep[:-1] + 1]
    return [(int(starts[i]), int(ends[j]), vals[i]) for i, j in zip(first, keep)]


def _fmt(v):
    return str(int(v)) if v == int(v) else f"{v:.1f}"


def to_bedgraph(src, dst):
    """Binary depth -> bedGraph (sorted by contig order, then position)."""
    hdr, blocks = _load(src)
    with open(dst, "w") as o:
        o.write("track type=bedGraph name=true_depth\n")
        for contig, s, e, b, vals in blocks:
            o.writelines(f"{contig}\t{a}\t{z}\t{_fmt(v)}\n" for a, z, v in intervals(contig, s, e, b, vals))
    return dst


def to_bigwig(src, dst):
    import pyBigWig
    hdr, blocks = _load(src)
    bw = pyBigWig.open(dst, "w")
    bw.addHeader([tuple(x) for x in hdr["contigs"]])
    for contig, s, e, b, vals in blocks:
        iv = intervals(contig, s, e, b, vals)
        if iv:
            bw.addEntries([contig] * len(iv), [x[0] for x in iv], ends=[x[1] for x in iv],
                          values=[float(x[2]) for x in iv])
    bw.close()
    return dst


def _load(src):
    hdr, blocks = {"contigs": []}, []
    with open(src, "rb") as f:
        for x in read(f):
            if x[0] == "header":
                hdr = x[1]
            else:
                blocks.append(x)
    order = {c: i for i, (c, _) in enumerate(hdr["contigs"])}
    blocks.sort(key=lambda x: (order.get(x[0], len(order)), x[1]))
    return hdr, blocks


def convert(src, dst):
    """By extension of dst: .bw/.bigwig -> bigWig, .bdg/.bedgraph -> bedGraph."""
    low = dst.lower()
    if low.endswith((".bw", ".bigwig")):
        return to_bigwig(src, dst)
    return to_bedgraph(src, dst)
