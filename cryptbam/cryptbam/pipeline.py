"""BAM -> one region-keyed Crypt4GH BAM + one Crypt4GH file of true depth (fixed-width binary, depthfmt).

Plaintext layout (both files):
  layout="genomic"  [_public header] [atom 1] ... [atom n] [_public EOF]   one run per atom, coordinate order
  layout="class"    [_public header] [class A] ... [class m] [_public EOF] one run per access class: the
                    atoms of a class are stored together (each class in coordinate order). Far less
                    padding when there are many small atoms (exon-level targets); the BAM is marked
                    SO:unsorted and a reader of several classes must sort it (samtools sort).
Every run = 1 junk byte + content + padding up to whole 64 KiB segments, so one
segment never mixes two keys and any subset of runs is still a valid BAM / depth file.
Depth is stored per base (gene sets) or as 100 bp bin means (background) in fixed-width
uint16, so a run's size depends only on its coordinates: no CNV signal in the file size.

Policy (JSON, paths relative to the file):
{
  "gene_sets": {"breast_cancer": {"bed": "beds/breast_cancer.bed", "depth": 10},
                "a-thalassemia": {"bed": "beds/a-thalassemia.bed", "depth": 0, "softclip": "inside"}},
  "recipients": {"breast_analyst": {"pubkey": "keys/b.pub", "reads": ["breast_cancer"], "coverage": []},
                 "owner": {"pubkey": "keys/o.pub", "reads": ["*"], "coverage": ["*"], "background": true}}
}
Per gene set:  depth       0 = real reads (only clipped), K > 0 = K synthetic reads per position
               quantize_af round allele fractions to 0 / 0.5 / 1 (hides allelic imbalance)
               softclip    "drop" (default) | "inside"
A region shared by several gene sets uses the most protective setting.
"""
import gzip
import heapq
import json
import os
import struct
import tempfile
import time
import zlib

import pysam

from . import bgzf, c4gh, depthfmt
from .regions import BACKGROUND, PUBLIC, build_atoms, read_bed, readable
from .transform import clip_read, consensus_reads, primary, true_depth


def load_policy(path, depth_overrides=None):
    base = os.path.dirname(os.path.abspath(path))
    pol = json.load(open(path, encoding="utf-8"))
    for name, gs in pol["gene_sets"].items():
        gs["bed"] = os.path.join(base, gs["bed"])
        if name in (depth_overrides or {}):
            gs["depth"] = depth_overrides[name]
    for r in pol["recipients"].values():
        r["pubkey"] = os.path.join(base, r["pubkey"])
    return pol


def scaling(gene_sets, labels, default_depth):
    """Combine the settings of every gene set covering a region (most protective wins)."""
    opts = [gene_sets[g] for g in labels]
    ks = [o.get("depth", default_depth) for o in opts]
    k = min([x for x in ks if x > 0], default=0)
    return (k, any(o.get("quantize_af") for o in opts),
            "inside" if opts and all(o.get("softclip") == "inside" for o in opts) else "drop")


def _read_bam_header(f):
    """Read the BAM header (magic, text, references) from an uncompressed stream; return its bytes."""
    out = [f.read(4)]
    assert out[0] == b"BAM\1", "not a BAM stream"
    lt = f.read(4)
    out += [lt, f.read(struct.unpack("<i", lt)[0])]
    nr = f.read(4)
    out.append(nr)
    for _ in range(struct.unpack("<i", nr)[0]):
        ln = f.read(4)
        out += [ln, f.read(struct.unpack("<i", ln)[0] + 4)]
    return b"".join(out)


def encrypt(bam_path, policy, out, default_depth=10, read_len=150, background=True, log=print, layout="genomic",
            reference=None, tmpdir=None, threads=4, depth_bin=1, background_bin=100):
    """Write OUT.bam.c4gh, OUT.depth.c4gh and OUT.owner_manifest.json.
    depth_bin / background_bin: bp per stored depth value in gene-set / background regions.
    Records, bedGraph text and ciphertext are staged (compressed) in a temporary directory
    (in `tmpdir`, default: next to OUT) and streamed in chunks, so RAM stays bounded even
    for whole-chromosome background atoms. `reference` (FASTA) is needed for CRAM input."""
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    tmpdir = tmpdir or os.path.dirname(os.path.abspath(out))
    with pysam.AlignmentFile(bam_path, reference_filename=reference) as bam, \
            tempfile.TemporaryDirectory(dir=tmpdir, prefix=".cryptbam-") as work:
        return _encrypt(bam, policy, out, default_depth, read_len, background, log, layout, work, threads,
                        depth_bin, background_bin)


CHUNK = 0xff00 * 256                   # ~16 MB, a whole number of BGZF blocks (bgzf.compress is chunkable)


def _staged(f, off, n):
    f.seek(off)
    return f.read(n)


def _copy(f, off, n, sink):
    """Stream n staged bytes at off into sink in CHUNK pieces."""
    f.seek(off)
    while n:
        b = f.read(min(n, CHUNK))
        sink(b)
        n -= len(b)


def _clipped(bam, a, header, soft):
    """Clipped primary reads of atom `a` in coordinate order, streamed.
    fetch() yields reads by original start; clipping only moves a start right, to
    >= max(original start, a.start), so a record can be released once the fetch
    position has passed it. Same order as a stable sort by clipped start."""
    heap, seq = [], 0
    for r in bam.fetch(a.contig, a.start, a.end):
        if not primary(r):
            continue
        pos = r.reference_start
        while heap and heap[0][0] <= pos:
            yield heapq.heappop(heap)[2]
        c = clip_read(r, a.start, a.end, header, soft)
        if c is not None:
            heapq.heappush(heap, (c.reference_start, seq, c))
            seq += 1
    while heap:
        yield heapq.heappop(heap)[2]


def _records(raw, n, sink):
    """Read n length-prefixed BAM records from raw, BGZF-compress in CHUNK pieces into sink.
    Output bytes equal bgzf.compress(all records) because CHUNK is a multiple of the block size."""
    buf, total = bytearray(), 0
    for _ in range(n):
        size = raw.read(4)
        buf += size
        buf += raw.read(struct.unpack("<i", size)[0])
        if len(buf) >= CHUNK:
            c = bgzf.compress(bytes(buf[:CHUNK]))
            del buf[:CHUNK]
            sink(c)
            total += len(c)
    if buf:
        c = bgzf.compress(bytes(buf))
        sink(c)
        total += len(c)
    return total


def _contigs_with_reads(bam):
    """Contigs with mapped reads: from the BAI counts, or (CRAM: .crai has no counts) by probing."""
    try:
        stats = bam.get_index_statistics()
    except ValueError:
        stats = None
    if stats and any(s.mapped for s in stats):
        return {s.contig for s in stats if s.mapped}
    return {c for c in bam.references if next(bam.fetch(c), None) is not None}


def _rm(f):
    f.close()
    os.remove(f.name)


def _encrypt(bam, policy, out, default_depth, read_len, background, log, layout, work, threads=4,
             depth_bin=1, background_bin=100):
    h = bam.header.to_dict()           # drop @PG CL (paths) and @CO (free text)
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate" if layout == "genomic" else "unsorted"}, "SQ": h["SQ"],
         "RG": h.get("RG", []), "PG": [{"ID": "cryptbam", "PN": "cryptbam"}]})
    gene_sets = policy["gene_sets"]
    beds = {g: s["bed"] for g, s in gene_sets.items()}
    # Only tile contigs that have reads or appear in a BED: a real GRCh38 header has
    # thousands of contigs and every atom costs at least one 64 KiB segment.
    used = _contigs_with_reads(bam) | {c for p in beds.values() for c, _, _ in read_bed(p)}
    contigs = [(c, n) for c, n in zip(bam.references, bam.lengths) if c in used]
    atoms = build_atoms(beds, contigs, log)
    classes = sorted({a.cls for a in atoms})
    # Pass 1: every atom's records go through ONE BAM writer (opening a writer per atom
    # costs 0.5-4 s with a full GRCh38 header); its depth blocks go to a stage file as
    # zlib-compressed 1 Mb chunks. Both stages are compressed: uncompressed they would be
    # ~350 GB + ~26 GB for a 30x WGS.
    tmp = os.path.join(work, "records.bam")
    depth_stage = open(os.path.join(work, "depth.stage"), "w+b")
    plan, timing, t0 = [], {}, time.time()
    with pysam.AlignmentFile(tmp, "wb", header=header, threads=threads) as writer:
        for i, a in enumerate(atoms):
            if a.cls == BACKGROUND and not background:
                continue
            k, quant, soft = scaling(gene_sets, a.labels, default_depth)
            if k and a.cls != BACKGROUND:
                recs = consensus_reads(bam, header, a.contig, a.start, a.end, k, read_len, quant, f"syn{i}")
            else:
                recs = _clipped(bam, a, header, soft)
            n_recs = 0
            for r in recs:
                writer.write(r)
                n_recs += 1
            del recs
            chunks, total = [], 0                # 1 Mb chunks: a whole chromosome would not fit in memory
            bin_w = background_bin if a.cls == BACKGROUND else depth_bin
            for s in range(a.start, a.end, depthfmt.CHUNK):
                dep = true_depth(bam, a.contig, s, min(s + depthfmt.CHUNK, a.end))
                z = zlib.compress(depthfmt.block(a.contig, s, dep, bin_w), 1)
                chunks.append((depth_stage.tell(), len(z)))
                depth_stage.write(z)
                total += int(dep.sum())
            plan.append((a, k, n_recs, chunks, total))
        timing["records_and_depth_s"] = round(time.time() - t0, 1)
        t0 = time.time()
    timing["writer_close_s"] = round(time.time() - t0, 1)
    t0 = time.time()

    # Pass 2: split the record stream back into atoms (BAM records are length-prefixed and
    # each atom's count is known), compress, and encrypt straight into two body files.
    def depth_text(chunks, sink):
        for off, n in chunks:
            sink(zlib.decompress(_staged(depth_stage, off, n)))

    reads = c4gh.RunWriter(open(os.path.join(work, "reads.body"), "w+b"), classes + [PUBLIC])
    depth = c4gh.RunWriter(open(os.path.join(work, "depth.body"), "w+b"), classes + [PUBLIC])
    raw = gzip.open(tmp, "rb")
    reads.add(PUBLIC, bgzf.compress(_read_bam_header(raw)), bgzf.padding)
    depth.add(PUBLIC, depthfmt.header(contigs), depthfmt.fill, depthfmt.MIN_GAP)
    content_stage = open(os.path.join(work, "content.stage"), "w+b") if layout == "class" else None
    grouped = {}                       # layout="class": class -> [(content offset, length, depth chunks)]
    manifest = []
    for a, k, n, d_chunks, total in plan:
        if layout == "class":
            c_off = content_stage.tell()
            nbytes = _records(raw, n, content_stage.write)
            grouped.setdefault(a.cls, []).append((c_off, nbytes, d_chunks))
        else:
            reads.begin(a.cls)
            _records(raw, n, reads.write)
            nbytes = reads.end(bgzf.padding)
            depth.begin(a.cls)
            depth_text(d_chunks, depth.write)
            depth.end(depthfmt.fill, depthfmt.MIN_GAP)
        manifest.append({"region": f"{a.contig}:{a.start}-{a.end}", "class": a.cls, "depth": k,
                         "records": n, "bytes": nbytes, "true_depth": round(total / (a.end - a.start), 2)})
        log(f"{manifest[-1]['region']:>28} {a.cls:<16} depth={k or 'raw'} records={n}")
    raw.close()
    os.remove(tmp)
    timing["split_and_compress_s"] = round(time.time() - t0, 1)
    t0 = time.time()
    for cls, chunks in grouped.items():          # first-appearance (genomic) order
        reads.begin(cls)
        depth.begin(cls)
        for c_off, c_len, d_chunks in chunks:
            _copy(content_stage, c_off, c_len, reads.write)
            depth_text(d_chunks, depth.write)
        reads.end(bgzf.padding)
        depth.end(depthfmt.fill, depthfmt.MIN_GAP)
    for w, eof in ((reads, bgzf.EOF), (depth, depthfmt.eof())):
        w.begin(PUBLIC)
        w.write(eof)
        w.end(None)
    for f in (depth_stage, content_stage):     # free the stages before the outputs are written
        if f:
            _rm(f)

    access = {}
    for suffix, runs, field in ((".bam.c4gh", reads, "reads"), (".depth.c4gh", depth, "coverage")):
        rcpt = []                      # every file and class has its own fresh key (RunWriter)
        for name, r in policy["recipients"].items():
            cl = readable(r.get(field, []), classes, r.get("background", False))
            access.setdefault(name, {})[field] = sorted(cl)
            if cl:
                rcpt.append((c4gh.load_pk(r["pubkey"]), cl | {PUBLIC}))
        with open(out + suffix, "wb") as f:
            runs.finish(f, rcpt)
        _rm(runs.body)                 # body copied into the output: free it before the next file
    timing["crypt4gh_write_s"] = round(time.time() - t0, 1)
    with open(out + ".owner_manifest.json", "w") as f:     # owner-only: reveals per-region record counts
        json.dump({"access": access, "timing": timing, "depth_bin": {"gene_sets": depth_bin, "background": background_bin},
                   "atoms": manifest}, f, indent=1)
    return access, manifest
