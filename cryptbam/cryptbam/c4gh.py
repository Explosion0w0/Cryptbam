"""Minimal Crypt4GH v1 (GA4GH) with several data keys and per-reader edit lists.

File   = "crypt4gh" | version u32=1 | n_packets u32 | packets | segments
Packet = len u32 | method u32=0 | writer_pk 32 | nonce 12 | ChaCha20-Poly1305(payload)
         payload 0: data key  (u32 type=0, u32 method=0, key 32)
         payload 1: edit list (u32 type=1, u32 n, n x u64 skip/keep lengths)
Segment= nonce 12 | ChaCha20-Poly1305(<= 64 KiB plaintext)

Each reader can only open the header packets encrypted to its public key, so it
only learns its own data keys and its own edit list. Byte-compatible with the
reference `crypt4gh` CLI.
"""
import base64
import hashlib
import os
import shutil
import struct

from cryptography.exceptions import InvalidTag
from cryptography.hazmat.primitives.asymmetric.x25519 import X25519PrivateKey, X25519PublicKey
from cryptography.hazmat.primitives.ciphers.aead import ChaCha20Poly1305
from cryptography.hazmat.primitives.serialization import Encoding, NoEncryption, PrivateFormat, PublicFormat

SEG = 65536                 # plaintext segment size
CSEG = SEG + 28             # nonce + MAC
KEY_MAGIC = b"c4gh-v1"


# ---- key files (Crypt4GH format, unencrypted private keys) ----------------
def _pem(path, kind, body=None):
    if body is None:
        lines = [l.strip() for l in open(path) if l.strip()]
        return base64.b64decode("".join(lines[1:-1]))
    with open(path, "w") as f:
        f.write(f"-----BEGIN CRYPT4GH {kind} KEY-----\n{base64.b64encode(body).decode()}\n"
                f"-----END CRYPT4GH {kind} KEY-----\n")


def _s(b):
    return struct.pack(">H", len(b)) + b


def keygen(sk_path, pk_path):
    sk = X25519PrivateKey.generate()
    raw = sk.private_bytes(Encoding.Raw, PrivateFormat.Raw, NoEncryption())
    _pem(sk_path, "PRIVATE", KEY_MAGIC + _s(b"none") + _s(b"none") + _s(raw))
    os.chmod(sk_path, 0o600)
    _pem(pk_path, "PUBLIC", sk.public_key().public_bytes(Encoding.Raw, PublicFormat.Raw))


def load_pk(path):
    return _pem(path, "PUBLIC")


def load_sk(path):
    d = _pem(path, "PRIVATE")
    if not d.startswith(KEY_MAGIC + _s(b"none") + _s(b"none")):
        raise ValueError(f"{path}: only unencrypted keys are supported (crypt4gh-keygen --nocrypt)")
    return d[len(KEY_MAGIC) + 14:][:32]


# ---- header packets (X25519 + libsodium crypto_kx + ChaCha20-Poly1305) -----
def _kx(dh, reader_pk, writer_pk):
    return hashlib.blake2b(dh + reader_pk + writer_pk, digest_size=64).digest()[:32]


def _pub(sk):
    return sk.public_key().public_bytes(Encoding.Raw, PublicFormat.Raw)


def seal_packet(payload, writer_sk, reader_pk):
    wpk, nonce = _pub(writer_sk), os.urandom(12)
    key = _kx(writer_sk.exchange(X25519PublicKey.from_public_bytes(reader_pk)), reader_pk, wpk)
    body = struct.pack("<I", 0) + wpk + nonce + ChaCha20Poly1305(key).encrypt(nonce, payload, None)
    return struct.pack("<I", len(body) + 4) + body


def open_packet(body, sk_raw):
    if struct.unpack("<I", body[:4])[0] != 0:
        return None
    sk = X25519PrivateKey.from_private_bytes(sk_raw)
    wpk = body[4:36]
    key = _kx(sk.exchange(X25519PublicKey.from_public_bytes(wpk)), _pub(sk), wpk)
    try:
        return ChaCha20Poly1305(key).decrypt(body[36:48], body[48:], None)
    except InvalidTag:
        return None          # packet addressed to someone else


# ---- writer -----------------------------------------------------------------
def edit_list(runs, readable):
    """Skip/keep lengths for one reader. runs = [(key_id, bytes)].
    Every run starts with 1 junk byte that everybody skips: the reference
    crypt4gh (<=1.8.6) wrongly decrypts the last segment of a skip whose length
    is an exact multiple of 64 KiB, so a skip must end inside a readable segment."""
    return _edit_lengths(((kid, len(data)) for kid, data in runs), readable)


def _edit_lengths(layout, readable):
    """Same as edit_list from run lengths only: layout = [(key_id, n_bytes)]."""
    out, skip = [], 0
    for kid, length in layout:
        if kid in readable:
            out += [skip + 1, length - 1]
            skip = 0
        else:
            skip += length
    assert skip == 0, "last run must be readable by everyone"
    return out


def write(f, runs, keys, recipients):
    """runs: [(key_id, bytes)], each a multiple of SEG except the last.
    keys: key_id -> 32 bytes. recipients: [(public_key, set_of_key_ids)]."""
    layout = [(kid, len(data)) for kid, data in runs]
    packets = write_header(f, layout, keys, recipients)
    for kid, data in runs:
        write_run(f, data, keys[kid])
    return {"header_packets": packets, "segments": sum(-(-n // SEG) for _, n in layout)}


def write_header(f, layout, keys, recipients):
    """Header for runs of known lengths; returns the number of packets."""
    wsk = X25519PrivateKey.generate()          # ephemeral writer key
    packets = []
    for pk, kids in recipients:
        packets += [seal_packet(struct.pack("<II", 0, 0) + keys[k], wsk, pk) for k in sorted(kids)]
        el = _edit_lengths(layout, kids)
        payload = struct.pack(f"<II{len(el)}Q", 1, len(el), *el)
        packets.append(seal_packet(payload, wsk, pk))
    f.write(b"crypt4gh" + struct.pack("<II", 1, len(packets)) + b"".join(packets))
    return len(packets)


def _seal_segment(aead, chunk):
    nonce = os.urandom(12)
    return nonce + aead.encrypt(nonce, chunk, None)


def write_run(f, data, key):
    aead = ChaCha20Poly1305(key)
    for i in range(0, len(data), SEG):
        f.write(_seal_segment(aead, data[i:i + SEG]))


class RunWriter:
    """Encrypt runs as they are produced into `body` (a temporary file); only
    (key_id, length) stays in memory. The header is written last, by finish().

        w = RunWriter(body, key_ids)
        w.begin(kid); w.write(b"..."); ...; w.end(filler, min_gap)   # padded run
        w.begin(PUBLIC); w.write(eof); w.end(None)                     # last, unpadded run
        w.finish(out_file, recipients)
    A padded run is 1 junk byte + content + filler(n), n >= min_gap (or 0), total a
    multiple of SEG: the same bytes as bgzf.pad_run(content, SEG, filler, min_gap)."""

    def __init__(self, body, key_ids):
        self.body = body
        self.keys = {k: os.urandom(32) for k in key_ids}
        self.layout = []
        self._kid = None

    def begin(self, kid):
        assert self._kid is None, "previous run not ended"
        self._kid, self._aead, self._buf, self._n = kid, ChaCha20Poly1305(self.keys[kid]), bytearray(b"\0"), 1

    def write(self, data):
        self._buf += data
        self._n += len(data)
        if len(self._buf) >= SEG:
            cut = len(self._buf) // SEG * SEG
            for i in range(0, cut, SEG):
                self.body.write(_seal_segment(self._aead, bytes(self._buf[i:i + SEG])))
            del self._buf[:cut]

    def end(self, filler, min_gap=28):
        if filler is not None:
            n = -(-self._n // SEG) * SEG
            while 0 < n - self._n < min_gap:
                n += SEG
            self.write(filler(n - self._n))
            assert not self._buf
        elif self._buf:
            self.body.write(_seal_segment(self._aead, bytes(self._buf)))
        self.layout.append((self._kid, self._n))
        self._kid = None
        return self.layout[-1][1]

    def add(self, kid, content, filler, min_gap=28):
        self.begin(kid)
        self.write(content)
        return self.end(filler, min_gap)

    def finish(self, out, recipients):
        """Write header + body to `out`; returns write()'s statistics."""
        assert self._kid is None, "run not ended"
        packets = write_header(out, self.layout, self.keys, recipients)
        self.body.flush()
        self.body.seek(0)
        shutil.copyfileobj(self.body, out, length=1 << 20)
        return {"header_packets": packets, "segments": sum(-(-n // SEG) for _, n in self.layout)}


# ---- reader -----------------------------------------------------------------
def read_header(f, sk_raw):
    magic, ver, n = struct.unpack("<8sII", f.read(16))
    if magic != b"crypt4gh" or ver != 1:
        raise ValueError("not a Crypt4GH v1 file")
    keys, edits = [], None
    for _ in range(n):
        ln = struct.unpack("<I", f.read(4))[0]
        p = open_packet(f.read(ln - 4), sk_raw)
        if p is None:
            continue
        typ, x = struct.unpack("<II", p[:8])
        if typ == 0:
            keys.append(ChaCha20Poly1305(p[8:40]))
        elif edits is None:
            edits = list(struct.unpack(f"<{x}Q", p[8:8 + 8 * x]))
        else:
            raise ValueError("more than one edit list for this reader")
    if not keys:
        raise PermissionError("no data key in this file is addressed to this private key")
    return keys, edits


def decrypt(f, out, sk_raw, use_edit_list=True):
    """Decrypt what this key may read. Segments fully skipped by the edit list
    are never touched. With use_edit_list=False every segment is tried (audit)."""
    keys, edits = read_header(f, sk_raw)
    keep, pos = [], 0                          # absolute plaintext keep ranges
    for i, n in enumerate(edits if use_edit_list and edits else []):
        if i % 2:
            keep.append((pos, pos + n))
        pos += n
    if not use_edit_list or not edits:
        keep = [(0, float("inf"))]
    elif len(edits) % 2:
        keep.append((pos, float("inf")))
    st = {"decrypted": 0, "skipped": 0, "failed": 0}
    # keep is sorted and disjoint: walk it with a cursor, and on a seekable file jump
    # straight over segments that no keep range touches (they are counted as skipped).
    i = cursor = 0
    n_seg = None
    if use_edit_list and edits and getattr(f, "seekable", lambda: False)():
        body = f.tell()
        n_seg = -(-(f.seek(0, os.SEEK_END) - body) // CSEG)
        f.seek(body)
    while True:
        while cursor < len(keep) and keep[cursor][1] <= i * SEG:
            cursor += 1
        if n_seg is not None:
            nxt = min(n_seg, keep[cursor][0] // SEG) if cursor < len(keep) else n_seg
            if nxt > i:
                st["skipped"] += nxt - i
                i = nxt
                f.seek(body + i * CSEG)
        cseg = f.read(CSEG)
        if not cseg:
            break
        a, b = i * SEG, i * SEG + len(cseg) - 28
        i += 1
        want, j = [], cursor
        while j < len(keep) and keep[j][0] < b:
            want.append((max(keep[j][0], a) - a, min(keep[j][1], b) - a))
            j += 1
        if not want:
            st["skipped"] += 1
            continue
        plain = None
        for k in keys:
            try:
                plain = k.decrypt(cseg[:12], cseg[12:], None)
                break
            except InvalidTag:
                pass
        if plain is None:
            if use_edit_list:
                raise ValueError(f"segment {i - 1}: authentication failed (wrong key or tampered)")
            st["failed"] += 1
            continue
        st["decrypted"] += 1
        for s, e in want:
            out.write(plain[s:e])
    return st
