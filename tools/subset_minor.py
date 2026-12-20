#!/usr/bin/env python3
"""Cut a smaller minor-planet data file out of a larger one.

    python3 tools/subset_minor.py data/eph-minor.bin OUT.bin --numbers 10,16,433,1221
    python3 tools/subset_minor.py data/eph-minor.bin --list

An application that needs a handful of the 1,000+ bodies of
data/eph-minor.bin (5.7 MB) can ship just those: the chosen bodies' records
and Chebyshev data are copied byte for byte, in the order given, so their
positions are bit-identical to the source file's.  The output has the
source's container version, a fresh info section naming the bodies and the
source, and a fresh CRC.  Numbers take ranges (1-10).  Standard library
only.  The section format is in src/data.h (kSectionMinor).
"""
from __future__ import annotations

import argparse
import os
import struct
import sys
import zlib

SECTION_INFO = 7
SECTION_MINOR = 9
RECORD = struct.Struct("<IIffffIIQQ")  # number, name offset, H, G, radius, q,
#                                        nseg, ncoef, data offset, reserved


def read_minor(blob: bytes):
    """The minor-planet records of a data file: dicts with number, name,
    record (the 48 bytes) and data (the body's Chebyshev bytes)."""
    if blob[:4] != b"EPHD":
        raise ValueError("not an Ephemera data file")
    version, nsec, crc = struct.unpack_from("<III", blob, 4)
    if zlib.crc32(blob[16:]) != crc:
        raise ValueError("bad checksum")
    sec = None
    for i in range(nsec):
        typ, _sid, off, size = struct.unpack_from("<IIQQ", blob, 16 + 24 * i)
        if typ == SECTION_MINOR:
            sec = (off, size)
    if sec is None:
        raise ValueError("no minor-planet section")
    s = sec[0]
    count, pool_size = struct.unpack_from("<II", blob, s)
    pool = s + 8 + RECORD.size * count
    bodies = []
    for i in range(count):
        r = s + 8 + RECORD.size * i
        number, name_off, _h, _g, _rad, _q, nseg, ncoef, data_off, _ = RECORD.unpack_from(blob, r)
        end = blob.index(b"\0", pool + name_off)
        length = (nseg + 1) * 8 + nseg * 3 * 8 + nseg * 3 * (ncoef - 1) * 4
        bodies.append({
            "number": number,
            "name": blob[pool + name_off:end].decode("utf-8"),
            "record": blob[r:r + RECORD.size],
            "data": blob[s + data_off:s + data_off + length],
        })
    return version, bodies


def pad8(b: bytes) -> bytes:
    return b + b"\0" * (-len(b) % 8)


def build(bodies, version: int, info: str) -> bytes:
    names = [b["name"].encode("utf-8") + b"\0" for b in bodies]
    pool = b"".join(names)
    head_len = 8 + RECORD.size * len(bodies) + len(pool)
    off = head_len + (-head_len % 8)
    recs, blobs, name_off = b"", b"", 0
    for b, n in zip(bodies, names):
        f = list(RECORD.unpack(b["record"]))
        f[1], f[8] = name_off, off + len(blobs)
        recs += RECORD.pack(*f)
        name_off += len(n)
        blobs += pad8(b["data"])
    payload = struct.pack("<II", len(bodies), len(pool)) + recs + pad8(pool) + blobs
    sections = [(SECTION_INFO, info.encode("utf-8")), (SECTION_MINOR, payload)]
    start = 16 + 24 * len(sections)
    index, body = b"", b""
    for typ, data in sections:
        aligned = (start + len(body) + 7) // 8 * 8
        body += b"\0" * (aligned - start - len(body))
        index += struct.pack("<IIQQ", typ, 0, aligned, len(data))
        body += data
    rest = index + body
    return b"EPHD" + struct.pack("<III", version, len(sections), zlib.crc32(rest)) + rest


def parse_numbers(spec: str):
    out = []
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            out += range(int(a), int(b) + 1)
        elif part:
            out.append(int(part))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("source")
    ap.add_argument("out", nargs="?")
    ap.add_argument("--numbers", default="")
    ap.add_argument("--list", action="store_true", help="list the source's bodies")
    args = ap.parse_args(argv)
    with open(args.source, "rb") as f:
        version, bodies = read_minor(f.read())
    if args.list:
        for b in bodies:
            print("%d\t%s\t%d bytes" % (b["number"], b["name"], len(b["data"])))
        return 0
    numbers = parse_numbers(args.numbers)
    if not args.out or not numbers:
        ap.error("give OUT and --numbers (or --list)")
    by_number = {b["number"]: b for b in bodies}
    missing = [n for n in numbers if n not in by_number]
    if missing:
        sys.exit("not in %s: %s" % (args.source, ", ".join(map(str, missing))))
    chosen = [by_number[n] for n in dict.fromkeys(numbers)]
    info = "Minor planets %s: a subset of %s by tools/subset_minor.py." % (
        ", ".join("%d %s" % (b["number"], b["name"]) for b in chosen),
        os.path.basename(args.source))
    data = build(chosen, version, info)
    with open(args.out, "wb") as f:
        f.write(data)
    print("%s: %d bodies, %d bytes" % (args.out, len(chosen), len(data)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
