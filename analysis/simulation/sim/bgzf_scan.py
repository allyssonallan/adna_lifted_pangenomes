#!/usr/bin/env python3
"""Scan a BGZF file block by block; report blocks that fail to inflate / CRC. bgzf_scan.py <file> [stop_after_n_bad]"""
import sys, struct, zlib
f = open(sys.argv[1], "rb"); stop = int(sys.argv[2]) if len(sys.argv) > 2 else 5
off = 0; bad = []; nblk = 0
import os
size = os.path.getsize(sys.argv[1])
while off < size:
    f.seek(off); h = f.read(18)
    if len(h) < 18 or h[:4] != b"\x1f\x8b\x08\x04" or h[12:14] != b"BC":
        bad.append((off, "bad_header")); 
        # resync: search next magic
        f.seek(off + 1); buf = f.read(1 << 20); j = buf.find(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC")
        if j < 0: break
        off = off + 1 + j
        if len(bad) >= stop: break
        continue
    bsize = struct.unpack("<H", h[16:18])[0] + 1
    f.seek(off); blk = f.read(bsize)
    try:
        d = zlib.decompress(blk[18:-8], -15)
        crc, isz = struct.unpack("<II", blk[-8:])
        if zlib.crc32(d) != crc or len(d) != isz: raise ValueError("crc")
    except Exception as e:
        bad.append((off, str(e)[:40]))
        if len(bad) >= stop: break
    off += bsize; nblk += 1
print(sys.argv[1].split("/")[-1][:12], "size", size, "blocks_ok", nblk, "bad", bad, "scanned_to", off)
