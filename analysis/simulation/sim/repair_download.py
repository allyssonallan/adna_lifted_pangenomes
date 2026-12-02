#!/usr/bin/env python3
"""Repair a resumed download in which the proxy wrote its error text into the body ('<Error><Code>ConnectionClosed...').
Every occurrence is re-fetched (range request, 2 kb before to 8 kb after) and overwritten in place.
repair_download.py <file> <url>"""
import sys, mmap, subprocess
fn, url = sys.argv[1], sys.argv[2]
f = open(fn, "r+b"); m = mmap.mmap(f.fileno(), 0)
i = 0; n = 0
while True:
    j = m.find(b"<Error><Code>", i)
    if j < 0: break
    a, b = max(0, j - 2048), min(len(m), j + 8192)
    r = subprocess.run(["curl", "-sS", "-f", "--retry", "5", "-r", f"{a}-{b-1}", url], capture_output=True).stdout
    assert len(r) == b - a and b"<Error><Code>" not in r, (fn, j, len(r))
    nd = sum(1 for x, y in zip(r, m[a:b]) if x != y)
    m[a:b] = r; n += 1; i = j + 1
    print(fn.split("/")[-1][:14], "patched offset", j, "bytes changed", nd, flush=True)
m.flush(); print(fn.split("/")[-1][:14], "repaired", n)
