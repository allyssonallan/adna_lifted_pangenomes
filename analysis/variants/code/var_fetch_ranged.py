#!/usr/bin/env python3
"""Ranged parallel download (EBI FTP-over-HTTPS is slow per connection). Usage: var_fetch_ranged.py URL OUT NCONN"""
import sys, os, subprocess, urllib.request
from concurrent.futures import ThreadPoolExecutor
url, out, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
size = int(urllib.request.urlopen(urllib.request.Request(url, method="HEAD")).headers["Content-Length"])
step = 16 * 2 ** 20
parts = [(i, s, min(size, s + step) - 1) for i, s in enumerate(range(0, size, step))]
def get(p):
    i, a, b = p; f = f"{out}.part{i:04d}"
    for _ in range(8):
        if os.path.exists(f) and os.path.getsize(f) == b - a + 1:
            return f
        subprocess.run(["curl", "-sS", "-L", "-r", f"{a}-{b}", "-o", f, url])
    raise RuntimeError(f"part {i} failed")
with ThreadPoolExecutor(n) as ex:
    fs = list(ex.map(get, parts))
with open(out, "wb") as o:
    for f in fs:
        o.write(open(f, "rb").read()); os.remove(f)
assert os.path.getsize(out) == size
print("done", out, size)
