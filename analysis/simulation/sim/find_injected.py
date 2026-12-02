#!/usr/bin/env python3
"""Find proxy error text injected into a download (b'<Error><Code>'): prints offsets. find_injected.py <file>"""
import sys, mmap
f = open(sys.argv[1], "rb"); m = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
pos = []; i = 0
while True:
    j = m.find(b"<Error><Code>", i)
    if j < 0: break
    pos.append(j); i = j + 1
print(sys.argv[1].split("/")[-1][:24], len(pos), pos, m[pos[0]:pos[0]+230] if pos else "")
