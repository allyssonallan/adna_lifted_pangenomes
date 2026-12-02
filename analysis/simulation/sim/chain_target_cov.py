#!/usr/bin/env python3
"""Target (query-side) intervals covered by ungapped chain blocks: chain_target_cov.py <chain> > bed"""
import sys
for l in open(sys.argv[1]):
    p = l.split()
    if not p: continue
    if p[0] == "chain":
        qn, qs, qstrand, q0, q1 = p[7], int(p[8]), p[9], int(p[10]), int(p[11]); q = q0; continue
    n = int(p[0])
    a, b = (q, q + n) if qstrand == "+" else (qs - (q + n), qs - q)
    print(f"{qn}\t{a}\t{b}")
    q += n + (int(p[2]) if len(p) == 3 else 0)
