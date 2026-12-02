#!/usr/bin/env python3
"""Lift random source positions through two chains with the same source/target and report concordance.
Usage: compare_chains.py <chainA> <chainB> <source.fai> [n=20000] [exclude contigs comma-separated]"""
import bisect
import random
import sys


def load(path):
    seg = {}
    for line in open(path):
        if line.startswith("chain"):
            h = line.split()
            c, s, tn, tl, st, t = h[2], int(h[5]), h[7], int(h[8]), h[9], int(h[10])
        elif line.strip():
            f = line.split()
            n = int(f[0])
            seg.setdefault(c, []).append((s, s + n, tn, t, st, tl))
            s += n
            t += n
            if len(f) > 1:
                s += int(f[1])
                t += int(f[2])
    for c in seg:
        seg[c].sort()
    return seg


def lift(S, c, x):
    L = S.get(c, [])
    i = bisect.bisect_right(L, (x, float("inf"))) - 1
    if i < 0:
        return None
    s, e, tn, t, st, tl = L[i]
    if not (s <= x < e):
        return None
    p = t + (x - s)
    return tn, (p if st == "+" else tl - 1 - p)


A, B = load(sys.argv[1]), load(sys.argv[2])
L = {l.split()[0]: int(l.split()[1]) for l in open(sys.argv[3])}
n = int(sys.argv[4]) if len(sys.argv) > 4 else 20000
excl = set(sys.argv[5].split(",")) if len(sys.argv) > 5 else set()
cs = [c for c in L if c not in excl]
random.seed(1)
both = agree = only_a = only_b = neither = 0
for _ in range(n):
    c = random.choices(cs, [L[k] for k in cs])[0]
    x = random.randrange(L[c])
    a, b = lift(A, c, x), lift(B, c, x)
    if a and b:
        both += 1
        agree += a[0] == b[0] and abs(a[1] - b[1]) <= 5
    elif a:
        only_a += 1
    elif b:
        only_b += 1
    else:
        neither += 1
print(f"points={n} both_lift={both} agree_within_5bp={agree} ({100*agree/max(both,1):.2f}% of both) "
      f"A_only={only_a} B_only={only_b} neither={neither}")
