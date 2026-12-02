#!/usr/bin/env python3
"""Chain utilities for using CN1 (T2T Han Chinese, CRGD v1.0.1) as the levioSAM2 source genome.

Subcommands
  official   Adapt the CRGD chain CN1_combine.v1.0.over.GRCh38.p14.chain to the NCBI GRCh38 no-alt analysis set:
             RefSeq NC_ accessions -> chrN, drop chains to ALT/patch scaffolds (NT_/NW_), drop source contigs whose
             length differs between CN1 v1.0 (chain) and v1.0.1 (FASTA) - chr15 - and drop chrM (CN1 mito != rCRS).
  addmt      Append an identity chain rCRS -> rCRS (CN1 analysis set chrM is rCRS; target MT/chrM is rCRS).
  unliftable Write source-coordinate BED of CN1 regions not covered by any chain block, merged, >= min size
             (same rule as levioSAM2-experiments 'source-unliftable-s_5000').
  check      Verify chain source/target names and lengths against FASTA indexes.
"""
import argparse
import re
import sys


def fai(path):
    return {l.split()[0]: int(l.split()[1]) for l in open(path)}


def iter_chains(path):
    head, body = None, []
    for line in open(path):
        if line.startswith("chain"):
            if head:
                yield head, body
            head, body = line.split(), []
        elif line.strip():
            body.append(line)
    if head:
        yield head, body


def refseq_to_ucsc(n):
    m = re.fullmatch(r"NC_0000(\d\d)\.\d+", n)
    if m:
        k = int(m.group(1))
        return {23: "chrX", 24: "chrY"}.get(k, f"chr{k}")
    if n.startswith("NC_012920"):
        return "chrM"
    return None


def official(a):
    src_len, tgt_len = fai(a.source_fai), fai(a.target_fai)
    kept = dropped_alt = dropped_len = dropped_m = 0
    with open(a.out, "w") as o:
        for h, body in iter_chains(a.chain):
            if h[2] == "chrM":
                dropped_m += 1
                continue
            if src_len.get(h[2]) != int(h[3]):
                dropped_len += 1
                continue
            t = refseq_to_ucsc(h[7])
            if t is None or t == "chrM":
                dropped_alt += 1
                continue
            if tgt_len.get(t) != int(h[8]):
                sys.exit(f"target length mismatch {h[7]}->{t}: {h[8]} vs {tgt_len.get(t)}")
            h[7] = t
            o.write(" ".join(h) + "\n" + "".join(body) + "\n")
            kept += 1
    print(f"official: kept {kept}; dropped ALT/patch targets {dropped_alt}, "
          f"source-length-mismatch (v1.0 vs v1.0.1) {dropped_len}, chrM {dropped_m}")


def addmt(a):
    with open(a.chain, "a") as o:
        o.write(f"chain 1000000 chrM {a.length} + 0 {a.length} {a.target_name} {a.length} + 0 {a.length} 999999999\n"
                f"{a.length}\n\n")
    print(f"appended identity chain chrM -> {a.target_name} ({a.length} bp)")


def unliftable(a):
    L = fai(a.source_fai)
    blocks = {}
    for h, body in iter_chains(a.chain):
        c, pos = h[2], int(h[5])
        for line in body:
            p = line.split()
            size = int(p[0])
            blocks.setdefault(c, []).append((pos, pos + size))
            pos += size + (int(p[1]) if len(p) > 1 else 0)
    n = tot = 0
    with open(a.out, "w") as o:
        for c in L:
            iv = sorted(blocks.get(c, []))
            merged = []
            for s, e in iv:
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            prev = 0
            for s, e in merged + [[L[c], L[c]]]:
                if s - prev >= a.min_size:
                    o.write(f"{c}\t{prev}\t{s}\n")
                    n += 1
                    tot += s - prev
                prev = max(prev, e)
    print(f"unliftable: {n} regions, {tot/1e6:.1f} Mb (>= {a.min_size} bp) -> {a.out}")


def check(a):
    ok = True
    for spec in a.specs:
        chain, sfai, tfai = spec.split(":")
        S, T = fai(sfai), fai(tfai)
        bad, n = set(), 0
        for h, _ in iter_chains(chain):
            n += 1
            if S.get(h[2]) != int(h[3]):
                bad.add(("source", h[2], h[3], S.get(h[2])))
            if T.get(h[7]) != int(h[8]):
                bad.add(("target", h[7], h[8], T.get(h[7])))
        print(f"check {chain}: {n} chains, mismatches: {sorted(bad) if bad else 0}")
        ok &= not bad
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("official"); p.add_argument("--chain"); p.add_argument("--source-fai"); p.add_argument("--target-fai"); p.add_argument("--out")
    p = sp.add_parser("addmt"); p.add_argument("--chain"); p.add_argument("--target-name"); p.add_argument("--length", type=int, default=16569)
    p = sp.add_parser("unliftable"); p.add_argument("--chain"); p.add_argument("--source-fai"); p.add_argument("--out"); p.add_argument("--min-size", type=int, default=5000)
    p = sp.add_parser("check"); p.add_argument("specs", nargs="+", help="chain:source.fai:target.fai")
    a = ap.parse_args()
    {"official": official, "addmt": addmt, "unliftable": unliftable, "check": check}[a.cmd](a)
