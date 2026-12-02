#!/usr/bin/env python3
"""Rename UCSC hg19 contigs to 1000 Genomes b37/hs37d5 names in a chain file and a target-coordinate BED,
and check chain contig names/lengths against FASTA indexes.

hg19 -> b37:  chr1..chr22,chrX,chrY -> 1..22,X,Y ; chrN_gl000191_random / chrUn_gl000227 -> GL000191.1 / GL000227.1
chrM chains/intervals are DROPPED: hg19 chrM (NC_001807) is not the rCRS used by hs37d5 MT.
"""
import argparse
import re
import sys


def rename(n: str):
    if n == "chrM":
        return None
    m = re.fullmatch(r"chr([0-9]+|X|Y)", n)
    if m:
        return m.group(1)
    m = re.search(r"gl(\d+)", n)
    if m:
        return f"GL{m.group(1)}.1"
    raise ValueError(f"unmapped contig name {n}")


def convert_chain(fin, fout):
    keep, n_in, n_out = True, 0, 0
    with open(fin) as f, open(fout, "w") as o:
        for line in f:
            if line.startswith("chain"):
                n_in += 1
                p = line.split()
                new = rename(p[7])
                keep = new is not None
                if keep:
                    p[7] = new
                    n_out += 1
                    line = " ".join(p) + "\n"
            if keep:
                o.write(line)
    print(f"{fin}: {n_in} chains in, {n_out} written (chrM dropped)")


def convert_bed(fin, fout):
    n = 0
    with open(fin) as f, open(fout, "w") as o:
        for line in f:
            p = line.rstrip("\n").split("\t")
            new = rename(p[0])
            if new is None:
                continue
            p[0] = new
            o.write("\t".join(p) + "\n")
            n += 1
    print(f"{fin}: {n} intervals written")


def check(specs):
    ok = True
    for s in specs:
        parts = s.split(":")
        chain, fai = parts[0], parts[1]
        side = parts[2] if len(parts) > 2 else "target"
        name_i, len_i = (7, 8) if side == "target" else (2, 3)
        L = {l.split()[0]: int(l.split()[1]) for l in open(fai)}
        bad, n = set(), 0
        for line in open(chain):
            if line.startswith("chain"):
                p = line.split()
                n += 1
                if L.get(p[name_i]) != int(p[len_i]):
                    bad.add((p[name_i], int(p[len_i]), L.get(p[name_i])))
        print(f"check {chain} [{side}] vs {fai}: {n} chains, mismatches: {sorted(bad) if bad else 0}")
        ok &= not bad
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain-in")
    ap.add_argument("--chain-out")
    ap.add_argument("--bed-in")
    ap.add_argument("--bed-out")
    ap.add_argument("--check", nargs="+", help="chain:fai[:source|target]")
    a = ap.parse_args()
    if a.check:
        check(a.check)
    if a.chain_in:
        convert_chain(a.chain_in, a.chain_out)
    if a.bed_in:
        convert_bed(a.bed_in, a.bed_out)
