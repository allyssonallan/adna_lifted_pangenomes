#!/usr/bin/env python3
"""Chain-block liftover helper (position level, both directions, with multiplicity), used to explain CrossMap results.

A UCSC chain 'chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id' is expanded into its
ungapped blocks. Each block is written twice:
  <prefix>.by_source.bed : tName tStart tEnd qName qAnchor sign chainId score   (sorted by source = first assembly)
  <prefix>.by_target.bed : qName qFwdStart qFwdEnd tName tAnchor sign chainId score (sorted by target = second assembly)
qAnchor = forward-strand target coordinate (0-based) aligned to the first source base of the block; a source position p
maps to qAnchor + sign*(p - tStart). tAnchor = source coordinate aligned to qFwdStart; a target position q maps to
tAnchor + sign*(q - qFwdStart).
lift(sites, bed) intersects 0-based sites with the blocks (bedtools) and returns every hit, so positions with 0, 1 or
>1 images are distinguishable.
"""
import subprocess, sys, io, os
import pandas as pd


def build(chain, prefix):
    src, tgt = open(prefix + ".by_source.unsorted", "w"), open(prefix + ".by_target.unsorted", "w")
    for l in open(chain):
        p = l.split()
        if not p:
            continue
        if p[0] == "chain":
            score, tn, ts, tstr, t0 = p[1], p[2], int(p[3]), p[4], int(p[5])
            qn, qs, qstr, q0, cid = p[7], int(p[8]), p[9], int(p[10]), p[12]
            assert tstr == "+"
            sign = 1 if qstr == "+" else -1
            continue
        size = int(p[0])
        if sign == 1:
            qa = q0; qf0, qf1, ta = q0, q0 + size, t0
        else:
            qa = qs - 1 - q0; qf0, qf1 = qs - (q0 + size), qs - q0; ta = t0 + size - 1
        src.write(f"{tn}\t{t0}\t{t0 + size}\t{qn}\t{qa}\t{sign}\t{cid}\t{score}\n")
        tgt.write(f"{qn}\t{qf0}\t{qf1}\t{tn}\t{ta}\t{sign}\t{cid}\t{score}\n")
        if len(p) == 3:
            t0 += size + int(p[1]); q0 += size + int(p[2])
    src.close(); tgt.close()
    for s in ("by_source", "by_target"):
        subprocess.run(f"LC_ALL=C sort -k1,1 -k2,2n {prefix}.{s}.unsorted > {prefix}.{s}.bed && rm {prefix}.{s}.unsorted",
                       shell=True, check=True)


def lift(df, bed, chrom="chrom", pos="pos"):
    """df with 1-based positions -> DataFrame of hits: idx, o_chrom, o_pos (1-based), sign, chain_id, score."""
    tmp = f"{bed}.q{os.getpid()}.bed"
    q = pd.DataFrame({"c": df[chrom].astype(str).values, "s": df[pos].values - 1, "e": df[pos].values, "i": range(len(df))})
    q.sort_values(["c", "s"]).to_csv(tmp, sep="\t", header=False, index=False)
    out = subprocess.run(f"bedtools intersect -a {tmp} -b {bed} -wa -wb", shell=True, check=True, capture_output=True, text=True).stdout
    os.remove(tmp)
    if not out:
        return pd.DataFrame(columns=["idx", "o_chrom", "o_pos", "sign", "chain_id", "score"])
    h = pd.read_csv(io.StringIO(out), sep="\t", header=None, dtype={0: str, 7: str},
                    names=["c", "s", "e", "idx", "bc", "bs", "be", "o_chrom", "anchor", "sign", "chain_id", "score"])
    h["o_pos"] = h.anchor + h.sign * (h.s - h.bs) + 1
    return h[["idx", "o_chrom", "o_pos", "sign", "chain_id", "score"]]


if __name__ == "__main__":
    build(sys.argv[1], sys.argv[2])
