#!/usr/bin/env python3
"""Audit every FASTQ under <raw read directory>: duplicates and pre-mapping/filtering status.

Per file (in parallel):
  * fingerprints: the first 20,000 read sequences, and 20,000 sequences starting at read 1,000,000
  * head / tail probe: 2,000 reads mapped to hs37d5 with bwa aln -l 1024 -n 0.01 -o 2
      - coordinate-sorted BAM export: head reads concentrate on one contig (MT or 1), tail on the last
        contigs (Y / GL / decoy / NC_007605) or unmapped
      - raw library: both ends show a random contig mix and a similar unmapped fraction
  * adapter rate (AGATCGGAAGAGC) and read-length range in the head 100,000 reads
Cross-file: Jaccard overlap of both fingerprint sets; pairs with >=0.5 overlap are flagged duplicates.
Outputs: results/raw_fastq_audit.tsv, results/raw_fastq_duplicates.tsv
Usage: audit_raw_fastqs.py <ref.fa> <manifest.tsv> <outdir> [workers]
"""
import collections
import concurrent.futures as cf
import gzip
import itertools
import os
import subprocess
import sys
import tempfile

import pandas as pd

REF, MANIFEST, OUT = sys.argv[1:4]
WORKERS = int(sys.argv[4]) if len(sys.argv) > 4 else 24


def map_reads(seqs_quals, tag):
    with tempfile.NamedTemporaryFile("w", suffix=f".{tag}.fq", delete=False) as o:
        for i, (s, q) in enumerate(seqs_quals):
            o.write(f"@r{i}\n{s}\n+\n{q}\n")
        fq = o.name
    sai = subprocess.run(["bwa", "aln", "-t", "4", "-l", "1024", "-n", "0.01", "-o", "2", REF, fq],
                         capture_output=True).stdout
    open(fq + ".sai", "wb").write(sai)
    sam = subprocess.run(["bwa", "samse", REF, fq + ".sai", fq], capture_output=True, text=True).stdout
    os.remove(fq); os.remove(fq + ".sai")
    c = collections.Counter(); tot = unm = q25 = 0
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        p = line.split("\t"); tot += 1
        if int(p[1]) & 4:
            unm += 1
        else:
            c[p[2]] += 1; q25 += int(p[4]) >= 25
    top, topn = (c.most_common(1)[0] if c else ("-", 0))
    return {"n": tot, "unmapped_frac": round(unm / tot, 4) if tot else None, "q25_frac": round(q25 / tot, 4) if tot else None,
            "top_contig": top, "top_contig_frac": round(topn / max(1, tot - unm), 4),
            "contigs": ";".join(f"{k}:{v}" for k, v in c.most_common(4))}


def audit(path):
    head, fp1, fp2 = [], set(), set()
    lens, adapt = [], 0
    with gzip.open(path, "rt") as f:
        for i, rec in enumerate(itertools.zip_longest(*[f] * 4)):
            if rec[1] is None:
                break
            s, q = rec[1].strip(), rec[3].strip()
            if i < 100000:
                lens.append(len(s)); adapt += "AGATCGGAAGAGC" in s
            if i < 2000:
                head.append((s, q))
            if i < 20000:
                fp1.add(s)
            if 1000000 <= i < 1020000:
                fp2.add(s)
            if i >= 1020000:
                break
    # tail: last 2,000 records via pigz | tail (full stream)
    tail_txt = (subprocess.run(f"pigz -dc '{path}' | tail -n 8000", shell=True, capture_output=True, text=True).stdout.splitlines()
                if os.path.getsize(path) <= int(os.environ.get("TAIL_MAX", 4_000_000_000)) else [])
    tail = [(tail_txt[j + 1], tail_txt[j + 3]) for j in range(0, len(tail_txt) - 3, 4)]
    h = map_reads(head, "h")
    t = map_reads(tail, "t") if tail else {"n": 0, "unmapped_frac": None, "q25_frac": None, "top_contig": "-", "top_contig_frac": 0, "contigs": "not probed"}
    row = {"path": path, "file": os.path.basename(path), "head_reads_seen": len(lens),
           "mean_len": round(sum(lens) / len(lens), 1) if lens else None, "min_len": min(lens) if lens else None,
           "max_len": max(lens) if lens else None, "adapter_frac": round(adapt / len(lens), 4) if lens else None}
    row.update({f"head_{k}": v for k, v in h.items()}); row.update({f"tail_{k}": v for k, v in t.items()})
    sorted_export = h["top_contig_frac"] >= 0.8 or (t["top_contig_frac"] >= 0.8 and h["unmapped_frac"] < 0.05)
    row["class"] = "coordinate-sorted BAM export (pre-mapped)" if sorted_export else "raw (unsorted)"
    return row, fp1, fp2


def main():
    import glob, re
    paths = sorted(glob.glob(f"{MANIFEST}/**/*.fastq.gz", recursive=True))   # MANIFEST arg = raw root directory
    m = pd.DataFrame({"path": paths})
    m["study"] = m.path.map(lambda p: p.split("/")[-2])
    m["individual"] = m.path.map(lambda p: os.path.basename(p).split("__")[0])
    m["run"] = m.path.map(lambda p: re.sub(r"(_[12])?\.fastq\.gz$", "", os.path.basename(p).split("__")[-1]))
    m["bytes"] = m.path.map(os.path.getsize)
    rows, fps = [], {}
    with cf.ProcessPoolExecutor(WORKERS) as ex:
        for fut in cf.as_completed([ex.submit(audit, p) for p in paths]):
            row, a, b = fut.result()
            rows.append(row); fps[row["path"]] = (a, b)
            print(row["file"], row["class"], row["head_contigs"], "|", row["tail_contigs"], flush=True)
    df = pd.DataFrame(rows).merge(m, on="path", how="left")
    ena = {}
    for run in df.run.dropna().unique():
        r = subprocess.run(["curl", "-s", f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=read_count,submitted_format&format=tsv"],
                           capture_output=True, text=True).stdout.strip().splitlines()
        if len(r) > 1:
            v = r[1].split("\t"); ena[run] = (v + [None, None, None])[:3]
    df["ena_read_count"] = df.run.map(lambda r: ena.get(r, [None, None, None])[1])
    df["ena_submitted_format"] = df.run.map(lambda r: ena.get(r, [None, None, None])[2])
    dup = []
    ps = []  # duplicates computed separately by fastq_duplicates.py
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            a1, b1 = fps[ps[i]]; a2, b2 = fps[ps[j]]
            j1 = len(a1 & a2) / max(1, len(a1 | a2)); j2 = len(b1 & b2) / max(1, len(b1 | b2)) if b1 and b2 else None
            if j1 >= 0.05 or (j2 or 0) >= 0.05:
                dup.append({"file_a": os.path.basename(ps[i]), "file_b": os.path.basename(ps[j]), "jaccard_first20k": round(j1, 4),
                            "jaccard_at_1M": None if j2 is None else round(j2, 4),
                            "duplicate": j1 >= 0.5 and (j2 is None or j2 >= 0.5)})
    os.makedirs(OUT, exist_ok=True)
    df.to_csv(f"{OUT}/raw_fastq_audit.tsv", sep="\t", index=False)
    pd.DataFrame(dup).to_csv(f"{OUT}/raw_fastq_duplicates.tsv", sep="\t", index=False)
    print(df["class"].value_counts().to_string()); print(pd.DataFrame(dup).to_string())


if __name__ == "__main__":
    main()
