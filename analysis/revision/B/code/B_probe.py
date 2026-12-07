#!/usr/bin/env python3
"""Pre-download verification probe of one ENA/SRA FASTQ (read 1 file).
Fetches the first BYTES of the gzip file by HTTP range, decodes up to N reads and reports: header of read 1,
read-length distribution, adapter rate (AGATCGGAAGAGC, Illumina TruSeq / aDNA library adapter start), then trims
the reads with AdapterRemoval (pipeline settings) and maps them to hs37d5 with bwa aln -l 1024 -n 0.01 -o 2:
fraction mapped, fraction MAPQ>=25 and the most frequent contig (a coordinate-sorted BAM export puts the head reads
on one contig). Usage: B_probe.py <label> <url> <outdir>"""
import sys, os, subprocess, zlib, collections, statistics, json
label, url, out = sys.argv[1:4]
E = "/home/test1/.claude-science/conda/envs/leviosam/bin"
REF = "/home/test1/adna_clinical/leviosam2_experiments/refs/hs37d5/hs37d5.fa"
BYTES = int(os.environ.get("PROBE_BYTES", 6_000_000)); N = int(os.environ.get("PROBE_N", 20000))
os.makedirs(out, exist_ok=True)
raw = subprocess.run(["curl", "-sS", "-L", "-m", "300", "-r", f"0-{BYTES-1}", url], capture_output=True).stdout
d = zlib.decompressobj(16 + zlib.MAX_WBITS); txt = b""
buf = raw
while buf:
    txt += d.decompress(buf)
    buf = d.unused_data
    if buf: d = zlib.decompressobj(16 + zlib.MAX_WBITS)
lines = txt.decode(errors="replace").split("\n")
recs = []
for i in range(0, len(lines) - 4, 4):
    if not lines[i].startswith("@"): break
    recs.append((lines[i], lines[i+1], lines[i+3]))
    if len(recs) >= N: break
L = [len(r[1]) for r in recs]
mode, modec = collections.Counter(L).most_common(1)[0]
ad = sum("AGATCGGAAGAGC" in r[1] for r in recs)
fq = os.path.join(out, f"{label}.head.fq")
with open(fq, "w") as o:
    for h, s, q in recs: o.write(f"{h}\n{s}\n+\n{q}\n")
b = os.path.join(out, label)
subprocess.run(f"{E}/AdapterRemoval --file1 {fq} --basename {b} --trimns --trimqualities --minquality 20 --minlength 30 --threads 4", shell=True, capture_output=True)
tr = b + ".truncated"
ntr = sum(1 for _ in open(tr)) // 4
sai = subprocess.run(f"{E}/bwa aln -t 8 -l 1024 -n 0.01 -o 2 {REF} {tr}", shell=True, capture_output=True).stdout
open(tr + ".sai", "wb").write(sai)
sam = subprocess.run(f"{E}/bwa samse {REF} {tr}.sai {tr}", shell=True, capture_output=True, text=True).stdout
c = collections.Counter(); tot = unm = q25 = 0
for line in sam.splitlines():
    if line.startswith("@"): continue
    p = line.split("\t"); tot += 1
    if int(p[1]) & 4: unm += 1
    else:
        c[p[2]] += 1; q25 += int(p[4]) >= 25
top = c.most_common(3)
res = dict(label=label, url=url, n_reads=len(recs), header=recs[0][0][:80] if recs else "", len_min=min(L), len_median=statistics.median(L),
           len_max=max(L), len_mode=mode, frac_at_mode=round(modec/len(L), 3), adapter_frac=round(ad/len(recs), 4),
           trimmed_kept=round(ntr/len(recs), 3), mapped_frac=round((tot-unm)/max(tot,1), 4), q25_frac_of_trimmed=round(q25/max(tot,1), 4),
           q25_frac_of_raw=round(q25/len(recs), 4), top_contigs=";".join(f"{k}:{v}" for k, v in top), n_contigs=len(c))
print(json.dumps(res))
for ext in (".truncated", ".truncated.sai", ".discarded", ".settings"):
    try: os.remove(b + ext)
    except FileNotFoundError: pass
