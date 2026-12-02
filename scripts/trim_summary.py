#!/usr/bin/env python3
"""Collect AdapterRemoval .settings reports (full/trim/) into one TSV."""
import glob, os, re, sys
import pandas as pd


def grab(text, key):
    m = re.search(re.escape(key) + r":\s*([0-9.]+)", text)
    return m.group(1) if m else None


rows = []
for f in sorted(glob.glob(os.path.join(sys.argv[1], "*.settings"))):
    t = open(f).read()
    rows.append({"file": os.path.basename(f),
                 "total_reads_or_pairs": grab(t, "Total number of reads") or grab(t, "Total number of read pairs"),
                 "retained": grab(t, "Number of retained reads"),
                 "with_adapters": grab(t, "Number of reads with adapters[1]") or grab(t, "Number of reads with adapters"),
                 "full_length_collapsed": grab(t, "Number of full-length collapsed pairs"),
                 "truncated_collapsed": grab(t, "Number of truncated collapsed pairs"),
                 "avg_len_retained": grab(t, "Average length of retained reads")})
d = pd.DataFrame(rows)
d.to_csv(sys.argv[2], sep="\t", index=False)
print(d.to_string(index=False))
