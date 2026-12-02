#!/usr/bin/env python3
"""MHC follow-up, step 12: run the unchanged step-1 extraction / filter / metric code (mhc_01_extract_metrics.one) on the no-defer
re-lifted arms built by mhc_11. Filters are therefore identical to every other arm: primary, MAPQ>=25,
`samtools view -u -F 0x904 -q 25 | samtools markdup -s -r`, mismatches recomputed from the target FASTA.
New arms (coordinates = <tgt>): chm13_to_<tgt>_nodefer_hd5, _nodefer_hd15, _nodefer_hd5_strict, _nodefer_hd15_strict, _ctrl_defer_hd5.
Usage: mhc_12_nodefer_metrics.py <stage1_dir> <workers>"""
import importlib.util, os, sys
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location("m01", os.path.join(os.path.dirname(os.path.abspath(__file__)), "mhc_01_extract_metrics.py"))
m = importlib.util.module_from_spec(spec); sys.modules["m01"] = m; spec.loader.exec_module(m)
def run(task): return m.one(task)
CFG = ["nodefer_hd5", "nodefer_hd15", "nodefer_hd5_strict", "nodefer_hd15_strict", "ctrl_defer_hd5"]
NEW = {f"chm13_to_{t}_{c}": t for t in ("hs37d5", "grch38") for c in CFG}
m.ARM_BUILD.update(NEW)
_old = m.bam_path
m.bam_path = lambda lib, arm: f"nodefer/final/{lib}.{arm}.bam" if arm in NEW else _old(lib, arm)
if __name__ == "__main__":
    out, nw = sys.argv[1], int(sys.argv[2])
    libs = [l.strip() for l in open("nodefer/libs.txt")]
    tasks = sorted([(l, a, out) for l in libs for a in NEW], key=lambda t: -os.path.getsize(m.bam_path(t[0], t[1])))
    with Pool(nw) as p:
        for msg in p.imap_unordered(run, tasks, chunksize=1): print(msg, flush=True)
