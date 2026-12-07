"""Ungapped blocks of a chain as BED in SOURCE coordinates with the target mapping:
src_ctg src_start src_end tgt_ctg tgt_start_of_block_on_strand tgt_size strand  (tgt coordinate of src_start, strand coords)
Usage: E_chain_blocks.py <chain> > blocks.bed"""
import sys
for l in open(sys.argv[1]):
    p = l.split()
    if not p: continue
    if p[0] == "chain": sc, ss, qn, qsz, qst, qs = p[2], int(p[5]), p[7], int(p[8]), p[9], int(p[10]); continue
    L = int(p[0]); print(f"{sc}\t{ss}\t{ss+L}\t{qn}\t{qs}\t{qsz}\t{qst}"); ss += L; qs += L
    if len(p) == 3: ss += int(p[1]); qs += int(p[2])
