"""CN1 nuclear tiles of 2,000 bp every 1,000 bp (name <contig>:<start0>); tiles with >10% N skipped.
Usage: E_make_tiles.py <cn1_nuclear.fa> > tiles.fa"""
import sys
def fa(p):
    n=None; s=[]
    for l in open(p):
        if l[0]==">":
            if n: yield n,"".join(s)
            n=l[1:].split()[0]; s=[]
        else: s.append(l.strip())
    if n: yield n,"".join(s)
W,S=2000,1000
for n,s in fa(sys.argv[1]):
    s=s.upper()
    for a in range(0,max(1,len(s)-W+1),S):
        t=s[a:a+W]
        if t.count("N")>0.1*len(t): continue
        sys.stdout.write(f">{n}:{a}\n{t}\n")
