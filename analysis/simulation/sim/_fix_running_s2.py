#!/usr/bin/env python3
"""One-off (same reason as _fix_running_s1.py): the S2 smoke test was started from the pre-gargammel run_s2.sh, which was
edited while the job was inside 11_s2_variants.py. Rebuild the old text to find the byte offset bash will resume from,
then write filler + a band of blank lines + the remaining steps. Final script kept as sim/run_s2_garg.sh."""
new = open('sim/run_s2_garg.sh').read()
a = new.index('if [ "${ANC:-gargammel}"'); b = new.index("rm -r $T/raw")
blk = new[a:b]
lines = [l[2:] for l in blk.split("\n") if l.startswith("  cat $T/anc/jobs.txt | LEVELS") or l.startswith("  awk 'FNR==1&&NR>1")]
assert len(lines) == 2
old = new[:a] + "\n".join(lines) + "\n" + new[b:]
old = old.replace("O=$W/${S2OUT:-s2}/$LVL;", "O=$W/s2/$LVL;")
old = old.replace("# Env: ANC=gargammel (default, primary) | own (cross-check); S2OUT=output root (default s2).\n", "")
key = "python sim/11_s2_variants.py"
i = old.index(key); N = old.index("\n", i) + 1
tail = old[N:]
PAD = 400
filler = ("# filler (see _fix_running_s2.py)\n" * 400)[:N - PAD]
filler = filler[:-1] + "\n"
open('sim/run_s2.sh', 'w').write(filler + "\n" * (2 * PAD) + tail)
print("offset N =", N, "; tail:\n" + tail)
