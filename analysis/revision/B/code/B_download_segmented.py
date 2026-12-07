#!/usr/bin/env python3
"""Segmented, resumable, md5-verified download of every file in B_manifest.tsv (replaces B_download_reads.sh after
the 5 Dec restart: single HTTPS streams from ftp.sra.ebi.ac.uk ran at ~0.4 MB/s each, so each file is split into
byte-range segments fetched concurrently).

Per file <out> (downloads/reads/<library_id>/<name>):
  * <out>.parts/BOUNDS is written once (atomically): segment boundaries. If a partial <out> from the earlier
    single-stream download exists, it becomes segment 0 (bytes 0..size-1, a valid prefix written by curl -C -),
    and the rest of the file is split into segments of SEG bytes.
  * each segment is fetched to <out>.parts/pNNNN with HTTP range requests, resuming from its current size;
  * when all segments are complete they are concatenated to <out>.assembling, md5-checked against ENA fastq_md5,
    renamed to <out>, and 'VERIFIED <out> <md5>' is appended to logs/download_reads.log (the line B1_driver.sh
    waits for). On an md5 mismatch the parts are deleted and the file is fetched again (up to 3 times), then
    'FAILED <out>' is logged.
curl runs with -f (--fail) and only 206 answers are kept (see fetch_seg): an HTTP error (ENA returns intermittent '403 Forbidden' pages) writes nothing. The
earlier single-stream B_download_reads.sh lacked -f, so its partial files began with a 403 HTML page and were
resumed from there (found at the 5 Dec restart: md5 mismatch); such prefixes are discarded.
Usage: B_download_segmented.py [connections=16] [segment_MB=512]"""
import os, sys, time, hashlib, subprocess, threading, datetime
from concurrent.futures import ThreadPoolExecutor
B = "/home/test1/adna_clinical/revision_tracks/B"
LOG = f"{B}/logs/download_reads.log"
NCON = int(sys.argv[1]) if len(sys.argv) > 1 else 16
SEG = (int(sys.argv[2]) if len(sys.argv) > 2 else 512) << 20
lock = threading.Lock()
def log(msg):
    with lock:
        with open(LOG, "a") as f: f.write(f"{datetime.datetime.now().astimezone().isoformat(timespec='seconds')} {msg}\n")
def files():
    rows = [l.rstrip("\n").split("\t") for l in open(f"{B}/B_manifest.tsv")]
    h = rows[0]; out = []
    for r in rows[1:]:
        d = dict(zip(h, r))
        for u, b, m in zip(d["file_urls"].split(";"), d["bytes"].split(";"), d["md5"].split(";")):
            out.append((u, f"{B}/downloads/reads/{d['library_id']}/{u.rsplit('/', 1)[1]}", int(b), m))
    return out
def md5file(p):
    h = hashlib.md5()
    with open(p, "rb") as r:
        for b in iter(lambda: r.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
def verified(out):
    if not os.path.exists(LOG): return False
    return any(l.split()[1:3] and l.split()[1] == "VERIFIED" and l.split()[2] == out for l in open(LOG))
def bounds(out, tot):
    d = out + ".parts"; os.makedirs(d, exist_ok=True); bf = f"{d}/BOUNDS"
    if not os.path.exists(bf):
        segs = []; s = 0
        if os.path.exists(out) and 0 < os.path.getsize(out) < tot:
            cur = os.path.getsize(out); os.replace(out, f"{d}/p0000"); segs.append((0, cur - 1)); s = cur
        while s < tot:
            e = min(s + SEG, tot) - 1; segs.append((s, e)); s = e + 1
        with open(bf + ".tmp", "w") as f: f.write("".join(f"{a}\t{b}\n" for a, b in segs))
        os.replace(bf + ".tmp", bf)
    return [tuple(map(int, l.split())) for l in open(bf)]
def fetch_seg(url, path, s, e):
    """Each attempt downloads to <part>.attempt; its bytes are appended to <part> only if the server answered
    206 Partial Content (a byte range starting where the part ends). A 200 (range ignored: content from byte 0),
    403 or any other answer is discarded."""
    want = e - s + 1; att = path + ".attempt"
    for attempt in range(5000):
        cur = os.path.getsize(path) if os.path.exists(path) else 0
        if cur > want: os.remove(path); continue   # never keep an over-long segment
        if cur == want: return True
        r = subprocess.run(["timeout", "7200", "curl", "-f", "-sS", "-L", "--connect-timeout", "30", "--speed-time", "120",
                            "--speed-limit", "1024", "-r", f"{s + cur}-{e}", "-o", att, "-w", "%{http_code}", url],
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        code = r.stdout.strip()[-3:]
        if code == "206" and os.path.exists(att) and os.path.getsize(att) <= want - cur:
            with open(path, "ab") as w, open(att, "rb") as a:
                for b in iter(lambda: a.read(1 << 24), b""): w.write(b)
        elif code not in ("206", "000", ""):
            log(f"segment {path} answer {code} discarded")
        if os.path.exists(att): os.remove(att)
        time.sleep(5 if attempt < 20 else 30)
    return False
def spot_check(url, d, segs, k=65536):
    """Compare the first and last k bytes of every part with a fresh 206 range fetch; return parts that differ."""
    bad = []
    for i, (s, e) in enumerate(segs):
        p = f"{d}/p{i:04d}"
        for a, b in ((s, min(e, s + k - 1)), (max(s, e - k + 1), e)):
            r = subprocess.run(["curl", "-f", "-sS", "-L", "--connect-timeout", "30", "-m", "300", "-r", f"{a}-{b}",
                                "-w", "\n%{http_code}", url], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            body, code = r.stdout[:-4], r.stdout[-3:]
            if code != b"206" or len(body) != b - a + 1: continue
            with open(p, "rb") as f: f.seek(a - s); mine = f.read(b - a + 1)
            if mine != body: bad.append(i); break
    return bad
def assemble(out, segs, md5):
    d = out + ".parts"; tmp = out + ".assembling"; h = hashlib.md5()
    with open(tmp, "wb") as w:
        for i in range(len(segs)):
            with open(f"{d}/p{i:04d}", "rb") as r:
                while True:
                    b = r.read(1 << 24)
                    if not b: break
                    h.update(b); w.write(b)
    if h.hexdigest() != md5:
        os.remove(tmp); return h.hexdigest()
    os.replace(tmp, out)
    for f in os.listdir(d): os.remove(f"{d}/{f}")
    os.rmdir(d)
    return True
def main():
    todo = [f for f in files() if not verified(f[1])]
    log(f"START segmented download: {len(todo)} files to fetch, {NCON} connections, segments {SEG >> 20} MB")
    pool = ThreadPoolExecutor(NCON); asm = ThreadPoolExecutor(32)
    def run_file(url, out, tot, md5, tries=3):
        if os.path.exists(out) and os.path.getsize(out) == tot and not os.path.exists(out + ".parts"):
            if md5file(out) == md5: log(f"VERIFIED {out} {md5}"); return
        segs = bounds(out, tot); d = out + ".parts"
        futs = [pool.submit(fetch_seg, url, f"{d}/p{i:04d}", s, e) for i, (s, e) in enumerate(segs)]
        def finish():
            if not all(f.result() for f in futs): log(f"FAILED {out} segment fetch"); return
            r = assemble(out, segs, md5)
            if r is True: log(f"VERIFIED {out} {md5}")
            elif tries > 1:
                bad = spot_check(url, d, segs)
                if bad:
                    log(f"md5 mismatch {out} ({r} != {md5}): refetch parts {bad} (head/tail spot check differs)")
                    for i in bad: os.remove(f"{d}/p{i:04d}")
                else:
                    log(f"md5 mismatch {out} ({r} != {md5}): spot check found no bad part, refetch all")
                    for f in os.listdir(d): os.remove(f"{d}/{f}")
                nf = run_file(url, out, tot, md5, tries - 1)
                if nf is not None: nf.result()
            else: log(f"FAILED {out} md5 {r} != {md5}")
        return asm.submit(finish)
    jobs = [run_file(*f) for f in todo]
    while any(j is not None and not j.done() for j in jobs): time.sleep(30)
    time.sleep(5)
    log("DOWNLOADS_FINISHED")
if __name__ == "__main__":
    main()
