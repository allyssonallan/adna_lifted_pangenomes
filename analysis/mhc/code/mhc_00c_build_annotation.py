#!/usr/bin/env python3
"""Per-build MHC annotation used by every later step.
 hs37d5 / grch38 : pack genes.bed + cds_named.bed (GENCODE v35).
 chm13           : pack (GENCODE v35 CAT/Liftoff); a gene whose merged pack CDS is <80% of its GRCh38 merged CDS is replaced by
                   the Liftoff projection made here (flagged). 'HLA-DRB5' is renamed HLA-DRB3 (RefSeq mRNA evidence, mhc_00b).
 cn1             : pack lacks many MHC genes (HLA-B/-C/-G/-DPB1/-DOA, C4A, CYP21A2, TNXB, TAP2, MICB ...), so ALL CN1 models are
                   the Liftoff v1.6.3 projection of the GRCh38 GENCODE v35 models (exons = merged CDS). 'HLA-DRB5' -> HLA-DRB3.
Outputs (annot/): <build>.genes.tsv (one row per gene: body = main CDS cluster span, or gene span for non-coding),
                  <build>.cds.bed (merged CDS per gene), <build>.subregions.bed (class I / III / II tiling of the MHC interval),
                  annotation_summary.tsv
"""
import collections, re, sys
import pandas as pd
PACK, A = "pack", "annot"
CHR = {"hs37d5": "6", "grch38": "chr6", "chm13": "chr6", "cn1": "chr6"}
def mhc(b):
    f = open(f"{PACK}/{b}/strata/MHC.bed").read().split(); return int(f[1]), int(f[2])
def merge(iv):
    iv = sorted(iv); o = [list(iv[0])]
    for a, c in iv[1:]:
        if a <= o[-1][1]: o[-1][1] = max(o[-1][1], c)
        else: o.append([a, c])
    return [tuple(x) for x in o]
def main_cluster(iv, gap=30000):
    """largest (by bp) cluster of CDS segments when splitting at gaps > gap (drops read-through outliers, e.g. HLA-B)"""
    cl = [[iv[0]]]
    for x in iv[1:]:
        if x[0] - cl[-1][-1][1] > gap: cl.append([x])
        else: cl[-1].append(x)
    return max(cl, key=lambda c: sum(b - a for a, b in c))
def from_pack(b):
    s, e = mhc(b); s -= 1_000_000; e += 1_000_000
    genes, seen = {}, collections.Counter()
    for l in open(f"{PACK}/{b}/genes.bed"):
        f = l.rstrip("\n").split("\t")
        if f[0] == CHR[b] and int(f[2]) > s and int(f[1]) < e:
            nm, bt = (f[3].split("|") + [""])[:2]
            seen[nm] += 1
            if seen[nm] > 1: continue          # duplicated names (snoRNA/Y_RNA families): keep the first only
            genes[nm] = dict(gene=nm, biotype=bt, span=(int(f[1]), int(f[2])), cds=[], source="pack")
    for l in open(f"{PACK}/{b}/cds_named.bed"):
        f = l.rstrip("\n").split("\t")
        if f[0] == CHR[b] and int(f[2]) > s and int(f[1]) < e and f[3] in genes:
            genes[f[3]]["cds"].append((int(f[1]), int(f[2])))
    for g in genes.values():
        if g["cds"]: g["cds"] = merge(g["cds"])
    return genes
def from_liftoff(b):
    genes, par = {}, {}
    for l in open(f"{A}/lo_{b}/{b}.liftoff.gff3"):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t"); at = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        if f[2] == "gene":
            genes[at["ID"]] = dict(gene=at["ID"], name=at["Name"], biotype=at.get("biotype", ""), span=(int(f[3]) - 1, int(f[4])), cds=[],
                                   has_cds=at.get("has_cds") == "1", cov=float(at.get("coverage", "nan")),
                                   seqid=float(at.get("sequence_ID", "nan")), extra=at.get("extra_copy_number", "0"), source="liftoff_GRCh38_GENCODEv35")
        elif f[2] == "mRNA": par[at["ID"]] = at["Parent"]
        elif f[2] == "exon":
            g = genes[par[at["Parent"]]]
            if g["has_cds"]: g["cds"].append((int(f[3]) - 1, int(f[4])))
    for g in genes.values():
        if g["cds"]: g["cds"] = merge(g["cds"])
    return genes
ann = {b: from_pack(b) for b in ("hs37d5", "grch38", "chm13")}
lo = {b: from_liftoff(b) for b in ("chm13", "cn1")}
g38cds = {k: sum(b - a for a, b in v["cds"]) for k, v in ann["grch38"].items() if v["cds"]}
notes = []
# validation of the Liftoff procedure against the pack CHM13 (CAT) models
agree = tot = 0
for k, v in ann["chm13"].items():
    if v["cds"] and k in lo["chm13"] and lo["chm13"][k]["cds"]:
        a = set(); [a.update(range(x, y)) for x, y in v["cds"]]
        c = set(); [c.update(range(x, y)) for x, y in lo["chm13"][k]["cds"]]
        tot += 1; agree += len(a & c) / max(1, len(a | c)) >= 0.9
notes.append(("chm13", "liftoff_vs_pack_CDS_jaccard>=0.9", f"{agree}/{tot} genes"))
# chm13 patches
for k, n38 in g38cds.items():
    p = sum(b - a for a, b in ann["chm13"].get(k, {}).get("cds", []))
    l = sum(b - a for a, b in lo["chm13"].get(k, {}).get("cds", []))
    if p < 0.8 * n38 and l >= 0.8 * n38:
        g = lo["chm13"][k]
        ann["chm13"][k] = dict(gene=k, biotype=g["biotype"], span=g["span"], cds=g["cds"], source=g["source"])
        notes.append(("chm13", "pack_model_replaced_by_liftoff", f"{k}: pack CDS {p} bp vs GRCh38 {n38} bp; liftoff {l} bp"))
# cn1 = liftoff models
ann["cn1"] = {}
for k, g in lo["cn1"].items():
    if g["has_cds"] and sum(b - a for a, b in g["cds"]) < 0.5 * g38cds.get(g["name"], 0):
        notes.append(("cn1", "liftoff_partial_CDS", f"{k}: {sum(b - a for a, b in g['cds'])} of {g38cds.get(g['name'])} bp"))
    ann["cn1"][k] = dict(gene=k, biotype=g["biotype"], span=g["span"], cds=g["cds"], source=g["source"], cov=g["cov"], seqid=g["seqid"])
    if g["cov"] < 0.9 or g["seqid"] < 0.9:
        notes.append(("cn1", "liftoff_low_cov_or_identity", f"{k}: coverage {g['cov']}, sequence_ID {g['seqid']}"))
packcn1 = from_pack("cn1")
for k, v in packcn1.items():           # pack-only CN1 names (RefSeq nomenclature): keep as extra labels unless they overlap a liftoff gene
    if k not in ann["cn1"] and not re.match(r"^(LOC|TR[A-Z]-|Unknown|mrna-)", k):
        ov = [g["gene"] for g in ann["cn1"].values() if g["span"][0] < v["span"][1] and v["span"][0] < g["span"][1] and g["biotype"] == "protein_coding"]
        if k == "HLA-DRB3": continue
        if not ov:
            ann["cn1"][k] = dict(gene=k, biotype=v["biotype"] or "pack_only", span=v["span"], cds=v["cds"], source="pack")
# DRB relabelling (mhc_00b: NM_022555 HLA-DRB3 mRNA matches this locus at 98.6-98.7%, NM_002125 HLA-DRB5 at <=92.3%)
for b in ("chm13", "cn1"):
    g = ann[b].pop("HLA-DRB5"); g["gene"] = "HLA-DRB3"; g["source"] += ";renamed_from_HLA-DRB5(mRNA evidence)"; ann[b]["HLA-DRB3"] = g
    notes.append((b, "renamed", f"HLA-DRB5 -> HLA-DRB3 at {g['span']}"))
    if "HLA-DRB6" in ann[b]:
        g = ann[b].pop("HLA-DRB6"); g["gene"] = "HLA-DRB6(partial_liftover)"; ann[b][g["gene"]] = g
rows = []
for b, G in ann.items():
    s, e = mhc(b)
    out = []
    for g in G.values():
        if g["cds"]:
            mc = main_cluster(g["cds"]); body = (mc[0][0], mc[-1][1])
        else: body = g["span"]
        inmhc = body[1] > s and body[0] < e
        out.append(dict(build=b, chrom=CHR[b], gene=g["gene"], biotype=g["biotype"], model_source=g["source"], span_start=g["span"][0], span_end=g["span"][1],
                        body_start=body[0], body_end=body[1], cds_bp=sum(y - x for x, y in g["cds"]), n_cds_segments=len(g["cds"]), in_mhc=int(inmhc)))
    d = pd.DataFrame(out).sort_values(["body_start", "body_end"]); d.to_csv(f"{A}/{b}.genes.tsv", sep="\t", index=False)
    with open(f"{A}/{b}.cds.bed", "w") as fo:
        for g in sorted(G.values(), key=lambda g: g["span"]):
            for x, y in g["cds"]: fo.write(f"{CHR[b]}\t{x}\t{y}\t{g['gene']}\n")
    m1, n4 = G["MCCD1"]["span"][0], G["NOTCH4"]["span"][1]
    with open(f"{A}/{b}.subregions.bed", "w") as fo:
        fo.write(f"{CHR[b]}\t{s}\t{m1}\tclassI\n{CHR[b]}\t{m1}\t{n4}\tclassIII\n{CHR[b]}\t{n4}\t{e}\tclassII\n")
    dm = d[d.in_mhc == 1]
    rows.append(dict(build=b, mhc_start=s, mhc_end=e, mhc_bp=e - s, classI_bp=m1 - s, classIII_bp=n4 - m1, classII_bp=e - n4, genes_in_mhc=len(dm),
                     cds_genes_in_mhc=int((dm.cds_bp > 0).sum()), merged_cds_bp_in_mhc=int(dm.cds_bp.sum())))
pd.DataFrame(rows).to_csv(f"{A}/annotation_summary.tsv", sep="\t", index=False)
pd.DataFrame(notes, columns=["build", "note", "detail"]).to_csv(f"{A}/annotation_notes.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string()); print(pd.DataFrame(notes, columns=["build", "note", "detail"]).to_string())
req = "HLA-A HLA-B HLA-C HLA-E HLA-F HLA-G HLA-DRA HLA-DRB1 HLA-DRB3 HLA-DRB4 HLA-DRB5 HLA-DQA1 HLA-DQA2 HLA-DQB1 HLA-DQB2 HLA-DPA1 HLA-DPB1 HLA-DMA HLA-DMB HLA-DOA HLA-DOB MICA MICB TAP1 TAP2 C4A C4B CYP21A2 TNXB C2 CFB TNF LTA".split()
t = pd.DataFrame({b: {g: (ann[b][g]["cds"] and sum(y - x for x, y in ann[b][g]["cds"])) if g in ann[b] else "absent" for g in req} for b in ann})
print(t.to_string())
cs = {b: {k for k, v in G.items() if v["cds"] and (v["span"][1] > mhc(b)[0] and v["span"][0] < mhc(b)[1])} for b, G in ann.items()}
print("CDS genes in all 4:", len(set.intersection(*cs.values())), {b: sorted(cs[b] - set.intersection(*cs.values()))[:40] for b in cs})
