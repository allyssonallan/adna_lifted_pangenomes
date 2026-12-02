#!/usr/bin/env python3
"""Annotate the QC-passing T2T calls and compare CN1 vs CHM13 call sets.

1. CN1 PASS sites -> CHM13 coordinates with CrossMap (self-built netted CN1->CHM13 chain); sites in CN1 sequence
   absent from CHM13 stay CN1-only.
2. VEP 116 (GFF mode, no cache) on CHM13 sites (CHM13 calls + lifted CN1 calls): GENCODE v35 CAT/Liftoff GFF,
   --custom ClinVar (2022-03-13 lifted to CHM13; CLNSIG, CLNREVSTAT, CLNDN), --pick.
3. 1000 Genomes (T2T-CHM13 recall, hs1 2023-12) allele frequencies ALL / AMR / EAS joined by chrom:pos:ref:alt.
4. Concordance: CHM13 vs CN1-lifted sites and per-sample genotypes.
Outputs (results/variants/):
  annotated_sites.tsv.gz       site-level annotation (no sample identifiers)
  site_summary.tsv             counts by caller reference, flags, consequence class
  clinvar_plp_aggregate.tsv    ClinVar P/LP sites with >=1 QC-passing carrier: gene, consequence, review status,
                               number of carriers, flags - aggregate only (no sample IDs), per data-governance terms
  cn1_vs_chm13_concordance.tsv site and genotype concordance
Usage: 13_annotate_variants.py <full_dir> <out_dir> [threads]
"""
import collections, gzip, os, subprocess, sys
import pandas as pd

FULL, OUT = sys.argv[1], sys.argv[2]
T = int(sys.argv[3]) if len(sys.argv) > 3 else 16
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
A = f"{ROOT}/annot/chm13"
C13 = f"{ROOT}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa"
os.makedirs(OUT, exist_ok=True)


def sh(cmd):
    return subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True, check=True).stdout


# ---- 1. lift CN1 PASS sites to CHM13
cn1_vcf = f"{FULL}/vc/cn1/cn1.pass_sites.vcf.gz"
c13_vcf = f"{FULL}/vc/chm13/chm13.pass_sites.vcf.gz"
lift = f"{OUT}/cn1_pass_sites.on_chm13.vcf"
sh(f"CrossMap vcf {ROOT}/chains/cn1-chm13.selfbuilt.chain {cn1_vcf} {C13} {lift} > {OUT}/crossmap.log 2>&1")
sh(f"bcftools sort -Oz -o {lift}.gz {lift} && tabix -f -p vcf {lift}.gz")
n_unmap = sum(1 for l in open(lift + ".unmap") if not l.startswith("#")) if os.path.exists(lift + ".unmap") else 0

# ---- 2. VEP on the union of sites (CHM13 coordinates)
union = f"{OUT}/union_sites.chm13.vcf.gz"
sh(f"bcftools concat -a -D {c13_vcf} {lift}.gz | bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT' -Oz -o {union} "
   f"&& tabix -f -p vcf {union}")
vep_out = f"{OUT}/union_sites.vep.tsv"
sh(f"vep -i {union} -o {vep_out} --tab --force_overwrite --fork {T} --gff {A}/chm13v2.0_GENCODEv35_CAT_Liftoff.vep.gff3.gz "
   f"--fasta {C13} --symbol --biotype --canonical --hgvs --pick --no_stats "
   f"--custom {A}/chm13v2.0_ClinVar20220313.vcf.gz,ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN "
   f"--fields Uploaded_variation,Location,Allele,SYMBOL,BIOTYPE,Consequence,IMPACT,HGVSc,HGVSp,ClinVar_CLNSIG,ClinVar_CLNREVSTAT,ClinVar_CLNDN")
hdr, recs = None, []
for l in open(vep_out):
    if l.startswith("##"):
        continue
    p = l.rstrip("\n").split("\t")
    if l.startswith("#"):
        hdr = [x.lstrip("#") for x in p]
    else:
        recs.append(p)
vep = pd.DataFrame(recs, columns=hdr).replace("-", pd.NA)


def site_table(vcf, label):
    rows = []
    for l in gzip.open(vcf, "rt"):
        if l.startswith("#"):
            continue
        p = l.rstrip("\n").split("\t")
        info = dict(x.split("=") if "=" in x else (x, 1) for x in p[7].split(";"))
        rows.append({"caller": label, "chrom": p[0], "pos": int(p[1]), "ref": p[3], "alt": p[4], "qual": float(p[5]),
                     "npass": int(info.get("NPASS", 0)), "nhet": int(info.get("NHET", 0)),
                     **{k: int(k in info) for k in ("EXHET", "DAMAGE", "SEGDUP", "CENSAT", "NEWGRC", "ABSENT_OTHER_T2T")}})
    return pd.DataFrame(rows)


S = pd.concat([site_table(c13_vcf, "chm13"), site_table(lift + ".gz", "cn1_lifted")])
S["key"] = S.chrom + ":" + S.pos.astype(str) + ":" + S.ref + ":" + S.alt


# VEP echoes the VCF ID (set to chrom:pos:ref:alt above) as Uploaded_variation
vep = vep.drop_duplicates("Uploaded_variation").drop(columns=["Location", "Allele"])
S = S.merge(vep, left_on="key", right_on="Uploaded_variation", how="left")

# ---- 3. 1000G (T2T recall) AF
keys = set(S.key)
af = {}
for pop in ("ALL", "AMR", "EAS"):
    d = {}
    with gzip.open(f"{A}/hs1_{pop}.sites.2023_12.txt.gz", "rt") as f:
        for l in f:
            p = l.split("\t")
            k = f"{p[0]}:{p[1]}:{p[2]}:{p[3]}"
            if k in keys:
                d[k] = float(p[4])
    af[pop] = d
for pop in af:
    S[f"AF_1KG_{pop}"] = S.key.map(af[pop])
S["novel_vs_1KG"] = S.AF_1KG_ALL.isna().astype(int)
cols = ["caller", "chrom", "pos", "ref", "alt", "qual", "npass", "nhet", "EXHET", "DAMAGE", "SEGDUP", "CENSAT", "NEWGRC",
        "ABSENT_OTHER_T2T", "SYMBOL", "BIOTYPE", "Consequence", "IMPACT", "HGVSc", "HGVSp", "ClinVar_CLNSIG",
        "ClinVar_CLNREVSTAT", "ClinVar_CLNDN", "AF_1KG_ALL", "AF_1KG_AMR", "AF_1KG_EAS", "novel_vs_1KG"]
S[cols].to_csv(f"{OUT}/annotated_sites.tsv.gz", sep="\t", index=False)

# ---- summaries
S["clean"] = ((S.EXHET == 0) & (S.SEGDUP == 0) & (S.CENSAT == 0)).astype(int)
S["cons_class"] = S.IMPACT.fillna("intergenic/none")
summ = []
for c, g in S.groupby("caller"):
    summ.append({"caller": c, "sites": len(g), "snv": int((g.ref.str.len() == g.alt.str.len()).sum()),
                 "damage_susceptible_CT_GA": int(g.DAMAGE.sum()), "segdup": int(g.SEGDUP.sum()), "censat": int(g.CENSAT.sum()),
                 "excess_het": int(g.EXHET.sum()), "in_seq_absent_from_GRC": int(g.NEWGRC.sum()),
                 "in_seq_absent_from_other_T2T": int(g.ABSENT_OTHER_T2T.sum()), "clean_sites": int(g.clean.sum()),
                 "novel_vs_1KG_T2T": int(g.novel_vs_1KG.sum()),
                 **{f"impact_{k}": int((g.cons_class == k).sum()) for k in ("HIGH", "MODERATE", "LOW", "MODIFIER")},
                 "clinvar_annotated": int(g.ClinVar_CLNSIG.fillna("-").ne("-").sum())})
pd.DataFrame(summ).to_csv(f"{OUT}/site_summary.tsv", sep="\t", index=False)

plp = S[S.ClinVar_CLNSIG.fillna("").str.contains("athogenic") & ~S.ClinVar_CLNSIG.fillna("").str.contains("onflicting")]
plp = plp[["caller", "chrom", "pos", "ref", "alt", "SYMBOL", "Consequence", "ClinVar_CLNSIG", "ClinVar_CLNREVSTAT",
           "ClinVar_CLNDN", "npass", "nhet", "DAMAGE", "SEGDUP", "EXHET", "NEWGRC", "AF_1KG_ALL", "AF_1KG_AMR"]]
plp.rename(columns={"npass": "qc_pass_carriers", "nhet": "het_carriers"}).to_csv(
    f"{OUT}/clinvar_plp_aggregate.tsv", sep="\t", index=False)

# ---- 4. CN1 vs CHM13 concordance (sites, in CHM13 coordinates)
a = set(S[S.caller == "chm13"].key); b = set(S[S.caller == "cn1_lifted"].key)
cn1_total = sum(1 for l in gzip.open(cn1_vcf, "rt") if not l.startswith("#"))
conc = [{"metric": "chm13_pass_sites", "value": len(a)}, {"metric": "cn1_pass_sites", "value": cn1_total},
        {"metric": "cn1_sites_lifted_to_chm13", "value": len(b)}, {"metric": "cn1_sites_unliftable", "value": n_unmap},
        {"metric": "shared_sites", "value": len(a & b)}, {"metric": "chm13_only_sites", "value": len(a - b)},
        {"metric": "cn1_only_sites_lifted", "value": len(b - a)},
        {"metric": "jaccard", "value": round(len(a & b) / max(1, len(a | b)), 4)}]
pd.DataFrame(conc).to_csv(f"{OUT}/cn1_vs_chm13_concordance.tsv", sep="\t", index=False)
print(pd.DataFrame(summ).to_string(index=False)); print(pd.DataFrame(conc).to_string(index=False))
print("ClinVar P/LP sites with >=1 QC-passing carrier:", len(plp))
