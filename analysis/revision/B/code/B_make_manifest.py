#!/usr/bin/env python3
"""Write B_manifest.tsv (before any read download) from the ENA filereports in meta/ and the probe results."""
import csv, json, glob, sys
B = "/home/test1/adna_clinical/revision_tracks/B"
ena = {}
for f in glob.glob(f"{B}/meta/ena_*.tsv"):
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r.get("run_accession"): ena[r["run_accession"]] = r
probe = {}
for f in (f"{B}/meta/B_probe_results.jsonl", f"{B}/meta/B_probe_results_retry3.jsonl"):
    for l in open(f):
        if l.strip(): p = json.loads(l); probe[p["label"]] = p
# library_id, run, probe label, group, population/site, period, library type / UDG, publication, file filter
SEL = [l.rstrip("\n").split("\t") for l in open(f"{B}/meta/B_selection.tsv") if l.strip() and not l.startswith("#")]
cols = ["library_id", "group", "accession_run", "study", "sample_alias", "population_site", "period", "library_type_udg",
        "publication", "layout", "instrument", "read_count_run", "submitted_format", "submitted_files", "file_urls",
        "bytes", "md5", "verification_evidence", "subsample_rule"]
with open(f"{B}/B_manifest.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for lib, run, plab, grp, pop, per, lt, pub, keep in SEL:
        r = ena[run]
        urls = r["fastq_ftp"].split(";"); by = r["fastq_bytes"].split(";"); md = r["fastq_md5"].split(";")
        idx = [i for i, u in enumerate(urls) if (keep == "all") or any(u.endswith(k) for k in keep.split(","))]
        p = probe[plab]
        ev = (f"ENA submitted_format={r['submitted_format'] or 'n/a (SRA; original files listed as semantic_name=fastq in SRA XML)'}; "
              f"probe of first {p['n_reads']} reads of {p['url'].rsplit('/',1)[1]}: header '{p['header'][:60]}'; length min/median/max "
              f"{p['len_min']}/{p['len_median']}/{p['len_max']} (fraction at mode {p['frac_at_mode']}); adapter AGATCGGAAGAGC in "
              f"{p['adapter_frac']:.1%} of reads; after AdapterRemoval+bwa aln to hs37d5: {p['mapped_frac']:.1%} mapped, "
              f"{p['q25_frac_of_raw']:.1%} MAPQ>=25, contigs spread ({p['n_contigs']} contigs; top {p['top_contigs']}) -> not a "
              f"coordinate-sorted export")
        o.write("\t".join([lib, grp, run, r["study_accession"], r["sample_alias"], pop, per, lt, pub, r["library_layout"],
                           r["instrument_model"], r["read_count"], r["submitted_format"] or "SRA",
                           r["submitted_ftp"].replace("ftp.sra.ebi.ac.uk/vol1/", "") or "see SRA XML",
                           ";".join("https://" + urls[i] for i in idx), ";".join(by[i] for i in idx), ";".join(md[i] for i in idx),
                           ev, "AdapterRemoval (pipeline settings; PE collapsed, collapsed+collapsed.truncated kept) then seqtk sample -s11 to 20,000,000 reads if more"]) + "\n")
print(open(f"{B}/B_manifest.tsv").read().count("\n") - 1, "rows")
