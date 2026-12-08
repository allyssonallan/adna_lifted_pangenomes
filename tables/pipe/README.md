# tables/pipe/ — result tables of the pipeline survey

Methods and column dictionaries: `analysis/pipeline_survey/README.md`. All files are tab-separated; one observation per row.
Only the tables read by `derive/01_derive_tables_and_numbers.py` are kept in the repository; the complete set is in the
data deposit (`docs/ZENODO.md`). Per-library rows hold technical metrics only (`docs/DATA_GOVERNANCE.md`).

| File | Content | Columns |
|---|---|---|
| `pipe_survey.tsv` | One row per aDNA pipeline, laboratory convention or reference source: references shipped/defaulted/documented, CHM13 status with evidence, lift-over and graph options, default mapper and parameters, CHM13-breaking assumptions, source URLs, version, commit SHA and date checked (16 rows x 18 columns). | pipeline_or_convention, category, version_or_release, commit_sha, source_last_commit_date, date_checked, human_references_shipped_defaulted_or_documented, chm13_status, … (18 columns) |
| `pipe_t2t_adna_literature.tsv` | Publications that used T2T assemblies or pangenome graphs with ancient/archaic DNA: relevance class, data, reference or graph, mapper and parameters, what was done, gain reported, evidence source, CrossRef verification and retraction flag (16 rows). | ref_key, relevance_class, publication_status, year, authors_crossref, journal, title, doi, … (17 columns) |
