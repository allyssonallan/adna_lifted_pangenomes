# analysis/pipeline_survey/ — do ancient-DNA pipelines support T2T references?

**Question.** Do nf-core/eager and other ancient-DNA pipelines ship, test or document T2T-CHM13, and do they have a
lift-over or graph-reference stage?

| File | Content |
|---|---|
| `pipe_survey.tsv` | one row per pipeline or convention, with the source read for every cell |
| `pipe_t2t_adna_literature.tsv` | publications that map ancient or archaic reads to T2T references |
| `pipe_references.tsv`, `pipe_references.bib` | references verified against CrossRef |
| `pipe_leviosam2_structure_map.md` | section-by-section map of the levioSAM2 paper to this study |
| `pipe_natgenet_requirements.md` | journal format requirements used for the manuscript |
| `pipe_RESULTS.md` | findings |

No code was run for this track: repositories, configuration files and release notes were read on 1-2 December 2026.
No pipeline was executed on CHM13. The survey is a dated snapshot and cannot be regenerated.

---

## Pipelines track: methods

Track: Pipelines (web and literature work; no alignment or variant computation). Work period 2026-12-01 to 2026-12-02 (UTC). All outputs were written in the track workspace; nothing was written to `$LEVIOSAM2_ADNA_ROOT`.

### Deliverables

| File | Content |
|---|---|
| `pipe_survey.tsv` | One row per pipeline, convention or reference source (16 rows, 18 columns) |
| `pipe_t2t_adna_literature.tsv` | Publications that used T2T assemblies or pangenome graphs with ancient or archaic DNA (16 rows) |
| `pipe_references.tsv` | Verified reference list for the manuscript (113 rows) |
| `pipe_references.bib` | BibTeX for the same 113 entries |
| `pipe_leviosam2_structure_map.md` | levioSAM2 paper structure mapped to an aDNA version |
| `pipe_natgenet_requirements.md` | Nature Genetics requirements from nature.com |
| `pipe_RESULTS.md` | Findings |

### Column definitions

`pipe_survey.tsv`: `pipeline_or_convention`; `category`; `version_or_release` (release or branch state read); `commit_sha` (full SHA of the commit read); `source_last_commit_date`; `date_checked` (host local date); `human_references_shipped_defaulted_or_documented`; `chm13_status` (controlled wording: ships / iGenomes key / custom FASTA only / not documented); `chm13_evidence` (file and line or search that supports the status); `supports_any_fasta`; `ships_and_tests_chm13`; `liftover_stage`; `pangenome_graph_option`; `default_mapper`; `default_mapper_parameters`; `reference_specific_assumptions_that_break_on_chm13`; `source_urls` (semicolon-separated); `notes`. "not documented" means the sources read say nothing; it is not a statement that the feature is absent.

`pipe_t2t_adna_literature.tsv`: `ref_key`; `relevance_class` (A = ancient/archaic reads mapped to a T2T linear reference; B = aDNA reads aligned or genotyped against a pangenome/variation graph; B-mt = mitochondrial graph only; C = related use without read mapping to T2T or a graph); `publication_status`; `year`, `authors_crossref`, `journal`, `title`, `doi` (CrossRef record); `ancient_or_archaic_data`; `reference_or_graph_used`; `mapper_and_parameters`; `what_was_done`; `gain_reported` (as stated by the authors); `evidence_source` (full text or abstract only); `crossref_verified`; `retracted`; `notes`.

`pipe_references.tsv`: `ref_key`; `category`; `manuscript_use`; `first_author`; `authors_crossref_short`; `year` (CrossRef issued year; online-first year where it precedes the issue); `journal`; `title`; `doi`; `doi_url`; `pmid`; `pmcid`; `openalex_id`; `crossref_resolves`; `crossref_registry`; `pubmed_record` (PMID present in Europe PMC's MEDLINE-sourced record); `openalex_record`; `title_match_crossref_openalex` (first 40 normalised characters equal); `retracted_crossref`; `retracted_openalex`; `retraction_notice_doi`; `publication_type`; `cite_status`.

### Part 1: pipeline survey

Sources. Only primary sources were used: the pipelines' own repositories (configuration files, schemas, templates, documentation source, changelogs), the public AWS iGenomes bucket, the Harvard Dataverse record of the AADR, and the pipeline papers. The rendered documentation sites nf-co.re, paleomix.readthedocs.io, poseidon-adna.org and reich.hms.harvard.edu were not reachable from the sandbox (allowlist); the repository files from which those sites are built were read instead.

Commands. Repositories were shallow-cloned and searched with grep; single files were fetched from raw.githubusercontent.com; release tags and commit dates came from the GitHub REST API.

```
git clone -q --depth 1 [--branch <b>] https://github.com/<owner>/<repo>      # git 2.56.1
grep -rnI -i -E "chm13|t2t|hs1[^0-9]" --exclude=*.svg --exclude=*.html --exclude-dir=.git .
grep -rnI -i -E "leviosam|crossmap|liftover|lift-over|pangenome|giraffe|graph genome" ...
grep -rnI -i -E "hs37d5|hs37|hg19|GRCh37|GRCh38|hg38" ...
curl -s https://raw.githubusercontent.com/<owner>/<repo>/<branch>/<path>      # curl 8.5.0
curl -s "https://api.github.com/repos/<owner>/<repo>/releases?per_page=1"
curl -s "https://ngi-igenomes.s3.amazonaws.com/?list-type=2&prefix=igenomes/Homo_sapiens/UCSC/CHM13/"
curl -s -r <byte0>-<byte1> https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/CHM13/Sequence/WholeGenomeFasta/genome.fa
curl -s "https://dataverse.harvard.edu/api/datasets/:persistentId/versions/:latest-published?persistentId=doi:10.7910/DVN/FFIDCW"
```

Commits read (repository, SHA, commit date):

```
eager_master 2a0aa48be63063c63c8683f6f004c9fcfe9ec2f4 2026-07-27T16:25:47+02:00
eager_dev adb04d14806a4494943f72c72be7c55af867f06e 2026-11-28T14:01:49+01:00
paleomix b0ea8ff4a4449a7acf029497d6a99b6437603d1d 2026-10-19T10:18:42+02:00
eager1_gui 0ea6c476765b8dd52f9fe541ea6867b3f03b1a00 2020-07-18T15:51:38+02:00
eager1_lib 90d3f58a886ec0332be457b082529a491b1a3b0f 2019-07-18T08:09:27+02:00
mapache ba188dd228cb638ab555d9da7b38ccede869ee72 2026-09-02T16:42:01+02:00
nfcore_configs 8deafa6379a82e05979e445f40c43197d9155085 2026-11-30T10:49:24+01:00
reich_adna_workflow 07c6da8e64234decb7373fe7109e09395a45cb58 2020-10-29T10:45:32-04:00
poseidon_schema 733a4a21e6d2e00c27fe37d9aeb2d6570f883f09 2026-03-23T06:06:39+01:00
poseidon_site d8eb63340edc008c189de7fc1226e0f50e22a9f9 2026-11-25T20:10:55Z
minotaur_recipes 0efacefd2f7e6b6fbb81f394f88d2ce012be04b0 2026-11-10T11:25:14+01:00
quicksand 85a568e1f73023e21896d35a6c1ab26e82d40e93 2026-11-27T12:50:35+01:00
autorun_eager 5509a68c778586b6459cdb33e08253f4944c70d2 2026-06-08T15:27:53Z
ameta d8cc33bdfa1e380167b0efdb62c9a00c99b55e3f 2026-06-12T12:23:48+02:00
sexdet eb3ef4f5f9bea3d24432f35bb2adb1bd61b7766c 2023-05-02T12:26:25+02:00
GenErode (files via raw, main) f0d507ea53718ae2a851c3ac9ed3a9522963f9d1 2026-12-01; release 0.7.1
DNAharvester (files via raw, main) af916d60e13c09646a039e42758cc512c49b9d68 2026-11-26
sedimix (files via raw, main) 32b0cee0d89094d6f71b936a32bd0543f4a8abd9 2026-07-14
poseidon-eager (files via raw, main) 71ab90f1be6aff87e8a309671bac65db9f245d90 2025-09-04
nf-core/coproid (files via raw, master) ca53143aeda96598be5449598f00a2956564aa44 2026-10-07
milkschen/leviosam2 (workflow/leviosam2.sh, main) ce406a122b04f2d3cfca16f9cf8b25797c1637b8 2026-11-02; release v0.5.0
ewels/AWS-iGenomes (README, master) 1066c8c059073f8d3080303a2142bc7030ce5992 2026-05-29
```

iGenomes CHM13 characterisation. The `.fai` (787 bytes) was downloaded; byte offsets from it were used for HTTP range requests of 200 bp at chrY:1,000,001, 2,400,001, 2,500,001 and 62,300,001 and of the whole chrM (16,569 bp). The N fraction and the chrM md5 (upper-cased sequence) were compared with the project's `chm13v2.0_maskedY_rCRS.fa` (`samtools faidx`, environment `leviosam`) and, for chrM, with the unmasked `chm13v2.0.fa.gz` (`zcat | awk | md5sum`, one thread). The full FASTA was not downloaded.

Additional aDNA workflows were looked for with four GitHub repository searches (`ancient DNA snakemake pipeline`, `ancient DNA nextflow pipeline`, `aDNA mapping pipeline`, `paleogenomics pipeline`; top 12 by stars each). Maintained workflows with a mapping stage were added (DNAharvester, sedimix, quicksand, aMeta, nf-core/coproid); small personal or unmaintained repositories (last push 2018-2020) were not surveyed.

### Part 2: literature

Search (Europe PMC REST API, 2026-12-01; hit counts in parentheses). Title/abstract and Methods-section queries combined ancient-DNA terms (ancient DNA, ancient genome(s), paleogenom*, Neanderthal/Neandertal, Denisovan, archaic) with: T2T-CHM13/CHM13v2 in Methods (12); T2T/telomere-to-telomere/CHM13 in title or abstract (14); pangenome / variation graph / graph genome / vg giraffe (24); reference bias or mapping bias in the title (14); full-text CHM13 plus ancient terms (20); Methods CHM13/T2T plus archaic names plus re-mapping verbs (11); reference genome plus T2T/GRCh38/liftover in title or abstract (0); liftover/levioSAM/CrossMap plus ancient terms in title or abstract (0); T2T plus Y chromosome plus ancient terms (9); full-text CHM13 plus an aDNA tool name (mapDamage, nf-core/eager, PALEOMIX, leeHom, DamageProfiler, pileupCaller, PMDtools, bwa aln) (8); graph terms plus an aDNA tool name plus "ancient" (7); full-text levioSAM/levioSAM2 plus ancient terms (2). The queries returned 68 distinct titles. Two web searches were run for orientation.

Forward citation step (OpenAlex, with the stored API key): works citing Nurk 2022, Aganezov 2022, Rhie 2023, Liao 2023, Yang 2023, Mun 2021 (levioSAM) and Chen 2024 (levioSAM2), filtered to ancient-DNA terms in title or abstract (31, 6, 8, 22, 4, 0 and 0 matches); 30 records not already screened were read by title and four were opened.

Evidence extraction. For 29 candidate DOIs the Europe PMC core record was retrieved and, where open, the full-text XML (21 of 29). Sentences that contain both a reference/graph term and an ancient-DNA term were written to a working file and read; `what_was_done` and `gain_reported` in the table restate those sentences. Entries marked "abstract only" were not read in full.

Verification of every reference. Each DOI was resolved with the `verify_dois` helper of the literature-review skill (CrossRef REST API, with doi.org fallback), which returns title, authors, year, journal and retraction marks. Titles were read against the intended paper for all entries. Each DOI was then looked up in Europe PMC (PMID/PMCID and publication type) and in OpenAlex (title, year, `is_retracted`). CrossRef and OpenAlex titles were compared programmatically (no mismatch in 100 of 100). DOIs recalled from memory that were wrong or absent were replaced after a CrossRef bibliographic lookup (`crossref_lookup`; among the kept entries: Tsosie 2021). A CPT1A reference set (11 entries) was removed in December 2026 together with all health-related analyses. BibTeX was obtained by CrossRef content negotiation (`/works/<doi>/transform/application/x-bibtex`) and keys were renamed; the arXiv, blog and Dataverse entries were written by hand from the verified records.

Retractions. CrossRef and OpenAlex both flag 10.3390/genes14030727 (Toncheva 2023; retraction notice 10.3390/genes16091026, whose CrossRef title begins "RETRACTED: Toncheva et al.") and 10.1002/ajpa.24714 (Cortez 2023; the mark is in the record's own title, "Retracted: ..."). Both stay in the table only as an exclusion list. No other reference carried a retraction mark in either index.

levioSAM2 structure. `fetch_article_fulltext` for 10.1038/s41592-023-02069-6 returned the bioRxiv preprint PDF; the published structure was therefore parsed from the article HTML on nature.com (h2/h3 headings, figure captions and legends, Extended Data titles, the supplementary inventory line, and the Results text).

Nature Genetics requirements. Eight pages on www.nature.com were fetched with curl (cookie redirect through idp.nature.com) on 2026-12-02 and converted to text; the limits were read from the text.

Software: Python 3 with requests 2.34.2 and pandas 2.3.3; curl 8.5.0; git 2.56.1; samtools (environment `leviosam`).

### Machine state

No compute job was launched. MemFree and ZFS ARC size read from `/proc/meminfo` and `/proc/spl/kstat/zfs/arcstats` at the checks made during the track: 573 GiB / 373 GiB (start), 654 GiB / 206 GiB (after the runner stall), 563 GiB / not read, 340 GiB / 499 GiB, 359 GiB / 504 GiB, 333 GiB / not read (end). MemFree stayed above the 120 GiB threshold throughout. One thread was used except for network requests (up to 6 concurrent HTTP threads).

### Not done

1. Rendered documentation sites (nf-co.re, readthedocs, poseidon-adna.org, Reich-lab site) were not read; only their source repositories.
2. The PALEOMIX template at the v1.4.1 release tag was not retrieved; the default mapper algorithm is confirmed for repository HEAD (2.0.0a0) only.
3. GenErode, DNAharvester, sedimix, poseidon-eager, nf-core/coproid, ADNA-Tools and levioSAM2 were read as selected files, not as full clones; aMeta and nf-core/coproid mapper settings were not examined; the DNAharvester wiki was not read.
4. Internal MPI-EVA and Reich-lab processing documents are not public and were not covered; the bwa aln values used by the Reich-lab workflow are not in the public repository.
5. No pipeline was executed; "breaks on CHM13" entries are read from configuration and code, not from a test run.
6. The iGenomes CHM13 FASTA was not downloaded in full or checksummed.
7. Full text was not available for 8 of 29 screened candidates (among them Yilmaz 2024, Soto 2025, Gao 2026, Bolognini 2026 and four preprints); their entries rest on abstracts.
8. The levioSAM2 Supplementary Information PDF was not opened; titles of Supplementary Tables 1, 2, 4 and 5 and of the Supplementary Figures are not in the map.
9. No systematic PubMed (E-utilities) query was run; PubMed coverage is through Europe PMC's MEDLINE records. Scopus and Web of Science were not searched.
10. The DNAharvester and sedimix publications were not verified and are not in the reference list.
11. A manuscript-ready numbered reference list in Nature style was not produced; the .bib file is the hand-over.
