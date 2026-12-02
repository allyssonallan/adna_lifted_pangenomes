# Data governance

The 23 exome libraries (PRJNA288803) come from ancestors of the Metlakatla and Lax Kw'alaams First Nations and were
generated under a research partnership described by Lindo et al. (2016, 2017). This repository and the data deposit
follow these rules:

* Variants of possible health relevance are reported as aggregate counts across libraries only. No table contains a
  per-individual genotype at a clinically annotated site.
* No BAM, VCF, pile-up or pseudo-haploid call file of these libraries is distributed. Raw reads are referenced by
  accession and must be obtained from the original archives under their terms.
* Per-library tables contain technical metrics only (yield, coverage, mismatch rates, damage, duplication,
  contamination, sex-chromosome read ratios).
* Mitochondrial haplogroup columns were removed from `tables/existing/lit_validation__lindo2016_per_library_comparison.tsv`.
* Per-library *HLA-DQA1* pile-ups (`lit_validation__dqa1.pileup*.tsv`) are not distributed; pooled counts are.

Before submission the authors must document consultation with the Metlakatla and Lax Kw'alaams First Nations about
this secondary analysis and about the reporting of health-relevant variants (for example *CPT1A* p.Pro479Leu). The
manuscript draft carries this as an open item. Data from the Ancient One (Kennewick) were deliberately not used.
