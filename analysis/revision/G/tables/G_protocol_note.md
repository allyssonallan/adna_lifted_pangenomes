# Track G: library protocol and library-to-individual mapping (sources checked 4 December 2026)

## Sources (read-only)
- Lindo J, et al. 2016. A time transect of exomes from a Native American population before and after European contact. *Nat Commun* 7:13175. doi:10.1038/ncomms13175, PMID 27845766, PMC5116069. Main text from PubMed Central (full text via the PubMed/PMC connector, plus the Europe PMC XML). Supplementary Information `ncomms13175-s1.pdf`: the publisher and PMC copies could not be fetched (HTTP 403 and a CAPTCHA page). I read the local copy that was already in the project instead (`leviosam2_experiments/docs/41467_2016_BFncomms13175_MOESM669_ESM.pdf`). Its md5 is e00c9ef81f7e5da2c790bb2aad79aaf3, and the first 12 hex digits match the PMC file path `e00c9ef81f7e/ncomms13175-s1.pdf` in the Europe PMC XML, so it is the deposited file.
- Raghavan M, et al. 2015. Genomic evidence for the Pleistocene and recent population history of Native Americans. *Science* 349:aab3884. doi:10.1126/science.aab3884, PMID 26198033, PMC4733658. Supplementary Materials section S1b (Enoque65), from the local copy `leviosam2_experiments/docs/raghavan-sm.pdf`.
- ENA read_run reports for PRJNA288803 and PRJEB9733, and EBI BioSample records (fetched 4 December 2026; copies in `work/lit/`).

## Library protocol of the 23 Lindo exomes
| Point | Evidence (short quotes) | Location |
|---|---|---|
| Library kit | "New England Biolabs Ultra Kit for Illumina (E7370S)", run following the manufacturer's protocol with these changes: no fragmentation, MinElute clean-ups, two-step amplification | SI Note 5, "Library build" |
| Second-round PCR polymerase | "Phusion® High-Fidelity PCR Master Mix" | SI Note 5 |
| UDG/USER treatment | The words USER, UDG, uracil and Endonuclease do not occur anywhere in the main text or the SI (0 hits each). No damage-repair step is described. | full-text search |
| Two libraries built elsewhere | PRH 406 and 507 were "extracted, libraries built, and sequenced" in Copenhagen with the protocols of Rasmussen et al. | SI Note 5, "Copenhagen sample sequencing" |
| Libraries per individual | "four libraries were captured and then pooled" per ancient individual, on one lane | Methods, "Exome capture" |
| Read processing by the authors | Trimmomatic with minimum length 25, then reads "additional trimmed for 5 bp at each end"; bwa with seeding disabled | SI Note 6 |
| Authors' reading of the damage | damage "consistent with use of both the AT overhang library technique and blunt end" | SI Note 6 |

**Conclusion.** Lindo 2016 documents no USER or UDG treatment of the ancient extracts or libraries, so labelling the exomes "USER-treated" (old Fig. 1a) is not supported by the source. What it does document is a NEBNext Ultra double-stranded library amplified with a proofreading polymerase (Phusion), with 2 of the 23 libraries (406, 507) made under a different protocol (Copenhagen). Two points are interpretation, not taken from the paper:
1. The standard NEBNext Ultra (E7370) workflow cleaves its hairpin adaptor with USER enzyme after ligation. The paper does not mention this step.
2. Phusion-type polymerases do not copy uracil-containing templates. Strands that carry uracils would then be lost, while the strand filled in opposite a deaminated 5′ overhang during end repair would survive. That pattern would suppress 5′ C→T and keep 3′ G→A.

This fits what we see in T01. 5′ C→T is low (0.4–5.4%). 3′ G→A is above 5′ C→T in 21 of the 23 exomes, reaching 33% in Lindo525. The two exceptions are exactly the two Copenhagen libraries, 406 (5′ 5.4%, 3′ 4.3%) and 507 (4.6%, 3.4%), which also have the highest 5′ C→T. A protocol difference therefore separates the two damage patterns. I did not test the mechanism itself. Suggested wording: "libraries as deposited (NEBNext Ultra, proofreading amplification, no UDG treatment described; two libraries prepared in Copenhagen; Lindo et al. 2016 Supplementary Note 5)".

A separate note: the deposited FASTQs have a 25-bp length floor (review_checks D), which matches Trimmomatic minimum length 25. Whether they were deposited before or after the authors' 5-bp end trim cannot be read from the paper. If they were trimmed, terminal damage measured on them refers to molecule positions 6 onwards.

## Enoque65
- One individual: Toca do Enoque (site 951), Serra da Capivara, Piauí, Brazil; "skeleton 3 from burial 3"; left femur; about 3500 cal BP (Raghavan 2015 SM S1b; Table S2 3635-3483 cal BP).
- "Three double stranded DNA Illumina libraries were constructed from the extract", as blunt-end libraries with NEBNext E6070, amplified with Platinum Taq High Fidelity. No UDG/USER step is described.
- ENA: 3 runs (ERR966314, ERR966315, ERR966316), 3 experiments, library names Enoque65_1, Enoque65_2 and Enoque65_3, all one BioSample (SAMEA3486784). The paper's "Enoque65 library" is therefore three libraries of one individual merged into one data set. Untreated damage (T01 27% 5′ C→T, 29% 3′ G→A) agrees with the protocol.

## Library-to-individual check
The library-to-individual table and the genetic identity check are kept off the public repository (see the track README).
