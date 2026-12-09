# ApoB ancestry and provenance audit

**Resource:** GCST90013994, Mbatchou et al. 2021, UK Biobank field 30640, n = 388,022.  
**Audit date:** 9 December 2026.  
**Status:** `PASS`.

## Evidence reconciliation

The current GWAS Catalog v2 study record describes the initial sample as **“388,022 British ancestry individuals”** and identifies the cohort as UK Biobank. The same record gives the standardised discovery-ancestry representation as **“388022 European (U.K.)”**. These fields answer different questions: the first preserves the detailed author/sample description, whereas the second is the Catalog’s controlled ancestry-category representation. The labels are therefore complementary rather than contradictory.

- GWAS Catalog study API: https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90013994
- GWAS Catalog study page: https://www.ebi.ac.uk/gwas/studies/GCST90013994
- GWAS Catalog population-descriptor framework: https://www.ebi.ac.uk/gwas/docs/population-descriptors/overview/
- Original publication: Mbatchou J, et al. *Nature Genetics*. 2021;53:1097–1103. https://doi.org/10.1038/s41588-021-00870-7

The original publication reports UK Biobank analyses in European-ancestry participants and uses White British subsets for benchmark analyses. This supports retaining a detailed British-ancestry UK Biobank description while also reporting the Catalog’s European (U.K.) category.

## Local file provenance

| Stage | Local file | Bytes | SHA256 |
|---|---|---:|---|
| Raw GCST90013994 file, native GRCh38 | `ModRisk-MultiNet-data/raw/exposures/ApoB/GCST90013994_buildGRCh38.tsv.gz` | 243,548,395 | `9b81b9f700607312a91048df38bd3ed460e5159ae10ccbb5b67a8fe290b65055` |
| Derived GRCh37 liftover | `ModRisk-MultiNet-data/derived/ApoB_GCST90013994_hg19.tsv.gz` | 242,679,596 | `29db1b0a4fe32812bcf59d9d8ec46b083e70c2253bbfdee8535057cc86ca15c3` |
| LDSC input | `ModRisk-MultiNet-data/munged/ApoB_GCST90013994.sumstats.gz` | 40,452,307 | `68c9a6e30346da8b7d0653f4e07f1e3f3b262025dd7e6df2a0d6fb980acafb64` |

The raw file contains seven summary-statistic columns and no per-variant sample-size column; the constant n = 388,022 is taken from the GWAS Catalog record. The native coordinates are GRCh38 and were lifted to GRCh37 under the documented project workflow.

## Submission-file decision

Methods, main Table 1 and Supplementary Table S2 now use the same wording: **British-ancestry UK Biobank; GWAS Catalog standardised discovery-ancestry category European (U.K.)**. No statistical value or analysed file changed.

