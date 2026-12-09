# ModRisk-MultiNet reproducibility archive v1.0.4

This public release contains project-authored code and derived, non-restricted outputs for the BMC Genomics major revision of *Genome-wide mapping of shared and residual genetic architecture of multimorbidity after conditioning on six modifiable risk-factor traits*.

The package contains the frequency audit of all 54 palindromic variants. Thirty-seven variants were supported by effect-allele frequency and 17 remained frequency-ambiguous. Those 17 variants were excluded before the strict-primary MVMR analysis, leaving 406 variants (405 for four outcomes in which rs705217 was unavailable). The archive also includes complete instrument-set A–D comparisons, strict-primary IVW and robust estimators, covariance-aware heterogeneity statistics, 6,086 leave-one-SNP-out fits, method-specific confidence intervals, the final 2,485-pair classification file and the complete withdrawn 54-variant MR-AHC provenance. MR-AHC is retained only as provenance; no clustering result is treated as current evidence.

Version 1.0.4 adds the exact 11-SNP omitted-axis sensitivity analysis, an embedded data dictionary, reconstruction-status records, ApoB ancestry provenance, covariance-matrix diagnostics and reproduction of the sampling-error correlation estimate. The omitted-axis analysis comprises 30 estimates across 15 outcomes: no coefficient direction changed, two nominal-significance classifications changed and one FDR-significance classification changed. This release does not change the primary network estimates or the strict-primary MVMR results.

The archive does not redistribute third-party GWAS summary-statistic files. Source data must be obtained from the resources in `SOURCE_DATA_MANIFEST.tsv` and placed in local paths before code is rerun. Source-file paths and checksums in the audit tables identify the inputs used; they do not grant redistribution rights. The 17 frequency-ambiguous palindromic variants are retained only in the disclosed historical 423-variant sensitivity model and are excluded from the strict-primary model.

Manuscripts, response letters and submission documents are excluded. Version v1.0.3 is archived at DOI [10.5281/zenodo.24528964](https://doi.org/10.5281/zenodo.24528964). Version v1.0.4 is the current GitHub release and is intended for archival as the next Zenodo version.

## Licence

Project-authored code, documentation and derived outputs are available under the [Creative Commons Attribution 4.0 International License](LICENSE). Third-party datasets and software remain subject to their original terms and are not relicensed here.

## Key entry points

- `derived_results/PAIR_LEVEL_CLASSIFICATION.csv`: final pair-level data.
- `derived_results/UVMR_FULL_RESULTS.tsv`: independent outcome-specific UVMR estimates.
- `derived_results/MVMR_STRICT_FULL_RESULTS.tsv`: strict-primary IVW, weighted-LAD median, Q-minimisation and directional MVMR-Egger results.
- `derived_results/MVMR_INSTRUMENT_SET_COMPARISON.tsv`: predefined instrument-set A–D comparison.
- `derived_results/MVMR_STRICT_HETEROGENEITY.tsv` and `MVMR_STRICT_LEAVE_ONE_OUT_*.tsv`: covariance-aware Q and influence diagnostics.
- `derived_results/MVMR_STRICT_INSTRUMENT_MANIFEST.tsv`: strict-primary set membership and per-outcome availability.
- `derived_results/MVMR_423_INSTRUMENT_PROVENANCE.tsv`: complete 423-variant source chain.
- `derived_results/PALINDROMIC_SNP_EAF_AUDIT.tsv`: frequency and orientation audit for all 54 palindromic variants.
- `derived_results/MVMR_RESTRICTED_412_*.tsv`: historical implementation of the BMI-or-smoking genome-wide-significant sensitivity set; the current A–D comparison files are authoritative.
- `derived_results/MVMR_OMITTED_AXIS_11_SNP_LIST.tsv` and `derived_results/MVMR_OMITTED_AXIS_11_SNP_SENSITIVITY.tsv`: exact Round 3.2 omitted-axis sensitivity inputs and estimates.
- `DATA_DICTIONARY_Round3.2.md`: field-level descriptions and scope notes for Round 3.2 additions.
- `code/`: analysis, covariance, conditional-F, CI validation and figure scripts.
- `audits/`: scientific qualification and withdrawal records.
- `references/`: reference metadata, claim-support and first-citation-order audits.
