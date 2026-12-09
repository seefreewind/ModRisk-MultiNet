# Round 3.1 consolidated data dictionary

This dictionary describes the current submission workbook. Historical comparison fields were removed from `Pair_classification`; the analytical values and current classifications were not changed. Blank cells mean unavailable or not applicable, never an assumed zero.

## Workbook-level conventions

- Genetic correlations and MR effects retain full exported precision in the workbook.
- P values and q values are numeric. Benjamini–Hochberg families are defined in the manuscript and the README worksheet.
- Boolean fields are stored as logical TRUE/FALSE values.
- Third-party GWAS files are not redistributed. `Instrument_manifest` contains exposure associations and harmonisation decisions; complete harmonised SNP–outcome inputs remain subject to source terms.
- Zenodo v1.0.3 contains the archived project release through that version. The Round 3.1 omitted-axis sensitivity data are in the workbook and Supplementary Table S11 but not in v1.0.3.

## Pair_classification

Current pair-level network classification and residual-state data for 2,485 disease pairs.

| Field | Type | Definition |
|---|---|---|
| `pair_id` | text | Stable identifier formed from the two disease-trait codes. |
| `trait_1` | text | First disease trait in the unordered pair. |
| `trait_2` | text | Second disease trait in the unordered pair. |
| `baseline_rg` | numeric | Baseline pairwise genetic-correlation estimate. |
| `baseline_se` | numeric | Standard error of the baseline genetic-correlation estimate. |
| `baseline_p` | numeric | Two-sided P value for the baseline genetic correlation. |
| `baseline_fdr` | numeric | Benjamini–Hochberg q value within the 2,485 baseline pair tests. |
| `joint_rg` | numeric | Residual genetic-correlation estimate after joint conditioning on six risk-factor traits. |
| `joint_se` | numeric | Standard error of the joint residual genetic correlation. |
| `joint_p` | numeric | Two-sided P value for the joint residual genetic correlation. |
| `residual_fdr` | numeric | Benjamini–Hochberg q value within the 2,485 residual-correlation tests. |
| `signed_difference` | numeric | Baseline minus joint residual genetic correlation. |
| `difference_se` | numeric | Standard error of the signed baseline-to-joint difference. |
| `difference_p` | numeric | Two-sided P value for the signed difference. |
| `difference_fdr` | numeric | Benjamini–Hochberg q value within the 2,485 joint signed-difference tests. |
| `baseline_abs_rg` | numeric | Absolute value of the baseline genetic correlation. |
| `joint_abs_rg` | numeric | Absolute value of the joint residual genetic correlation. |
| `absolute_attenuation` | numeric | Absolute-magnitude change, |baseline r_g| minus |joint residual r_g|; positive values indicate attenuation. |
| `proportional_attenuation` | numeric | Absolute attenuation divided by baseline |r_g| where defined. |
| `residual_ci_lower` | numeric | Lower 95% confidence limit for the joint residual genetic correlation. |
| `residual_ci_upper` | numeric | Upper 95% confidence limit for the joint residual genetic correlation. |
| `change_class` | text | Current change classification: attenuated, enhanced or no FDR-significant signed change. |
| `sign_reversal_flag` | boolean | Whether nonzero baseline and joint residual estimates have opposite signs. |
| `residual_state` | text | Current residual-state classification after applying residual significance precedence. |
| `residual_significant` | boolean | Whether residual_fdr is below 0.05. |
| `near_null_classified` | boolean | Whether the descriptive near-null rule is met after residual-significance precedence. |
| `equivalent_005` | boolean | Whether the complete residual 95% confidence interval lies within ±0.05; exploratory and unadjusted. |
| `equivalent_010` | boolean | Whether the complete residual 95% confidence interval lies within ±0.10; exploratory and unadjusted. |
| `significant_reversal_flag` | boolean | Whether sign reversal and an FDR-significant signed difference are both present. |
| `sign_reversal_definition` | text | Operational definition used for the sign-reversal flag. |
| `significant_reversal_definition` | text | Operational definition used for the significant-reversal flag. |
| `trait_1_resource_code` | text | Source-resource code for trait_1. |
| `trait_2_resource_code` | text | Source-resource code for trait_2. |

## UVMR_results

Independent exposure-specific univariable MR results.

| Field | Type | Definition |
|---|---|---|
| `exposure` | text | Exposure analysed in the MR model. |
| `outcome` | text | Disease outcome analysed in the MR model. |
| `instrument_set` | text | Named instrument set used for the estimate or diagnostic. |
| `method` | text | MR estimator or analysis method. |
| `nsnp` | numeric | Number of variants used in the univariable MR estimate. |
| `mean_F` | numeric | Mean univariable instrument-strength F statistic. |
| `beta` | numeric | Effect estimate on the stated outcome scale per stated exposure unit. |
| `SE` | numeric | Standard error of the effect estimate. |
| `CI_lower` | numeric | Lower 95% confidence limit for the effect estimate. |
| `CI_upper` | numeric | Upper 95% confidence limit for the effect estimate. |
| `P` | numeric | Two-sided P value for the reported estimate. |
| `FDR_q` | numeric | Benjamini–Hochberg q value within the multiplicity family stated for the analysis. |
| `intercept` | numeric | MR-Egger intercept estimate where applicable. |
| `intercept_SE` | numeric | Standard error of the MR-Egger intercept. |
| `intercept_P` | numeric | Two-sided P value for the MR-Egger intercept. |
| `exposure_unit` | text | Unit of the exposure association or MR effect estimate. |
| `outcome_scale` | text | Scale of the disease-outcome association. |
| `convergence_status` | text | Model or fit convergence indicator. |
| `warning` | blank | Model warning retained from the analysis output. |
| `exclusion_reason` | blank | Reason a record or variant was excluded, where applicable. |

## MVMR_results

Strict-primary and sensitivity multivariable MR results.

| Field | Type | Definition |
|---|---|---|
| `method` | text | MR estimator or analysis method. |
| `exposure` | text | Exposure analysed in the MR model. |
| `outcome` | text | Disease outcome analysed in the MR model. |
| `n_instruments` | numeric | Number of variants used in the multivariable model. |
| `beta` | numeric | Effect estimate on the stated outcome scale per stated exposure unit. |
| `SE` | numeric | Standard error of the effect estimate. |
| `P` | numeric | Two-sided P value for the reported estimate. |
| `FDR_q` | numeric | Benjamini–Hochberg q value within the multiplicity family stated for the analysis. |
| `CI_lower` | numeric | Lower 95% confidence limit for the effect estimate. |
| `CI_upper` | numeric | Upper 95% confidence limit for the effect estimate. |
| `multiplicity_family` | text | Set of estimates used for multiplicity correction. |
| `uncertainty_method` | text | Method and reference distribution used to estimate uncertainty. |
| `orientation` | text | Effect-allele orientation used for directional MVMR-Egger. |
| `intercept` | numeric | MR-Egger intercept estimate where applicable. |
| `intercept_SE` | numeric | Standard error of the MR-Egger intercept. |
| `intercept_P` | numeric | Two-sided P value for the MR-Egger intercept. |
| `intercept_FDR_q` | numeric | Benjamini–Hochberg q value for the intercept within its stated family. |
| `intercept_CI_lower` | numeric | Lower 95% confidence limit for the MR-Egger intercept. |
| `intercept_CI_upper` | numeric | Upper 95% confidence limit for the MR-Egger intercept. |
| `instrument_set` | text | Named instrument set used for the estimate or diagnostic. |
| `analysis_role` | text | Role of the analysis in the study hierarchy. |

## Instrument_dictionary

Definitions and selection rules for the instrument sets.

| Field | Type | Definition |
|---|---|---|
| `instrument_set` | text | Named instrument set used for the estimate or diagnostic. |
| `analysis_label` | text | Short code identifying the instrument set or analysis. |
| `count` | text | Instrument-count description for the analysis set. |
| `selection_or_definition` | text | Instrument selection rule or analysis-set definition. |
| `exposure_scale` | text | Scale of the exposure association. |
| `outcome_scale` | text | Scale of the disease-outcome association. |
| `covariance_definition` | text | Definition of the exposure-association sampling covariance. |
| `status` | text | Current analysis-set status. |

## Heterogeneity_LOO

Outcome-level heterogeneity and per-variant leave-one-SNP-out diagnostics.

| Field | Type | Definition |
|---|---|---|
| `record_type` | text | Outcome-summary or leave-one-SNP-out record type. |
| `outcome` | text | Disease outcome analysed in the MR model. |
| `n_instruments` | numeric | Number of variants used in the multivariable model. |
| `heterogeneity_method` | text | Method used to calculate the heterogeneity statistic. |
| `Q` | numeric | Covariance-aware IVW heterogeneity Q statistic. |
| `Q_df` | numeric | Degrees of freedom for Q. |
| `Q_P` | numeric | Nominal P value for Q. |
| `Q_FDR` | numeric | Benjamini–Hochberg q value for Q across outcomes. |
| `nominal_significant` | boolean | Whether the nominal P value is below 0.05. |
| `FDR_significant` | boolean | Whether the FDR q value is below 0.05. |
| `BMI_full_beta` | numeric | Full-model BMI coefficient. |
| `BMI_LOO_min_beta` | numeric | Minimum leave-one-SNP-out coefficient for BMI. |
| `BMI_LOO_max_beta` | numeric | Maximum leave-one-SNP-out coefficient for BMI. |
| `BMI_LOO_sign_reversal_count` | numeric | Number of leave-one-SNP-out sign reversals for BMI. |
| `Smoking_full_beta` | numeric | Full-model Smoking coefficient. |
| `Smoking_LOO_min_beta` | numeric | Minimum leave-one-SNP-out coefficient for Smoking. |
| `Smoking_LOO_max_beta` | numeric | Maximum leave-one-SNP-out coefficient for Smoking. |
| `Smoking_LOO_sign_reversal_count` | numeric | Number of leave-one-SNP-out sign reversals for Smoking. |
| `influential_variant_ids` | text | Variant identifiers associated with leave-one-out sign changes or influence flags. |
| `convergence_status` | text | Model or fit convergence indicator. |
| `omitted_SNP` | text | Variant omitted in the leave-one-SNP-out fit. |
| `success` | boolean | Whether the leave-one-SNP-out fit completed successfully. |
| `BMI_beta` | numeric | BMI coefficient from the leave-one-SNP-out fit. |
| `SMK_beta` | numeric | Smoking-initiation coefficient from the leave-one-SNP-out fit. |
| `message` | blank | Fit message or diagnostic text. |
| `instrument_set` | text | Named instrument set used for the estimate or diagnostic. |

## Instrument_manifest

Per-variant exposure associations, selection provenance and harmonisation decisions.

| Field | Type | Definition |
|---|---|---|
| `SNP` | text | dbSNP rs identifier. |
| `analysis_set` | text | Analysis set represented by the row. |
| `exposure` | text | Exposure analysed in the MR model. |
| `EA` | text | Effect allele after harmonisation. |
| `OA` | text | Other allele after harmonisation. |
| `beta` | numeric | Effect estimate on the stated outcome scale per stated exposure unit. |
| `SE` | numeric | Standard error of the effect estimate. |
| `P` | numeric | Two-sided P value for the reported estimate. |
| `EAF` | numeric | Effect-allele frequency where available. |
| `selection_rule` | text | Rule by which the variant entered the analysis set. |
| `INDEPENDENT_SMK_OUTCOME_USABLE_84` | boolean | INDEPENDENT SMK OUTCOME USABLE 84 as exported from the frozen analysis output. |
| `exposure_unit` | text | Unit of the exposure association or MR effect estimate. |
| `outcome_unit` | text | Unit of the outcome association. |
| `harmonisation_note` | text | Summary of the harmonisation decision. |
| `missing_value_meaning` | text | Interpretation of blank values in the row. |
| `chrom` | numeric | Chromosome. |
| `pos` | numeric | Genomic position on the stated build. |
| `BMI_P` | numeric | P value for BMI. |
| `SMK_P` | numeric | P value for SMK. |
| `SBP_P` | numeric | P value for SBP. |
| `ApoB_P` | numeric | P value for ApoB. |
| `FG_P` | numeric | P value for FG. |
| `SLEEP_P` | numeric | P value for SLEEP. |
| `BMI_F` | numeric | Instrument-strength F statistic for BMI. |
| `SMK_F` | numeric | Instrument-strength F statistic for SMK. |
| `BMI_GWS` | boolean | Whether BMI met P < 5 × 10⁻⁸. |
| `SMK_GWS` | boolean | Whether SMK met P < 5 × 10⁻⁸. |
| `SBP_GWS` | boolean | Whether SBP met P < 5 × 10⁻⁸. |
| `ApoB_GWS` | boolean | Whether ApoB met P < 5 × 10⁻⁸. |
| `FG_GWS` | boolean | Whether FG met P < 5 × 10⁻⁸. |
| `SLEEP_GWS` | boolean | Whether SLEEP met P < 5 × 10⁻⁸. |
| `BMI_or_SMK_GWS` | boolean | Whether BMI or SMK met P < 5 × 10⁻⁸. |
| `neither_BMI_nor_SMK_GWS` | boolean | Whether neither BMI nor SMK met P < 5 × 10⁻⁸. |
| `six_axis_GWS_memberships` | text | Risk-factor axes for which the variant met genome-wide significance. |
| `genome_build` | text | Genome assembly used for genomic coordinates. |
| `BMI_aligned_EAF` | numeric | Aligned effect-allele frequency for BMI aligned. |
| `BMI_MAF` | numeric | Minor-allele frequency for BMI. |
| `SMK_aligned_EAF` | numeric | Aligned effect-allele frequency for SMK aligned. |
| `SMK_MAF` | numeric | Minor-allele frequency for SMK. |
| `BMI_smoking_alignment` | text | Alignment relationship between the BMI and smoking records. |
| `decision` | text | Current harmonisation or inclusion decision. |
| `decision_reason` | text | Reason for the current decision. |
| `outcome_valid_count` | numeric | Number of outcome associations available after harmonisation. |
| `all_valid_outcomes_aligned_to_smoking_EA` | boolean | Whether all available outcome records were aligned to the smoking effect allele. |
| `strict_primary_role` | text | Variant role in the strict-primary MVMR set. |
| `palindromic_exclusion_reason` | text | Reason for exclusion of a frequency-ambiguous palindromic variant. |

## MVMR_omitted_axis_sensitivity

Complete comparison of strict-primary and 11-variant-exclusion MVMR-IVW results.

| Field | Type | Definition |
|---|---|---|
| `outcome` | text | Disease outcome analysed in the MR model. |
| `exposure` | text | Exposure analysed in the MR model. |
| `excluded_SNP_count` | numeric | Number of omitted-axis variants excluded in the sensitivity model. |
| `excluded_SNPs` | text | Comma-separated identifiers of the 11 excluded variants. |
| `primary_n_instruments` | numeric | Number of variants in the strict-primary model for this outcome. |
| `sensitivity_n_instruments` | numeric | Number of variants after excluding the 11 omitted-axis variants. |
| `primary_beta` | numeric | Strict-primary MVMR-IVW coefficient. |
| `sensitivity_beta` | numeric | MVMR-IVW coefficient after excluding the 11 variants. |
| `absolute_beta_change` | numeric | Absolute difference between sensitivity and primary coefficients. |
| `relative_beta_change` | numeric | Signed coefficient change divided by the primary coefficient. |
| `primary_SE` | numeric | Standard error of the strict-primary coefficient. |
| `sensitivity_SE` | numeric | Standard error after excluding the 11 variants. |
| `primary_CI_lower` | numeric | Lower 95% confidence limit for the strict-primary coefficient. |
| `primary_CI_upper` | numeric | Upper 95% confidence limit for the strict-primary coefficient. |
| `sensitivity_CI_lower` | numeric | Lower 95% confidence limit after exclusion. |
| `sensitivity_CI_upper` | numeric | Upper 95% confidence limit after exclusion. |
| `primary_P` | numeric | P value for primary. |
| `sensitivity_P` | numeric | P value for sensitivity. |
| `primary_FDR_q` | numeric | FDR q value in the strict-primary 30-estimate family. |
| `sensitivity_FDR_q` | numeric | FDR q value in the restricted 30-estimate family. |
| `direction_consistent` | boolean | Whether the coefficient direction is unchanged. |
| `nominal_significance_consistent` | boolean | Whether P < 0.05 status is unchanged. |
| `FDR_significance_consistent` | boolean | Whether q < 0.05 status is unchanged. |
| `primary_conditional_F` | numeric | Instrument-strength F statistic for primary conditional. |
| `sensitivity_conditional_F` | numeric | Instrument-strength F statistic for sensitivity conditional. |
| `conditional_F_change` | numeric | Restricted minus primary conditional F statistic. |
| `primary_Q` | numeric | Strict-primary covariance-aware IVW Q statistic. |
| `sensitivity_Q` | numeric | Covariance-aware IVW Q statistic after exclusion. |
| `primary_Q_df` | numeric | Degrees of freedom for the strict-primary Q statistic. |
| `sensitivity_Q_df` | numeric | Degrees of freedom for the restricted Q statistic. |
| `primary_Q_P` | numeric | P value for primary Q. |
| `sensitivity_Q_P` | numeric | P value for sensitivity Q. |
| `primary_Q_FDR_q` | numeric | FDR q value for the strict-primary Q statistic. |
| `sensitivity_Q_FDR_q` | numeric | FDR q value for the restricted Q statistic. |
| `interpretation_status` | text | Summary status comparing the primary and restricted estimates. |
| `primary_model` | text | Label of the strict-primary model. |
| `sensitivity_model` | text | Label of the 11-variant-exclusion model. |
