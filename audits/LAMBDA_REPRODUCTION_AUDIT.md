# Lambda reproduction audit

**Status:** `PASS`.

- Harmonised BMI–smoking variants: 1,947,085.
- Null variants meeting |z| < 0.5 in both GWASs: 159,637.
- Reproduced lambda: 0.09151891347580807.
- Function: `mr.simss::est_lambda(data, z.threshold = 0.5)`.
- Archived source: mr.simss v0.1.0, commit `22439bb9783dbace228ae74113b2c7b3f573ea93`.
- Input SHA256: `5f5ecd838872d94f633264650137921cbe5f78aa2ca4951948064213548fabce`.
- Null SNPs were not LD-pruned, consistent with the function documentation.
- Lambda is used as the exposure-association sampling-error correlation in SNP-specific 2 x 2 covariance matrices; it is not a participant-overlap fraction or genetic correlation.
- The available Reviewer 1 comment did not request a confidence interval. No ordinary SNP bootstrap was added because LD dependence would invalidate an independence-based resampling interpretation.

The exact mr.simss version used in the initial environment remains unrecoverable. The current archived source reproduces the stored estimate to machine precision; this verifies the calculation without assigning an unverified package version to the initial run.

