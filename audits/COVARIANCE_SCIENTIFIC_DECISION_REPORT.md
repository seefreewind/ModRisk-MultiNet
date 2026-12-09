# Investigation of covariance indefiniteness

## Origin of the finding

The unadjusted 71-disease covariance block is already materially non-PSD (minimum eigenvalue -0.03302079; 9 materially negative eigenvalues).
The 77-trait joint matrix remains non-PSD (minimum eigenvalue -0.03479851; 10 materially negative eigenvalues), and the Schur residual matrix is also non-PSD (minimum eigenvalue -0.03594185; 10 materially negative eigenvalues).

The defect is therefore not introduced solely by inversion of the six-exposure block. It originates in the element-wise, pairwise LDSC covariance estimates used to assemble the large disease matrix. Pairwise estimation does not impose a global positive-semidefinite constraint.

## Pairwise admissibility

Across all 2-trait principal submatrices of the 77-trait joint covariance matrix, 0 have a negative determinant below -1e-10.
Across all 2485 disease-pair-specific 8x8 blocks (two diseases plus six exposures), 0 are materially non-PSD; across the corresponding 2x2 Schur residual blocks, 0 are materially non-PSD.
Thus, the stored entries can be individually admissible while the full matrix is globally inconsistent as a covariance matrix.

## Scientific consequence

Positive diagonal residual variances and |r| <= 1 do not establish validity of the full conditional covariance matrix. Because the Schur output is indefinite, it cannot be interpreted as a valid 71-dimensional covariance structure without a prespecified, justified covariance-estimation or regularisation procedure. The Round 3.2 instructions prohibit forcing validity through nearPD, ridge regularisation, pseudoinversion or eigenvalue clipping. No such correction was applied.

Pairwise conditional correlations remain numerically reproducible from the frozen pipeline. The local disease-pair analyses pass the PSD check, but network-wide claims that rely on the full matrix as a coherent covariance object require explicit qualification and, for a fully multivariate covariance interpretation, a new prespecified analysis protocol.
