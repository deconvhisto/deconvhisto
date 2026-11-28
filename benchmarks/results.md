# Simulation benchmark

Fractions: 40 datasets per scenario, 40 samples, 6 cell types, 300 signature genes.
RMSE in percentage points of fraction; r = Pearson correlation with the true fractions.

| Scenario | Method | RMSE | r | r, rarest type |
|---|---|---|---|---|
| base | this method | 0.96 | 0.997 | 0.984 |
| base | this method + batch correction | 0.92 | 0.998 | 0.985 |
| base | nu-SVR | 1.70 | 0.992 | 0.935 |
| base | plain NNLS | 2.40 | 0.984 | 0.885 |
| noisy reference | this method | 2.04 | 0.989 | 0.977 |
| noisy reference | this method + batch correction | 1.76 | 0.992 | 0.982 |
| noisy reference | nu-SVR | 3.44 | 0.970 | 0.892 |
| noisy reference | plain NNLS | 4.50 | 0.933 | 0.849 |
| outlier genes | this method | 1.01 | 0.997 | 0.984 |
| outlier genes | this method + batch correction | 0.96 | 0.997 | 0.984 |
| outlier genes | nu-SVR | 1.92 | 0.990 | 0.924 |
| outlier genes | plain NNLS | 4.56 | 0.948 | 0.848 |
| platform shift | this method | 4.46 | 0.955 | 0.963 |
| platform shift | this method + batch correction | 3.25 | 0.970 | 0.981 |
| platform shift | nu-SVR | 8.76 | 0.892 | 0.777 |
| platform shift | plain NNLS | 9.91 | 0.778 | 0.767 |

Tests and reliability: 200 datasets per sample size, 6 genes x 6 cell types each.

| Samples | False positives at p<0.05 | Power | Empirical FDR at q<0.05 | 95% CI coverage | Share reliable / uncertain / not detected | Median abs log2 error by class | Within-group r, resolved / unresolved | Share resolved |
|---|---|---|---|---|---|---|---|---|
| 24 | 5.6% | 51% | 18.6% | 99.0% | 6% / 11% / 84% | 0.14 / 0.24 / 1.22 | 0.79 / 0.06 | 13% |
| 40 | 6.0% | 84% | 8.3% | 98.8% | 14% / 6% / 79% | 0.13 / 0.33 / 1.10 | 0.84 / 0.06 | 13% |
| 80 | 5.5% | 98% | 4.7% | 98.6% | 18% / 6% / 76% | 0.10 / 0.37 / 0.87 | 0.88 / 0.05 | 14% |
