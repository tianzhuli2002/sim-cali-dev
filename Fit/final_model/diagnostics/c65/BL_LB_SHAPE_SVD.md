# C65 bl/lb normalized mSV shape SVD

Classification: `ONE_MODE` using a predeclared 90% cumulative explained-squared-norm criterion.
Input matrix: 66 valid ordered-pair/active-pT/companion-pT/raw-child/component rows × 3 fitted mSV bins.
Each row is alternative minus nominal after separate normalization of the three-bin component shape. No rate difference enters the SVD. Each valid category row has equal weight; signed and non-normalizable rows are retained in the diagnostic CSV with status and excluded only where a probability vector cannot be formed.

| mode | singular value | explained squared norm | cumulative | mode mSV bin 1 | bin 2 | bin 3 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2.837171 | 99.6556% | 99.6556% | 0.7065063 | 0.0011994265 | -0.70770573 |
| 2 | 0.1667989 | 0.3444% | 100.0000% | 0.40928658 | -0.8164957 | 0.40720912 |
| 3 | 8.3865268e-16 | 0.0000% | 100.0000% | 0.57735027 | 0.57735027 | 0.57735027 |

Mode signs are fixed by requiring the first nonzero mSV-bin component to be positive. Per-category mode amplitudes and normalized input/output shapes are in `BL_LB_SHAPE_SVD.csv`.
