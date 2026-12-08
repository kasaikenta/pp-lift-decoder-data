# Numerical supplement

These files accompany *A Decoder Exploiting Lift Structure in Binary Quantum LDPC Codes*, by Yoji Uchiyama and Kenta Kasai.

| File | Contents |
|---|---|
| [Symbol-decoder results](symbol-decoder.csv) | Trial and logical-error counts at each physical depolarizing probability, FER and interval endpoints, stage-two errors, final-search activations, seeds and available audit fingerprints. Includes measured points beyond the right edge of Figure 1. |
| [Cohort counts](cohorts.csv) | One row per seed with trials, final errors and inclusion in the pooled point. For p = 0.040 the pilot is separate. The reported interim result pools the first twelve audited confirmation groups. |
| [Binary-decoder results](binary-decoder.csv) | Counts before and after the conditional search, final FER, replay scope and number of corrections switched during replay. |
| [Decoder settings](decoder-settings.md) | Update parameters, iteration budgets, search cutoffs and OSD library settings. |
| [Lift arrays](lift-arrays.csv) | Six shifts and six initial binary block labels for each block row of each of the four codes, in manuscript column order. |
| [Short-code witnesses](short-witnesses.csv) | Supports of the weight-14 X logical operator at P=27 and the weight-16 Z logical operator at P=54, in zero-based symbol-major coordinates. |
| [Search coverage](distance-search.csv) | Weight cutoff W, roots per type, support size at partitioning, partition moduli and completed X and Z partitions. |

The final error count divided by the total number of trials gives each point estimate. The individual confirmation groups use two-sided 95% Clopper–Pearson intervals. For zero errors the individual upper endpoint is 1 − 0.025^(1/N). The figure uses the fixed-sample, sequential or interim procedure described below and identified for each point in the decoder CSV files. The [repository index](../README.md) links the underlying matrices, longer-code logical operators and distance verification records.

## Measurement plan and checks

Cohort sizes and seeds were specified before observing their outcomes. The plotted estimates use completed cohorts audited through final postprocessing. For a fixed sample, the error bar is a two-sided 95% Clopper–Pearson interval based on the final logical-error count. See C. J. Clopper and E. S. Pearson, [Biometrika 26, 404–413 (1934), Sec. 1](https://doi.org/10.1093/biomet/26.4.404).

At p = 0.040, a pilot of 10,000,000 trials preceded a separate planned confirmation sample of 150,000,000 trials. Fourteen interim looks were prespecified. At each interim look the pooled confirmation count uses a two-sided Clopper–Pearson interval with alpha = 0.05/14. The pilot contributes to neither the numerator nor the denominator of that estimate. At p = 0.034 and 0.060, the interval is the intersection of the cohort intervals at alpha_j = 0.05/[j(j+1)]. Conditional on previous results, each additional cohort has fixed size and a binomial error count for the fixed decoder. The cohort significance levels sum to 0.05, so their intersection covers the true FER at every cohort endpoint simultaneously with probability at least 95%. The Bonferroni allocation at p = 0.040 gives the same simultaneous coverage guarantee across its prespecified looks. The proposed-decoder points at p = 0.050 and 0.060 use the TSUBAME cohorts only.

For the extension degrees m = 9, 23 and 26 the multiplicative orders of 2 modulo 2m+1 are 18, 23 and 52, respectively. For the short-code supports listed here, appending the witness to the same-type check matrix increases its binary rank from 486 to 487 at P=27 and from 972 to 973 at P=54. Both opposite-type syndromes vanish. All 16 short-code search partitions (two codes, both types, four partitions each) were replayed.
