# Decoder settings for the [[1458,486,14]] code

| Operation | Configuration |
|---|---|
| Initial symbol BP | Parallel sum-product updates, at most 100 iterations. Floor message entries at 1e-15 before normalization. No damping or alphabet truncation. Stop early when both hard-decision syndromes agree. |
| Conditional binary OSD | ldpc 2.4.1, OSD_CS, osd_order = 20. Clip flip probabilities to [1e-12, 0.499999]. Use one parallel NMS iteration with scaling 1e-12 before OSD for a nonzero residual. |
| Additional qubit-level search | Start with joint BP for at most 100 iterations. If the syndrome still disagrees, use local repair and up to 100 iterations of NMS at each of the factors 0.75 and 0.8. |
| Local repair | Use up to 32 candidate supports from cycles of lengths 4 through 8 and their unions. Enumerate the restricted kernel for dimension at most 18. For larger kernels, attempt weight reductions with basis vectors. Keep up to four distinct candidates per component. |
| Further candidates after the initial qubit-level BP fails | BP with priors 0.5p, p and 1.5p, up to 300 iterations each. NMS with factors 0.4, 0.5, 0.6, 0.7, 0.8, 0.9 and 1, up to 300 iterations each. One BP run with prior p for up to 1,000 iterations. No additional local repair in these eleven settings. |
| Binary comparison | Initial joint qubit BP for up to 100 iterations. In the conditional final search, select up to eight nonpivot columns per component by increasing absolute LLR. Try sums of up to two associated kernel vectors per component. |
