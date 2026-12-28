# Algorithm overview

## Purpose

Q8Align addresses thresholded local DNA search under one fixed scoring model. It aims to avoid full local alignment for targets that cannot reach a user-specified score threshold. It is a conservative filter: rejecting a target is intended to be sound under the mathematical assumptions, whereas passing the filter is not sufficient to establish that the target meets the threshold.

## Score-loss budget

For a query of length `n`, the perfect score is `2n`. For threshold `T`, define `S = 2n - T`. Under match `+2`, mismatch `-3`, and linear gap `-4`, the loss relative to a perfect query score is

`L = 2a + 2c + 5X + 6D + 4I`,

where `a,c` are clipped query bases, `X` mismatching diagonal columns, `D` query-consuming gap bases, and `I` target-consuming gap bases. Any alignment scoring at least `T` must have `L <= S`.

## Q8 anchors and bridge cost

The query is partitioned at offset zero into `K = floor(n/8)` non-overlapping complete 8-mers and a residual suffix of `t = n - 8K` bases. A complete block is intact only when it aligns as eight consecutive exact-match columns. Exact target occurrences are represented as anchors `(i,p)`, where `i` is the query-block index and `p` the target start coordinate. The anchor diagonal is `d = p - 8i`.

For consecutive intact anchors, let `m` be the number of complete query blocks between them and `Delta` the signed change in diagonal. The distinct-witness argument gives `X + D + I >= m`, while coordinate accounting gives `I - D = Delta`. Minimizing bridge loss yields

`gamma(m, Delta) = max(5m - Delta, 4Delta, -6Delta)`.

Prefix/suffix costs and an all-block escape cost complete the necessary-condition certificate. Let `C_min` be the minimum legal anchor-chain cost in a target and `C_kill(K,t)` the minimum loss required to have no intact complete Q8 block. A qualifying alignment must satisfy

`S >= C_kill(K,t) OR C_min <= S`.

Thus Q8Align can reject only if both `S < C_kill(K,t)` and `C_min > S` hold. Every survivor must be exactly verified.

## Stage-0

The optional Stage-0 scans inclusive diagonal windows. The theorem provides a lower bound on the number of distinct query-block anchors in any chain affordable within the budget and bounds the total absolute diagonal variation. Stage-0 retains the union of passing windows and reconstructs the exact hits in those windows; retaining only counts would not preserve the identities needed by the chain dynamic program. The current CLI Stage-0 path is narrower than the abstract theorem: one threshold, one repeat, and source-level query-block/slack eligibility restrictions.

## Scope and caution

The result is limited to canonical DNA, fixed offset-zero Q8 blocks, local Smith-Waterman, match `+2`, mismatch `-3`, and linear gap cost `4` per character. It is not a guarantee for affine gaps, proteins, ambiguous symbols, alternative scoring, shifted partitions or other alignment modes. The mathematical arguments are internal derivations and have not been independently reviewed by an external specialist or proof assistant. See the proof supplement and review status before making publication claims.
