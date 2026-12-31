# Q6 Active-Predecessor: five-method 117-query benchmark

**Status:** completed experimental benchmark; all recorded audits passed.  
**Run archive:** `q8_q6opt_blast_fiveway_full117_20261231T234042`  
**Scope:** 117 biological query cases, 100 targets per case, three score thresholds (70%, 80%, 90%).  
**This is a benchmark report, not a new Q8Align release.** Q8Align V2.1 and its release tag remain unchanged. Q6 RC2 and Q6 Active-Predecessor are experimental comparison builds.

## Executive summary

The optimized Q6 Active-Predecessor build achieved the lowest aggregate median process wall time among the five measured configurations:

| Method | Median wall (ms) | P95 wall (ms) | Pipeline (ms) | Filter (ms) |
|---|---:|---:|---:|---:|
| Q8Align V2.1 | 6.326 | 32.818 | 1.341 | 0.950 |
| Q6 Hybrid RC2 | 5.573 | 31.235 | 0.911 | 0.621 |
| **Q6 Active-Predecessor (experimental)** | **5.473** | **24.354** | **0.855** | **0.483** |
| BLAST word-size 7 + exact verification | 537.630 | 12,415.030 | 537.630 | n/a |
| BLAST word-size 11 + exact verification | 64.116 | 317.885 | 64.116 | n/a |

Summary statistics are the median of the per-query/threshold measured-run medians; P95 is the 95th percentile of those per-pair medians. BLAST wall time includes BLASTN search plus exact Parasail verification. Q8/Q6 wall time includes the executable process. These are measurements on the recorded machine and workload, not universal performance claims.

Against Q8Align V2.1, Q6 Active-Predecessor had a **13.47% lower median wall time** (1.1557x ratio) and was faster on 289 of 351 query/threshold pairs. Against Q6 RC2 it had a **1.79% lower median wall time** (1.0182x) and was faster on 212 of 351 pairs. The optimized Q6 filter median was 0.483 ms versus 0.950 ms for Q8 V2.1 and 0.621 ms for Q6 RC2.

Q6 Active-Predecessor produced 4,691 candidates versus 13,469 for Q8Align V2.1 (65.17% fewer), with no candidate false negatives and no final decision errors in this panel.

## Dataset and protocol

- 54 bacterial query cases and 63 human-repeat query cases (117 total).
- 100 target sequences per query; 11,700 target/query combinations per threshold.
- Thresholds: 70%, 80%, and 90% of the maximum match score, using the benchmark's integer-floor threshold calculation.
- Alignment truth: existing Biopython 1.89 `PairwiseAligner` Smith–Waterman truth tables.
- Scoring: local alignment, match +2, mismatch -3, linear gap -4 per base.
- Five configurations: Q8Align V2.1, Q6 Hybrid RC2, Q6 Active-Predecessor, BLASTN word-size 7 + exact verification, and BLASTN word-size 11 + exact verification.
- One warm-up and five measured rounds per method/query/threshold combination.
- Case/threshold order and method order within each pair were randomized on each pass.
- Total executions: 10,530 (1,755 method/query/threshold/round fingerprint groups).
- BLASTN settings matched the existing comparison runner: task `blastn`, reward 2, penalty -3, gap-open 0, gap-extend 4, plus strand, DUST disabled, soft masking disabled, E-value 1e100, maximum one HSP per target, one BLAST thread, tabular output. Each BLAST result was passed to the exact Parasail verifier. BLAST version recorded by the prior runner: 2.16.0+.
- The benchmark runner removed `RGEA_PACKED_CACHE_DIR` and `RGEA_MMAP_LAZY_STAGE0` from the run environment.

## Accuracy and repeatability

- Independent SW audits: **10,530/10,530 PASS**.
- Stable method/pair fingerprints: **1,755/1,755 PASS**.
- Q6 RC2 versus optimized Q6 exact-output and decision-counter checks: **2,106/2,106 PASS**.
- All methods: candidate false negatives 0; final false negatives 0; final false positives 0; score errors 0; decision errors 0; output-shape errors 0.
- Truth positives over the 351 query/threshold pairs: 1,057 per method.
- Q6 RC2 and Q6 Active-Predecessor had identical candidate counts and final decisions.

See [ACCURACY_SUMMARY.csv](ACCURACY_SUMMARY.csv), [TIMING_SUMMARY.csv](TIMING_SUMMARY.csv), and [PAIRWISE_COMPARISONS.csv](PAIRWISE_COMPARISONS.csv).

## Performance by biological group

| Group | Method | Wall (ms) | Pipeline (ms) | Filter (ms) |
|---|---|---:|---:|---:|
| Bacterial (54 cases × 3 thresholds) | Q8 V2.1 | 6.181 | 1.252 | 0.948 |
| Bacterial | Q6 RC2 | 5.346 | 0.689 | 0.593 |
| Bacterial | Q6 Active-Predecessor | 5.329 | 0.562 | 0.514 |
| Bacterial | BLAST7 + verify | 952.459 | 952.459 | n/a |
| Bacterial | BLAST11 + verify | 57.593 | 57.593 | n/a |
| Human repeats (63 cases × 3 thresholds) | Q8 V2.1 | 6.967 | 2.036 | 0.952 |
| Human repeats | Q6 RC2 | 5.960 | 1.164 | 0.659 |
| Human repeats | Q6 Active-Predecessor | 5.857 | 1.057 | 0.482 |
| Human repeats | BLAST7 + verify | 453.608 | 453.608 | n/a |
| Human repeats | BLAST11 + verify | 67.435 | 67.435 | n/a |

## Performance by threshold

| Threshold | Method | Wall (ms) | Pipeline (ms) | Filter (ms) |
|---|---|---:|---:|---:|
| 70% | Q8 V2.1 | 13.166 | 8.240 | 1.187 |
| 70% | Q6 RC2 | 6.885 | 2.132 | 0.786 |
| 70% | Q6 Active-Predecessor | 6.361 | 1.589 | 0.543 |
| 70% | BLAST7 + verify | 535.413 | 535.413 | n/a |
| 70% | BLAST11 + verify | 64.831 | 64.831 | n/a |
| 80% | Q8 V2.1 | 6.160 | 1.252 | 0.919 |
| 80% | Q6 RC2 | 5.389 | 0.911 | 0.643 |
| 80% | Q6 Active-Predecessor | 5.534 | 0.799 | 0.543 |
| 80% | BLAST7 + verify | 538.025 | 538.025 | n/a |
| 80% | BLAST11 + verify | 63.891 | 63.891 | n/a |
| 90% | Q8 V2.1 | 5.501 | 0.960 | 0.874 |
| 90% | Q6 RC2 | 5.123 | 0.455 | 0.330 |
| 90% | Q6 Active-Predecessor | 5.064 | 0.427 | 0.318 |
| 90% | BLAST7 + verify | 537.630 | 537.630 | n/a |
| 90% | BLAST11 + verify | 64.061 | 64.061 | n/a |

Note the 80% aggregate process-wall median: optimized Q6 (5.534 ms) was slightly slower than RC2 (5.389 ms), despite a lower filter and pipeline median. Therefore, the result should be described as an aggregate improvement across this full panel, not as an improvement in every threshold/case.

## Executable identities

The benchmark used these exact executable identities:

| Configuration | SHA-256 |
|---|---|
| Local Q8Align V2.1 comparison executable | `038341b09191b844fa6c5321af7e30a071ac0c169f0d4c76bfd967f7501eeab7` |
| Q6 Hybrid RC2 | `a76e080d7201bd461321b9d9839f1e08ef9bfc3345a042f20feec8d44a588a9b` |
| Q6 Active-Predecessor experimental build | `8a69995ca98bfa8031fab73a72935166c9676e3e55d03509220aebad09af36d3` |
| Exact BLAST verifier | `f7d44124bd6264f8af47921ad2c635ec4c0566758f42a333be53946ff0f6e00c` |

The Q8 executable hash above identifies the local comparison binary; it is not asserted to be byte-identical to the hosted Q8Align 2.1.0-rc1 release executable. Q6 RC2 and Q6 Active-Predecessor are experimental builds and are not part of the frozen Q8Align V2.1 release.

Input manifest SHA-256: `d469406eff75cb4b370b5528dafcf9de1cfcd7b5a9b67946c8f0df0419902171`.

## Machine and limitations

The benchmark was run on an Intel Core i7-1355U system (12 logical CPUs, AVX2) under WSL2/Linux. It characterizes these specified binaries, this machine, the 117 supplied query cases, 100-target sets, and thresholds/scoring above.

This is not a complete-human-genome benchmark, not an independent external replication, and not evidence of universal superiority over BLAST or all alignment tools. BLAST is a heuristic seed-and-extend search followed by exact verification of its reported candidates; the truth audit confirms the result on this finite panel, not completeness for all possible query/target sequences.

The uploaded files are consolidated summaries. Per-invocation logs, FASTA inputs, full decision TSVs, and the local runner archive remain in the author's local benchmark directory and are not included in this repository commit.

## Release status

Q8Align V2.1 remains the published/frozen baseline. This benchmark documents an experimental Q6 successor candidate only. No release tag, Q8Align V2.1 source, or release asset is changed by this benchmark report. The complete-genome comparison remains future work.
