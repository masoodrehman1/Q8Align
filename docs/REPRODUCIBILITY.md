# Reproducibility record

## Source identity

The source snapshot used for the reported V2.1 evaluation has the following SHA-256 identities:

| File | SHA-256 |
|---|---|
| `src/main.rs` | `0615e68534f577be2879ad45644239145ed9101b0c88d5dfcd6a623e3262e546` |
| `src/rgea_weighted_bridge.rs` | `38fbe1b634226591ca2eb8816e845f2269062bde62640418ec4f92ed6f5850e9` |

`scripts/verify_source_identity.sh` checks these identities. `Cargo.toml` pins `parasail-rs = 0.9.2`, and `Cargo.lock` records the resolved dependencies. The recovered original manifest had package name `rgea_v13_parasail_verify`, package version `0.1.0`, and Rust edition 2021. These historical identifiers are retained so the source snapshot is not silently renamed or edited.

## Historical measured executable

The V2.1 executable reported in the project validation ledger had SHA-256:

`febe731532412ff3ba78aa49dbcf93b5a7f485173874255f05aa2d19207723b3`

**That executable is not included in this repository candidate.** The hash is a historical identity copied from the recorded evaluation report. A new build produced by Cargo or GitHub Actions must be hashed separately; it must not be described as byte-identical to the measured executable unless the resulting SHA-256 matches.

## Recorded environment

- WSL2 on a Windows host.
- Intel Core i7-1355U, 12 logical CPUs, AVX2.
- Rust/Cargo 1.100.0.
- Python 3.14.4.
- Parasail-RS 0.9.2.
- BLAST+ 2.16.0+.
- The benchmark used `RUSTFLAGS=-C target-cpu=native` on the recorded host.

The CI workflow builds on a hosted x86-64 Linux runner and is a separate build environment. It can confirm that the source compiles and tests there; it does not recreate the i7-1355U benchmark binary or timing environment.

## Recorded internal tests

The V2.1 project ledger reports eight Rust unit tests, 219,250 specialized gamma checks, 80,901 weighted-bridge checks, 80,901 three-plane equivalence checks, 327,680 exhaustive binary-DNA query/target pairs, and additional Stage-0, sparse/dense, packed-scan, multiword and cache tests. These are finite project tests. They are not independent proof, proof-assistant verification, or testing across all possible DNA sequences.

## Matched benchmark record

The V2.1 matched benchmark comprised 300 query/database combinations in six cohorts: *Bacillus subtilis*, human chromosome 22, and *Escherichia coli*, each with query lengths 1,024 and 2,048 nt. Each cohort contained 50 controlled variants derived from one base query and a fixed target database of 100 records. Therefore, these were 300 controlled query variants from six base-query families, not 300 unrelated natural query families.

The truth set contained 30,000 exact query-target local-SW scores from Parasail under the same `+2/-3/-4` linear scoring model. In the recorded comparison, Q8Align V2.1 was faster than the tested BLASTn-plus-candidate-verification pipeline in 300/300 paired query/database comparisons. The median of paired BLASTn/Q8Align ratios was 4.763589x. Setup-inclusive totals were 11,480.311 ms for Q8Align and 85,594.198 ms for BLASTn (ratio 7.455738x). The aggregate is influenced materially by the human chromosome 22, 2,048-nt cohort. This is a finite implementation-level pipeline comparison, not a pure kernel comparison and not a universal speedup claim.

A separate shared-template experiment compared Q8Align against project implementations of the Itoh-style strategy, not an official upstream Itoh executable. At 50-query reuse, setup-inclusive totals were 11.480 s for Q8Align, 12.521 s for Itoh precomputed and 45.496 s for Itoh on-demand. The advantage over the precomputed variant is modest (aggregate ratio 1.091x).

Earlier V14 biological-panel outcomes are not assigned to V2.1 and are intentionally excluded from the V2.1 result totals in this file.

## Build and verification commands

```bash
./scripts/verify_source_identity.sh
cargo test --locked
cargo build --release --locked
./target/release/rgea_v13_parasail_verify --self-test
./target/release/rgea_v13_parasail_verify --sparse-self-test
./target/release/rgea_v13_parasail_verify --multiword-self-test
./target/release/rgea_v13_parasail_verify --packed-scan-self-test
./target/release/rgea_v13_parasail_verify --packed-cache-self-test
```

Run these on the final public tag and attach the CI log to the release. Also record `rustc -Vv`, `cargo -V`, OS/kernel, CPU features, build flags, executable SHA-256 and the exact git commit. For benchmark replication, restore the exact benchmark inputs and process boundaries from the archived validation package; the synthetic examples in this repository are only smoke tests.
