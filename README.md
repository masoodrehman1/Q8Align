# Q8Align V2.1 - source release candidate

Q8Align is an experimental Rust implementation of a one-sided filter-and-verify method for thresholded DNA local-alignment search. It uses exact, non-overlapping 8-base query blocks, a signed-diagonal weighted-chain certificate, optional Stage-0 hit screening, and exact Smith-Waterman verification of candidates that survive filtering.

> **Repository status (28 December 2026):** the source repository is public at https://github.com/masoodrehman1/Q8Align. The V2.1 source snapshot and dependency lockfile are included; source identities are checked by `scripts/verify_source_identity.sh`. GitHub Actions CI run #5 passed on commit `aba6535b3fb099b3635d6967d4bcc63ca7ee2354`, including source identity, the automated dependency licence report check, Rust unit tests, and scripted self-tests. The author also built and tested the release executable locally on WSL/Linux. Its SHA-256 is `febe731532412ff3ba78aa49dbcf93b5a7f485173874255f05aa2d19207723b3`. This local build is not claimed to be byte-identical to any historical benchmark executable or to a future GitHub Actions build.
>
> **Licensing status:** MIT applies only to Q8Align-authored code that the author owns or is authorized to license; see `LICENSE` and `LICENSE_APPROVAL.md`. The automated dependency licence inventory for `x86_64-unknown-linux-gnu` is generated in `THIRD_PARTY_LICENSES.html`. CI regenerated the report and matched all 36 active Cargo dependency packages with zero missing or extra packages. This is a target-specific metadata/report check, not legal advice or a substitute for reviewing third-party licence obligations. Third-party components retain their own terms; see `THIRD_PARTY_NOTICES.md`.

## Scope

The current correctness claim is restricted to canonical DNA (`A`, `C`, `G`, `T`), a fixed offset-zero partition into non-overlapping 8-mers, Smith-Waterman local alignment with match `+2`, mismatch `-3`, and a linear gap penalty of `-4` per gap character. Ambiguous nucleotide symbols, proteins, affine gaps, alternate scoring systems, shifted partitions, and other alignment modes are outside the current theorem scope.

Q8Align is a thresholded candidate filter, not a general-purpose aligner and not a statistical homology or function predictor. A filter survivor is not automatically a positive: exact verification is required. The software also offers full-score/audit execution modes; see the User Guide.

## Contents

- `src/main.rs` - preserved Q8Align/BHER V2.1 Rust source snapshot.
- `src/rgea_weighted_bridge.rs` - companion generalized weighted-bridge module.
- `Cargo.toml`, `Cargo.lock` - pinned Rust package manifest and dependency resolution.
- `docs/USER_GUIDE.md` - prerequisites, build, FASTA input, command examples, output.
- `docs/ALGORITHM_OVERVIEW.md` - concise algorithm and theorem overview.
- `docs/REPRODUCIBILITY.md` - source/binary identities, benchmark scope, recorded environment.
- `THIRD_PARTY_NOTICES.md` - Parasail notices and dependency inventory information.
- `THIRD_PARTY_LICENSES.html` - generated per-dependency licence report for the Linux x86-64 target.
- `AI_USAGE_DISCLOSURE.md` - identified AI tools, uses, oversight, and record limitations.
- `AUTHOR_DECLARATIONS_CONFIRMED.md` - funding, competing interests, contribution statement, and AI declaration.
- `paper/` - updated SoftwareX-style manuscript (DOCX and PDF).
- `LICENSE`, `LICENSE_APPROVAL.md` - MIT terms for Q8Align-authored code and the approval record.
- `.github/workflows/` - CI and tagged-release workflows.

## Quick start

Requirements: Rust and Cargo, a C toolchain, CMake 3.5 or later, and Clang/libclang for the Parasail Rust dependency's build path. The Parasail-backed verifier currently requires x86-64 with AVX2. The exact commands are in [`docs/USER_GUIDE.md`](docs/USER_GUIDE.md).

```bash
./scripts/verify_source_identity.sh
cargo test --locked
cargo build --release --locked
./target/release/rgea_v13_parasail_verify --self-test
```

The preserved Cargo package name and package version (`rgea_v13_parasail_verify` 0.1.0) are historical; the project-level release candidate is labelled Q8Align 2.1.0-rc1. The executable is named `rgea_v13_parasail_verify`. `scripts/build_release.sh` copies it to `dist/q8align` after tests pass.

## Example run

```bash
./target/release/rgea_v13_parasail_verify \
  --fasta examples/query.fa examples/targets.fa \
  --thresholds 60 --repeats 1 --decision-tsv decisions.tsv
```

This default scalar mode is a full-score/audit run, not a filter-only timing run. For the Parasail survivor-verification path and Stage-0 restrictions, consult the User Guide and check that the host has AVX2.

## Validation status

The packaged local build passed 8 Rust unit tests and the scripted V2.1 self-tests on the author's WSL/Linux environment on 28 December 2026, including gamma/weighted-bridge, exhaustive binary-DNA, Stage-0, dense/sparse, multiword, packed-scan/cache, and FASTA CLI checks.

GitHub Actions CI run #5 passed on 28 December 2026 for commit `aba6535b3fb099b3635d6967d4bcc63ca7ee2354`. The hosted job completed source-identity verification, regenerated and checked the dependency licence report, and ran the Rust tests and source self-tests. [View the CI run](https://github.com/masoodrehman1/Q8Align/actions/runs/52302912672).

The project archive records a matched 300-query benchmark. These are finite project results, not independent verification and not a universal performance claim. The benchmark compared one V2.1 executable with the tested BLASTn-plus-candidate-verification pipeline in six fixed cohorts. The 300 queries were controlled variants from six base query families, and each target database had 100 records. See [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

## Publication / release status

1. The public source repository is available at https://github.com/masoodrehman1/Q8Align.
2. The local WSL/Linux build and packaged tests passed; its executable SHA-256 is recorded in `RELEASE_STATUS.md`.
3. Hosted GitHub Actions CI run #5 passed. The automated dependency inventory for `x86_64-unknown-linux-gnu` covers all 36 active packages in the locked Cargo dependency tree, with zero missing or extra package entries.
4. The tag-based release workflow is configured to repeat source-identity verification, regenerate and check the dependency licence report, run the packaged build/tests, and publish a Linux x86-64/AVX2 executable with its SHA-256, the dependency licence report, notices, user guide, and reproducibility record. It is triggered by a tag matching `q8align-v*`; the initial candidate tag is `q8align-v2.1.0-rc1`. The workflow has not yet been triggered.
5. Before publishing, the author should review the generated report and applicable upstream notices for the exact release dependency set. The automated checks establish report reproducibility and package coverage; they are not a legal opinion.
6. Archive the eventual versioned GitHub release (for example, with Zenodo) and update manuscript metadata with the permanent URL/DOI.

Until the tagged build and release workflow complete successfully, describe this as a public source release candidate, not a completed binary release or a journal publication.

## Contact

Masood Ur Rehman - `masoodrehman@gmail.com`
