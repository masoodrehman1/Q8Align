# Q8Align V2.1 - software release candidate

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25721390.svg)](https://doi.org/10.5281/zenodo.25721390)

Q8Align is an experimental Rust implementation of a one-sided filter-and-verify method for thresholded DNA local-alignment search. It uses exact, non-overlapping 8-base query blocks, a signed-diagonal weighted-chain certificate, optional Stage-0 hit screening, and exact Smith-Waterman verification of candidates that survive filtering.

> **Repository and release status (28 December 2026):** the public source repository is https://github.com/masoodrehman1/Q8Align. The release tag `q8align-v2.1.0-rc1` points to source commit `4317bf46ca40b9d88bc7e1270fdd45efd2f692f9`. GitHub Actions CI passed on that commit, and the tagged release workflow completed successfully. The workflow published a Linux x86-64/AVX2 executable and its checksum, together with the user guide, reproducibility record, and third-party notices/licence report. The hosted executable SHA-256 is `984f63fdb0a32c36ccc1e6eb5e7745005a2ca8e4f176557d6b2266918ffef249`. The hosted binary is a new build and is not asserted to be byte-identical to any historical benchmark executable. The GitHub release is marked as a prerelease (2.1.0-rc1).
>
> **Zenodo archive:** the exact 2.1.0-rc1 software archive has version-specific DOI [10.5281/zenodo.25721390](https://doi.org/10.5281/zenodo.25721390). The all-versions Concept DOI is [10.5281/zenodo.25721389](https://doi.org/10.5281/zenodo.25721389). Cite the version-specific DOI when referring to this release.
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
- `docs/INDEPENDENT_TESTING.md` - step-by-step release download, checksum verification, self-tests, FASTA smoke test, and tester report template.
- `docs/ALGORITHM_OVERVIEW.md` - concise algorithm and theorem overview.
- `docs/REPRODUCIBILITY.md` - source/binary identities, benchmark scope, recorded environment.
- `THIRD_PARTY_NOTICES.md` - Parasail notices and dependency inventory information.
- `THIRD_PARTY_LICENSES.html` - generated per-dependency licence report for the Linux x86-64 target.
- `AI_USAGE_DISCLOSURE.md` - identified AI tools, uses, oversight, and record limitations.
- `AUTHOR_DECLARATIONS_CONFIRMED.md` - funding, competing interests, contribution statement, and AI declaration.
- `paper/` - updated SoftwareX-style manuscript (DOCX and PDF).
- `LICENSE`, `LICENSE_APPROVAL.md` - MIT terms for Q8Align-authored code and the approval record.
- `.github/workflows/` - CI and tagged-release workflows.

## Independent testing

New testers should start with the [independent testing quick-start](docs/INDEPENDENT_TESTING.md). It gives copy-and-paste commands for the prebuilt Linux x86-64/AVX2 release, checksum verification, bundled self-tests, a synthetic FASTA example, and reporting results. It also explains what these smoke tests do—and do not—establish.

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

GitHub Actions CI passed on 28 December 2026 for source commit `4317bf46ca40b9d88bc7e1270fdd45efd2f692f9`. The hosted job completed source-identity verification, regenerated and checked the dependency licence report, and ran the Rust tests and source self-tests. [View the CI run](https://github.com/masoodrehman1/Q8Align/actions/runs/52314076089). The tagged release workflow also completed successfully, including its packaged build and checks. [View the release workflow](https://github.com/masoodrehman1/Q8Align/actions/runs/52319949236).

The project archive records a matched 300-query benchmark. These are finite project results, not independent verification and not a universal performance claim. The benchmark compared one V2.1 executable with the tested BLASTn-plus-candidate-verification pipeline in six fixed cohorts. The 300 queries were controlled variants from six base query families, and each target database had 100 records. See [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

## Citation and archived release

For the exact Q8Align 2.1.0-rc1 release, cite:

> Rehman, M. U. (2026). *Q8Align: score-aware filtering for thresholded DNA local alignment* (Version 2.1.0-rc1) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25721390

- **Version-specific DOI:** [10.5281/zenodo.25721390](https://doi.org/10.5281/zenodo.25721390) - identifies this exact archived release.
- **Concept DOI:** [10.5281/zenodo.25721389](https://doi.org/10.5281/zenodo.25721389) - identifies the Zenodo record across all versions.
- **GitHub source and release:** [repository](https://github.com/masoodrehman1/Q8Align) · [2.1.0-rc1 release](https://github.com/masoodrehman1/Q8Align/releases/tag/q8align-v2.1.0-rc1).

The Zenodo record archives the versioned source and release assets. The GitHub release remains explicitly marked as a prerelease; this software archive is not a peer-reviewed journal publication.

## Contact

Masood Ur Rehman - `maasoodrehman@gmail.com`
