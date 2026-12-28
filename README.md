# Q8Align V2.1 - source release candidate

Q8Align is an experimental Rust implementation of a one-sided filter-and-verify method for thresholded DNA local-alignment search. It uses exact, non-overlapping 8-base query blocks, a signed-diagonal weighted-chain certificate, optional Stage-0 hit screening, and exact Smith-Waterman verification of candidates that survive filtering.

> **Release status (28 December 2026):** this is a locally assembled source release candidate, not yet a public GitHub release. The V2.1 source and dependency lockfile are included and source identities are checked by `scripts/verify_source_identity.sh`. A new binary has not been built in this environment. The benchmarked V2.1 executable is not included; its historical SHA-256 is recorded in `docs/REPRODUCIBILITY.md`. Do not describe a binary built later on a different machine as that historical executable.
>
> **Licensing status:** MIT is approved for Q8Align-authored code that the author owns or is authorized to license; see the operative `LICENSE` and `LICENSE_APPROVAL.md`. Third-party components are not relicensed and retain their own terms; see `THIRD_PARTY_NOTICES.md`. A complete transitive dependency licence inventory is still required before distributing a compiled binary.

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
- `THIRD_PARTY_NOTICES.md` - Parasail notices and citation.
- `AI_USAGE_DISCLOSURE.md` - identified AI tools, uses, oversight, and record limitations.
- `AUTHOR_DECLARATIONS_CONFIRMED.md` - funding, competing interests, contribution statement, and AI declaration.
- `paper/` - updated SoftwareX-style manuscript (DOCX and PDF).
- `LICENSE`, `LICENSE_APPROVAL.md` - approved MIT terms for Q8Align-authored code and the approval record.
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

The project archive records V2.1 internal tests and a matched 300-query benchmark. These are finite project results, not independent verification and not a universal performance claim. The benchmark compared one V2.1 executable with the tested BLASTn-plus-candidate-verification pipeline in six fixed cohorts. The 300 queries were controlled variants from six base query families, and each target database had 100 records. See [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

## Publication / release steps still required

1. Funding and competing-interest declarations are author-confirmed. A CRediT contribution statement and an AI-use declaration covering ChatGPT, DeepSeek, and Claude is included in the manuscript and `AUTHOR_DECLARATIONS_CONFIRMED.md`. The author should check that no additional AI services used outside the retained project record need to be added before submission.
2. Connect an authorized GitHub account, create a public repository, push this package, and run the included CI workflow.
3. Build and test a release binary on the intended supported platform; attach the generated binary and SHA-256 file to a versioned GitHub Release.
4. Complete a transitive dependency licence inventory and preserve every required notice for any distributed binary.
5. Archive the repository release (for example, with Zenodo) and update the manuscript metadata with the permanent URL/DOI.

Until these steps are complete, this package should be described as a release candidate, not a publicly released open-source product.

## Contact

Masood Ur Rehman - `maasoodrehman@gmail.com`
