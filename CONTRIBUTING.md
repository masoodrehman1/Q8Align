# Contributing to Q8Align

Thank you for your interest in improving Q8Align. Contributions should improve the software's correctness, reproducibility, documentation, usability, or maintainability.

## Before making a change

- Search the public issue tracker for an existing report or proposal.
- For a substantial change, open an issue first to describe the problem, intended behavior, and proposed approach.
- Do not include confidential human genomic data, personal information, credentials, or other restricted material in issues or pull requests. Use a small synthetic reproducer whenever possible.

## Development workflow

1. Fork the repository and create a focused feature branch from main.
2. Keep changes narrowly scoped and explain the user-facing effect.
3. Add or update automated tests for changed behavior.
4. Update the user guide, algorithm overview, reproducibility record, and changelog when relevant.
5. Preserve third-party notices and update the generated licence inventory if dependencies change.
6. Submit a pull request describing the motivation, implementation, tests run, platform, and any limitations.

## Checks

From the repository root, run:

```bash
./scripts/verify_source_identity.sh
cargo fmt --check
cargo test --locked
./scripts/run_checks.sh
./scripts/check_licenses.sh
```

The source-identity check pins the preserved V2.1 source snapshot. An intentional source change will therefore require a documented new source identity and corresponding test/release updates; do not bypass or silently remove that check. The historical q8align-v2.1.0-rc1 tag and its Zenodo archive must remain unchanged. New source changes should be developed and released as a new version.

## Review expectations

- Do not broaden the correctness claim beyond the documented canonical-DNA, fixed-offset Q8 partition, and +2/-3/-4 linear-gap Smith–Waterman scope without a derivation, tests, and documentation.
- Distinguish candidate filtering from exact verification.
- Report performance measurements with reproducible commands, inputs, versions, hardware, and process boundaries. Avoid universal speedup claims.
- Explain any AI-assisted contributions in the pull request and preserve the project's AI-use disclosure record.
- Ensure you have the right to contribute the code and documentation you submit.

The maintainer may request changes, tests, or clarification before merging. All contributions are subject to maintainer review.
