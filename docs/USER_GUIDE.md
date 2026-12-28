# Q8Align V2.1 User Guide

## 1. What the program does

Q8Align accepts one DNA query, a FASTA collection of target sequences, and one or more minimum Smith-Waterman score thresholds. Under the documented model it can reject a target only when its one-sided certificate proves that the target cannot attain the threshold. Targets that survive filtering are verified by an exact local-alignment implementation in the selected execution mode.

Scoring model: exact match `+2`, mismatch `-3`, and linear gap `-4` per gap character. The theorem applies only to canonical `A/C/G/T` input and the fixed offset-zero, non-overlapping Q8 partition. Lowercase bases are accepted by the parser and normalized by the code. Ambiguous letters such as `N` are not supported by the theorem and should not be supplied.

## 2. Build prerequisites

- Rust toolchain with Cargo. The recorded project benchmark used Rust/Cargo 1.100.0; this is the recorded environment, not a declared minimum supported version.
- A C/C++ build toolchain (`build-essential` on Ubuntu).
- CMake 3.5 or newer.
- Clang and libclang development files for the dependency build path (for example `clang` and `libclang-dev` on Ubuntu).
- For `--verifier parasail`: x86-64 with AVX2. The source requests the Parasail AVX2 16-bit scan verifier and explicitly errors when AVX2 is unavailable.

On Ubuntu/WSL2, a typical prerequisite command is:

```bash
sudo apt-get update
sudo apt-get install -y build-essential cmake clang libclang-dev pkg-config
```

Then install Rust/Cargo from the official Rust distribution and open a new shell so `cargo` is on `PATH`.

## 3. Verify and build

From the repository root:

```bash
./scripts/verify_source_identity.sh
cargo test --locked
cargo build --release --locked
```

Run the built-in self-test entry points:

```bash
./target/release/rgea_v13_parasail_verify --self-test
./target/release/rgea_v13_parasail_verify --sparse-self-test
./target/release/rgea_v13_parasail_verify --multiword-self-test
./target/release/rgea_v13_parasail_verify --packed-scan-self-test
./target/release/rgea_v13_parasail_verify --packed-cache-self-test
```

The `--packed-cache-self-test` exercises the packed-cache round trip. These commands are part of the source's test interface; passing them on a newly built binary should be recorded with the toolchain and platform used.

To build a distributable local binary after the checks pass:

```bash
./scripts/build_release.sh
```

The script places the copied executable and its checksum in `dist/`. It does not reproduce the benchmark machine's historical executable hash unless the entire build environment, compiler, linker, flags, and dependencies are identical. The benchmarked binary itself is not in this source package.

## 4. FASTA input

- Query FASTA: exactly one non-empty record.
- Target FASTA: one or more records; each record becomes a target.
- Sequence alphabet: canonical DNA `A`, `C`, `G`, `T`; do not use ambiguous symbols.
- The query must contain at least one complete 8-base block (length at least 8).
- Thresholds are comma-separated integers, for example `--thresholds 500,600,700`.
- Output decision TSV is optional and can be selected with `--decision-tsv FILE`.

The example files in `examples/` are synthetic smoke-test inputs, not biological data or benchmark inputs.

## 5. Basic full-score/audit run

```bash
./target/release/rgea_v13_parasail_verify \
  --fasta examples/query.fa examples/targets.fa \
  --thresholds 60 --repeats 1 \
  --decision-tsv example-decisions.tsv
```

This uses the default scalar verifier and the default full-SW audit mode. It computes scores for all selected target records; it is suitable for a small smoke test and output inspection. It is not the same process boundary as the accelerated filter-only pipeline benchmark.

## 6. Filter followed by Parasail verification of survivors

The preserved CLI requires `--filter-only` when `--verifier parasail` is selected. A strict single-threshold restricted Stage-0 example is:

```bash
./target/release/rgea_v13_parasail_verify \
  --fasta examples/query.fa examples/targets.fa \
  --thresholds 60 --repeats 1 \
  --stage0-sparse-restricted \
  --filter-only --verifier parasail \
  --skip-quadratic-reference \
  --decision-tsv example-parasail-decisions.tsv
```

The Parasail verifier requires an x86-64 AVX2 host. The Stage-0 mode currently requires exactly one threshold and `--repeats 1`. The command reports the filter decision and verifies survivors; filter-rejected targets do not receive a score from this filter-only run. To estimate false-negative rates, compare the filter decisions against an independent all-target exact-SW truth table (for example, generated separately with Parasail), not merely against scores for survivors.

## 7. Decision TSV

The optional TSV has these columns:

```text
query_id	target_index	threshold	filter_decision	verified_score	final_decision
```

`target_index` is the zero-based target record index. In filter-only mode, a rejected target may have no `verified_score`, because it was not sent to the verifier. A survivor's final decision is based on verification. Keep the all-target truth scores separately when auditing the absence of false rejections.

## 8. Packed target cache

Build a packed target cache:

```bash
./target/release/rgea_v13_parasail_verify \
  --build-packed-cache examples/targets.fa cache-dir
```

Use the cache for subsequent FASTA runs:

```bash
RGEA_PACKED_CACHE_DIR=cache-dir \
  ./target/release/rgea_v13_parasail_verify \
  --fasta examples/query.fa examples/targets.fa \
  --thresholds 60 --repeats 1
```

The loader derives cache identity from the target FASTA path and content. Do not externally modify or truncate cache files while the program is using memory-mapped cache data. The payload FNV check is an accidental-corruption check, not a cryptographic authenticity guarantee. Keep the original target FASTA available: it is used to identify the cache.

An additional lazy Stage-0 mmap path is gated by `RGEA_MMAP_LAZY_STAGE0=1` and strict combinations of Parasail, filter-only, sparse-restricted Stage-0 and other options. It is an advanced path; use the ordinary command above unless you have read the source's option validation and are explicitly evaluating this mode.

## 9. Interpreting output safely

- `filter_decision=REJECT` is a one-sided certificate under the theorem's assumptions and this exact software implementation.
- A filter survivor is not automatically a positive; check its exact verified score against the user threshold.
- Do not interpret alignment score as percent identity, statistical significance, homology probability, or biological function.
- Do not use V14 biological-panel results as V2.1 release validation. Version histories and executable identities are separate.

## 10. Troubleshooting

- **Parasail says AVX2 is unavailable:** use a supported x86-64 AVX2 host or use the scalar verification path; do not force AVX2 instructions on unsupported hardware.
- **Query FASTA has more than one record:** split it into one query per FASTA file/run.
- **Query shorter than eight bases:** the current anchor method requires at least one complete Q8 block.
- **Stage-0 refuses multiple thresholds or repeats:** current CLI requires one threshold and `--repeats 1` for Stage-0.
- **Unknown or unsupported symbols:** supply only `A/C/G/T`.
- **Cargo cannot compile Parasail:** verify CMake, Clang/libclang and C build tools are installed. The `libparasail-sys` dependency may use a system Parasail installation or build its C library using CMake.

## 11. Reporting a problem

When reporting an issue, include the Q8Align source commit or source SHA-256, Rust/Cargo version, OS and CPU, complete command line, stderr/stdout, a small synthetic FASTA reproducer where possible, and whether AVX2/packed-cache/Stage-0 were enabled. Do not attach human genomic data unless its licence and privacy restrictions permit redistribution.
