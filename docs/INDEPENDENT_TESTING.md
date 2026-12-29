# Independent testing quick-start

This guide is for someone who has not used Q8Align before. It takes you through obtaining the published release, checking its identity, running the bundled self-tests, executing a tiny FASTA example, and reporting what happened.

**Release under test:** Q8Align `q8align-v2.1.0-rc1`  
**Source tag:** `q8align-v2.1.0-rc1`  
**Source commit:** `4317bf46ca40b9d88bc7e1270fdd45efd2f692f9`  
**Release status:** prerelease  
**Published binary:** Linux x86-64 with AVX2

This is a smoke-test guide. Passing it shows that the release can be downloaded, its checksum can be checked, and the bundled tests and example can run on your machine. It does **not** independently prove the mathematical theorem, establish zero false negatives for arbitrary sequences, reproduce the research benchmark, or demonstrate biological utility.

## 1. Choose a supported environment

The prebuilt executable is for **Linux x86-64 with AVX2**. It may also be used in WSL2 when WSL exposes AVX2 from the Windows host.

Open a Linux terminal and run:

```bash
uname -m
grep -m1 -ow avx2 /proc/cpuinfo || true
```

For the prebuilt executable, `uname -m` should report `x86_64`, and the second command should print `avx2`. **Do not run the prebuilt binary if your CPU does not support AVX2.** The source-build route is described in section 5; the Parasail accelerated-verifier test still requires AVX2.

You need `git`, `curl`, and `sha256sum` for the prebuilt route. On Ubuntu/WSL, install missing basic tools with:

```bash
sudo apt-get update
sudo apt-get install -y git curl coreutils
```

## 2. Download the exact source tag and the prebuilt executable

Clone the tagged source so the example FASTA files and documentation match the release:

```bash
git clone --depth 1 --branch q8align-v2.1.0-rc1 \
  https://github.com/masoodrehman1/Q8Align.git
cd Q8Align
```

Download the executable published with that release:

```bash
curl -fL --retry 3 \
  -o q8align-linux-x86_64 \
  https://github.com/masoodrehman1/Q8Align/releases/download/q8align-v2.1.0-rc1/q8align-linux-x86_64
```

Check the downloaded file against the SHA-256 published for this release:

```bash
echo '984f63fdb0a32c36ccc1e6eb5e7745005a2ca8e4f176557d6b2266918ffef249  q8align-linux-x86_64' | sha256sum --check
chmod +x q8align-linux-x86_64
```

The checksum command should report `q8align-linux-x86_64: OK`. If it reports a mismatch, stop and report it; do not execute the file.

The release asset is a new hosted build. It is **not** claimed to be byte-identical to the historical executable used for the benchmark.

## 3. Run the bundled self-tests

Run the test entry points one by one and save their output:

```bash
mkdir -p tester-results

set -o pipefail
for test_name in \
  --self-test \
  --sparse-self-test \
  --multiword-self-test \
  --packed-scan-self-test \
  --packed-cache-self-test
do
  echo "===== ${test_name} ====="
  ./q8align-linux-x86_64 "${test_name}" 2>&1 | tee "tester-results/${test_name#--}.log" || exit 1
done
```

A test is successful when its command exits with status code zero. Keep the complete output files in `tester-results/`. Do not edit or omit failing output; include it in your report.

These are built-in developer-provided tests. They are useful for checking the executable, but are not a substitute for an independent test suite or independent proof review.

## 4. Run the small FASTA smoke example

The repository includes a tiny synthetic example: one 32-base query and three target records. Run the default full-score/audit mode:

```bash
./q8align-linux-x86_64 \
  --fasta examples/query.fa examples/targets.fa \
  --thresholds 60 --repeats 1 \
  --decision-tsv tester-results/smoke-decisions.tsv
```

Inspect the output:

```bash
head -n 5 tester-results/smoke-decisions.tsv
wc -l tester-results/smoke-decisions.tsv
```

The TSV should contain a header and one decision row for each of the three target FASTA records. Preserve the file exactly as produced. The sample sequences are synthetic smoke-test data, not biological benchmark inputs.

### Optional: exercise the accelerated filter-plus-verifier path

Only run this optional test if the machine is Linux x86-64 with AVX2:

```bash
./q8align-linux-x86_64 \
  --fasta examples/query.fa examples/targets.fa \
  --thresholds 60 --repeats 1 \
  --stage0-sparse-restricted \
  --filter-only --verifier parasail \
  --skip-quadratic-reference \
  --decision-tsv tester-results/parasail-filter-decisions.tsv
```

The Stage-0 restricted CLI currently requires exactly one threshold and `--repeats 1`; this example follows those restrictions. In this filter-only mode, rejected targets do not receive a verified score. **Do not use this output alone to claim that the filter has no false negatives.** Such a claim requires comparison of every target's filter decision with independently computed full-target Smith–Waterman truth scores.

## 5. Alternative: build and test from source

Use this route if you prefer to compile the tagged source yourself. On Ubuntu/WSL, install the documented native build prerequisites:

```bash
sudo apt-get update
sudo apt-get install -y build-essential cmake clang libclang-dev pkg-config git
```

Install Rust and Cargo using the official instructions at https://www.rust-lang.org/tools/install, open a new terminal, and check that `rustc` and `cargo` are available.

From the cloned `Q8Align` repository at the release tag, run:

```bash
mkdir -p tester-results
./scripts/verify_source_identity.sh
cargo test --locked
cargo build --release --locked
```

Then run the same built-in tests against the locally compiled executable:

```bash
BIN=./target/release/rgea_v13_parasail_verify
for test_name in \
  --self-test \
  --sparse-self-test \
  --multiword-self-test \
  --packed-scan-self-test \
  --packed-cache-self-test
do
  echo "===== ${test_name} ====="
  "${BIN}" "${test_name}" || exit 1
done
```

Run the example with the local build:

```bash
"${BIN}" \
  --fasta examples/query.fa examples/targets.fa \
  --thresholds 60 --repeats 1 \
  --decision-tsv tester-results/source-build-smoke-decisions.tsv
```

Record the compiler version and the hash of your local binary:

```bash
rustc -Vv
cargo -V
sha256sum "${BIN}"
```

A locally compiled executable is a separate build. Do not expect its SHA-256 to equal the published release binary's SHA-256.

## 6. What to send back

Open a comment on the [independent testing issue](https://github.com/masoodrehman1/Q8Align/issues/2), or create a new issue if you found a defect. You may use this template:

```text
Q8Align independent test report

Tester name/affiliation (optional):
Date:
Q8Align tag or commit: q8align-v2.1.0-rc1
Test route: prebuilt release / source build

Operating system and version:
Kernel:
Architecture:
CPU:
AVX2 available: yes / no
Rust version (source build only):
Cargo version (source build only):

Release SHA-256 check: PASS / FAIL / not applicable
--self-test: PASS / FAIL
--sparse-self-test: PASS / FAIL
--multiword-self-test: PASS / FAIL
--packed-scan-self-test: PASS / FAIL
--packed-cache-self-test: PASS / FAIL
FASTA smoke example: PASS / FAIL
Optional Parasail filter run: PASS / FAIL / not run

Commands run:
Unexpected output or errors:
Files/logs attached:
Reproduction steps for any problem:
Suggestions:
```

Please include full error messages and relevant logs, not only a statement that a test failed. You do not need to share your name, employer, or institution if you prefer not to.

**Data privacy:** use the bundled synthetic examples or DNA data that you are legally permitted to use and share. Do not upload confidential human genomic data, identifiable personal data, controlled-access data, or sequences whose licence does not permit redistribution.

## 7. What counts as independent validation?

Please distinguish these levels in any report:

- **Installation/smoke test:** the release starts, built-in tests run, and the example produces a TSV.
- **Independent software test:** you design and run additional tests not supplied by the author, and report exact commands and outcomes.
- **Independent algorithm validation:** you compare filter decisions for every tested target against an independently implemented or independently invoked full-target Smith–Waterman reference under the stated scoring model. Report false rejections, score disagreements, and decision disagreements, including the complete test scope.
- **Scientific/code review:** you inspect the theorem, assumptions, proof-to-code correspondence, or implementation and document concerns. A successful build alone is not a mathematical review.

A report should state exactly which level it reaches. Passing a small smoke test is useful, but it must not be presented as independent correctness certification or biological validation.

## Release and project links

- [GitHub repository](https://github.com/masoodrehman1/Q8Align)
- [Q8Align 2.1.0-rc1 release and assets](https://github.com/masoodrehman1/Q8Align/releases/tag/q8align-v2.1.0-rc1)
- [Independent testing issue #2](https://github.com/masoodrehman1/Q8Align/issues/2)
- [Versioned Zenodo archive](https://doi.org/10.5281/zenodo.25721390)
- [General user guide](USER_GUIDE.md)
- [Reproducibility record](REPRODUCIBILITY.md)
