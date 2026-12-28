#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
./scripts/verify_source_identity.sh
cargo test --locked
cargo build --release --locked
BIN="target/release/rgea_v13_parasail_verify"
"$BIN" --self-test
"$BIN" --sparse-self-test
"$BIN" --multiword-self-test
"$BIN" --packed-scan-self-test
"$BIN" --packed-cache-self-test
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
"$BIN" --fasta examples/query.fa examples/targets.fa --thresholds 60 --repeats 1 --decision-tsv "$TMP/full-audit.tsv"
grep -q $'query_id\ttarget_index\tthreshold\tfilter_decision\tverified_score\tfinal_decision' "$TMP/full-audit.tsv"
"$BIN" --fasta examples/query.fa examples/targets.fa --thresholds 60 --repeats 1 --stage0-sparse-restricted --skip-quadratic-reference --decision-tsv "$TMP/stage0-audit.tsv"
grep -q $'query_id\ttarget_index\tthreshold\tfilter_decision\tverified_score\tfinal_decision' "$TMP/stage0-audit.tsv"
echo "CLI_SMOKE_TESTS_PASS"
