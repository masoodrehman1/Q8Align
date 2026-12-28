#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
./scripts/run_checks.sh
mkdir -p dist
cp target/release/rgea_v13_parasail_verify dist/q8align
chmod 0755 dist/q8align
(
  cd dist
  sha256sum q8align > SHA256SUMS.txt
)
echo "Release candidate built: $ROOT/dist/q8align"
cat dist/SHA256SUMS.txt
