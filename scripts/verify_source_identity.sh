#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
EXPECTED_MAIN="0615e68534f577be2879ad45644239145ed9101b0c88d5dfcd6a623e3262e546"
EXPECTED_BRIDGE="38fbe1b634226591ca2eb8816e845f2269062bde62640418ec4f92ed6f5850e9"
EXPECTED_MANIFEST="43e7d5ae653bd4bfa000eeac5d728ee3dc25d6892cd4db2074f67a8132dd9834"
EXPECTED_LOCK="3ac1d4f4667f519905a40e221d1ed19e58e2399e3273b9e5663bce1e93b6eaff"
ACTUAL_MAIN="$(sha256sum src/main.rs | awk '{print $1}')"
ACTUAL_BRIDGE="$(sha256sum src/rgea_weighted_bridge.rs | awk '{print $1}')"
ACTUAL_MANIFEST="$(sha256sum Cargo.toml | awk '{print $1}')"
ACTUAL_LOCK="$(sha256sum Cargo.lock | awk '{print $1}')"
printf 'main.rs: %s\n' "$ACTUAL_MAIN"
printf 'rgea_weighted_bridge.rs: %s\n' "$ACTUAL_BRIDGE"
printf 'Cargo.toml: %s\n' "$ACTUAL_MANIFEST"
printf 'Cargo.lock: %s\n' "$ACTUAL_LOCK"
[[ "$ACTUAL_MAIN" == "$EXPECTED_MAIN" ]] || { echo "ERROR: main.rs differs from the archived V2.1 source snapshot" >&2; exit 1; }
[[ "$ACTUAL_BRIDGE" == "$EXPECTED_BRIDGE" ]] || { echo "ERROR: bridge module differs from the archived V2.1 source snapshot" >&2; exit 1; }
[[ "$ACTUAL_MANIFEST" == "$EXPECTED_MANIFEST" ]] || { echo "ERROR: Cargo.toml differs from the recovered V2.1 manifest" >&2; exit 1; }
[[ "$ACTUAL_LOCK" == "$EXPECTED_LOCK" ]] || { echo "ERROR: Cargo.lock differs from the recovered V2.1 lockfile" >&2; exit 1; }
echo "SOURCE_IDENTITY_PASS"
