#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

TARGET="x86_64-unknown-linux-gnu"
EXPECTED_VERSION="cargo-about 0.9.3"

echo "===== CHECK CARGO-ABOUT VERSION ====="
ACTUAL_VERSION="$(cargo about --version)"
echo "$ACTUAL_VERSION"

if [[ "$ACTUAL_VERSION" != "$EXPECTED_VERSION" ]]; then
    echo "ERROR: Expected $EXPECTED_VERSION" >&2
    exit 1
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

echo
echo "===== REGENERATE LINUX LICENCE REPORT ====="

cargo about generate \
    --locked \
    --fail \
    --target "$TARGET" \
    --output-file "$TMP/generated.html" \
    about.hbs

echo
echo "===== NORMALIZE AND COMPARE HTML ====="

python3 - "$TMP/generated.html" "$TMP/generated.normalized.html" \
    "$TMP/committed.normalized.html" THIRD_PARTY_LICENSES.html <<'PY'
import re
import sys
from pathlib import Path

generated, generated_out, committed_out, committed = map(Path, sys.argv[1:])

def normalize(source, destination):
    data = source.read_bytes()
    data = re.sub(rb"[ \t]+(?=\r?$)", b"", data, flags=re.MULTILINE)
    destination.write_bytes(data)

normalize(generated, generated_out)
normalize(committed, committed_out)
print("HTML_NORMALIZATION_PASS")
PY

if ! cmp -s "$TMP/generated.normalized.html" "$TMP/committed.normalized.html"; then
    echo "ERROR: Committed licence report differs from regenerated report." >&2
    diff -u "$TMP/committed.normalized.html" \
            "$TMP/generated.normalized.html" || true
    exit 1
fi

echo "LICENCE_REPORT_REPRODUCIBILITY_PASS"

echo
echo "===== CHECK CARGO DEPENDENCY COVERAGE ====="

cargo tree \
    --locked \
    --target "$TARGET" \
    --edges all \
    --prefix none \
    --format '{p}' > "$TMP/cargo-tree.txt"

python3 - "$TMP/cargo-tree.txt" THIRD_PARTY_LICENSES.html <<'PY'
import re
import sys
from html.parser import HTMLParser
from pathlib import Path

tree_file = Path(sys.argv[1])
report_file = Path(sys.argv[2])

active = set()

for line in tree_file.read_text(encoding="utf-8").splitlines():
    match = re.match(r"^([A-Za-z0-9_.+-]+) v([0-9][^ ]*)", line.strip())
    if match:
        active.add((match.group(1), match.group(2)))

if not active:
    raise SystemExit("ERROR: Cargo dependency tree was empty.")

class LicenceParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.in_used_by = False
        self.in_link = False
        self.buffer = ""
        self.entries = set()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        classes = attrs.get("class", "").split()

        if tag == "ul" and "license-used-by" in classes:
            self.in_used_by = True
        elif tag == "a" and self.in_used_by:
            self.in_link = True
            self.buffer = ""

    def handle_data(self, data):
        if self.in_link:
            self.buffer += data

    def handle_endtag(self, tag):
        if tag == "a" and self.in_link:
            parts = self.buffer.strip().rsplit(" ", 1)
            if len(parts) == 2:
                self.entries.add((parts[0], parts[1]))
            self.in_link = False
        elif tag == "ul" and self.in_used_by:
            self.in_used_by = False

parser = LicenceParser()
parser.feed(report_file.read_text(encoding="utf-8"))

missing = sorted(active - parser.entries)
extra = sorted(parser.entries - active)

print("CARGO TREE ACTIVE PACKAGES:", len(active))
print("LICENCE REPORT UNIQUE PACKAGES:", len(parser.entries))
print("MISSING PACKAGES:", len(missing))

for name, version in missing:
    print("  MISSING:", name, version)

print("EXTRA PACKAGES:", len(extra))

for name, version in extra:
    print("  EXTRA:", name, version)

if missing or extra:
    raise SystemExit("DEPENDENCY_COVERAGE_FAIL")

print("DEPENDENCY_COVERAGE_PASS")
PY

echo
echo "ALL_LICENCE_CHECKS_PASS"
