#!/usr/bin/env bash
# Download the MoleculeACE benchmark at the pinned revision and verify every file hash.
#
# The benchmark CSVs are not committed to this repository. This script reconstructs data/
# from the upstream release and then checks the manifest it produces against the one
# committed here, so a silent change upstream cannot pass unnoticed. Run from anywhere;
# paths are resolved relative to the repository root.
set -euo pipefail

REVISION="7e6de0bd2968c56589c580f2a397f01c531ede26"

cd "$(dirname "$0")/.."
export PYTHONPATH="src${PYTHONPATH:+:$PYTHONPATH}"

reference="$(mktemp)"
trap 'rm -f "$reference"' EXIT
cp data/manifest.json "$reference"

python -m activity_cliff.data.fetch_data --revision "$REVISION" --data data "$@"

echo
echo "Comparing the fetched manifest against the committed one..."
python - "$reference" <<'PY'
import json
import sys
from pathlib import Path

committed = json.loads(Path(sys.argv[1]).read_text())
fetched = json.loads(Path("data/manifest.json").read_text())

if committed["archive_sha256"] != fetched["archive_sha256"]:
    sys.exit(f"archive hash differs: committed {committed['archive_sha256']}, "
             f"fetched {fetched['archive_sha256']}")

a, b = committed["files"], fetched["files"]
missing = sorted(set(a) - set(b))
added = sorted(set(b) - set(a))
differing = sorted(name for name in set(a) & set(b) if a[name] != b[name])
if missing or added or differing:
    for name in missing:
        print(f"missing upstream: {name}", file=sys.stderr)
    for name in added:
        print(f"unexpected extra: {name}", file=sys.stderr)
    for name in differing:
        print(f"content changed:  {name}", file=sys.stderr)
    sys.exit("the fetched benchmark does not match the audited one")

print(f"{len(a)}/{len(a)} files match the committed manifest")
print(f"archive SHA-256 {committed['archive_sha256']}")
PY
