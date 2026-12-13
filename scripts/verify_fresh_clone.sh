#!/usr/bin/env bash
set -euo pipefail

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
CLONE_DIR="/tmp/mh370_weather_jetstream_freshclone_$$"
trap 'rm -rf "$CLONE_DIR"' EXIT

echo "=== Fresh-clone verification: $REPO_DIR -> $CLONE_DIR ==="
git clone --quiet "$REPO_DIR" "$CLONE_DIR"

# Reuse cached public raw data directory (read-only copy) so fresh clone is deterministic & offline-safe
mkdir -p "$CLONE_DIR/data"
cp "$REPO_DIR"/data/*.npz "$CLONE_DIR/data/"

cd "$CLONE_DIR"
uv venv --quiet .venv
uv pip install --quiet --python .venv/bin/python numpy scipy netCDF4 pytest requests zarr fsspec aiohttp

echo "1. Running pytest in fresh clone..."
.venv/bin/pytest -q

echo "2. Re-running Gates 1-3 in fresh clone..."
.venv/bin/python -m src.gates > /dev/null

echo "3. Re-running assumptions audit in fresh clone..."
.venv/bin/python -m src.assumptions_audit > /dev/null

echo "4. Re-running March 8 unblinding in fresh clone..."
.venv/bin/python -m src.unblind_march8 > /dev/null

echo "5. Comparing fresh-clone numeric outputs against original repo..."
.venv/bin/python - "$REPO_DIR" "$CLONE_DIR" <<'PYEOF'
import json, sys, math
from pathlib import Path

orig, clone = Path(sys.argv[1]), Path(sys.argv[2])

def compare(a, b, path=""):
    if isinstance(a, dict):
        for k in a:
            if k == "unblinded_utc":
                continue
            assert k in b, f"Missing key {path}.{k}"
            compare(a[k], b[k], f"{path}.{k}")
    elif isinstance(a, list):
        assert len(a) == len(b), f"Len mismatch at {path}"
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f"{path}[{i}]")
    elif isinstance(a, float):
        if math.isnan(a) and math.isnan(b):
            return
        assert abs(a - b) <= 1e-12, f"Float mismatch at {path}: {a} vs {b}"
    else:
        assert a == b, f"Value mismatch at {path}: {a} vs {b}"

for rel in ["results/gates_summary.json", "results/assumptions_audit.json", "results/march8_unblinded_results.json"]:
    da = json.loads((orig / rel).read_text())
    db = json.loads((clone / rel).read_text())
    compare(da, db, rel)
    print(f"  EXACT MATCH (<= 1e-12): {rel}")

print("=== FRESH-CLONE VERIFICATION PASSED 100% ===")
PYEOF
