#!/usr/bin/env bash
# R-vs-Python parity on the synthetic dataset, for every scenario in
# validation/scenarios (a TOML for tagnls + an R settings file with the same values).
# Needs: Rscript with dplyr (>= 1.1) and tidyr; tagnls installed.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

python "$ROOT/examples/make_synthetic.py" "$TMP/data" >/dev/null
status=0
for toml in "$ROOT"/validation/scenarios/*.toml; do
  name="$(basename "$toml" .toml)"
  echo "== scenario: $name"
  cp "$toml" "$TMP/data/$name.toml"
  tagnls run "$TMP/data/$name.toml" -o "$TMP/py_$name" >/dev/null 2>&1
  mkdir -p "$TMP/r_$name"
  TAGNLS_SETTINGS="$ROOT/validation/scenarios/$name.R" TAGNLS_DATA="$TMP/data" \
    TAGNLS_OUT="$TMP/r_$name" Rscript "$ROOT/R/tag_nls.R" >/dev/null 2>&1
  python "$ROOT/validation/compare_tables.py" "$TMP/py_$name" "$name" "$TMP/r_$name" "$name" || status=1
done
exit $status
