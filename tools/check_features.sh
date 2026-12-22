#!/usr/bin/env bash
# Build the library crate (not the workspace: from the workspace root `ptmlink-py` turns `fetch` on for every member,
# which hides a missing feature gate) for no features, each single feature and all features, as CI does.
# Usage: tools/check_features.sh [extra cargo args]
set -euo pipefail
cd "$(dirname "$0")/.."
status=0
for f in "" "parquet" "gzip" "fetch" "cli" "parquet,gzip"; do
  if [ -z "$f" ]; then args=(--no-default-features); else args=(--no-default-features --features "$f"); fi
  echo "== cargo check -p ptmlink --lib ${args[*]}"
  cargo check --locked -q -p ptmlink --lib "${args[@]}" "$@" || status=1
done
echo "== cargo check -p ptmlink --lib --all-features"
cargo check --locked -q -p ptmlink --lib --all-features "$@" || status=1
echo "== cargo check -p ptmlink --lib (default features)"
cargo check --locked -q -p ptmlink --lib "$@" || status=1
exit $status
