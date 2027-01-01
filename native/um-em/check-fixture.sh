#!/usr/bin/env bash
# Build um-em, run its unit tests, then compare it with the Python EM through the pipeline's own entry points
# (tests/test_native_em.py). Needs the unclassified_meta Python environment on PATH.
set -euo pipefail
: "${1:?usage: check-fixture.sh BUILD_DIRECTORY}"
project=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$project/../.." && pwd)
mkdir -p "$1"
build=$(cd "$1" && pwd)
export CARGO_TARGET_DIR="$build"
cargo test --release --locked -p um-em --manifest-path "$project/../Cargo.toml"
cargo build --release --locked -p um-em --manifest-path "$project/../Cargo.toml"
"$build/release/um-em" --version
cd "$root"
UNCLASSIFIED_META_NATIVE_DIR="$build/release" PYTHONPATH="$root/src" \
    python -m pytest -q -p no:warnings -p no:cacheprovider -rs tests/test_native_em.py
printf 'um-em agrees with the Python engine (%s)\n' "$build/release/um-em"
