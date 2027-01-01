#!/usr/bin/env bash
set -euo pipefail

# Install the Python package and its bundled R scripts (src/unclassified_meta/r/*.R).
"${PYTHON}" -m pip install . --no-deps --no-build-isolation --no-cache-dir -vvv

# Build and install optional native Rust helpers (um-em, um-fragments, um-paf) from native/Cargo.toml.
if [[ -f native/Cargo.toml ]] && command -v cargo >/dev/null 2>&1; then
    export CARGO_HOME="${CARGO_HOME:-${SRC_DIR}/.cargo}"
    export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-${SRC_DIR}/native/target}"
    cargo build --release --locked --manifest-path native/Cargo.toml
    mkdir -p "${PREFIX}/bin"
    for bin in um-em um-fragments um-paf; do
        install -m 0755 "${CARGO_TARGET_DIR}/release/${bin}" "${PREFIX}/bin/${bin}"
    done
    if command -v cargo-bundle-licenses >/dev/null 2>&1; then
        cargo-bundle-licenses --format yaml --output "${SRC_DIR}/THIRDPARTY.yml" --manifest-path native/Cargo.toml
    else
        printf "# Rust crate licenses require cargo-bundle-licenses at build time.\n" > "${SRC_DIR}/THIRDPARTY.yml"
    fi
fi
