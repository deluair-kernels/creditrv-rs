#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d .github/workflows ]] && find .github/workflows -type f \( -iname '*.yml' -o -iname '*.yaml' \) -print | grep .; then
    echo 'Hosted workflows are forbidden' >&2
    exit 1
fi
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --release
cargo build --release --workspace
clang -O3 -Wall -Wextra -Werror benchmarks/reference.c -o target/reference
export UV_CACHE_DIR="${UV_CACHE_DIR:-$PWD/target/uv-cache}"
uv run --no-project --with numpy --with scipy python benchmarks/check.py
