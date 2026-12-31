#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d .github/workflows ]] && find .github/workflows -type f \( -iname '*.yml' -o -iname '*.yaml' \) -print | grep .; then
    echo 'Hosted workflows are forbidden' >&2
    exit 1
fi
if git ls-files | grep -E '(^|/)(target/|__pycache__/|\.status$|\.prompt\.txt$|\.runner\.sh$|\.events\.jsonl$|\.last\.md$)|\.(DONE|dta|log)$'; then
    echo 'Tracked runner artifacts' >&2
    exit 1
fi
python="${PYTHON:-/tmp/sota-venv/bin/python}"
if [[ ! -x "$python" ]]; then python=python3; fi
export RUSTFLAGS="-C target-cpu=native"
export BENCH_FLAGS="-O3 -mcpu=native"
if [[ "$(uname -m)" != arm64 && "$(uname -m)" != aarch64 ]]; then
    export BENCH_FLAGS="-O3 -march=native"
fi
cargo fmt --all --check
cargo clippy --locked --workspace --all-targets -- -D warnings
cargo test --locked --release --workspace
cargo build --locked --release --workspace
clang $BENCH_FLAGS -Wall -Wextra -Werror benchmarks/reference.c -o target/reference -pthread -lm
"$python" benchmarks/check.py
"$python" benchmarks/run.py
if [[ "${RECORD:-0}" == 1 ]]; then
    cp target/results.json benchmarks/results.json
    "$python" benchmarks/tables.py --write
fi
"$python" benchmarks/tables.py
