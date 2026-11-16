#!/usr/bin/env bash
# Every check, locally, before each commit (D89; GitHub runs only when the owner asks). Run from the repository root
# in Git Bash on Windows:
#
#     tools/check-local.sh
#
# fmt, clippy, the workspace tests (with the determinism test against validation/determinism.hash), the validation
# run (--check), the Python data tests, the wasm32 builds, and on wasm32-wasip1 under wasmtime the library tests and
# the determinism hash. WASMTIME overrides the wasmtime.exe path (default: wasmtime v50.0.1 in ~/tools, D89).
set -u
cd "$(dirname "$0")/.."
fail=0
step() {
    echo "== $1"
    shift
    if ! "$@"; then
        echo "FAILED: $*"
        fail=1
    fi
}
step "fmt" cargo fmt --all -- --check
step "clippy" cargo clippy --workspace --all-targets --locked -- -D warnings
step "tests (native)" cargo test --workspace --locked
step "validation" cargo run -p fs-validation --bin fs-validate --locked -- --check
step "data tests" python -m unittest discover -s data/tools -p "test_*.py"
step "wasm32-unknown-unknown build" cargo build --workspace --exclude fs-service --target wasm32-unknown-unknown --locked

wt="${WASMTIME:-$HOME/tools/wasmtime-v50.0.1-x86_64-windows/wasmtime.exe}"
if [ ! -x "$wt" ]; then
    echo "FAILED: wasmtime not found at $wt"
    exit 1
fi
# cargo splits the runner on spaces: the short 8.3 path avoids the space in the profile directory.
wt_short="$(cygpath -d "$wt")"
repo="$(cygpath -w "$PWD")"
export MSYS_NO_PATHCONV=1 MSYS2_ENV_CONV_EXCL='*'
export CARGO_TARGET_WASM32_WASIP1_RUNNER="$wt_short run --dir $repo::/repo --env FS_VALIDATION_ROOT=/repo"
step "tests (wasm32, wasmtime)" cargo test -p fs-numerics -p fs-units -p fs-components -p fs-thermo -p fs-flash --lib \
    --target wasm32-wasip1 --locked
step "determinism hash (wasm32, wasmtime)" cargo test -p fs-validation --test determinism --target wasm32-wasip1 \
    --locked -- --nocapture

if [ "$fail" -ne 0 ]; then
    echo "== some checks FAILED"
    exit 1
fi
echo "== all checks passed"
