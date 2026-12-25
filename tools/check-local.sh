#!/usr/bin/env bash
# Every check, locally, before each commit (D89; GitHub runs only when the owner asks). Run from the repository root
# in Git Bash on Windows:
#
#     tools/check-local.sh
#
# fmt, clippy, the workspace tests (with the determinism test against validation/determinism.hash), the validation
# run (--check), the Python data tests, the wasm32 builds, and on wasm32-wasip1 under wasmtime the library tests and
# the determinism hash. WASMTIME overrides the wasmtime.exe path (default: wasmtime v50.0.1 in ~/tools, D89).
#
# Three lanes run side by side (D158); cargo locks its target directories only while it builds:
#   debug    fmt, the data tests, clippy, every test but the two below (debug: with the debug assertions), then
#            the test that runs the repository's cases and fs-validate --check, as release builds
#   release  the determinism test: every validation case, three times
#   wasm     the wasm32 builds and tests; the determinism hash as a release build, its cases shared by WASM_PARTS
#            processes (wasm has no threads), then one hash over all of them
# The hash is the same in debug and release. The three *_THREADS and WASM_PARTS cap the threads that compute at a
# time (14 of 16 by default), at below-normal priority, so the machine stays usable. The output of each step is in
# target/check-local/ and is printed for a step that fails; every failed step is named at the end.
set -u
cd "$(dirname "$0")/.."
# Every process started from here on inherits the below-normal priority.
if [ -z "${CHECK_LOCAL_NICE:-}" ]; then
    CHECK_LOCAL_NICE=1 exec nice -n 10 bash tools/check-local.sh
fi
TEST_THREADS="${TEST_THREADS:-3}"
VALIDATION_THREADS="${VALIDATION_THREADS:-4}"
DETERMINISM_THREADS="${DETERMINISM_THREADS:-5}"
WASM_PARTS="${WASM_PARTS:-5}"

wt="${WASMTIME:-$HOME/tools/wasmtime-v50.0.1-x86_64-windows/wasmtime.exe}"
if [ ! -x "$wt" ]; then
    echo "FAILED: wasmtime not found at $wt"
    exit 1
fi
logs=target/check-local
rm -rf "$logs"
mkdir -p "$logs/parts"
export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-5}"
export FS_VALIDATION_THREADS="$VALIDATION_THREADS"

# step NAME COMMAND...: runs it, its output in a log of its own; one line when it ends. The summary counts the
# "passed-" marks, so a step that never ran is a failure too.
step() {
    local name="$1" log="$logs/$1.log" t=$SECONDS
    shift
    if "$@" >"$log" 2>&1; then
        : >"$logs/passed-$name"
        echo "== ok      $name ($((SECONDS - t)) s)"
    else
        echo "== FAILED  $name ($((SECONDS - t)) s): $*"
        return 1
    fi
}

debug_lane() {
    step fmt cargo fmt --all -- --check
    step data-tests python -m unittest discover -s data/tools -p "test_*.py"
    step clippy cargo clippy --workspace --all-targets --locked -- -D warnings
    step tests-debug cargo test --workspace --locked --no-fail-fast -- --test-threads "$TEST_THREADS" \
        --skip same_hash_as_committed --skip the_repository_cases_pass
    step repository-cases one_test the_repository_cases_pass \
        cargo test --release -p fs-validation --test runner --locked --
    step validation cargo run --release -p fs-validation --bin fs-validate --locked -- --check
}

# Runs one test by its exact name and fails if it did not run (a renamed test must not pass by running nothing).
one_test() {
    local name="$1" out
    shift
    out="$("$@" --exact "$name" --nocapture 2>&1)"
    local code=$?
    echo "$out"
    [ $code -eq 0 ] && grep -q "test result: ok. 1 passed" <<<"$out"
}

release_lane() {
    FS_VALIDATION_THREADS="$DETERMINISM_THREADS" step determinism one_test same_hash_as_committed \
        cargo test --release -p fs-validation --test determinism --locked --
}

wasm_part() {
    FS_VALIDATION_PART="$1/$WASM_PARTS" one_test same_hash_as_committed \
        cargo test --release -p fs-validation --test determinism --target wasm32-wasip1 --locked --
}

wasm_lane() {
    step wasm-unknown-build \
        cargo build --workspace --exclude fs-service --target wasm32-unknown-unknown --locked
    # cargo splits the runner on spaces: the short 8.3 path avoids the space in the profile directory.
    local wt_short repo k
    wt_short="$(cygpath -d "$wt")"
    repo="$(cygpath -w "$PWD")"
    export MSYS_NO_PATHCONV=1 MSYS2_ENV_CONV_EXCL='*' FS_VALIDATION_PARTS="/repo/$logs/parts"
    export CARGO_TARGET_WASM32_WASIP1_RUNNER="$wt_short run --dir $repo::/repo --env FS_VALIDATION_ROOT=/repo"
    step wasm-lib-tests cargo test -p fs-numerics -p fs-units -p fs-components -p fs-thermo -p fs-flash -p fs-transport -p fs-unitops -p fs-solver --lib \
        --target wasm32-wasip1 --locked
    CARGO_TARGET_WASM32_WASIP1_RUNNER+=" --env FS_VALIDATION_PART --env FS_VALIDATION_PARTS"
    step wasm-determinism-build \
        cargo test --release -p fs-validation --test determinism --target wasm32-wasip1 --locked --no-run
    for ((k = 0; k < WASM_PARTS; k++)); do
        step "wasm-determinism-part-$k" wasm_part "$k" &
    done
    wait
    step wasm-determinism-hash wasm_part all
}

steps=(fmt data-tests clippy tests-debug determinism repository-cases validation wasm-unknown-build wasm-lib-tests
    wasm-determinism-build wasm-determinism-hash)
for ((k = 0; k < WASM_PARTS; k++)); do steps+=("wasm-determinism-part-$k"); done

debug_lane &
release_lane &
wasm_lane &
wait

grep -aoh "determinism hash [0-9a-f]\{16\} (.*" "$logs/determinism.log" "$logs/wasm-determinism-hash.log" 2>/dev/null
grep -h "^[0-9]* cases, " "$logs/validation.log" 2>/dev/null
failed=()
for s in "${steps[@]}"; do
    [ -e "$logs/passed-$s" ] && continue
    failed+=("$s")
    echo "== output of $s (last 60 lines; all of it in $logs/$s.log)"
    tail -n 60 "$logs/$s.log" 2>/dev/null || echo "(did not start)"
done
if [ ${#failed[@]} -ne 0 ]; then
    echo "== some checks FAILED: ${failed[*]} ($SECONDS s)"
    exit 1
fi
echo "== all checks passed ($SECONDS s)"
