#!/usr/bin/env bash
# Validation battery for deterministic-transcendental. Run from anywhere.
# Writes a timestamped log to ./logs/validate-<ts>.log.
set -uo pipefail
cd "$(dirname "$0")/.."
mkdir -p logs
TS=$(date +%Y%m%d-%H%M%S)
LOG="logs/validate-${TS}.log"
exec > >(tee -a "$LOG") 2>&1

echo "== toolchain =="
rustc --version; cargo --version

echo "== cargo fmt --check =="
cargo fmt --check || { echo "FMT FAILED"; exit 1; }

echo "== cargo clippy (all targets, -D warnings) =="
cargo clippy --all-targets -- -D warnings || { echo "CLIPPY FAILED"; exit 1; }

echo "== cargo test (debug) =="
cargo test || { echo "TEST DEBUG FAILED"; exit 1; }

echo "== cargo test --release =="
cargo test --release || { echo "TEST RELEASE FAILED"; exit 1; }

echo "== cargo check --target aarch64-unknown-linux-gnu =="
cargo check --target aarch64-unknown-linux-gnu || { echo "AARCH64 CHECK FAILED"; exit 1; }

echo "== cross-arch runtime bit-identity =="
if command -v qemu-aarch64 >/dev/null 2>&1 || command -v qemu-aarch64-static >/dev/null 2>&1; then
  echo "qemu-aarch64 present: running aarch64 test binary under qemu (not wired; see README)"
else
  echo "[unverified] qemu-aarch64 not installed; runtime cross-arch bit-identity NOT measured (compile-only)"
fi

echo "== oracle (100-digit enclosure, optional) =="
if command -v python3 >/dev/null 2>&1; then
  rustc --edition 2021 -L target/debug/deps     --extern deterministic_transcendental=$(ls -t target/debug/libdeterministic_transcendental*.rlib | head -1)     scratch/emit.rs -o scratch/emit 2>/dev/null
  ./scratch/emit > scratch/intervals.txt
  python3 scratch/oracle.py
else
  echo "python3 not found; skipping oracle"
fi

echo "== crates.io name check (read-only) =="
curl -s -o /dev/null -w "crates.io HTTP %{http_code}
"   -A "deterministic-transcendental-builder/0.1.0 (research prototype)"   https://crates.io/api/v1/crates/deterministic-transcendental

echo "== DONE: see $LOG =="
