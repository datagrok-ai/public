#!/usr/bin/env bash
# Builds wasm/proteomics_stats.js + proteomics_stats_bg.wasm from this crate.
# Needs rustup's wasm32-unknown-unknown target, wasm-bindgen-cli 0.2.129 (as pinned in Cargo.toml)
# and read access to datagrok-ai/crux-core.
set -euo pipefail
cd "$(dirname "$0")"
cargo build --release --target wasm32-unknown-unknown
wasm-bindgen --target web --out-dir ../wasm \
  target/wasm32-unknown-unknown/release/proteomics_stats.wasm
