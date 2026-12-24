#!/usr/bin/env bash
# Build pex-wasm (wasm32-wasip1, release) and stage the static workbench site
# into site/dist/. Never commits compiled .wasm binaries to git.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SITE_SRC="$REPO_ROOT/site"
DIST_DIR="$SITE_SRC/dist"
TARGET_DIR="${CARGO_TARGET_DIR:-$REPO_ROOT/target}"

echo "==> Building pex-wasm (--target wasm32-wasip1 --release)"
CARGO_TARGET_DIR="$TARGET_DIR" cargo build \
  --manifest-path "$REPO_ROOT/Cargo.toml" \
  --target wasm32-wasip1 \
  --release \
  -p pex-wasm

WASM_BIN="$TARGET_DIR/wasm32-wasip1/release/pex-wasm.wasm"
if [[ ! -f "$WASM_BIN" ]]; then
  WASM_BIN="$TARGET_DIR/wasm32-wasip1/release/pex_wasm.wasm"
fi
if [[ ! -f "$WASM_BIN" ]]; then
  echo "error: compiled wasm binary not found under $TARGET_DIR/wasm32-wasip1/release/" >&2
  exit 1
fi

rm -rf "$DIST_DIR"
mkdir -p "$DIST_DIR/assets/wasm" "$DIST_DIR/assets/brand" "$DIST_DIR/assets/presets"

cp "$SITE_SRC/index.html" "$DIST_DIR/index.html"
cp "$SITE_SRC/404.html" "$DIST_DIR/404.html"
cp "$SITE_SRC/assets/styles.css" "$DIST_DIR/assets/styles.css"
cp "$SITE_SRC/assets/workbench.js" "$DIST_DIR/assets/workbench.js"
cp "$SITE_SRC/assets/workbench-worker.js" "$DIST_DIR/assets/workbench-worker.js"
cp "$SITE_SRC/assets/brand/"*.webp "$DIST_DIR/assets/brand/"
cp "$SITE_SRC/assets/presets/"*.json "$DIST_DIR/assets/presets/"
cp "$WASM_BIN" "$DIST_DIR/assets/wasm/pex_wasm.wasm"

WASM_BYTES="$(wc -c < "$DIST_DIR/assets/wasm/pex_wasm.wasm" | tr -d '[:space:]')"
echo "==> Staged static site into $DIST_DIR"
echo "==> WASM artefact: $DIST_DIR/assets/wasm/pex_wasm.wasm (${WASM_BYTES} bytes)"
