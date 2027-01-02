#!/bin/sh
# Build from copies in a fresh directory. Keep the output available for inspection.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
cd "$here/../../.."
sha256sum --check --quiet lean/WALSH-COVER-SHA256SUMS
(cd "$here" && sha256sum --check --quiet LEAN.sha256)
build=$(mktemp -d "${TMPDIR:-/tmp}/walsh-edit.XXXXXXXX")
printf 'Isolated build in %s\n' "$build"
cp -R lean/WalshCover lean/WalshCover.lean lean/ManuscriptAudit.lean \
  lean/lean-toolchain \
  "$here/WalshEdit" "$here/WalshEdit.lean" "$here/CheckWalshEdit.lean" "$build/"
export LEAN_NUM_THREADS=1

case "${1:-}" in
  "")
    cp lean/lake-manifest.json "$build/"
    cp lean/walsh-cover.toml "$build/lakefile.toml"
    cd "$build"
    printf '\n[[lean_lib]]\nname = "WalshEdit"\n' >> lakefile.toml
    ;;
  --prebuilt)
    # Use only the listed dependency namespaces. No prior project modules are linked.
    : "${LEAN_PATH:?Set LEAN_PATH to the pinned prebuilt dependency directories}"
    sed '/^\[\[require\]\]/,/^$/d' lean/walsh-cover.toml > "$build/lakefile.toml"
    cd "$build"
    printf '\n[[lean_lib]]\nname = "WalshEdit"\n' >> lakefile.toml
    mkdir -p .lake/build/lib/lean
    IFS=:
    for dir in $LEAN_PATH; do
      case "$dir" in /*) ;; *) echo 'Expected absolute dependency paths' >&2; exit 2 ;; esac
      for package in Mathlib Batteries Qq Aesop ProofWidgets ImportGraph LeanSearchClient Plausible Cli; do
        if [ -d "$dir/$package" ]; then
          ln -s "$dir/$package" .lake/build/lib/lean/
          for file in "$dir/$package".*; do
            if [ -f "$file" ]; then ln -s "$file" .lake/build/lib/lean/; fi
          done
        fi
      done
    done
    unset IFS LEAN_PATH
    ;;
  *) echo 'Usage is sh verify.sh [--prebuilt]' >&2; exit 2 ;;
esac

lean --version
lake --no-cache --wfail build WalshEdit ManuscriptAudit
lake env lean -j1 -DautoImplicit=false -DwarningAsError=true CheckWalshEdit.lean
