#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 <install_dir>"
    exit 1
fi

INSTALL_DIR="$1"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_FILE="$SCRIPT_DIR/git_clone.txt"

if [[ ! -f "$REPO_FILE" ]]; then
    echo "Error: $REPO_FILE not found"
    exit 1
fi

mkdir -p "$INSTALL_DIR"

while IFS= read -r repo; do
    [[ -z "$repo" ]] && continue
    [[ "$repo" =~ ^# ]] && continue

    repo="${repo%$'\r'}"

    echo "[URL] $repo"

    dir=$(basename "$repo" .git)

    if [[ -d "$INSTALL_DIR/$dir" ]]; then
        echo "[SKIP ] $dir"
        continue
    fi

    git clone "$repo" "$INSTALL_DIR/$dir"

done < "$REPO_FILE"
