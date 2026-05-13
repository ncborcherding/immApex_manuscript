#!/usr/bin/env bash
# Mirror this repo into a personal Google Drive ResearchProjects folder.
# Source of truth is the git repo. Destination is rebuilt to match (rsync --delete).
# Filter rules live in scripts/sync-filter.txt. Full output appended to .git/sync.log.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
SRC="$REPO/"
DRIVE_ROOT="$HOME/Library/CloudStorage/GoogleDrive-ncborch@gmail.com/My Drive"
DST="$DRIVE_ROOT/ResearchProjects/immApex_manuscript/"
FILTER="$REPO/scripts/sync-filter.txt"
LOG="$REPO/.git/sync.log"

if [ ! -d "$DRIVE_ROOT" ]; then
  echo "[sync-to-drive] Drive not mounted — is Drive Desktop running?" >&2
  echo "  expected: $DRIVE_ROOT" >&2
  exit 1
fi
mkdir -p "$DST"

DRY=""
[ "${1-}" = "--dry-run" ] && DRY="--dry-run"

{
  echo "=== $(date '+%Y-%m-%d %H:%M:%S') ${DRY:+(dry run)} ==="
  rsync -ai --delete $DRY --filter=". $FILTER" "$SRC" "$DST"
  echo "OK"
} | tee -a "$LOG" | { [ -n "$DRY" ] && cat || tail -n 1; }
