#!/usr/bin/env bash
# Claude Code PostToolUse hook: trigger Drive sync after `git commit` Bash calls.
# Reads the tool-call JSON from stdin, extracts the Bash command, and only
# fires the sync when the command is a real `git commit` (not `git commit-graph`,
# not a `git log` mentioning the word "commit", etc.).
#
# Wired in .claude/settings.local.json under hooks.PostToolUse with matcher "Bash".
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"

# Stdin is JSON. Pull tool_input.command without requiring jq.
cmd="$(python3 -c '
import json, sys
try:
    data = json.load(sys.stdin)
except Exception:
    sys.exit(0)
print((data.get("tool_input") or {}).get("command", ""))
' 2>/dev/null || true)"

# Match a real `git commit` invocation. Allows leading whitespace and either
# end-of-string or a following space/flag. Excludes `git commit-graph`, etc.
if printf '%s' "$cmd" | grep -Eq '(^|[[:space:];&|]+)git[[:space:]]+commit([[:space:]]|$)'; then
  nohup bash "$REPO/scripts/sync-to-drive.sh" >/dev/null 2>&1 &
fi

exit 0
