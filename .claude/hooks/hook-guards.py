#!/usr/bin/env python3
"""
hook-guards: blocks dangerous commands listed in blocked-commands.txt.

Claude Code PreToolUse hook (JSON on stdin). Scans:
  Bash        tool_input.command
  Write/Edit  tool_input.content / new_string (scripts written into the codebase)

Exit 2 blocks the tool call; exit 0 allows it. Fails open on config errors.
Stdlib only.
"""
from __future__ import annotations

import json
import os
import pathlib
import re
import sys

PATTERNS_FILE = pathlib.Path(__file__).with_name("blocked-commands.txt")
FIELDS = ("command", "content", "new_string")


def load_patterns() -> list[tuple[str, re.Pattern[str]]]:
    patterns = []
    try:
        lines = PATTERNS_FILE.read_text().splitlines()
    except OSError as exc:
        print(f"hook-guards: cannot read {PATTERNS_FILE}: {exc}", file=sys.stderr)
        return patterns
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        regex = r"\s+".join(line.split())
        try:
            patterns.append((line, re.compile(regex)))
        except re.error as exc:
            print(f"hook-guards: skipping bad pattern {line!r}: {exc}", file=sys.stderr)
    return patterns


def main() -> int:
    try:
        event = json.load(sys.stdin)
    except (json.JSONDecodeError, OSError):
        return 0
    tool_input = event.get("tool_input") or {}
    texts = [tool_input[f] for f in FIELDS if isinstance(tool_input.get(f), str)]
    if not texts:
        return 0
    for line, pattern in load_patterns():
        if any(pattern.search(t) for t in texts):
            print(f"blocked by hook-guards: matched {line!r}", file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
