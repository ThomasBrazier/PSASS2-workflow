#!/usr/bin/env python3
"""Claude Code status line: model, context usage, session cost, rate limits."""
from __future__ import annotations

import json
import sys


BLUE, RED = "\033[38;5;117m", "\033[38;5;210m"  # pale blue, pale red
DIM, RESET = "\033[2m", "\033[0m"


def get(d: dict, *keys):
    for k in keys:
        if not isinstance(d, dict):
            return None
        d = d.get(k)
    return d


def bar(pct: float, width: int = 10) -> str:
    filled = round(max(0.0, min(100.0, pct)) / 100 * width)
    color = BLUE if pct <= 80 else RED
    return f"{color}{'█' * filled}{DIM}{'░' * (width - filled)}{RESET}"


def main() -> None:
    try:
        data = json.load(sys.stdin)
    except json.JSONDecodeError:
        data = {}
    parts = [get(data, "model", "display_name") or "Claude"]
    ctx = get(data, "context_window", "used_percentage")
    if ctx is not None:
        parts.append(f"ctx {bar(ctx)} {ctx:.0f}%")
    cost = get(data, "cost", "total_cost_usd")
    if cost is not None:
        parts.append(f"${cost:.2f}")
    for key, label in (("five_hour", "5h"), ("seven_day", "7d")):
        pct = get(data, "rate_limits", key, "used_percentage")
        if pct is not None:
            parts.append(f"{label} {bar(pct)} {pct:.0f}%")
    print(" | ".join(parts))


if __name__ == "__main__":
    main()
