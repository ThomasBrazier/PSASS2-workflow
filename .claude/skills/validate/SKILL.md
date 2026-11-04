---
name: validate
description: Validate with ruff and pytest, summarize errors
disable-model-invocation: true
allowed-tools: Bash(uv run ruff:*) Bash(uv run pytest:*)
---

Validate the project in two steps and summarize.

Run uv run ruff check . and note the errors (type and file)
Run uv run pytest -q and note the failing tests
Summarize in 3 points:
Overall status (green / red)
First blocker to address
Exact command to reproduce the blocker

Do not modify any file. If everything is green, confirm in one line.