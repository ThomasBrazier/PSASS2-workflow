#! /bin/bash

# Routine to validate Claude changes before commiting
# https://blog.stephane-robert.info/docs/developper/autres-outils/claude-code/mode-plan-diff-validations/
uv run ruff check .
uv run pytest -q

git diff
git status