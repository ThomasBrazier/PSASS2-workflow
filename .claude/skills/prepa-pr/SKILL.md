name: prepa-pr
description: Prepares a PR: diff, summary, suggested commit message
disable-model-invocation: true
argument-hint: "[target] optional, defaults to main"
allowed-tools: Bash(git diff:*) Bash(git log:*) Bash(git status)

Prepares a PR against the target branch (defaults to main).
Target: $ARGUMENTS

git status to check that nothing is pending
git diff <target>...HEAD --stat to list the files touched
git log <target>..HEAD --oneline to list the commits
Summarize in 5 points max:
Intent (what, why)
Significant files modified
What remains to be tested manually
A PR title (≤ 70 characters)
A PR body in 3 bullets

Do not suggest git push. The push remains a human action.