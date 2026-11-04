#!/usr/bin/env python3
"""
secret-guard: secrets + data-leak scanner for Claude Code hooks and git pre-commit.

Claude Code events (JSON on stdin):
  UserPromptSubmit  blocks prompts that contain secrets or PII (override per prompt with
                    [allow-secret], [allow-pii] or [allow-all])
  PreToolUse        denies/asks BEFORE any tool runs: secrets in the tool input,
                    secrets/PII inside files about to be read (Read, Grep, cat...),
                    sensitive files, env dumps, exfiltration commands, hook bypasses
  PostToolUse       warns Claude when a tool result or a written file contains a secret
Git:
  secret-guard.py --staged   scans staged changes (called by .githooks/pre-commit)

Stdlib only. Never prints or logs full secret values.
Suppress a line with a comment containing "secret-guard: allow" or "pragma: allowlist secret".

Env vars:
  SECRET_GUARD_STRICT=1        fail closed on internal errors (default: fail open)
  SECRET_GUARD_MAX_DATA_MB=5   staged data/model files larger than this are blocked
"""
from __future__ import annotations

import datetime
import fnmatch
import json
import math
import os
import pathlib
import re
import shlex
import subprocess
import sys
from typing import Iterable, NamedTuple

PROJECT = pathlib.Path(os.environ.get("CLAUDE_PROJECT_DIR") or os.getcwd())
LOG = PROJECT / ".claude" / "hooks" / "audit.log"
STRICT = os.environ.get("SECRET_GUARD_STRICT") == "1"
MAX_DATA_MB = float(os.environ.get("SECRET_GUARD_MAX_DATA_MB", "5"))
MAX_SCAN = 2_000_000  # characters scanned per string

# --------------------------------------------------------------------------- config

# Hosts that Bash commands may upload data to (suffix match).
NET_ALLOW = (
    "localhost", "127.0.0.1", "ollama", "host.docker.internal",
    "github.com", "githubusercontent.com", "ghcr.io",
    "pypi.org", "pythonhosted.org", "astral.sh",
    "huggingface.co", "hf.co", "ollama.com",
    "anthropic.com", "claude.ai", "opencode.ai",
    "npmjs.org", "npmjs.com",
)

SENSITIVE_GLOBS = (
    ".env", ".env.*", "*.pem", "*.key", "*.p12", "*.pfx", "*.kdbx",
    "id_rsa*", "id_ed25519*", "id_ecdsa*", "id_dsa*",
    ".netrc", ".pgpass", ".pypirc", ".git-credentials", ".credentials.json",
    "*.tfstate", "*.tfvars", "secrets.json", "secrets.yml", "secrets.yaml",
)
SENSITIVE_DIRS = {".ssh", ".aws", ".gnupg", ".kube", ".azure"}
TEMPLATE_SUFFIXES = (".example", ".sample", ".template", ".pub")

# Data / model artifacts that should not be committed as plain git blobs.
DATA_EXT = {
    ".csv", ".tsv", ".parquet", ".feather", ".arrow", ".h5", ".hdf5", ".npy", ".npz",
    ".pkl", ".pickle", ".pt", ".pth", ".ckpt", ".safetensors", ".onnx", ".gguf", ".bin",
    ".db", ".sqlite", ".sqlite3", ".jsonl", ".xlsx", ".zip", ".tar", ".gz", ".tgz",
}

SECRET_RULES = [
    (name, re.compile(rx))
    for name, rx in [
        ("aws-access-key", r"\b(?:AKIA|ASIA|ABIA|ACCA)[0-9A-Z]{16}\b"),
        ("github-token", r"\bgh[pousr]_[A-Za-z0-9]{36,}\b"),
        ("github-fine-grained", r"\bgithub_pat_[A-Za-z0-9_]{60,}\b"),
        ("anthropic-key", r"\bsk-ant-[A-Za-z0-9_\-]{20,}\b"),
        ("openai-key", r"\bsk-(?:proj-)?[A-Za-z0-9_\-]{32,}\b"),
        ("huggingface-token", r"\bhf_[A-Za-z0-9]{30,}\b"),
        ("slack-token", r"\bxox[abprs]-[A-Za-z0-9\-]{10,}\b"),
        ("google-api-key", r"\bAIza[0-9A-Za-z_\-]{35}\b"),
        ("stripe-key", r"\b[sr]k_live_[0-9A-Za-z]{20,}\b"),
        ("private-key", r"-----BEGIN (?:RSA |EC |DSA |OPENSSH |PGP |ENCRYPTED )?PRIVATE KEY(?: BLOCK)?-----"),
        ("jwt", r"\beyJ[A-Za-z0-9_\-]{10,}\.eyJ[A-Za-z0-9_\-]{10,}\.[A-Za-z0-9_\-]{10,}\b"),
        ("url-credentials", r"\b[a-z][a-z0-9+.\-]*://[^\s:/@]+:([^\s:/@]{6,})@[^\s/]+"),
        ("generic-assignment",
         r"""(?i)\b[\w.\-]*(?:api[_-]?key|secret|passwd|password|token|access[_-]?key|private[_-]?key)"""
         r"""[\w.\-]*\s*[:=]\s*['"]?([A-Za-z0-9_\-/+=.~!@#$%^&*]{16,})['"]?"""),
    ]
]
ENTROPY_RULES = {"generic-assignment", "openai-key"}
PLACEHOLDERS = (
    "example", "changeme", "change_me", "your_", "your-", "yourkey", "xxxx", "placeholder",
    "dummy", "fake", "sample", "redacted", "<", ">", "${", "{{", "****", "os.environ", "getenv",
)
ALLOW_MARK = re.compile(r"secret-guard:\s*allow|pragma:\s*allowlist\s+secret", re.I)

# --- bash heuristics
NO_VERIFY = re.compile(
    r"git\s+(?:-\S+\s+)*(?:commit|push)\b[^;&|\n]*\s(?:--no-verify|-[a-zA-Z]*n[a-zA-Z]*)(?=\s|$)|core\.hooksPath"
)
ENV_DUMP = re.compile(
    r"(?:^|[;&|(]\s*)(?:printenv|env|export\s+-p|declare\s+-x|set)\s*(?:$|[;&|>)])|/proc/[\w$/*]+/environ"
)
ECHO_SECRET = re.compile(
    r"\b(?:echo|printf|print)\b[^;&|\n]*\$\{?\w*(?:KEY|TOKEN|SECRET|PASSW(?:OR)?D|CREDENTIAL)", re.I
)
SENS_REF = re.compile(
    r"(?<![\w.\-])(?:"
    r"\.env(?:\.(?!example|sample|template)[\w.\-]+)?"
    r"|[\w./~\-]*\.(?:pem|p12|pfx|kdbx|tfstate|tfvars)"
    r"|[\w./~\-]*id_(?:rsa|ed25519|ecdsa|dsa)"
    r"|[\w./~\-]*\.(?:ssh|aws|gnupg|kube|azure)/"
    r"|[\w./~\-]*(?:\.netrc|\.pgpass|\.pypirc|\.git-credentials|\.credentials\.json)"
    r")(?![\w\-.])"
)
READ_VERBS = re.compile(
    r"(?:^|[\s;&|(])(?:cat|less|more|head|tail|bat|nl|tac|strings|xxd|od|base64|grep|egrep|rg|ag|awk|sed|"
    r"cut|sort|cp|mv|scp|rsync|tar|zip|7z|curl|wget|openssl|diff)(?=\s)"
)
NET_TOOL = re.compile(r"(?:^|[;&|(]\s*|\s)(?:curl|wget)\s")
UPLOAD_FLAG = re.compile(
    r"\s(?:-d|--data(?:-[\w]+)*|-F|--form(?:-string)?|-T|--upload-file|--json|--post-data|--post-file|"
    r"--body-data|--body-file|-X\s*(?:POST|PUT|PATCH))(?=[\s=@'\"]|$)"
)
EXFIL_BIN = re.compile(r"(?:^|[;&|(]\s*)(?:sudo\s+)?(?:nc|ncat|netcat|socat|telnet|scp|sftp|ftp|tftp)\s")
RSYNC_REMOTE = re.compile(r"\brsync\b[^;&|\n]*\s(?:[\w.\-]+@)?[\w.\-]+:\S")
PUBLISH = re.compile(
    r"\b(?:git\s+push|gh\s+(?:gist|release|repo\s+create)|twine\s+upload|uv\s+publish|npm\s+publish|"
    r"docker\s+push|huggingface-cli\s+upload|hf\s+upload|aws\s+s3\s+(?:cp|sync|mv)|gsutil\s+(?:cp|rsync|mv)|"
    r"az\s+storage)\b"
)
INLINE_NET = re.compile(
    r"requests\.(?:post|put|patch)|httpx\.(?:post|put|patch)|urllib\.request\.urlopen|socket\.socket|aiohttp"
)

# --------------------------------------------------------------------------- helpers


class Finding(NamedTuple):
    rule: str
    where: str
    line: int
    preview: str

    def __str__(self) -> str:
        loc = f"{self.where}:{self.line}" if self.line else self.where
        return f"[{self.rule}] {loc} ({self.preview})"


def entropy(s: str) -> float:
    n = len(s)
    return -sum(c / n * math.log2(c / n) for c in (s.count(ch) for ch in set(s))) if n else 0.0


def redact(v: str) -> str:
    return f"{v[:4]}..., {len(v)} chars"


def strings(obj, skip: tuple[str, ...] = ("old_string",), depth: int = 0) -> Iterable[str]:
    if depth > 8:
        return
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if k not in skip:
                yield from strings(v, skip, depth + 1)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            yield from strings(v, skip, depth + 1)


def scan_secrets(text: str, where: str = "input") -> list[Finding]:
    found: list[Finding] = []
    for i, line in enumerate(text[:MAX_SCAN].splitlines(), 1):
        if ALLOW_MARK.search(line):
            continue
        for rule, rx in SECRET_RULES:
            for m in rx.finditer(line):
                whole = m.group(0)
                val = m.group(1) if rx.groups else whole
                if any(p in whole.lower() for p in PLACEHOLDERS):
                    continue
                if rule in ENTROPY_RULES and (entropy(val) < 3.5 or not re.search(r"\d", val)):
                    continue
                found.append(Finding(rule, where, i, redact(val)))
    # one finding per (line, value): e.g. an sk-ant key also matches the generic openai rule
    unique = {(f.where, f.line, f.preview): f for f in reversed(found)}
    return list(reversed(list(unique.values())))


def luhn(digits: str) -> bool:
    total, alt = 0, False
    for ch in reversed(digits):
        d = int(ch)
        if alt:
            d = d * 2 - 9 if d * 2 > 9 else d * 2
        total += d
        alt = not alt
    return total % 10 == 0


CC_RX = re.compile(r"\b(?:\d[ -]?){13,19}\b")
SSN_RX = re.compile(r"\b(?!000|666|9\d\d)\d{3}-(?!00)\d{2}-(?!0000)\d{4}\b")


def scan_pii(text: str, where: str) -> list[Finding]:
    found = []
    for i, line in enumerate(text[:MAX_SCAN].splitlines(), 1):
        for m in CC_RX.finditer(line):
            d = re.sub(r"\D", "", m.group(0))
            if 13 <= len(d) <= 19 and d[0] in "3456" and luhn(d):
                found.append(Finding("credit-card-number", where, i, f"{d[:4]}..., {len(d)} digits"))
        for m in SSN_RX.finditer(line):
            found.append(Finding("us-ssn", where, i, "***-**-****"))
    return found


IBAN_RX = re.compile(r"\b[A-Z]{2}\d{2}(?: ?[A-Z0-9]{4}){3,7}(?: ?[A-Z0-9]{1,3})?\b")
EMAIL_RX = re.compile(r"\b[\w.+\-]+@(?!example\.|localhost)[A-Za-z0-9\-]+(?:\.[A-Za-z0-9\-]+)*\.[A-Za-z]{2,}\b")
ALLOW_TAG = re.compile(r"\[allow-(secret|pii|all)\]", re.I)


def iban_ok(raw: str) -> bool:
    v = raw.replace(" ", "")
    if not 15 <= len(v) <= 34:
        return False
    num = "".join(str(int(c, 36)) for c in v[4:] + v[:4])
    return int(num) % 97 == 1


def scan_prompt_pii(text: str, where: str) -> list[Finding]:
    """Stricter PII set for what the user types: also emails and IBANs."""
    found = scan_pii(text, where)
    for i, line in enumerate(text[:MAX_SCAN].splitlines(), 1):
        for m in IBAN_RX.finditer(line):
            if iban_ok(m.group(0)):
                found.append(Finding("iban", where, i, m.group(0)[:4] + "..."))
        for m in EMAIL_RX.finditer(line):
            found.append(Finding("email", where, i, redact(m.group(0))))
    return found


def read_file_text(path: str) -> str | None:
    """Text of a file (first+last 1 MiB if larger); None if missing, binary or unreadable."""
    try:
        pp = pathlib.Path(path).expanduser()
        if not pp.is_file():
            return None
        with pp.open("rb") as fh:
            head = fh.read(1 << 20)
            if b"\0" in head[:8192]:
                return None
            tail = b""
            if pp.stat().st_size > 2 << 20:
                fh.seek(-(1 << 20), os.SEEK_END)
                tail = fh.read()
        return (head + b"\n" + tail).decode(errors="ignore")
    except OSError:
        return None


def files_to_be_read(tool: str, ti: dict, cmd: str) -> list[str]:
    """Files this tool call is about to expose to the model."""
    if tool in ("Read", "NotebookRead"):
        return [v for v in (ti.get("file_path"), ti.get("notebook_path")) if isinstance(v, str)]
    if tool == "Grep":
        return [v for v in (ti.get("path"),) if isinstance(v, str)]
    if tool == "Bash" and cmd and READ_VERBS.search(cmd):
        try:
            toks = shlex.split(cmd)
        except ValueError:
            toks = cmd.split()
        return [t for t in toks if not t.startswith("-") and ("/" in t or pathlib.Path(t).is_file())]
    return []


def is_template(path: str) -> bool:
    return bool(path) and pathlib.PurePosixPath(path.replace("\\", "/")).name.endswith(TEMPLATE_SUFFIXES)


def is_sensitive_path(path: str) -> bool:
    if not path or is_template(path):
        return False
    pp = pathlib.PurePosixPath(path.replace("\\", "/"))
    if any(fnmatch.fnmatch(pp.name, g) for g in SENSITIVE_GLOBS):
        return True
    return any(part in SENSITIVE_DIRS for part in pp.parts)


def host_allowed(h: str) -> bool:
    return any(h == d or h.endswith("." + d) for d in NET_ALLOW)


def log(event: str, tool: str, findings: list, action: str) -> None:
    try:
        LOG.parent.mkdir(parents=True, exist_ok=True)
        rec = {
            "ts": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
            "event": event, "tool": tool, "action": action, "findings": [str(f) for f in findings],
        }
        with LOG.open("a") as fh:
            fh.write(json.dumps(rec) + "\n")
    except OSError:
        pass


# --------------------------------------------------------------------------- bash checks


def check_bash(cmd: str) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    if NO_VERIFY.search(cmd):
        out.append(("deny", "Bypassing git hooks (--no-verify / core.hooksPath) is not allowed. Fix the finding instead."))
    if ENV_DUMP.search(cmd) or ECHO_SECRET.search(cmd):
        out.append(("deny", "Dumping environment variables / secret variables into the transcript is not allowed."))
    if SENS_REF.search(cmd) and READ_VERBS.search(cmd):
        out.append(("deny", "Command reads or copies a sensitive file (.env, keys, credentials). The user must handle it manually."))
    if EXFIL_BIN.search(cmd):
        out.append(("deny", "Raw network / remote-copy tools (nc, scp, sftp, ...) are blocked."))
    if RSYNC_REMOTE.search(cmd):
        out.append(("ask", "rsync to a remote host: confirm no data leaves the machine."))
    if NET_TOOL.search(cmd) and UPLOAD_FLAG.search(cmd):
        hosts = [h.lower() for h in re.findall(
            r"\b[a-z][a-z0-9+.\-]*://(?:[^/\s@'\"]*@)?([^/\s:'\"?#]+)", cmd, re.I)]
        if hosts and not all(host_allowed(h) for h in hosts):
            bad = ", ".join(sorted({h for h in hosts if not host_allowed(h)}))
            out.append(("deny", f"Uploading data to a non-allowlisted host ({bad}). Add it to NET_ALLOW if it is trusted."))
        elif not hosts:
            out.append(("ask", "Data upload with an unknown destination host: confirm."))
    if PUBLISH.search(cmd):
        out.append(("ask", "This publishes/pushes data off the machine (git push, upload, publish): confirm."))
    if INLINE_NET.search(cmd):
        out.append(("ask", "Inline network call in a command: confirm no data is being sent out."))
    return out


# --------------------------------------------------------------------------- hook handlers


def pre_tool_use(p: dict) -> int:
    tool = p.get("tool_name", "")
    ti = p.get("tool_input") or {}
    decisions: list[tuple[str, str]] = []
    findings: list[Finding] = []

    for key in ("file_path", "notebook_path", "path"):
        v = ti.get(key)
        if isinstance(v, str) and is_sensitive_path(v):
            decisions.append(("deny", f"'{v}' is a sensitive file (credentials/keys). The user must edit or read it manually."))

    cmd = ti.get("command", "") if tool == "Bash" else ""
    if cmd:
        decisions += check_bash(cmd)

    for fpath in dict.fromkeys(files_to_be_read(tool, ti, cmd)):
        text = read_file_text(fpath)
        if text is None:
            continue
        hits = scan_secrets(text, fpath) + scan_pii(text, fpath)
        if hits:
            findings += hits
            decisions.append(("deny", f"'{fpath}' contains sensitive data that would be sent to the model: " +
                              "; ".join(map(str, hits[:3])) + ". Redact it first or have the user handle it."))

    if not is_template(ti.get("file_path", "") or ""):
        for s in strings(ti):
            findings += scan_secrets(s, f"{tool} input")
    if findings:
        decisions.append(("deny", "Secret detected in tool input: " + "; ".join(map(str, findings[:3])) +
                          ". Use an environment variable or secret manager instead of inlining it."))

    outbound = tool in ("WebFetch", "WebSearch") or tool.startswith("mcp__") or (cmd and NET_TOOL.search(cmd))
    if outbound:
        pii = [f for s in strings(ti) for f in scan_pii(s, f"{tool} input")]
        if pii:
            decisions.append(("ask", "Possible PII (card/SSN numbers) in an outbound request: " +
                              "; ".join(map(str, pii[:3]))))
            findings += pii

    if not decisions:
        return 0
    level = "deny" if any(lv == "deny" for lv, _ in decisions) else "ask"
    reason = "secret-guard: " + " | ".join(dict.fromkeys(r for _, r in decisions))
    log("PreToolUse", tool, findings or [Finding("policy", tool, 0, reason[:60])], level)
    print(json.dumps({"hookSpecificOutput": {
        "hookEventName": "PreToolUse",
        "permissionDecision": level,
        "permissionDecisionReason": reason,
    }}))
    return 0


def post_tool_use(p: dict) -> int:
    tool = p.get("tool_name", "")
    ti = p.get("tool_input") or {}
    found: list[Finding] = []
    for s in strings(p.get("tool_response"), skip=()):
        found += scan_secrets(s, f"{tool} output")
    fp = ti.get("file_path") or ti.get("notebook_path")
    if tool in ("Write", "Edit", "MultiEdit", "NotebookEdit") and fp and not is_template(fp):
        try:
            found += scan_secrets(pathlib.Path(fp).read_text(errors="ignore"), fp)
        except OSError:
            pass
    found = list(dict.fromkeys(found))
    if not found:
        return 0
    log("PostToolUse", tool, found, "warn")
    print(
        "secret-guard: possible secret(s) in " + tool + " result/file: " + "; ".join(map(str, found[:5])) +
        "\nTreat as compromised. Do NOT repeat, copy, log, commit or send the value anywhere. "
        "Tell the user so it can be rotated, and move it to an environment variable or secret manager.",
        file=sys.stderr,
    )
    return 2


def prompt_submit(p: dict) -> int:
    prompt = p.get("prompt", "")
    tags = ALLOW_TAG.findall(prompt)
    allow = tags[-1].lower() if tags else ""  # last tag wins
    if allow == "all":
        return 0
    found: list[Finding] = []
    if allow != "secret":
        found += scan_secrets(prompt, "prompt")
    if allow != "pii":
        found += scan_prompt_pii(prompt, "prompt")
    if not found:
        return 0
    log("UserPromptSubmit", "-", found, "block")
    print("secret-guard: prompt blocked, it appears to contain sensitive data: " + "; ".join(map(str, found[:5])) +
          "\nRemove or redact it (rotate it if it is a real secret), then resend."
          "\nTo send it anyway, add [allow-secret] (secrets), [allow-pii] (PII) or [allow-all] to the prompt.",
          file=sys.stderr)
    return 2


# --------------------------------------------------------------------------- git pre-commit


def git(*args: str) -> str:
    return subprocess.run(["git", "-c", "core.quotepath=off", *args], capture_output=True, text=True).stdout


def scan_staged() -> int:
    problems: list[str] = []
    for n in filter(None, git("diff", "--cached", "--name-only", "--diff-filter=ACMR", "-z").split("\0")):
        if is_sensitive_path(n):
            problems.append(f"{n}: sensitive file staged (credentials/keys)")
        if pathlib.PurePosixPath(n).suffix.lower() in DATA_EXT:
            size = git("cat-file", "-s", f":{n}").strip()
            if size.isdigit() and int(size) > MAX_DATA_MB * 1e6:
                problems.append(f"{n}: data/model file is {int(size) / 1e6:.1f} MB (> {MAX_DATA_MB} MB). "
                                "Use DVC / git-lfs / object storage, or raise SECRET_GUARD_MAX_DATA_MB.")
    current, lineno = None, 0
    for line in git("diff", "--cached", "-U0", "--no-color", "--diff-filter=ACMR").splitlines():
        if line.startswith("+++ "):
            current = line[6:] if line.startswith("+++ b/") else None
            continue
        m = re.match(r"@@ -\S+ \+(\d+)", line)
        if m:
            lineno = int(m.group(1))
            continue
        if line.startswith("+") and current:
            if not is_template(current):
                problems += [str(f._replace(line=lineno)) for f in scan_secrets(line[1:], current)]
            lineno += 1
    if problems:
        log("pre-commit", "git", [Finding("staged", "git", 0, p[:80]) for p in problems], "block")
        print("secret-guard: commit blocked\n  " + "\n  ".join(problems) +
              "\nSuppress a false positive with a 'secret-guard: allow' comment on that line.", file=sys.stderr)
        return 1
    return 0


def main() -> int:
    if "--staged" in sys.argv[1:]:
        return scan_staged()
    try:
        payload = json.load(sys.stdin)
    except Exception:
        return 0
    try:
        event = payload.get("hook_event_name")
        if event == "PreToolUse":
            return pre_tool_use(payload)
        if event == "PostToolUse":
            return post_tool_use(payload)
        if event == "UserPromptSubmit":
            return prompt_submit(payload)
    except Exception as exc:  # never crash the session because of the guard
        print(f"secret-guard internal error: {exc}", file=sys.stderr)
        return 2 if STRICT else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
