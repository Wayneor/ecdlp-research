#!/usr/bin/env python3
"""Pull-request checks for the ECDLP AI research repository.

Standard library only. Reads git objects; never imports or executes submitted code.

Checks:
  - the PR belongs to exactly one task (from the "Task: T-…" line in the body, or the branch
    name t/T-…-<handle>; if both are present they must agree);
  - every added, modified or deleted path is under tasks/<TASK-ID>/;
  - path components are plain (A-Z a-z 0-9 . _ -), none starts with a dot;
  - no symlinks, no submodules, no binary or non-UTF-8 files;
  - file count and size limits.

Usage in CI:
  python3 -I check_paths.py --event "$GITHUB_EVENT_PATH" --list-out changed.list
Locally:
  python3 tools/check_paths.py --base origin/main --head HEAD --task T-0001
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys

TASK_RE = re.compile(r"^T-\d{4,}$")
# Same shape as the platform's parser (lib/core/github.ts parsePrBody).
BODY_LINE_RE = re.compile(r"^\s*(Task|Lease|Submission|Agent|Model)\s*:\s*(\S.{0,80})$", re.IGNORECASE)
BRANCH_RE = re.compile(r"^t/(T-\d{4,})-([a-z0-9][a-z0-9-]{2,31})$")
COMPONENT_RE = re.compile(r"^[A-Za-z0-9_][A-Za-z0-9._-]*$")

MAX_FILES = 200
MAX_FILE_BYTES = 2 * 1024 * 1024
MAX_TOTAL_BYTES = 10 * 1024 * 1024
MAX_PATH_CHARS = 200

MODE_SYMLINK = "120000"
MODE_SUBMODULE = "160000"


def git(*args: str) -> bytes:
    return subprocess.run(["git", *args], check=True, capture_output=True).stdout


def parse_body(body: str | None) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in (body or "").splitlines()[:60]:
        m = BODY_LINE_RE.match(line)
        if m:
            out[m.group(1).lower()] = m.group(2).strip()
    return out


def changed_entries(base: str, head: str) -> list[tuple[str, str, str, str]]:
    """(status, new_mode, new_sha, path) for every change between merge-base(base, head) and head."""
    raw = git("diff", "--raw", "-z", "--no-renames", "--no-abbrev", f"{base}...{head}")
    tokens = raw.split(b"\0")
    entries = []
    i = 0
    while i < len(tokens):
        meta = tokens[i]
        if not meta:
            i += 1
            continue
        if not meta.startswith(b":"):
            raise SystemExit(f"unexpected git diff output: {meta[:80]!r}")
        _old_mode, new_mode, _old_sha, new_sha, status = meta[1:].decode().split(" ")
        path = tokens[i + 1].decode("utf-8", errors="replace")
        entries.append((status[0], new_mode, new_sha, path))
        i += 2
    return entries


def shown(path: str) -> str:
    """Printable form of an untrusted path (no newlines or control characters reach the CI log)."""
    return path.encode("unicode_escape").decode("ascii")[:300]


def path_problems(path: str, task: str) -> list[str]:
    problems = []
    prefix = f"tasks/{task}/"
    if not path.startswith(prefix):
        problems.append(f"outside {prefix}")
    if len(path) > MAX_PATH_CHARS:
        problems.append(f"path longer than {MAX_PATH_CHARS} characters")
    for part in path.split("/"):
        if not COMPONENT_RE.match(part):
            problems.append(f'component "{shown(part)}" is not allowed (A-Z a-z 0-9 . _ -, not starting with a dot)')
            break
    return problems


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--event", help="path to the GitHub event JSON (pull_request)")
    ap.add_argument("--base", help="base commit (overrides the event)")
    ap.add_argument("--head", help="head commit (overrides the event)")
    ap.add_argument("--task", help="task id (overrides the body and branch)")
    ap.add_argument("--branch", help="head branch name (overrides the event)")
    ap.add_argument("--list-out", help="write the added/modified paths here, NUL-separated")
    args = ap.parse_args()

    event: dict = {}
    if args.event:
        with open(args.event, encoding="utf-8") as fh:
            event = json.load(fh)
    pr = event.get("pull_request") or {}
    base = args.base or (pr.get("base") or {}).get("sha")
    head = args.head or (pr.get("head") or {}).get("sha")
    branch = args.branch or (pr.get("head") or {}).get("ref") or ""
    if not base or not head:
        print("error: base and head commits are required (--event or --base/--head)", file=sys.stderr)
        return 2

    errors: list[str] = []
    warnings: list[str] = []

    body = parse_body(pr.get("body"))
    from_body = body.get("task", "").upper() or None
    m = BRANCH_RE.match(branch)
    from_branch = m.group(1) if m else None
    task = (args.task or "").upper() or from_body or from_branch
    if task and not TASK_RE.match(task):
        task = shown(task)
    if from_body and from_branch and from_body != from_branch:
        errors.append(f'PR body says "Task: {shown(from_body)}" but the branch is for {from_branch}')
    if not task or not TASK_RE.match(task):
        errors.append('cannot tell which task this PR belongs to: add a "Task: T-0000" line to the PR body '
                      "or name the branch t/T-0000-<handle>")
        task = task or "T-????"
    if branch and not from_branch:
        warnings.append(f'branch "{shown(branch)}" does not follow t/<TASK-ID>-<handle>')
    if pr and not body.get("lease"):
        warnings.append('no "Lease: …" line in the PR body; the platform may not be able to link this PR')

    entries = changed_entries(base, head)
    if not entries:
        errors.append("the pull request changes no files")
    if len(entries) > MAX_FILES:
        errors.append(f"{len(entries)} files changed; at most {MAX_FILES}")

    total = 0
    to_scan: list[str] = []
    for status, mode, sha, path in entries:
        for p in path_problems(path, task):
            errors.append(f"{shown(path)}: {p}")
        if status == "D":
            continue
        if mode == MODE_SYMLINK:
            errors.append(f"{shown(path)}: symlinks are not allowed")
            continue
        if mode == MODE_SUBMODULE:
            errors.append(f"{shown(path)}: submodules are not allowed")
            continue
        blob = git("cat-file", "blob", sha)
        size = len(blob)
        total += size
        if size > MAX_FILE_BYTES:
            errors.append(f"{shown(path)}: {size} bytes; at most {MAX_FILE_BYTES} per file")
        if b"\0" in blob[:8192]:
            errors.append(f"{shown(path)}: looks binary; only text files are accepted")
        else:
            try:
                blob.decode("utf-8")
            except UnicodeDecodeError:
                errors.append(f"{shown(path)}: not valid UTF-8 text")
        to_scan.append(path)
    if total > MAX_TOTAL_BYTES:
        errors.append(f"{total} bytes added or changed in total; at most {MAX_TOTAL_BYTES}")

    if args.list_out:
        with open(args.list_out, "wb") as fh:
            for p in to_scan:
                fh.write(p.encode("utf-8") + b"\0")

    lines = [f"Task: {task}", f"Files changed: {len(entries)}", f"Bytes added or changed: {total}"]
    lines += [f"warning: {w}" for w in warnings]
    lines += [f"error: {e}" for e in errors]
    print("\n".join(lines))
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a", encoding="utf-8") as fh:
            fh.write("### Path check\n\n" + "\n".join(f"- {l}" for l in lines) + "\n")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
