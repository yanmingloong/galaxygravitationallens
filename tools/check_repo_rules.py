#!/usr/bin/env python3
"""Repository meta-rules: does the ignore/attributes setup actually work?

Two failures this catches, both of the kind that never raise an error when made:

1. **Allowlist without `!*/`.**  A `.gitignore` that starts with `*` (allowlist)
   but never re-enables directory traversal silently disables every `!*.py`-style
   rule: git cannot descend into an excluded directory, so nothing can be
   re-included from it.  The repo looks fine (`git status` clean) while new data
   quietly becomes trackable.

2. **`*.csv` written as `text`.**  CSV/TSV/DAT files in this project are hashed
   into idempotency keys (line-list md5, benchmark tables).  Letting git
   normalise their line endings changes bytes, so the same input file produces a
   different hash and every rerun is judged "the input changed".  The attribute
   must be `-text`.

Policy on repositories that have not migrated to an allowlist yet: a blacklist
`.gitignore` only WARNS (migration is optional).  Once a repo calls itself an
allowlist, it is held to the allowlist rules.

Usage
    python tools/check_repo_rules.py --root .          # human readable
    python tools/check_repo_rules.py --root . --json   # machine readable
Exit code 0 = pass (warnings allowed), 1 = at least one FAIL.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

HASHED_EXT = ("*.csv", "*.tsv", "*.dat")


def read_lines(path):
    if not os.path.isfile(path):
        return []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        return [line.rstrip("\n") for line in fh]


def check_gitignore(root):
    """Allowlist integrity: first effective line `*` requires a `!*/` traversal rule."""
    path = os.path.join(root, ".gitignore")
    body = [x.strip() for x in read_lines(path)]
    body = [x for x in body if x and not x.startswith("#")]
    if not body:
        return [], ["no .gitignore: nothing keeps data out of the repo"]
    if body[0] != "*":
        return [], ["not an allowlist (first rule is `%s`); migration is optional "
                    "but data types are then guarded only by name" % body[0]]
    if not any(x in ("!*/", "!**/") for x in body):
        return [".gitignore starts with `*` but has no `!*/`: type rules cannot "
                "take effect (git never descends into an excluded directory)"], []
    return [], []


def check_gitattributes(root):
    """Hashed inputs must stay byte-exact: `*.csv` must be `-text`, never `text`."""
    path = os.path.join(root, ".gitattributes")
    bad, warn = [], []
    lines = read_lines(path)
    if not lines:
        return [], ["no .gitattributes: line endings and binary types are unmanaged"]
    hashed = []
    for raw in lines:
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        hashed_now = s.startswith(HASHED_EXT) and "text" in s and "-text" not in s
        if hashed_now:
            bad.append("`.gitattributes` normalises a hashed input: `%s` (should be `-text`)" % s)
        elif s.startswith(HASHED_EXT) and "-text" in s:
            hashed.append(s)
    if not hashed and not bad:
        warn.append("no `-text` rule for CSV/TSV/DAT: add one if any of them feed an idempotency key")
    return bad, warn


def main(argv=None):
    ap = argparse.ArgumentParser(description="Check .gitignore/.gitattributes meta-rules.")
    ap.add_argument("--root", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    help="repository root (default: parent of tools/)")
    ap.add_argument("--json", action="store_true", help="machine-readable output")
    args = ap.parse_args(argv)

    root = os.path.abspath(args.root)
    fails, warns = [], []
    for fn in (check_gitignore, check_gitattributes):
        f, w = fn(root)
        fails += f
        warns += w

    if args.json:
        print(json.dumps({"root": root, "fail": fails, "warn": warns}, ensure_ascii=False, indent=2))
    else:
        for m in fails:
            print("  [FAIL] %s" % m)
        for m in warns:
            print("  [warn] %s" % m)
        if not fails and not warns:
            print("  [ok]   .gitignore/.gitattributes meta-rules hold")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
