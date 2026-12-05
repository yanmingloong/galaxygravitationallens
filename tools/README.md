# Path guards — find, list, and rewrite hard-coded local paths

Five small, dependency-free scripts (stdlib only) that turn two conventions —
"don't hard-code paths" and "the ignore/attributes setup must actually work" —
into executable gates. They were written while cleaning 579
hard-coded paths out of a 47 GB research project, and are kept here so the same code
can be pointed at any repository.

| Script | What it does | Exit code |
|---|---|---|
| `check_paths.py` | Audits a tree: **A** hard-coded local paths (`/mnt/...`, `/home/<user>`, `C:\Users\...`) → ERROR in code, WARN in docs; **B** multi-level `../../` jumps → WARN; **C** cross-repo references that bypass an env var → WARN | 0 clean / 1 new findings / 2 error |
| `path_debt_report.py` | Classifies every A-class hit into batches (S1–S9: project root, `.slurm`, cluster home, old workdir, conda interpreter, …) and emits a CSV worklist | 0 |
| `path_rewrite.py` | Rewrites project-root literals into `P("rel")` (or `EXPR / "rel"` with `--base/--expr`). Dry-run by default, per-line log, runs `py_compile`, checks undefined names and bootstrap order | 0 / 1 |
| `check_names.py` | Static check for module-level *use before binding* — the `NameError` class that `py_compile` cannot see (a bootstrap import inserted at the bottom of a file) | 0 clean / 1 used-before-binding |
| `check_repo_rules.py` | Meta-rules for `.gitignore`/`.gitattributes`: an allowlist (`*` first) without `!*/` silently disables every type rule; `*.csv` written as `text` instead of `-text` breaks content-hash idempotency keys | 0 pass / 1 fail |

## Usage

```bash
# audit a tree (default root = parent of this directory)
python tools/check_paths.py --root /path/to/project

# adopt gradually: record the existing debt once, then only fail on NEW findings
python tools/check_paths.py --root /path/to/project --write-baseline
python tools/check_paths.py --root /path/to/project --baseline      # CI / pre-commit

# what is the debt made of? batch it
python tools/path_debt_report.py --root /path/to/project --csv debt.csv
python tools/path_debt_report.py --root /path/to/project --batch S1

# rewrite (dry-run first; --apply to write)
python tools/path_rewrite.py --root /path/to/project --batch S1 --dry-run
python tools/path_rewrite.py --root /path/to/project --batch S1 --filter 'plot|check' --apply
python tools/path_rewrite.py --base /home/clusteruser --expr CLUSTER_HOME --apply   # other bases

# names: catch use-before-binding (exclude vendored trees to keep the exit code meaningful)
python tools/check_names.py --root /path/to/project --exclude '*learning*' --exclude '*vendor*'

# repository meta-rules (also part of the pre-commit hook)
python tools/check_repo_rules.py --root .          # [ok] / [warn] / [FAIL]
python tools/check_repo_rules.py --root . --json
```

## Conventions the gate encodes

- **Package resources** — `Path(__file__).parent / ...` (the only form that survives a move).
- **In-project data** — one `projroot.py` with `ROOT` (env-overridable) and `P("rel")`; never `../../`.
- **Cross-repo / cross-disk** — env var or explicit argument, never a relative path.
- **Exemptions must be visible and justified**: inline `# path-ok: reason`, directory-level
  `.pathignore` (one glob per line, `#` starts a reason), and `#SBATCH` lines are skipped
  automatically because `sbatch` does not expand variables.

## The two mistakes this tooling was born from

1. `Path("root/A/")` drops the trailing slash, so `base + name` silently becomes `A` + `name`.
   `path_rewrite.py` detects the trailing slash and re-appends `str(P(...)) + "/"`.
2. A bootstrap import inserted after "the last import in the file" lands below the code that
   uses it whenever a later `import` exists (e.g. a hand-added `import os` near the bottom).
   `check_names.py` catches it statically; `py_compile` does not.

## Optional: make it a commit gate

The hook lives in `tools/git-hooks/pre-commit` (git does not version `.git/hooks`, so it needs one copy
inside the repo). Install once per clone:

```bash
cp tools/git-hooks/pre-commit .git/hooks/pre-commit && chmod +x .git/hooks/pre-commit
```

It runs three things — `check_paths.py --baseline` (fails only on **new** findings; existing debt is
recorded in `.path_baseline.json`), `check_names.py --files` on the staged `.py` files only, and
`check_repo_rules.py` (allowlist needs `!*/`; `*.csv` must be `-text`) — so a commit costs about a
second. The third one prints a `[warn]` for repositories still on a blacklist `.gitignore` and only
fails once a repo calls itself an allowlist, so adopting it is not a cliff.
`git commit --no-verify` bypasses it — that is self-deception, not a fix.
