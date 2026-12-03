# Path guards — find, list, and rewrite hard-coded local paths

Four small, dependency-free scripts (stdlib only) that turn "don't hard-code paths"
from a convention into an executable gate. They were written while cleaning 579
hard-coded paths out of a 47 GB research project, and are kept here so the same code
can be pointed at any repository.

| Script | What it does | Exit code |
|---|---|---|
| `check_paths.py` | Audits a tree: **A** hard-coded local paths (`/mnt/...`, `/home/<user>`, `C:\Users\...`) → ERROR in code, WARN in docs; **B** multi-level `../../` jumps → WARN; **C** cross-repo references that bypass an env var → WARN | 0 clean / 1 new findings / 2 error |
| `path_debt_report.py` | Classifies every A-class hit into batches (S1–S9: project root, `.slurm`, cluster home, old workdir, conda interpreter, …) and emits a CSV worklist | 0 |
| `path_rewrite.py` | Rewrites project-root literals into `P("rel")` (or `EXPR / "rel"` with `--base/--expr`). Dry-run by default, per-line log, runs `py_compile`, checks undefined names and bootstrap order | 0 / 1 |
| `check_names.py` | Static check for module-level *use before binding* — the `NameError` class that `py_compile` cannot see (a bootstrap import inserted at the bottom of a file) | 0 clean / 1 used-before-binding |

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

It runs `check_paths.py --baseline` (fails only on **new** findings; existing debt is recorded in
`.path_baseline.json`) and `check_names.py --files` on the staged `.py` files only, so a commit costs
about a second. `git commit --no-verify` bypasses it — that is self-deception, not a fix.
