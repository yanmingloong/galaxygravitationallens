#!/usr/bin/env python
"""检查项目内的路径写法：硬编码本机路径、多层相对跳转、绕过环境变量的跨仓引用。

为什么要有这个脚本
------------------
2026-12-03 把 `galaxygravitationallens` 从 `GalaxyGravLens/` 搬到 `ResearchProjects/` 下时，
9 个文件需要改路径，而且出现三种互不兼容的解析基准（cwd、项目根、绝对路径）。
「搬一次改九处」不是文件数量的问题，是**约定没有判据**。这个脚本把约定变成可执行判据。

三类规则
--------
A  硬编码本机路径（ERROR）：`/mnt/d/...`、`/home/<user>`、`C:\\Users\\...`
   代码里出现即报错——换机器、换目录、共享出去都会断。
B  多层相对跳转（WARN）：出现 `../../` 及以上的相对路径。
   它依赖「本文件在第几层」，目录一动就静默指向别处。
C  绕过环境变量的跨仓引用（WARN）：代码里直接出现兄弟仓库名
   （galaxygravitationallens / Spectroscopy），而不是通过环境变量取根。

豁免
----
同一行加 `# path-ok: <理由>` 即可豁免（理由必填，便于审计）。文档里的示例路径
（`*.md`）默认按 WARN 处理，可用 `--strict-docs` 升为 ERROR。

用法
----
    python tools/check_paths.py                     # 扫描默认根，打印报告
    python tools/check_paths.py --root . --json out.json
    python tools/check_paths.py --write-baseline     # 记录当前存量到 .path_baseline.json
    python tools/check_paths.py --baseline           # 只报新增（与基线的差集）
    python tools/check_paths.py --strict-docs        # 文档也按 ERROR

退出码：0 = 无 ERROR；1 = 有 ERROR；2 = 参数/路径错误。
"""
from __future__ import annotations

import argparse
import fnmatch
import json
import os
import re
import sys
from collections import Counter, defaultdict

# ---------------------------------------------------------------- 扫描范围

TEXT_EXT = {".py", ".sh", ".slurm", ".md", ".yaml", ".yml", ".toml", ".cfg", ".ini", ".cff"}
SKIP_DIRS = {".git", "__pycache__", ".pytest_cache", "_archive", "node_modules",
             ".ipynb_checkpoints", ".mypy_cache", ".ruff_cache"}
# 检查器自己的 docstring 里必须出现坏写法示例，跳过自身
SKIP_FILES = {"check_paths.py"}
MAX_BYTES = 1_000_000

# ---------------------------------------------------------------- 规则

PAT_MACHINE = re.compile(
    r"(/mnt/[a-z]/|/home/(?!\$\{?HOME)[a-z_][a-z0-9_]*/|[A-Za-z]:\\{1,2}Users\\{1,2}[^\\\s\"']+)"
)
PAT_UPDIRS = re.compile(r"(?:\.\./){2,}|(?:\.\.\\){2,}")
SIBLING_REPOS = ("galaxygravitationallens", "Spectroscopy")
PAT_SIBLING = re.compile(r"(?<![A-Za-z0-9_])(?:\.\./)*(%s)/" % "|".join(SIBLING_REPOS))
# 「已走环境变量」的判据只看环境变量语法本身；如果把仓库名也当提示，规则 C 就永远不会报。
ENV_HINT = re.compile(r"environ|getenv|\$\{?[A-Z][A-Z0-9_]{2,}|[A-Z][A-Z0-9_]{3,}_ROOT|GALAXYLENS_PKG_ROOT")
ALLOW = re.compile(r"#\s*path-ok:\s*\S+|<!--\s*path-ok:\s*\S+\s*-->")
# 文件级豁免：专门讲路径的文档（清单/审计报告）整篇跳过
ALLOW_FILE = re.compile(r"path-ok-file:\s*\S+")

# 文档里允许出现路径示例：这些前缀是「说明性路径」，不算硬编码
DOC_EXAMPLE_OK = ("/mnt/d/HermesAgent", "C:\\Users")



def docstring_lines(path):
    """行号集合：属于模块/函数/类 docstring 的行（这些行里的路径只是说明，不是代码）。"""
    try:
        import io
        import tokenize

        lines = set()
        last_end = None
        with open(path, "rb") as fh:
            for tok in tokenize.tokenize(fh.readline):
                if tok.type == tokenize.STRING:
                    # 单独成句的字符串 = docstring：前一个有效 token 是 NEWLINE/INDENT/DEDENT
                    if last_end in {None, tokenize.ENCODING, tokenize.NEWLINE,
                                   tokenize.INDENT, tokenize.DEDENT}:
                        lines.update(range(tok.start[0], tok.end[0] + 1))
                if tok.type not in (tokenize.COMMENT, tokenize.NL, tokenize.ENCODING):
                    last_end = tok.type
        return lines
    except Exception:
        return set()


IGNORED_FILES: list = []          # 被 .pathignore 跳过的文件（用于报告，保持透明）
SBATCH_LINES: list = []           # #SBATCH 里的路径：sbatch 不展开变量，物理上无法参数化


def _load_ignore(root):
    """读 <root>/.pathignore：每行一个 glob（`#` 后为理由），逐条可审计。"""
    path = os.path.join(root, ".pathignore")
    pats = []
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                line = line.split("#")[0].strip()
                if line:
                    pats.append(line)
    return pats


def iter_files(root):
    pats = _load_ignore(root)
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS and not d.startswith("KOA_")]
        for name in filenames:
            ext = os.path.splitext(name)[1].lower()
            if ext not in TEXT_EXT or name in SKIP_FILES:
                continue
            rel = os.path.relpath(os.path.join(dirpath, name), root).replace(os.sep, "/")
            if any(fnmatch.fnmatch(rel, pat) for pat in pats):
                IGNORED_FILES.append(rel)
                continue
            path = os.path.join(dirpath, name)
            try:
                if os.path.getsize(path) > MAX_BYTES:
                    continue
            except OSError:
                continue
            yield path


def _code_part(line, ext):
    """去掉行尾注释：规则 C 只关心代码里真的拿仓库名当路径的地方，注释里的说明不算。"""
    if ext not in (".py", ".sh", ".slurm", ".toml", ".cfg", ".ini", ".yaml", ".yml"):
        return line
    out, quote = [], None
    for ch in line:
        if quote:
            out.append(ch)
            if ch == quote:
                quote = None
            continue
        if ch in "\"'":
            quote = ch
            out.append(ch)
            continue
        if ch == "#":
            break
        out.append(ch)
    return "".join(out)


def _in_url(code, pos):
    """匹配点是否属于 URL（回看到最近的引号/空白/括号，看这一段里有没有 ://）。"""
    j = pos
    while j > 0 and code[j - 1] not in "\"' \t(=":
        j -= 1
    return "://" in code[j:pos]


def check_file(path, root, strict_docs):
    ext = os.path.splitext(path)[1].lower()
    is_doc = ext in (".md", ".cff")
    rel = os.path.relpath(path, root).replace(os.sep, "/")
    findings = []
    skip_lines = docstring_lines(path) if ext == ".py" else set()
    try:
        with open(path, encoding="utf-8", errors="ignore") as fh:
            head = "".join(fh.readline() for _ in range(5))
            if ALLOW_FILE.search(head):
                return []
            fh.seek(0)
            for lineno, line in enumerate(fh, 1):
                if ALLOW.search(line) or len(line) > 400 or lineno in skip_lines:
                    continue
                # SLURM 指令由 sbatch 在 shell 之前解析，不展开 $HOME / ${VAR}，
                # 因此 #SBATCH --output/--error 里的绝对路径无法参数化（物理限制，不是疏忽）
                if line.lstrip().startswith("#SBATCH"):
                    if PAT_MACHINE.search(line):
                        SBATCH_LINES.append("%s:%d" % (rel, lineno))
                    continue
                stripped = line.strip()

                if PAT_MACHINE.search(line):
                    severity = ("WARN" if is_doc else "ERROR") if not strict_docs else "ERROR"
                    # 文档里的「示例路径」不算错
                    if is_doc and any(tok in line for tok in ("/path/to", "example", "例如", "示例")):
                        severity = None
                    if severity:
                        findings.append((severity, "A 硬编码本机路径", lineno,
                                         PAT_MACHINE.search(line).group(0), stripped))

                m = PAT_UPDIRS.search(line)
                if m:
                    findings.append(("WARN", "B 多层相对跳转", lineno, m.group(0), stripped))

                code = _code_part(line, ext)
                m = PAT_SIBLING.search(code) if not is_doc else None
                if m and not ENV_HINT.search(code) and not _in_url(code, m.start()):
                    findings.append(("WARN", "C 跨仓引用未走环境变量", lineno, m.group(0), stripped))
    except OSError:
        return []
    return [(sev, rule, rel, lineno, token, text) for sev, rule, lineno, token, text in findings]


def main(argv=None):
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=here, help="扫描根（默认：本脚本所在项目的上一层）")
    ap.add_argument("--json", dest="json_out", default=None, help="把报告写成 JSON")
    ap.add_argument("--strict-docs", action="store_true", help="文档里的硬编码路径也算 ERROR")
    ap.add_argument("--write-baseline", action="store_true", help="把当前存量写成基线文件")
    ap.add_argument("--baseline", action="store_true", help="只报告基线与当前的差集（新增项）")
    ap.add_argument("--quiet", action="store_true", help="只打印统计")
    args = ap.parse_args(argv)

    root = os.path.abspath(args.root)
    IGNORED_FILES.clear()
    SBATCH_LINES.clear()
    if not os.path.isdir(root):
        print("不是目录: %s" % root, file=sys.stderr)
        return 2
    baseline_file = os.path.join(root, ".path_baseline.json")
    baseline = set()
    if args.baseline and os.path.isfile(baseline_file):
        baseline = set(json.load(open(baseline_file)))

    results = []
    for path in iter_files(root):
        results.extend(check_file(path, root, args.strict_docs))

    def key(item):
        sev, rule, rel, lineno, token, _ = item
        return "%s|%s|%s" % (rel, lineno, token)

    if args.write_baseline:
        json.dump(sorted({key(r) for r in results}), open(baseline_file, "w"), indent=1)
        print("基线已写入 %s（%d 条存量）" % (baseline_file, len(results)))
        return 0
    if args.baseline:
        results = [r for r in results if key(r) not in baseline]

    by_rule = defaultdict(list)
    for item in results:
        by_rule[item[1]].append(item)

    if not args.quiet:
        for rule in sorted(by_rule):
            items = by_rule[rule]
            sev = "ERROR" if any(i[0] == "ERROR" for i in items) else "WARN"
            print("\n[%s] %s —— %d 处" % (sev, rule, len(items)))
            for sev_i, _, rel, lineno, token, text in items[:40]:
                print("  %-5s %s:%d  «%s»" % (sev_i, rel, lineno, token))
                print("        %s" % text[:110])
            if len(items) > 40:
                print("  … 另有 %d 处（用 --json 导出全量）" % (len(items) - 40))

    counts = Counter(r[0] for r in results)
    rule_counts = Counter(r[1] for r in results)
    files_hit = len({r[2] for r in results})
    print("\n" + "=" * 60)
    print("扫描根: %s" % root)
    print("命中: %d 处 / %d 个文件 | ERROR %d、WARN %d"
          % (len(results), files_hit, counts.get("ERROR", 0), counts.get("WARN", 0)))
    for rule, n in sorted(rule_counts.items()):
        print("  %-26s %d" % (rule, n))
    ignored = _load_ignore(root)
    print("豁免写法：同一行加 `# path-ok: 理由`；目录级见 .pathignore（%d 条规则，跳过 %d 个文件）"
          % (len(ignored), len(IGNORED_FILES)))
    if SBATCH_LINES:
        print("另有 %d 行 #SBATCH 指令含绝对路径（sbatch 不展开变量，已豁免）" % len(SBATCH_LINES))
    print("=" * 60)

    if args.json_out:
        json.dump([dict(severity=s, rule=r, file=f, line=l, token=t, text=x)
                   for s, r, f, l, t, x in results],
                  open(args.json_out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
        print("JSON: %s" % args.json_out)

    return 1 if counts.get("ERROR", 0) else 0


if __name__ == "__main__":
    sys.exit(main())
