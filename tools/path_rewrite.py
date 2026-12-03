#!/usr/bin/env python
"""把写死的项目绝对路径改写成 projroot 的 P()/ROOT 表达式。

为什么做成工具而不是一次性脚本
------------------------------
S1 有 210 处、158 个文件，形态还分好几种（Path("…")、直接赋字符串、f-string、
sys.path、os.path.join 参数）。一次性敲 sed 无法处理多行字符串拼接，
改错又不留痕。这个工具：
  · 默认 dry-run，只打印计划
  · 每次替换逐条记日志（工具目录 path_rewrite.log）
  · 改完自动 py_compile 全部改动文件，编译失败立刻报告
  · 支持按文件名正则分批（先改 plot/check 类，再改拟合类）

改写规则
--------
    Path("<项目根>/A/B")        →  P("A/B")
    "<项目根>/A/B"              →  str(P("A/B"))
    f"<项目根>/A/{x}"           →  str(P(f"A/{x}"))
    sys.path.insert(0, "<项目根>/A")  →  sys.path.insert(0, str(P("A")))
    跨行拼接 "A/"  "B"          →  合并成一个 P("A/B")

项目根字面量：/mnt/d/HermesAgent/ResearchProjects/GalaxyGravLens（含无尾斜杠的形式）

用法
----
    python tools/path_rewrite.py --batch S1 --dry-run
    python tools/path_rewrite.py --batch S1 --filter 'plot|check|diag' --apply
    python tools/path_rewrite.py --batch S1 --apply
"""
from __future__ import annotations

import argparse
import ast
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_paths as cp  # noqa: E402
import path_debt_report as pdr  # noqa: E402

BASE_STR = pdr.PROJECT_ROOT      # 默认改写项目内路径；--base 可换成集群根
EXPR = "P"                       # 目标表达式：P("rel") 或 CLUSTER_HOME / "rel"


def _make_lit(base):
    return re.compile(r'(?P<pre>[fFrRbB]{0,2})(?P<q>["\'])(?P<lit>'
                      + re.escape(base) + r'(?:/[^"\']*)?)(?P=q)')


LIT = _make_lit(BASE_STR)


def _join_expr(rel: str) -> str:
    return 'P("%s")' % rel if EXPR == "P" else '%s / "%s"' % (EXPR, rel)
BOOTSTRAP_TMPL = '''# ── 路径根：唯一入口，见 tools/projroot.py ──
import sys as _sys
from pathlib import Path as _Path
for _up in _Path(__file__).resolve().parents:
    if (_up / "tools" / "projroot.py").is_file():
        _sys.path.insert(0, str(_up / "tools"))
        break
from projroot import %s  # noqa: E402'''


def insert_after_imports(text: str, block: str) -> str:
    """把 bootstrap 插在 docstring 与 `from __future__` 之后、其余代码之前。

    不能只插在"最后一个 import"之后：像
        sys.path.insert(0, "...")   ← 这行本身就是代码，会被改写用到 P
        import some_local_module
    的场景里，最后一个 import 在用法之后，P 还没定义就先用了（NameError）。
    """
    tree = ast.parse(text)
    pos = 0
    body = list(tree.body)
    if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant) \
            and isinstance(body[0].value.value, str):
        pos = body[0].end_lineno or body[0].lineno
        body = body[1:]
    for node in body:
        if isinstance(node, ast.ImportFrom) and node.module == "__future__":
            pos = max(pos, node.end_lineno or node.lineno)
        else:
            break
    lines = text.split("\n")
    return "\n".join(lines[:pos] + [""] + block.split("\n") + lines[pos:])


def _merge_continuations(text: str, end: int):
    """从位置 end 起，吃掉紧邻的字符串续行（`"A/" "B"` 隐式拼接），返回 (拼接后的内容, 新位置)。"""
    extra = ""
    pos = end
    while True:
        m = re.compile(r'[ \t]*\n?[ \t]*(?P<q>["\'])(?P<cont>[^"\']*)(?P=q)').match(text, pos)
        if not m:
            break
        # 只有当前面是完整字面量、且中间只有空白/换行时才算续行
        extra += m.group("cont")
        pos = m.end()
    return extra, pos


def undefined_names(src: str):
    """粗查未定义名字：py_compile 只查语法，抓不到 NameError（例如漏 import os）。

    收集所有"被绑定"的名字：赋值、函数参数、def/class 名、import 别名、
    with/except 的 as、global/nonlocal、推导式目标；再从 Load 里减去。
    仍会误报动态创建的名字，只用于警告，不阻断。
    """
    import ast, builtins
    try:
        tree = ast.parse(src)
    except SyntaxError:
        return []
    bound = set(dir(builtins)) | {"__file__", "__name__", "__doc__", "self", "cls"}
    for n in ast.walk(tree):
        if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store):
            bound.add(n.id)
        elif isinstance(n, ast.arg):
            bound.add(n.arg)
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            bound.add(n.name)
        elif isinstance(n, ast.alias):
            bound.add((n.asname or n.name).split(".")[0])
        elif isinstance(n, ast.ExceptHandler) and n.name:
            bound.add(n.name)
        elif isinstance(n, (ast.Global, ast.Nonlocal)):
            bound |= set(n.names)
    loaded = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load)}
    return sorted(loaded - bound)


def bootstrap_order(src: str):
    """检查 `from projroot import ...` 是否晚于其中名字的首次使用（会 NameError）。

    典型场景：bootstrap 被插到文件里某个"靠后的 import"（函数内 import、后期手工加的 import）之后，
    而文件前面已经用了 P / TINYTIM / DINOS。返回 (import 行号, 首次使用行号, 名字) 或 None。
    """
    lines = src.split("\n")
    imp, names = None, []
    for i, l in enumerate(lines):
        m = re.match(r"from projroot import (.+?)(?:\s*#.*)?$", l.strip())
        if m:
            imp = i
            names = [x.strip() for x in m.group(1).split(",") if x.strip()]
            break
    if imp is None or not names:
        return None
    for i, l in enumerate(lines[:imp]):
        code = l.split("#")[0]
        if re.search(r"\b(_up|_sys|_Path)\b", code):
            continue
        for n in names:
            if re.search(r"(?<![\w.])%s\b" % re.escape(n), code):
                return (imp + 1, i + 1, n)
    return None


def rewrite_text(text: str, base: str = None, expr: str = None):
    """返回 (新文本, 变更列表[(行号, 原文, 新文)])。"""
    global EXPR
    base = base or BASE_STR
    if expr:
        EXPR = expr
    pat = _make_lit(base)
    changes = []
    out = []
    cursor = 0
    for m in pat.finditer(text):
        if m.start() < cursor:
            continue
        pre, lit = m.group("pre"), m.group("lit")
        rel = lit[len(base):].lstrip("/")
        cont, new_end = _merge_continuations(text, m.end())
        whole = text[m.start():new_end]

        # 判断是否被 Path( 包裹（允许中间的空白与换行）：是则把 Path( 一起吃掉，
        # 避免产生 Path(P(...)) 这种嵌套
        back = text[max(0, m.start() - 40):m.start()]
        wrap = re.search(r"(?:(?:pathlib)\.)?Path\(\s*$", back)
        # 结尾斜杠必须保留：`base = "A/"` 之后常有 `base + name` 的拼接，
        # Path 会吃掉尾斜杠导致 "A"+"x" → "Ax"
        trail = (rel + cont).endswith("/")
        body = (rel + cont).rstrip("/") if trail else (rel + cont)
        arg = '%s"%s"' % (pre, body)

        if wrap:
            start = max(0, m.start() - (len(back) - wrap.start()))
            repl = ("(" + _join_expr(body)) if EXPR != "P" else "P(" + arg
        else:
            start = m.start()
            repl = "str(%s)" % _join_expr(body)   # _join_expr 自带引号：P("rel") 或 EXPR / "rel"
        if trail and not wrap:
            repl += ' + "/"'           # 显式补回尾斜杠

        line_no = text.count("\n", 0, start) + 1
        changes.append((line_no, text[start:new_end].replace("\n", " ")[:90],
                        repl.replace("\n", " ")[:90]))
        out.append(text[cursor:start])
        out.append(repl)
        cursor = new_end
    out.append(text[cursor:])
    return "".join(out), changes


def main(argv=None):
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=here)
    ap.add_argument("--batch", default="S1")
    ap.add_argument("--filter", default=None, help="只处理相对路径匹配该正则的文件")
    ap.add_argument("--apply", action="store_true", help="实际写入（默认只打印计划）")
    ap.add_argument("--dry-run", action="store_true", help="显式 dry-run（默认行为）")
    ap.add_argument("--base", default=BASE_STR, help="要替换的路径前缀（默认项目根）")
    ap.add_argument("--expr", default="P", help="目标表达式：P（项目内）或 CLUSTER_HOME（集群）")
    args = ap.parse_args(argv)

    root = os.path.abspath(args.root)
    cp.IGNORED_FILES.clear()
    targets = {}
    for path in cp.iter_files(root):
        for sev, rule, rel, lineno, token, line in cp.check_file(path, root, strict_docs=False):
            if sev != "ERROR" or not rule.startswith("A"):
                continue
            batch, _, _ = pdr.classify(rel, line, token)
            if batch != args.batch:
                continue
            if args.filter and not re.search(args.filter, rel):
                continue
            targets.setdefault(rel, []).append(lineno)

    global EXPR
    EXPR = args.expr
    print("批次 %s：%d 个文件待处理%s" % (args.batch, len(targets),
                                        "（filter=%s）" % args.filter if args.filter else ""))
    log_lines, changed, failed = [], [], []
    py = sys.executable
    for rel in sorted(targets):
        p = os.path.join(root, rel)
        try:
            text = open(p, encoding="utf-8").read()
        except OSError as exc:
            failed.append((rel, "读取失败 %s" % exc))
            continue
        new, changes = rewrite_text(text, base=args.base, expr=args.expr)
        if not changes:
            continue
        # 注意用词边界：PKG_ROOT / PAPER_FIGS 都以 P 开头，子串判断会漏掉真正的缺失
        if not re.search(r"from projroot import[^\n]*\b%s\b" % EXPR, new):
            if re.search(r"from projroot import", new):      # 已有 projroot import，追加 P
                new = re.sub(r"from projroot import ([^\n#]+)(# noqa[^\n]*)?",
                             lambda m: "from projroot import %s, %s %s"
                             % (m.group(1).strip().rstrip(","), EXPR, (m.group(2) or "")),
                             new, count=1)
            else:
                try:
                    new = insert_after_imports(new, BOOTSTRAP_TMPL % EXPR)
                except SyntaxError as exc:
                    failed.append((rel, "插入 import 失败 %s" % exc))
                    continue
        # 写完前先编译检查
        try:
            compile(new, p, "exec")
        except SyntaxError as exc:
            failed.append((rel, "改写后语法错误 %s" % exc))
            continue
        if not args.apply:
            print("\n%s  (%d 处)" % (rel, len(changes)))
            for ln, old, nw in changes:
                print("   :%-4d %s\n        → %s" % (ln, old, nw))
        else:
            open(p, "w", encoding="utf-8").write(new)
            changed.append(rel)
            for ln, old, nw in changes:
                log_lines.append("%s:%d\t%s\t→\t%s" % (rel, ln, old, nw))

    if args.apply:
        log_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "path_rewrite.log")
        with open(log_path, "a", encoding="utf-8") as fh:
            fh.write("\n# %s  batch=%s filter=%s\n" % (os.popen("date +%F_%T").read().strip(),
                                                       args.batch, args.filter))
            fh.write("\n".join(log_lines) + "\n")
        r = subprocess.run([py, "-m", "py_compile"] + [os.path.join(root, f) for f in changed],
                           capture_output=True, text=True)
        print("\n改写 %d 个文件，py_compile %s" % (len(changed), "全部通过" if r.returncode == 0 else "失败"))
        if r.returncode != 0:
            print(r.stderr[-800:])
    if failed:
        print("\n失败 %d 个：" % len(failed))
        for rel, why in failed:
            print("   %s  %s" % (rel, why))
    return 0


if __name__ == "__main__":
    sys.exit(main())
