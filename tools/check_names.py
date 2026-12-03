#!/usr/bin/env python3
"""名字顺序检查：模块级"先使用、后绑定"会 NameError，py_compile 查不出来。

为什么需要它
------------
2026-12-03 清路径时，`from projroot import P` 被插到了文件末尾（某个后期手工
`import os` 之后），而常量在第 21 行就用了。`py_compile` 全过、幂等性检查也过，
只有真正 import 才炸。同类 bug 在两个文件里各出现一次。

它查什么
--------
只看**模块级**语句（函数体内部的名字解析留给运行时/类型检查器）：
  1. `used-before-bind`：模块级用到的名字，绑定语句出现在它之后（典型：bootstrap 位置错）
  2. `unbound`：模块级用到、但全文件模块级从未绑定，也不是内置名

不算问题的情况（避免噪声）：`try/except ImportError` 双路径导入、`if TYPE_CHECKING`、
`import *`（出现即整文件跳过）、函数内绑定后再用、`__file__` 之类模块级特殊名。

用法
----
    python tools/check_names.py                     # 扫 tools/ 的上级（项目根）
    python tools/check_names.py --root DIR
    python tools/check_names.py --files a.py b.py   # 只查指定文件
    python tools/check_names.py --json out.json

退出码：0 干净 / 1 有问题
"""
from __future__ import annotations

import argparse
import ast
import builtins
import json
import os
import sys

SKIP_DIRS = {"__pycache__", ".git", "_archive", "archive", "node_modules", ".ipynb_checkpoints"}
SPECIAL = {"__file__", "__name__", "__doc__", "__package__", "__spec__", "__loader__",
           "__builtins__", "__annotations__", "__dict__", "self", "cls"}


COMPREHENSIONS = (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)


def _comprehension_targets(node):
    names = set()
    for gen in node.generators:
        for sub in ast.walk(gen.target):
            if isinstance(sub, ast.Name) and isinstance(sub.ctx, ast.Store):
                names.add(sub.id)
    return names


def _walk_module_level(stmt, on_name, on_def, local=frozenset()):
    """只走模块级作用域：进入 if/for/while/with/try 的 body，不进入函数/类/lambda 的 body。

    函数与类在模块级只"绑定自己的名字"，其形参、局部变量都不绑定到模块命名空间——
    这正是第一版最大的假阳性来源（函数内 `import sys` 被当成模块级已绑定）。
    """
    import ast as _ast
    if isinstance(stmt, (_ast.FunctionDef, _ast.AsyncFunctionDef, _ast.ClassDef)):
        on_def(stmt)
        for d in getattr(stmt, "decorator_list", []) or []:
            _walk_module_level(d, on_name, on_def, local)
        if isinstance(stmt, (_ast.FunctionDef, _ast.AsyncFunctionDef)):
            args = stmt.args
            for d in list(args.defaults) + [x for x in args.kw_defaults if x]:
                _walk_module_level(d, on_name, on_def, local)
        else:  # ClassDef：基类与关键字参数在模块级求值
            for b in stmt.bases:
                _walk_module_level(b, on_name, on_def, local)
            for k in stmt.keywords:
                _walk_module_level(k.value, on_name, on_def, local)
        return
    if isinstance(stmt, _ast.Lambda):
        for d in list(stmt.args.defaults) + [x for x in stmt.args.kw_defaults if x]:
            _walk_module_level(d, on_name, on_def, local)
        return
    if isinstance(stmt, _ast.Name):
        if stmt.id not in local:
            on_name(stmt)
        return
    if isinstance(stmt, _ast.alias):
        on_name(stmt)
        return
    if isinstance(stmt, _ast.ExceptHandler) and stmt.name:
        on_name(stmt)
    if isinstance(stmt, (_ast.Global, _ast.Nonlocal)):
        on_name(stmt)
    if isinstance(stmt, COMPREHENSIONS):
        inner = local | _comprehension_targets(stmt)
        for child in _ast.iter_child_nodes(stmt):
            _walk_module_level(child, on_name, on_def, inner)
        return
    for child in _ast.iter_child_nodes(stmt):
        _walk_module_level(child, on_name, on_def, local)


def _bindings(tree: ast.Module):
    """{名字: 首次绑定的行号}，只看模块级作用域。"""
    first = {}

    def note(name, lineno):
        if name and (name not in first or lineno < first[name]):
            first[name] = lineno

    def on_name(node):
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            note(node.id, node.lineno)
        elif isinstance(node, ast.alias):
            note((node.asname or node.name).split(".")[0], getattr(node, "lineno", 0))
        elif isinstance(node, ast.ExceptHandler):
            note(node.name, node.lineno)
        elif isinstance(node, (ast.Global, ast.Nonlocal)):
            for n in node.names:
                note(n, getattr(node, "lineno", 0))

    def on_def(node):
        note(node.name, node.lineno)

    for stmt in tree.body:
        _walk_module_level(stmt, on_name, on_def, frozenset())
    return first


def _module_level_uses(tree: ast.Module):
    """模块级语句里 Load 到的名字 → 首次使用行号（函数体内不算）。"""
    uses = {}

    def on_name(node):
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load):
            uses.setdefault(node.id, node.lineno)

    for stmt in tree.body:
        _walk_module_level(stmt, on_name, lambda n: None)
    return uses


def check_file(path: str):
    src = open(path, encoding="utf-8", errors="ignore").read()
    import warnings
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", SyntaxWarning)
            tree = ast.parse(src)
    except SyntaxError as exc:
        return [{"kind": "syntax", "name": "", "line": exc.lineno, "msg": str(exc)}]
    # import * 会让静态判断失效
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom) and any(a.name == "*" for a in n.names):
            return []
    bound = _bindings(tree)
    used = _module_level_uses(tree)
    out = []
    for name, uline in used.items():
        if name in SPECIAL or name.startswith("__"):
            continue
        if hasattr(builtins, name) and name not in bound:
            continue
        if name not in bound:
            out.append({"kind": "unbound", "name": name, "line": uline,
                        "msg": "模块级用到但从未绑定"})
        elif bound[name] > uline:
            out.append({"kind": "used-before-bind", "name": name, "line": uline,
                        "bind_line": bound[name],
                        "msg": "第 %d 行用到，第 %d 行才绑定" % (uline, bound[name])})
    return sorted(out, key=lambda x: x["line"])


def iter_py(root):
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS]
        for name in sorted(filenames):
            if name.endswith(".py"):
                yield os.path.join(dirpath, name)


def main() -> int:
    ap = argparse.ArgumentParser(description="静态检查模块级名字顺序（先使用后绑定 = NameError）")
    ap.add_argument("--root", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    ap.add_argument("--files", nargs="*", help="只查这些文件（覆盖 --root 的遍历）")
    ap.add_argument("--json", dest="json_out")
    ap.add_argument("--exclude", action="append", default=[],
                    help="跳过匹配这些 fnmatch 模式的路径（可重复），如 --exclude '*learning*'")
    args = ap.parse_args()

    import fnmatch
    files = args.files or [f for f in iter_py(args.root)
                           if not any(fnmatch.fnmatch(f, pat) or fnmatch.fnmatch(os.path.relpath(f, args.root), pat)
                                      for pat in args.exclude)]
    root = os.path.abspath(args.root)
    findings = {}
    for f in files:
        rel = os.path.relpath(os.path.abspath(f), root)
        res = check_file(f)
        if res:
            findings[rel] = res

    total = sum(len(v) for v in findings.values())
    print("=" * 60)
    print("扫描 %d 个 .py | 有问题的文件 %d | 问题 %d 处" % (len(files), len(findings), total))
    print("=" * 60)
    for rel, items in sorted(findings.items()):
        for it in items:
            if it["kind"] == "used-before-bind":
                print("  ERROR %-56s :%-4d %-14s 第 %d 行已用、第 %d 行才绑定"
                      % (rel, it["line"], it["name"], it["line"], it["bind_line"]))
            else:
                print("  %-5s %-56s :%-4d %-14s %s"
                      % (it["kind"].upper()[:5], rel, it["line"], it["name"], it["msg"]))
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fh:
            json.dump(findings, fh, ensure_ascii=False, indent=1)
        print("\nJSON: %s" % args.json_out)
    hard = any(it["kind"] == "used-before-bind" for v in findings.values() for it in v)
    return 1 if hard else 0


if __name__ == "__main__":
    sys.exit(main())
