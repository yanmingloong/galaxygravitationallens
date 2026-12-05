"""Tests for tools/ path guards (stdlib only, no project deps).

Run: python -m pytest tests/test_path_guards.py -q
"""
from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
import textwrap

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOLS = os.path.join(ROOT, "tools")


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(TOOLS, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod          # path_rewrite imports path_debt_report by name
    spec.loader.exec_module(mod)
    return mod


def test_check_names_used_before_binding(tmp_path):
    cn = _load("check_names")
    bad = tmp_path / "bad.py"
    bad.write_text("X = P('a')\nimport os\nfrom projroot import P\n", encoding="utf-8")
    found = cn.check_file(str(bad))
    assert [f["kind"] for f in found] == ["used-before-bind"]
    assert found[0]["name"] == "P"


def test_check_names_ignores_function_local_and_comprehension(tmp_path):
    cn = _load("check_names")
    ok = tmp_path / "ok.py"
    ok.write_text(textwrap.dedent("""
        def f():
            import sys
            return sys

        d = {f"{a}/{b}": 1 for a in [1] for b in [2]}
        print(f)
    """), encoding="utf-8")
    assert cn.check_file(str(ok)) == []


def test_check_names_flags_module_level_unbound(tmp_path):
    cn = _load("check_names")
    bad = tmp_path / "bad2.py"
    bad.write_text("def g():\n    import os\nprint(os.sep)\n", encoding="utf-8")
    assert [f["kind"] for f in cn.check_file(str(bad))] == ["unbound"]


def test_check_paths_flags_hardcoded_path(tmp_path):
    proj = tmp_path / "proj"
    (proj / "pkg").mkdir(parents=True)
    (proj / "pkg" / "bad.py").write_text("BASE = '/mnt/d/somewhere/data'\n", encoding="utf-8")  # path-ok: 测试用例，故意构造违规字符串作为输入
    r = subprocess.run([sys.executable, os.path.join(TOOLS, "check_paths.py"), "--root", str(proj)],
                       capture_output=True, text=True)
    assert r.returncode == 1
    assert "ERROR" in r.stdout


def test_check_paths_sbatch_is_exempt_but_reported(tmp_path):
    proj = tmp_path / "proj"
    proj.mkdir()
    (proj / "run.slurm").write_text(
        "#!/bin/bash\n#SBATCH --output=/home/u/out/%j.out\necho hi\n", encoding="utf-8")  # path-ok: 测试用例，故意构造违规字符串作为输入
    r = subprocess.run([sys.executable, os.path.join(TOOLS, "check_paths.py"), "--root", str(proj)],
                       capture_output=True, text=True)
    assert r.returncode == 0
    assert "#SBATCH" in r.stdout           # 豁免是可见的，不是静默跳过


def test_check_paths_pathignore_and_inline_exemption(tmp_path):
    proj = tmp_path / "proj"
    (proj / "vendor").mkdir(parents=True)
    (proj / "vendor" / "v.py").write_text("X = '/mnt/d/v'\n", encoding="utf-8")  # path-ok: 测试用例，故意构造违规字符串作为输入
    (proj / "mine.py").write_text("Y = '/mnt/d/y'  # path-ok: 示例\n", encoding="utf-8")
    (proj / ".pathignore").write_text("vendor/**   # 第三方原样拷贝\n", encoding="utf-8")
    r = subprocess.run([sys.executable, os.path.join(TOOLS, "check_paths.py"), "--root", str(proj)],
                       capture_output=True, text=True)
    assert r.returncode == 0
    assert "跳过 1 个文件" in r.stdout


def test_path_rewrite_keeps_trailing_slash():
    pr = _load("path_rewrite")
    out, changes = pr.rewrite_text('base = "ROOTDIR/DiskLenses/"\n', base="ROOTDIR", expr="P")
    assert 'str(P("DiskLenses")) + "/"' in out
    assert len(changes) == 1


def test_path_rewrite_merges_multiline_concatenation():
    pr = _load("path_rewrite")
    src = 'CSV = ("ROOTDIR/a/b/"\n       "c.csv")\n'
    out, _ = pr.rewrite_text(src, base="ROOTDIR", expr="P")
    assert 'P("a/b/c.csv")' in out


def test_path_rewrite_custom_expr():
    pr = _load("path_rewrite")
    out, _ = pr.rewrite_text('OUT = Path("/home/u/x/y")\n', base="/home/u", expr="CLUSTER_HOME")  # path-ok: 测试用例，故意构造违规字符串作为输入
    assert '(CLUSTER_HOME / "x/y")' in out
    compile(out, "<t>", "exec")


def test_bootstrap_order_detects_late_import():
    pr = _load("path_rewrite")
    assert pr.bootstrap_order('x = P("a")\nfrom projroot import P\n') == (2, 1, "P")
    assert pr.bootstrap_order('from projroot import P\nx = P("a")\n') is None

def _scan(tmp_path, name, text):
    (tmp_path / name).write_text(text, encoding="utf-8")
    r = subprocess.run([sys.executable, os.path.join(TOOLS, "check_paths.py"), "--root", str(tmp_path)],
                       capture_output=True, text=True)
    return r.returncode, r.stdout


def test_rule_c_ignores_repo_url(tmp_path):
    """仓库地址里的仓库名不是跨仓路径引用（pyproject 的 Bug Tracker 行就这样被误判过）。"""
    rc, out = _scan(tmp_path, "pyproject.toml",
                    '[project.urls]\n"Bug Tracker" = "https://gitee.com/someone/galaxygravitationallens/issues"\n')
    assert rc == 0 and "C 跨仓引用" not in out


def test_rule_c_ignores_comment(tmp_path):
    """注释里的说明 (`# galaxygravitationallens/`) 不是代码里的跨仓引用。"""
    rc, out = _scan(tmp_path, "m.py",
                    'from pathlib import Path\n'
                    'repo = Path(__file__).resolve().parents[3]   # galaxygravitationallens/\n')  # path-ok: 测试用例，故意构造仓库名作为输入
    assert rc == 0 and "C 跨仓引用" not in out


def test_rule_c_flags_real_relative_cross_repo(tmp_path):
    rc, out = _scan(tmp_path, "m.py", 'SRC = Path("../galaxygravitationallens/src")\n')  # path-ok: 测试用例，故意构造仓库名作为输入
    assert "C 跨仓引用" in out

# ── tools/check_repo_rules.py：仓库元规则 ────────────────────────────────────

def _repo_rules(tmp_path, gitignore=None, gitattributes=None):
    if gitignore is not None:
        (tmp_path / ".gitignore").write_text(gitignore, encoding="utf-8")
    if gitattributes is not None:
        (tmp_path / ".gitattributes").write_text(gitattributes, encoding="utf-8")
    r = subprocess.run([sys.executable, os.path.join(TOOLS, "check_repo_rules.py"),
                        "--root", str(tmp_path)], capture_output=True, text=True)
    return r.returncode, (r.stdout + r.stderr)


def test_allowlist_without_traversal_fails(tmp_path):
    """首行 `*` 却没有 `!*/`：类型放行不会生效（git 不进被排除的目录）。"""
    rc, out = _repo_rules(tmp_path, "*\n!*.py\n", "*.csv -text\n")
    assert rc == 1 and "!*/" in out


def test_allowlist_with_traversal_passes(tmp_path):
    rc, out = _repo_rules(tmp_path, "*\n!*/\n!*.py\n", "*.csv -text\n")
    assert rc == 0 and "[ok]" in out


def test_hashed_input_written_as_text_fails(tmp_path):
    """CSV 被归一化 = 字节变了 = 幂等键的内容哈希变了，所以必须 -text。"""
    rc, out = _repo_rules(tmp_path, "*\n!*/\n", "*.csv text eol=lf\n")
    assert rc == 1 and "-text" in out


def test_blacklist_only_warns(tmp_path):
    """还没迁成白名单的仓只给 warn，不阻塞（迁移是可选政策）。"""
    rc, out = _repo_rules(tmp_path, "__pycache__/\n*.tar\n", "* text=auto\n*.csv -text\n")
    assert rc == 0 and "warn" in out
