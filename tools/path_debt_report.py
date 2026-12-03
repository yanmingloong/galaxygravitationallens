#!/usr/bin/env python
"""把 check_paths.py 的 A 类命中分成可执行的清理批次，输出 CSV + 汇总。

为什么单独一个脚本
------------------
`check_paths.py` 回答"有没有违规"，回答不了"先改哪个"。579 处散在 396 个文件里，
按文件逐个看会失去优先级。这个脚本按**路径性质**归类并给出批次，让清理可以按批验收：

    S1  项目内数据根（/mnt/d/.../GalaxyGravLens/...）→ 换成 ROOT 常量 / GALAXYLENS_DATA_ROOT
    S2  .slurm 里的集群路径                          → SBATCH 行不可参数化（豁免），body 用 $HOME
    S3  集群脚本里的 /home/teamlwp_b 与 /Raid6      → CLUSTER_HOME / CLUSTER_DATA 环境变量
    S4  本机旧工作目录（/home/longym/<旧目录>）      → 多数已失效，归档或改指项目 outputs
    S5  archive/ 与一次性临时脚本                     → 直接豁免，不投入
    S6  Python 环境绝对路径（conda env 的 python）    → 用 sys.executable 或 env 变量

用法
----
    python tools/path_debt_report.py                     # 打印批次汇总
    python tools/path_debt_report.py --csv path_debt.csv # 同时写清单
    python tools/path_debt_report.py --batch S1          # 只看某一批的文件列表
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_paths as cp  # noqa: E402

LITERAL = re.compile(r'["\'](/[^"\']+)["\']')

# 项目根从脚本位置推出，不写字面量（否则本脚本自己被 check_paths 判违规）
PROJECT_ROOT = os.environ.get(
    "GALAXYLENS_DATA_ROOT",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),  # abspath 不跟随符号链接
)
CLUSTER_HOMES = ("/home/teamlwp_b", "/home/team")
CLUSTER_SCRATCH = ("/Raid", "/raid", "/lustre", "/scratch")


def classify(rel, line, token):
    """返回 (批次, 类别, 建议替换)。判定顺序即优先级。"""
    m = LITERAL.findall(line)
    lit = m[0] if m else token
    in_archive = "/archive/" in rel or rel.startswith("archive/")

    if in_archive:
        return "S5", "已归档代码", "整目录移入 _archive/ 或加 `# path-ok: archived`"
    if "/learning/" in rel or rel.startswith("learning/"):
        return "S9", "第三方教程代码", "howtolens 课程原样拷贝：整目录豁免，不改"
    if rel.endswith(".slurm"):
        if lit.startswith("/home/teamlwp_b") or lit.startswith("/Raid"):
            return "S2", "slurm 集群路径", "#SBATCH 行 `# path-ok: sbatch 不可参数化`；body 用 $HOME"
        return "S2", "slurm 本机路径", "body 用 $HOME / 提交时 --output 覆盖"
    if any(lit.startswith(h) for h in CLUSTER_HOMES):
        return "S3", "集群 home", 'CLUSTER_HOME = os.environ.get("GALAXY_CLUSTER_HOME", str(Path.home()))'
    if any(lit.startswith(s) for s in CLUSTER_SCRATCH):
        return "S3", "集群数据盘", 'CLUSTER_DATA = os.environ["GALAXY_CLUSTER_DATA"]'
    if "/anaconda3/envs/" in lit or "/miniconda" in lit or "/software/" in lit:
        return "S6", "Python 环境", "sys.executable 或 PYTHON_BIN 环境变量"
    if lit.startswith(PROJECT_ROOT):
        return "S1", "项目内数据根", 'ROOT = Path(os.environ.get("GALAXYLENS_DATA_ROOT", <项目根>))'
    if lit.startswith(os.sep.join(["", "mnt", "d", "HermesAgent"])):
        return "S7", "项目外 HermesAgent 数据", "跨项目引用：改环境变量，或明确登记为外部依赖"
    if lit.startswith("/home/"):
        return "S4", "本机旧工作目录", "改指项目 outputs/，或归档整脚本"
    return "S8", "其它绝对路径", "逐例判断"


def main(argv=None):
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=here)
    ap.add_argument("--csv", default=None)
    ap.add_argument("--batch", default=None, help="只列某一批（S1…S6）的文件")
    args = ap.parse_args(argv)

    root = os.path.abspath(args.root)
    rows = []
    for path in cp.iter_files(root):
        for sev, rule, rel, lineno, token, text in cp.check_file(path, root, strict_docs=False):
            if not rule.startswith("A") or sev != "ERROR":
                continue
            batch, kind, fix = classify(rel, text, token)
            rows.append(dict(batch=batch, kind=kind, file=rel, line=lineno,
                             literal=LITERAL.findall(text)[0] if LITERAL.findall(text) else token,
                             fix=fix, text=text[:160]))

    rows.sort(key=lambda r: (r["batch"], r["file"], r["line"]))

    if args.csv:
        with open(args.csv, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, fieldnames=["batch", "kind", "file", "line", "literal", "fix", "text"])
            w.writeheader()
            w.writerows(rows)
        print("清单已写: %s（%d 条）" % (args.csv, len(rows)))

    if args.batch:
        sel = [r for r in rows if r["batch"] == args.batch]
        files = Counter(r["file"] for r in sel)
        print("\n%s：%d 处 / %d 个文件" % (args.batch, len(sel), len(files)))
        for f, n in files.most_common():
            print("  %3d  %s" % (n, f))
        return 0

    print("\n批次汇总（A 类 ERROR，共 %d 处 / %d 文件）"
          % (len(rows), len({r["file"] for r in rows})))
    print("-" * 74)
    by_batch = defaultdict(list)
    for r in rows:
        by_batch[r["batch"]].append(r)
    for b in sorted(by_batch):
        sel = by_batch[b]
        kinds = Counter(r["kind"] for r in sel)
        print("%-3s %-14s %4d 处 / %3d 文件   %s"
              % (b, "/".join(kinds), len(sel), len({r["file"] for r in sel}),
                 sel[0]["fix"][:44]))
    print("-" * 74)
    print("明细: --batch S1 ；导出 CSV: --csv tools/path_debt.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
