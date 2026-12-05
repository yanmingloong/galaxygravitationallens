# tools/ — 已迁移

本目录的工具已独立成仓：**`../../devtools/`**（2026-12-05）。

保留在此的 `*.py` 是**符号链接**，指向 `../../devtools/devtools/`，
调用方式完全不变（`tools/check_paths.py --root . --baseline`）。

| 文件 | 指向 |
|---|---|
| `check_paths.py` | `../../devtools/devtools/check_paths.py` |
| `check_names.py` | `../../devtools/devtools/check_names.py` |
| `check_repo_rules.py` | `../../devtools/devtools/check_repo_rules.py` |
| `path_debt_report.py` | `../../devtools/devtools/path_debt_report.py` |
| `path_rewrite.py` | `../../devtools/devtools/path_rewrite.py` |

## 为什么迁走

这些是**判据**，服务所有仓库，不属于任何单个项目。留在本仓的后果是：本仓
改名、迁移、或不再公开时，其他所有仓的闸门**静默失效**。迁移后各仓通过符号
链接或 pip 包引用同一份实现，"工具只有一份"才真正成立。

## 改工具去哪改

编辑 `../../devtools/devtools/xxx.py`，测试在 `../../devtools/tests/`：

```bash
cd ../../devtools && python -m pytest tests/ -q
```

工具说明：`../../devtools/README.md`（中文）、`../../devtools/README_en.md`（英文）。
