# 路径闸门 —— 找出、列清、批量改写硬编码的本机路径

五个只依赖标准库的小脚本，把两条约定——"不要写死路径"、"ignore/attributes 配置必须真的生效"——变成可执行判据。它们是在清掉一个
47 GB 研究项目里 579 处硬编码路径时写出来的，放在这里是为了同一套代码能指向任何仓库。

| 脚本 | 作用 | 退出码 |
|---|---|---|
| `check_paths.py` | 审计一棵树：**A** 硬编码本机路径（`/mnt/...`、`/home/<user>`、`C:\Users\...`）代码里是 ERROR、文档里是 WARN；**B** 多层 `../../` 跳转 → WARN；**C** 绕过环境变量的跨仓引用 → WARN | 0 干净 / 1 有新增 / 2 出错 |
| `path_debt_report.py` | 把 A 类命中按性质分批（S1–S9：项目根、`.slurm`、集群 home、旧工作目录、conda 解释器……）并导出 CSV 工作单 | 0 |
| `path_rewrite.py` | 把项目根字面量改写成 `P("rel")`；`--base/--expr` 可换成其它根（如 `CLUSTER_HOME / "rel"`）。默认 dry-run、逐条日志、改完编译、查未定义名与 bootstrap 顺序 | 0 / 1 |
| `check_names.py` | 静态检查"模块级先用后绑定"——`py_compile` 看不见的 `NameError`（bootstrap import 被插到文件末尾就是这类） | 0 干净 / 1 有先使用后绑定 |
| `check_repo_rules.py` | `.gitignore`/`.gitattributes` 的元规则：白名单（首行 `*`）缺 `!*/` 会让所有类型规则静默失效；`*.csv` 写成 `text` 而不是 `-text` 会破坏内容哈希幂等键 | 0 通过 / 1 失败 |

## 用法

```bash
# 审计（默认根 = 本目录的上一层）
python tools/check_paths.py --root /path/to/project

# 渐进采用：存量记一次账，此后只对新代码报错
python tools/check_paths.py --root /path/to/project --write-baseline
python tools/check_paths.py --root /path/to/project --baseline      # 挂 pre-commit / CI

# 存量都是什么？分批看
python tools/path_debt_report.py --root /path/to/project --csv debt.csv
python tools/path_debt_report.py --root /path/to/project --batch S1

# 改写（先 dry-run，再 --apply）
python tools/path_rewrite.py --root /path/to/project --batch S1 --dry-run
python tools/path_rewrite.py --root /path/to/project --batch S1 --filter 'plot|check' --apply
python tools/path_rewrite.py --base /home/clusteruser --expr CLUSTER_HOME --apply

# 名字检查（把第三方树排除掉，退出码才有意义）
python tools/check_names.py --root /path/to/project --exclude '*learning*' --exclude '*vendor*'
```

## 闸门固化的三条约定

- **包内资源** —— `Path(__file__).parent / ...`（唯一真正抗移动的写法）。
- **项目内数据** —— 一个 `projroot.py` 提供 `ROOT`（可被环境变量覆盖）与 `P("rel")`；不写 `../../`。
- **跨仓 / 跨盘** —— 环境变量或显式参数，绝不用相对路径。
- **豁免必须可见且带理由**：行内 `# path-ok: 理由`、目录级 `.pathignore`（一行一个 glob，`#` 后写理由）；
  `#SBATCH` 行自动跳过，因为 `sbatch` 不展开变量。

## 这套工具诞生的两个教训

1. `Path("根/A/")` 会吃掉尾斜杠，后续 `base + name` 就静默拼成 `A` + `name`。
   `path_rewrite.py` 会检测尾斜杠并输出 `str(P(...)) + "/"`。
2. bootstrap import 若插在"文件里最后一个 import"之后，一旦后面还有 import（比如手工补的
   `import os`），它就会落在使用者下方。`check_names.py` 能静态抓到，`py_compile` 抓不到。

## 可选：把它变成提交闸门

钩子脚本放在 `tools/git-hooks/pre-commit`（git 不版本化 `.git/hooks`，所以仓库里留一份）。每个 clone 装一次：

```bash
cp tools/git-hooks/pre-commit .git/hooks/pre-commit && chmod +x .git/hooks/pre-commit
```

它跑三件事：`check_paths.py --baseline`（只对**新增**违规报错，存量记在 `.path_baseline.json`）、
`check_names.py --files`（只查本次暂存的 `.py`）、以及 `check_repo_rules.py`（白名单要含 `!*/`、
`*.csv` 必须是 `-text`）。一次提交约 1 秒。第三项对仍用黑名单 `.gitignore` 的仓库只打印 `[warn]`，
只有当仓库自称白名单时才失败，所以接入没有悬崖。
`git commit --no-verify` 能绕过，但那是骗自己，不是修好。
