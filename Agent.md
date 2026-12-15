# Agent 指南：SymbolicRazavi

本文件面向协助本仓库的 AI 编程代理，说明代码组织、约定与提交规则。

## 项目概览

- `razavi/` 是 Python 包，提供符号化的 MOS 与电路建模，参数来自 Razavi 教材表 2.1（SPICE Level 1）。
- `Chapter2.ipynb` 是第 2 章习题的求解 notebook，使用 `from razavi import *`。
- 教材 PDF 与本地验证脚本不在版本控制中（见 `.gitignore`）。

## 修改代码时的约定

- 默认设计参数：VDD = 3 V，除非用户另有说明。
- 新器件沿用 `Device` 基类（`razavi/base.py`），通过 `next_name` 自动命名。
- MOS 端口符号形如 `<实例名>.vd / vg / vs / vb`；Circuit 通过这些符号合并节点。
- 单位保持 SI；`UO` 为 cm²/Vs，`TOX` 为 m。
- 模块注释与 docstring 以中文为主，保持一致。
- 修改 `razavi/` 后，应在 notebook 中重新执行相关单元验证结果。

## 环境

- 本机 Python：`E:\Miniconda3\python.exe`（不要使用系统 python）。
- 运行外部下载或不受信任的脚本时，使用 `-I` 隔离模式，避免当前目录被误导入。

## 提交规则

- Git 作者仅为 `Yifa Tian`，使用 GitHub noreply 邮箱（已在仓库本地配置）。
- 提交信息**不得**包含 `Co-Authored-By: Claude` 或任何指向 AI 的署名行。
- 不要提交 PDF、`__pycache__`、`.vscode/` 或 `verify_razavi.py`。
- 破坏性 git 操作（`reset --hard`、`clean -fd`、`push --force`、`branch -D`）需先征得用户明确确认。
