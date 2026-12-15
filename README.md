# SymbolicRazavi

基于 Behzad Razavi《Design of Analog CMOS Integrated Circuits》 2003 版的**符号化模拟 CMOS 电路建模**工具包。

使用教材表 2.1 的 SPICE Level 1（Shichman-Hodges）参数，对 MOS 器件、无源器件和电源建立符号模型，支持把器件连接成电路、推导节点方程，并用 sympy 表达式直接作图。

每一章的习题都有一个 ipynb 笔记本，给出解答，可作为使用的案例（正在更新中）。

该教材注重手算，有很多过度简化的地方，与真实值差异很大，在各个 notebook 中有更多说明。

## 安装

```bash
pip install -r requirements.txt
```

依赖：`sympy`、`numpy`、`matplotlib`；notebook 需要 `jupyter` 与 `ipykernel`。

## 快速上手

```python
from razavi import *
```

- `RazaviParams`：Razavi 表 2.1 的 NMOS / PMOS 参数，`derive_model_params` 可由工艺参数推导 KP、GAMMA、PHI。
- `MOS`：NMOS / PMOS 符号模型，端口电压为 `vd, vg, vs, vb`，实例名作前缀（如 `nmos1.vd`）。
- `Resistor`、`VSource`、`ISource`：无源器件与电源，参数默认为符号，可代入数值。
- `Circuit(devices, connections)`：按端口连接关系合并电路节点，给出替换表与约束。
- `ExprPlot`：对单变量 sympy 表达式作图，支持多条曲线。

## 目录结构

```
razavi/
  params.py    Razavi 表 2.1 参数与工艺参数推导
  base.py      自动命名与器件基类
  mos.py       MOS 器件（SPICE Level 1）
  passive.py   电阻、电压源、电流源
  circuit.py   电路节点合并
  plot.py      符号表达式作图
Chapter2.ipynb 第 2 章习题的符号求解与作图
```

## 约定

- 默认使用 Razavi Level 1 模型，电源 VDD = 3 V。
- 单位为 SI（长度 m）；`UO` 以 cm²/Vs 记录，`TOX` 以 m 记录。
- PMOS 采用极性镜像，`VTO` 取负值。
