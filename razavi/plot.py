"""绘图工具：对单变量 sympy 表达式作图。"""
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt


def ExprPlot(sympyexpr, var_range, n=600, ax=None, ylabel=None, labels=None, **plot_kwargs):
    """ExprPlot(sympyexpr, [var, min, max])
    ExprPlot([expr1, expr2, ...], [var, min, max])

    sympyexpr: 含单一自变量的 sympy 表达式（可含 Piecewise），或其列表；
               列表时每个表达式画一条曲线，画在同一张图上
    var_range: [var, min, max]，var 为 sympy Symbol，min/max 为数值
    n:         采样点数
    ax:        可选，绘制到已有的 Axes 上
    ylabel:    可选，纵轴标签；默认为表达式字符串（单条曲线且过长时用 'f(x)'，
               多条曲线时用 'f(x)'）
    labels:    可选，与表达式列表等长的曲线标签列表；给出时自动添加图例
    其余关键字参数传给 matplotlib 的 plot（对所有曲线生效）

    返回 (fig, ax)。调用 plt.show() 显示，或 fig.savefig() 保存。
    """
    if not (isinstance(var_range, (list, tuple)) and len(var_range) == 3):
        raise ValueError('var_range 必须为 [var, min, max]')
    var, vmin, vmax = var_range
    if not isinstance(var, sp.Basic):
        raise TypeError('var 必须为 sympy 符号')
    if vmin >= vmax:
        raise ValueError('需要 min < max')

    is_list = isinstance(sympyexpr, (list, tuple))
    exprs = [sp.sympify(e) for e in sympyexpr] if is_list else [sp.sympify(sympyexpr)]
    if not exprs:
        raise ValueError('表达式列表不能为空')
    if labels is not None and len(labels) != len(exprs):
        raise ValueError('labels 与表达式数量不一致')

    for expr in exprs:
        free = expr.free_symbols - {var}
        if free:
            raise ValueError(f'表达式含其他未代入的符号: {sorted(str(s) for s in free)}')

    x = np.linspace(float(vmin), float(vmax), n)

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 4))
    else:
        fig = ax.figure

    for i, expr in enumerate(exprs):
        f = sp.lambdify(var, expr, 'numpy')
        y = np.broadcast_to(np.asarray(f(x), dtype=float), x.shape)
        kw = dict(plot_kwargs)
        if labels is not None:
            kw['label'] = labels[i]
        ax.plot(x, y, **kw)

    ax.set_xlabel(str(var))
    if ylabel is None:
        if len(exprs) == 1:
            s = str(exprs[0])
            ylabel = s if len(s) <= 40 else 'f(' + str(var) + ')'
        else:
            ylabel = 'f(' + str(var) + ')'
    ax.set_ylabel(ylabel)
    if labels is not None:
        ax.legend()
    ax.grid(alpha=.3)
    fig.tight_layout()
    return fig, ax
