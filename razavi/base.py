"""公共工具：自动命名与器件基类。"""

_COUNTERS = {}


def next_name(prefix):
    """返回 prefix 的自增名字：nmos1, nmos2, ..."""
    _COUNTERS[prefix] = _COUNTERS.get(prefix, 0) + 1
    return f'{prefix}{_COUNTERS[prefix]}'


class Device:
    """无源器件与电源的基类。

    terminals:   {端口名: 电压节点符号}，如 R1.p
                 每个端口同时可作为属性访问：R1.p 等价于 R1.terminals['p']
    currents:    {端口名: 流入器件该端口的电流表达式}（各端口之和为 0）
    constraints: 必须等于 0 的约束表达式（如理想电压源 vp - vn - V）
    """

    def __init__(self, name, terminals, currents, constraints=()):
        self.name = name
        self.terminals = terminals
        for port, node in terminals.items():
            setattr(self, port, node)
        self.currents = currents
        self.constraints = list(constraints)
