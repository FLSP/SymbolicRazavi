"""电路对象：把器件的电压节点按连接关系合并为电路节点。"""


class Circuit:
    """Circuit(devices, connections)

    devices:     器件列表（MOS 命名空间或 Resistor / VSource / ISource）
    connections: [(port1, port2), ...]，port 为器件的电压节点符号，如 nmos1.vd

    属性
      devices        器件列表
      nodes          {节点代表符号: [属于该节点的端口, ...]}
      substitution   {端口符号: 节点代表符号}
      constraints    所有器件的约束（端口已替换为节点符号）
    方法
      node_of(port)  返回端口所在节点的代表符号
    """

    def __init__(self, devices, connections):
        self.devices = list(devices)

        names = [d.name for d in self.devices]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            raise ValueError(f'器件名重复: {dup}')

        ports = []
        for d in self.devices:
            ports.extend(d.terminals.values())
        port_set = set(ports)

        parent = {s: s for s in ports}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        self.connections = []
        for a, b in connections:
            for port in (a, b):
                if port not in port_set:
                    raise ValueError(f'端口 {port} 不属于电路中的任何器件')
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[rb] = ra
            self.connections.append((a, b))

        groups = {}
        for s in ports:
            groups.setdefault(find(s), []).append(s)

        self.nodes = {}
        self.substitution = {}
        for members in groups.values():
            rep = members[0]
            self.nodes[rep] = members
            for m in members:
                self.substitution[m] = rep

        self.constraints = []
        for d in self.devices:
            self.constraints += [c.xreplace(self.substitution) for c in d.constraints]

    def node_of(self, port):
        """返回端口所在节点的代表符号。"""
        try:
            return self.substitution[port]
        except KeyError:
            raise ValueError(f'端口 {port} 不属于该电路') from None

    def __repr__(self):
        return f'Circuit(devices={[d.name for d in self.devices]}, nodes={len(self.nodes)})'
