"""无源器件与电源：电阻、电压源、电流源。参数默认为符号，可代入数值。"""
import sympy as sp

from .base import Device, next_name


class Resistor(Device):
    """电阻，端口 p、n。电流 i = (vp - vn) / R，从 p 流入。"""

    def __init__(self, R=None, name=None):
        name = name or next_name('R')
        Rv = sp.Symbol(name, positive=True) if R is None else R
        p = sp.Symbol(f'{name}.p', real=True)
        n = sp.Symbol(f'{name}.n', real=True)
        i = (p - n) / Rv
        super().__init__(name, {'p': p, 'n': n}, {'p': i, 'n': -i})
        self.R = Rv


class VSource(Device):
    """理想电压源，端口 p（正）、n（负）。约束 vp - vn = V；电流 I_name 从 p 流入。"""

    def __init__(self, V=None, name=None):
        name = name or next_name('V')
        Vv = sp.Symbol(name, real=True) if V is None else V
        p = sp.Symbol(f'{name}.p', real=True)
        n = sp.Symbol(f'{name}.n', real=True)
        i = sp.Symbol(f'I_{name}', real=True)
        super().__init__(name, {'p': p, 'n': n}, {'p': i, 'n': -i}, [p - n - Vv])
        self.V = Vv
        self.current = i


class ISource(Device):
    """理想电流源，端口 p、n。电流 I 从 p 经器件流向 n，即向 p 端抽取、向 n 端注入。"""

    def __init__(self, I=None, name=None):
        name = name or next_name('I')
        Iv = sp.Symbol(name, real=True) if I is None else I
        p = sp.Symbol(f'{name}.p', real=True)
        n = sp.Symbol(f'{name}.n', real=True)
        super().__init__(name, {'p': p, 'n': n}, {'p': Iv, 'n': -Iv})
        self.I = Iv
