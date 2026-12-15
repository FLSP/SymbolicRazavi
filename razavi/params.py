"""Razavi 表 2.1 的 SPICE Level 1 参数，以及由工艺参数推导 KP / GAMMA / PHI。

单位：UO [cm^2/Vs]，TOX [m]，NSUB [cm^-3]，其余为 SPICE 单位。
LEVEL 仅为记录；模型几何用 beta = KP·W/Leff，Leff = L − 2·LD（见 mos.py）。
"""
import sympy as sp

EPS0 = 8.854e-12
EPS_OX = 3.9 * EPS0      # SiO2 介电常数 [F/m]
EPS_SI = 11.7 * EPS0     # Si 介电常数 [F/m]
Q = 1.602e-19            # 电子电荷 [C]
NI = 1.45e16             # 本征载流子浓度 [m^-3]
VT = 0.0259              # kT/q [V]

RazaviParams = {
    'N': dict(LEVEL=1, VTO=0.7, GAMMA=0.45, PHI=0.9, NSUB=9e14, LD=0.08e-6,
              UO=350, LAMBDA=0.1, TOX=9e-9, PB=0.9, CJ=0.56e-3, CJSW=0.35e-11,
              MJ=0.45, MJSW=0.2, CGDO=0.4e-9, JS=1.0e-8),
    'P': dict(LEVEL=1, VTO=-0.8, GAMMA=0.4, PHI=0.8, NSUB=5e14, LD=0.09e-6,
              UO=100, LAMBDA=0.2, TOX=9e-9, PB=0.9, CJ=0.94e-3, CJSW=0.32e-11,
              MJ=0.5, MJSW=0.3, CGDO=0.3e-9, JS=0.5e-8),
}


def select_params(plain, dev):
    """从 plain 中取出器件 dev 的参数字典，去掉值为 None 的项。

    plain 为 None：返回空字典（全部保留符号）。
    plain 为 {'N': {...}, 'P': {...}} 形式：取 plain[dev]。
    plain 为单器件扁平字典：直接使用。
    """
    if plain is None:
        return {}
    if dev in plain and isinstance(plain[dev], dict):
        plain = plain[dev]
    return {k: v for k, v in plain.items() if v is not None}


def derive_model_params(p):
    """由工艺参数推导模型参数（仅在输入齐全时推导）。

    KP   = UO * 1e-4 * eps_ox / TOX          （需 UO、TOX）
    GAMMA = sqrt(2 q eps_si NSUB) / Cox      （需 TOX、NSUB）
    PHI  = 2 VT ln(NSUB / ni)                （需 NSUB）
    返回只包含可推导项的字典。
    """
    out = {}
    if 'UO' in p and 'TOX' in p:
        out['KP'] = p['UO'] * 1e-4 * EPS_OX / p['TOX']
    if 'TOX' in p and 'NSUB' in p:
        nsub = p['NSUB'] * 1e6
        cox = EPS_OX / p['TOX']
        out['GAMMA'] = sp.sqrt(2 * Q * EPS_SI * nsub) / cox
        out['PHI'] = 2 * VT * sp.log(nsub / NI)
    return out
