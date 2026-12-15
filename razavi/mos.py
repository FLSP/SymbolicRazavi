"""MOS 器件：SPICE Level 1（Shichman-Hodges）符号模型，NMOS 与 PMOS。

约定
  - 端口电压为器件节点符号：vd, vg, vs, vb，实例名为前缀，如 nmos1.vd。
  - Id 为从漏极流入、源极流出的电流：NMOS 导通时 Id > 0，PMOS 导通时 Id < 0。
  - PMOS 采用极性镜像：Id_p(VGS, VDS, VBS) = -F_n(-VGS, -VDS, -VBS)，VTO 取负。
  - 线性区与饱和区都含 (1 + LAMBDA*|VDS|)。
  - 几何：beta = KP * W / Leff，Leff = L - 2*LD（单位均为 SI，m）。
  - 电流（流入器件）：d: Id；s: -Id (+IBS)；g: 0；b: 0 (-IBS)，其中 IBS 为衬底结电流。
"""
from types import SimpleNamespace

import sympy as sp

from .base import next_name
from .params import RazaviParams, derive_model_params, select_params

VT_J = 0.025852  # kT/q @300K [V]

# 局部电压符号：仅在构造内核时使用，实例化时替换为节点电压
_VGS, _VDS, _VBS = sp.symbols('V_GS V_DS V_BS', real=True)

_MODEL_KEYS = ('KP', 'W', 'L', 'LD', 'VTO', 'GAMMA', 'PHI', 'LAMBDA')
_CAP_KEYS = ('JS', 'AREA', 'PERIM', 'PB', 'CJ', 'CJSW', 'MJ', 'MJSW', 'CGDO')


def _build_core(pol):
    """构造某一极性的内核表达式（使用局部电压符号与参数符号）。"""
    sfx = '' if pol == 'N' else '_p'
    sgn = 1 if pol == 'N' else -1
    p = {
        'KP': sp.Symbol('KP' + sfx, positive=True),               # 工艺跨导 μCox [A/V^2]
        'W': sp.Symbol('W' + sfx, positive=True),                 # 沟道宽度 [m]
        'L': sp.Symbol('L' + sfx, positive=True),                 # 沟道长度 [m]
        'LD': sp.Symbol('LD' + sfx, nonnegative=True),            # 横向扩散长度 [m]
        'VTO': sp.Symbol('V_TO' + sfx, real=True),                # 零偏阈值 [V]
        'GAMMA': sp.Symbol('gamma' + sfx, nonnegative=True),      # 体效应系数 [V^0.5]
        'PHI': sp.Symbol('phi' + sfx, positive=True),             # 表面势 [V]
        'LAMBDA': sp.Symbol('lambda' + sfx, nonnegative=True),    # 沟长调制 [1/V]
    }
    c = {
        'JS': sp.Symbol('JS' + sfx, nonnegative=True),            # 结饱和电流密度 [A/m^2]
        'AREA': sp.Symbol('AREA' + sfx, positive=True),           # 源/漏面积 [m^2]
        'PERIM': sp.Symbol('PERIM' + sfx, positive=True),         # 源/漏周长 [m]
        'PB': sp.Symbol('PB' + sfx, positive=True),               # 结内建电势 [V]
        'CJ': sp.Symbol('CJ' + sfx, nonnegative=True),            # 底面零偏电容密度 [F/m^2]
        'CJSW': sp.Symbol('CJSW' + sfx, nonnegative=True),        # 侧壁零偏电容密度 [F/m]
        'MJ': sp.Symbol('MJ' + sfx, nonnegative=True),            # 底面梯度因子
        'MJSW': sp.Symbol('MJSW' + sfx, nonnegative=True),        # 侧壁梯度因子
        'CGDO': sp.Symbol('CGDO' + sfx, nonnegative=True),        # 栅漏交叠电容 [F/m]
    }

    if pol == 'N':
        vg, vd, vb = _VGS, _VDS, _VBS
        vto = p['VTO']
        vj = _VBS
    else:
        vg, vd, vb = -_VGS, -_VDS, -_VBS
        vto = -p['VTO']
        vj = -_VBS

    leff = p['L'] - 2 * p['LD']
    beta = p['KP'] * p['W'] / leff
    vth = vto + p['GAMMA'] * (sp.sqrt(p['PHI'] - vb) - sp.sqrt(p['PHI']))
    vov = vg - vth
    lin = beta * (vov - vd / 2) * vd * (1 + p['LAMBDA'] * vd)
    sat = beta / 2 * vov**2 * (1 + p['LAMBDA'] * vd)

    regions = {}
    for name, e in (('linear', sgn * lin), ('saturation', sgn * sat)):
        regions[name] = {
            'Id': e,
            'gm': sp.diff(e, _VGS),
            'gds': sp.diff(e, _VDS),
            'gmb': sp.diff(e, _VBS),
        }

    id_expr = sp.Piecewise(
        (sp.Integer(0), vov <= 0),
        (regions['linear']['Id'], vd < vov),
        (regions['saturation']['Id'], True),
    )

    # 衬底结电流（正向为正，从衬底经结流向源）与耗尽层电容
    ibs = c['JS'] * c['AREA'] * (sp.exp(vj / VT_J) - 1)
    cbs = (c['CJ'] * c['AREA'] / (1 - vj / c['PB'])**c['MJ']
           + c['CJSW'] * c['PERIM'] / (1 - vj / c['PB'])**c['MJSW'])
    cgd = c['CGDO'] * p['W']

    return SimpleNamespace(
        params=p, cap_params=c,
        BETA=beta, VTH=sgn * vth, VOV=vov,
        REGIONS=regions,
        ID=id_expr,  # 全区域分段电流，不建议直接使用，见 MOS() 文档
        IBS=ibs, CBS=cbs, CGD=cgd,
    )


_CORE = {'N': _build_core('N'), 'P': _build_core('P')}


def MOS(dev, cap=False, plain=RazaviParams, name=None):
    """构造一个 MOS 器件的符号命名空间。

    dev:   'N' 或 'P'
    返回的主要属性
      REGIONS[区域]['Id' | 'gm' | 'gds' | 'gmb']
             区域为 'linear' 或 'saturation'。每一项只在该区域内有效，
             小信号参数应从这里取，例如饱和区 gm = REGIONS['saturation']['gm']。
      ID     全区域分段电流（截止 / 线性 / 饱和）。不建议使用：它不带区域限定，
             容易被误读为饱和区电流；仅供 currents 端口电流与全区域作图使用。
      VTH, VOV, BETA, params, currents, IBS/CBS/CGD（cap=True 时）
      W, L   几何尺寸：给定时为数值，未给定时为符号（可用 m.W、m.L 代入）

    cap:   True 时加入衬底结电流、耗尽层电容与栅漏电容（栅漏电容用同一个 W）
    plain: 参数字典。默认 RazaviParams（取其中 dev 对应的一组）；
           None 表示不代入任何参数，全部保留符号；
           未在字典中给出的参数保留符号。
           几何参数为 W、L（单位 m，例如 W=50e-6, L=0.5e-6）；
           不再接受 WL，请分别给出 W 与 L。
    name:  实例名，默认 nmos1 / pmos1 ...；节点符号为 name.vd 等。
    """
    pol = str(dev).upper()
    if pol not in _CORE:
        raise ValueError("dev 必须为 'N' 或 'P'")
    core = _CORE[pol]
    name = name or next_name('nmos' if pol == 'N' else 'pmos')

    given = select_params(plain, pol)
    if 'WL' in given:
        raise ValueError('参数 WL 已废弃，请分别给出 W 与 L（单位 m）')
    values = {k: v for k, v in derive_model_params(given).items() if k in _MODEL_KEYS}
    values.update({k: given[k] for k in _MODEL_KEYS if k in given})  # 显式给定的优先
    cap_values = {k: given[k] for k in _CAP_KEYS if k in given}

    psubs = {core.params[k]: v for k, v in values.items()}
    psubs.update({core.cap_params[k]: v for k, v in cap_values.items()})

    nd = {t: sp.Symbol(f'{name}.{t}', real=True) for t in ('vd', 'vg', 'vs', 'vb')}
    local = {
        _VGS: nd['vg'] - nd['vs'],
        _VDS: nd['vd'] - nd['vs'],
        _VBS: nd['vb'] - nd['vs'],
    }

    def inst(e):
        return sp.sympify(e).xreplace(local).subs(psubs)

    ID = inst(core.ID)
    currents = {'d': ID, 'g': sp.Integer(0), 's': -ID, 'b': sp.Integer(0)}

    ns = SimpleNamespace(
        name=name,
        polarity=pol,
        cap=bool(cap),
        terminals={'d': nd['vd'], 'g': nd['vg'], 's': nd['vs'], 'b': nd['vb']},
        vd=nd['vd'], vg=nd['vg'], vs=nd['vs'], vb=nd['vb'],
        VGS=local[_VGS], VDS=local[_VDS], VBS=local[_VBS],
        params={k: values.get(k, core.params[k]) for k in _MODEL_KEYS},
        W=values.get('W', core.params['W']),  # 未给定时为符号，可直接用 m.W 代入
        L=values.get('L', core.params['L']),  # 未给定时为符号，可直接用 m.L 代入
        BETA=inst(core.BETA), VTH=inst(core.VTH), VOV=inst(core.VOV),
        REGIONS={r: {k: inst(e) for k, e in d.items()} for r, d in core.REGIONS.items()},
        ID=ID,
    )

    if cap:
        ns.IBS = inst(core.IBS)
        ns.CBS = inst(core.CBS)
        ns.CGD = inst(core.CGD)
        ns.cap_params = {k: cap_values.get(k, core.cap_params[k]) for k in _CAP_KEYS}
        currents['s'] = -ID + ns.IBS
        currents['b'] = -ns.IBS

    ns.currents = currents
    ns.constraints = []
    return ns
