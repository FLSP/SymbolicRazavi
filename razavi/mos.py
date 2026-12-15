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

    def _fwd_pieces(g, d, b):
        """以 (表达式, 条件) 列表形式返回 n 型正向电流（截止 / 线性 / 饱和）；g, d, b 为 n 型坐标下的 vg, vd, vb。

        体效应按 SPICE MOS1（Berkeley/ngspice mos1load.c）处理：
          b <= 0（反偏）：sarg = sqrt(PHI - b)
          b >  0（正偏）：sarg = max(sqrt(PHI) - b / (2 sqrt(PHI)), 0)，即 sqrt 在 0 点的一阶切线外延
        V_TH = VTO + GAMMA (sarg - sqrt(PHI))。正偏时阈值线性下降，b >= 2 PHI 后取下限 VTO - GAMMA sqrt(PHI)；
        在 b = 0 处 V_TH 及其一阶导数连续，gmb 不发散，且全区间为实数。
        反偏分支写成 sqrt(PHI - Min(b, 0))：lambdify 会对 Piecewise 的所有分支求值，
        这样未被选中的分支也不会出现 NaN（否则会报 RuntimeWarning）。
        """
        sq = sp.sqrt(p['PHI'])
        sarg = sp.Piecewise(
            (sp.sqrt(p['PHI'] - sp.Min(b, 0)), b <= 0),
            (sp.Max(sq - b / (2 * sq), 0), True),
        )
        v_th = vto + p['GAMMA'] * (sarg - sq)
        v_ov = g - v_th
        v_lin = beta * (v_ov - d / 2) * d * (1 + p['LAMBDA'] * d)
        v_sat = beta / 2 * v_ov**2 * (1 + p['LAMBDA'] * d)
        return [
            (sp.Integer(0), v_ov <= 0),
            (v_lin, d < v_ov),
            (v_sat, True),
        ]

    # 源漏互换：V_DS < 0 时电位较低的漏端充当源极。
    # 新源极为 d 节点：V_GS' = vg - vd，V_DS' = -vd，V_BS' = vb - vd；流入原漏极的电流取负。
    # 两组分段直接合并成一个扁平 Piecewise，每段条件同时包含 V_DS 的符号条件。
    rev = [(-e, sp.And(vd < 0, c)) for e, c in _fwd_pieces(vg - vd, -vd, vb - vd)]
    fwd = [(e, sp.And(vd >= 0, c)) for e, c in _fwd_pieces(vg, vd, vb)]
    id_expr = sp.Piecewise(*[(sgn * e, c) for e, c in rev + fwd])

    # 衬底结电流（正向为正，从衬底经结流向源）与耗尽层电容
    ibs = c['JS'] * c['AREA'] * (sp.exp(vj / VT_J) - 1)
    cbs = (c['CJ'] * c['AREA'] / (1 - vj / c['PB'])**c['MJ']
           + c['CJSW'] * c['PERIM'] / (1 - vj / c['PB'])**c['MJSW'])
    cgd = c['CGDO'] * p['W']

    return SimpleNamespace(
        params=p, cap_params=c,
        BETA=beta, VTH=sgn * vth, VOV=vov,
        REGIONS=regions,
        ID=id_expr,  # 全区域分段电流（含 V_DS<0 的源漏互换），见 MOS() 文档
        GM=sp.diff(id_expr, _VGS),
        GDS=sp.diff(id_expr, _VDS),
        GMB=sp.diff(id_expr, _VBS),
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
      GM, GDS, GMB  全区域分段的小信号参数（由 ID 求导）。它们不带区域限定，仅用于画全局曲线，
      ID     全区域分段电流（截止 / 线性 / 饱和）。V_DS<0 时自动做源漏互换（电位较低的漏端作为源），
             电流取负，即 Id 为从漏极流入的电流。它不带区域限定，仅供 currents 端口电流与全区域作图使用。
             体结正偏（V_BS > 0，含源漏互换后的 V_BS' = vb - vd）时，阈值按 SPICE MOS1 的线性外延计算：
             sqrt(PHI - V_BS) 换成 max(sqrt(PHI) - V_BS/(2 sqrt(PHI)), 0)，保证全区间为实数、数值求值无 NaN。
             注意 V_BS 正偏超过约 0.5 V 时体结已明显导通，结果只有数学意义。
             REGIONS 与 VTH 中的表达式不做此处理（保持教科书的 sqrt 形式）。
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
        GM=inst(core.GM), GDS=inst(core.GDS), GMB=inst(core.GMB),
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
