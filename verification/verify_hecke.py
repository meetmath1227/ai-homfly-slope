"""独立计算负三股环面结的零框架、未约化对称色 HOMFLY-PT 不变量。

运行 python verify_hecke.py，只用标准库。先在 H_3、H_6 中逐交叉作乘法和
闭合，取出次数。随后才与 Rosso–Jones 求和作二变量有理函数的精确比较。
变量满足 z=q-q^{-1}，van der Veen 的变量为 Q=q^2。
"""

from functools import lru_cache


# Laurent 多项式 {(A 次数, q 次数): 整数系数}，直接消去同类项。
ONE = {(0, 0): 1}
Z = {(0, 1): 1, (0, -1): -1}
PLUS = {(0, 1): 1, (0, -1): 1}
DA = {(1, 0): 1, (-1, 0): -1}


def add(out, f, a=0, q=0, scale=1):
    """将 f 的两项指数平移 (a, q)，乘 scale 后累加到独立的 out 中。"""
    for (i, j), c in f.items():
        key = (i+a, j+q)
        v = out.get(key, 0) + scale*c
        if v:
            out[key] = v
        else:
            out.pop(key, None)
    return out


def mul(*polys):
    p = ONE
    for f in polys:
        result = {}
        for (a, q), c in f.items():
            add(result, p, a, q, c)
        p = result
    return p


def step(state, i, kind):
    """右乘 T_i、T_i^{-1} 或 T_i+q^{-1}，位置从 0 开始。"""
    out = {}
    for w, p in state.items():
        down = w[i] > w[i+1]
        ws = w[:i] + (w[i+1], w[i]) + w[i+2:]
        add(out.setdefault(ws, {}), p)
        # T_w T_i = T_{ws_i} + [长度下降] z T_w，且 T_i^{-1}=T_i-z。
        same = out.setdefault(w, {})
        if kind == "sym":
            add(same, p, q=1 if down else -1)
        elif kind in ("+", "-"):
            sign = int(down) - int(kind == "-")
            if sign:
                add(same, p, q=1, scale=sign)
                add(same, p, q=-1, scale=-sign)
        else:
            raise ValueError(kind)
    return {w: p for w, p in out.items() if p}


@lru_cache(None)
def trace(w):
    """返回 z^k tr_k(T_w)，tr 是未约化的平面闭合迹。"""
    k = len(w)
    if k == 0:
        return ONE
    j = w.index(k-1)
    x = w[:j] + w[j+1:]
    if j == k-1:
        return mul(DA, trace(x))
    # T_w = T_x T_{k-2} Y，Y=T_{k-3} ... T_j。由迹的循环性和
    # 正卷曲关系 tr_k(T_w) = A tr_{k-1}(T_x Y)。
    state = {x: ONE}
    for i in range(k-3, j-1, -1):
        state = step(state, i, "+")
    total = {}
    for v, coeff in state.items():
        add(total, mul(coeff, trace(v)))
    return mul({(1, 0): 1}, Z, total)


def hecke(n):
    """返回负辫 (σ₁σ₂)^{-4} 的并线迹，经零框架修正后的分子及分母。"""
    assert n in (1, 2)
    state = {tuple(range(3*n)): ONE}
    den = mul(*([Z] * (3*n)))
    if n == 2:
        for i in (0, 2, 4):
            state = step(state, i, "sym")
            den = mul(den, PLUS)
    for i in [n, 0]*4:
        for j in ([i] if n == 1 else [i+1, i, i+2, i+1]):
            state = step(state, j, "-")
    num = {}
    for w, p in state.items():
        add(num, mul(p, trace(w)))
    # 未并线辫的 writhe 为 −8。按该颜色的 twist 乘 θ_(n)^8。
    return add({}, num, a=8*n, q=8*n*(n-1)), den


def degree(f, rank=None):
    if rank is None:
        return max(q for a, q in f)
    specialized = {}
    for (a, q), c in f.items():
        j = q+rank*a
        specialized[j] = specialized.get(j, 0) + c
    return max(j for j, c in specialized.items() if c)


def rosso_jones(n):
    """由 Lin–Zheng 定理 5.1 生成未约化右端，交叉相乘核验整个不变量。"""
    num, den = {}, ONE
    for z in range(n+1):
        for y in range(z, (3*n-z)//2+1):
            lam = (3*n-y-z, y, z)
            # s_λ(1,ζ,ζ²) 的 Weyl 行列式，ζ 为本原三次单位根。
            cols = [2-(v+2-i) % 3 for i, v in enumerate(lam)]
            if len(set(cols)) < 3:
                continue
            sign = (-1)**sum(a > b for i, a in enumerate(cols) for b in cols[i+1:])
            cells = [(i, j) for i, row in enumerate(lam) for j in range(row)]
            ct = sum(j-i for i, j in cells)
            assert ct % 3 == 0
            term = {(8*n, 12*n*(n-1)-8*ct//3): sign}
            hooks = ONE
            for i, j in cells:
                h = lam[i]-j + sum(r > j for r in lam[i+1:])
                term = mul(term, {(1, j-i): 1, (-1, i-j): -1})
                hooks = mul(hooks, {(0, h): 1, (0, -h): -1})
            num = add(mul(num, hooks), mul(term, den))
            den = mul(den, hooks)
    return num, den


if __name__ == "__main__":
    for n, expected in [(1, (5, 17)), (2, (22, 48))]:
        p, d = hecke(n)
        result = tuple(degree(p, N)-degree(d, N) for N in (None, 2))
        assert result == expected, (n, result)
        print(f"n={n}: Hecke generic degree {result[0]}, Jones degree {result[1]}")
        if n == 1:
            # Fang–Zhou arXiv:2610.00303，Example 8.2 的约化多项式。
            example = {(10, 0): 1}
            example.update({(8, j): -1 for j in (4, 2, 0, -2, -4)})
            example.update({(6, j): 1 for j in (6, 2, 0, -2, -6)})
            assert mul(p, Z) == mul(d, DA, example)
            print("  Example 8.2: exact match")
        r, s = rosso_jones(n)
        assert mul(p, s) == mul(d, r)
        print("  Rosso-Jones: exact two-variable match")
