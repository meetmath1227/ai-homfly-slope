"""用 Lin–Zheng, arXiv:math/0601267v1, p.14, Example 5.6 (5.20)
核对 T(3,-4) 的零框架、未约化单行颜色 (1)、(2)。运行 python -B verify_lin_zheng.py。
换元 t=q^(-2)=Q^(-1)，nu=A^(-2)=a^(-1)，A 与 q 独立。
"""

from verify_hecke import ONE, add, degree, hecke, mul


# 原式逐项抄录为 (e, sign, lambda)，每项为 sign * nu^(n*k) * t^(e*k) * s*_lambda。
TERMS = {
    1: [(-1, 1, (3,)), (0, -1, (2, 1)), (1, 1, (1, 1, 1))],
    2: [(-2, 1, (6,)), (0, -1, (5, 1)), (2, 1, (4, 1, 1)),
        (2, 1, (3, 3)), (3, -1, (3, 2, 1)), (4, 1, (2, 2, 2))],
}


def term(n, e, sign, lam):
    """用钩长与内容的乘积计算式 (4.25) 中的 Schur 特化。"""
    k = -4
    num, den = {(-2*n*k, -2*e*k): sign}, ONE
    for i, row in enumerate(lam):
        for j in range(row):
            h = row-j + sum(r > j for r in lam[i+1:])
            num = mul(num, {(1, j-i): 1, (-1, i-j): -1})
            den = mul(den, {(0, h): 1, (0, -h): -1})
    return num, den


def check(n):
    print(f"T(3,-4), color ({n}), t=q^-2, nu=A^-2")
    num, den = {}, ONE
    for e, sign, lam in TERMS[n]:
        p, d = term(n, e, sign, lam)
        print(f"  {lam}: q-degree {degree(p)-degree(d)}")
        num, den = add(mul(num, d), mul(p, den)), mul(den, d)

    p, d = hecke(n)
    if not den or not d or mul(num, d) != mul(p, den):
        raise AssertionError(f"color ({n}): Hecke comparison failed")
    print("  Hecke: exact equality of rational functions in A and q")
    # 各钩长因子关于 q 首一，故总分母的首项系数为 1。
    top = degree(num)
    lead = sorted(((a, c) for (a, j), c in num.items() if j == top), reverse=True)
    coeff = "".join(("+" if c > 0 else "-") + ("" if abs(c) == 1 else f"{abs(c)}*")
                    + f"A^{a}" for a, c in lead).lstrip("+")
    print(f"  q-degree {top-degree(den)}, leading coefficient {coeff}")


if __name__ == "__main__":
    for color in TERMS:
        check(color)
