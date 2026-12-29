"""用 Vandermonde 系数提取检验左手环面结的 Rosso–Jones 求和。

使用 Python 3.9+ 标准库，直接运行 python verify_adams.py，或加 --extended 扩大范围。
q 为 {k}=q^k-q^(-k) 的变量，计算零框架、未约化的对称幂着色次数。
公式用 Lin–Zheng arXiv:math/0601267v1 定理 5.1，t=q^(-2)，nu=A^(-2)。
"""

from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from math import gcd, comb


def partitions(size, cap):
    """枚举全部分拆，不设行数限制。"""
    if not size:
        yield ()
        return
    for k in range(min(size, cap), 0, -1):
        for tail in partitions(size-k, k):
            yield (k,) + tail


def adams(lam, m):
    """提取 det(x_i^(L-j)) h_n(x_1^m,...,x_L^m) 中 x^(lam+delta) 的系数。

    L 取分拆的行数。每个排列贡献其符号，条件是对所有 i，
    lam[i]+sigma(i)-i 都是 m 的非负整数倍。因此可按行展开 0-1 行列式。
    """
    @lru_cache(None)
    def minor(columns):
        if not columns:
            return 1
        i = len(lam) - len(columns)
        return sum(
            (-1)**j * minor(columns[:j] + columns[j+1:])
            for j, col in enumerate(columns)
            if lam[i]+col-i >= 0 and (lam[i]+col-i) % m == 0
        )

    return minor(tuple(range(len(lam))))


def degrees(lam, m, ell, n):
    """逐格计算量子维数的次数及 A=q^N 专化次数，略过零项。"""
    cells = [(i, j) for i, row in enumerate(lam) for j in range(row)]
    contents = [j-i for i, j in cells]
    hooks = sum(lam[i]-j + sum(row > j for row in lam[i+1:]) for i, j in cells)
    shift = m*ell*n*(n-1) - Fraction(2*ell*sum(contents), m)
    generic = shift + sum(map(abs, contents)) - hooks
    special = {
        N: shift + N*ell*(m-1)*n + sum(abs(k+N) for k in contents) - hooks
        for N in range(2, m+2) if -N not in contents
    }
    return generic, special


def check(m, ell, n):
    assert 2 <= m < ell and gcd(m, ell) == 1
    generic = []
    ranks = {N: [] for N in range(2, m+2)}
    for lam in partitions(m*n, m*n):
        c = adams(lam, m)
        if not c:
            continue
        assert len(lam) <= m
        h, j = degrees(lam, m, ell, n)
        generic.append((h, lam, c))
        for N, d in j.items():
            ranks[N].append((d, lam, c))

    generic.sort(reverse=True)
    top, winner, coeff = generic[0]
    assert winner == (n,)*m and coeff == (-1)**((m-1)*n)
    assert top > generic[1][0]
    correction = 2*(comb(m+1, 3)-comb(max(m-n+1, 0), 3))
    assert top == ell*(m-1)*n*n - m*m*n + correction
    for N, terms in ranks.items():
        terms.sort(reverse=True)
        h = min(N, m)
        a, b = divmod(n, h)
        target = tuple(m*a+b+(m-h)*(i < b) for i in range(h))
        assert terms[0][1] == target
        assert terms[0][0] > terms[1][0]
        expected = (
            Fraction(m*ell*(h-1)*n*n, h)
            + (-m*ell + N*ell*(m-1) + ell*h + m*(N-h))*n
            - Fraction(b*(h-b)*(m-h)*(ell-h), h)
        )
        assert terms[0][0] == expected
    if m == 2:
        # 与 van der Veen 式 (1) 后负二股辫的 Q 次数作对照，Q=q^2。
        assert top == ell*n*n - 4*n + 2
    if (m, ell) == (3, 4):
        assert ranks[2][0][0] == 6*n*n + 12*n - n % 2
    return top, ranks[2][0][0], top-generic[1][0]


def extended_checks():
    """交叉核查 Weyl 余数判据，并对更多互素参数核查精确次数。"""
    colors = ranks = diagrams = 0
    for m in range(2, 10):
        for n in range(1, 18//m + 1):
            for lam in partitions(m*n, m*n):
                c = adams(lam, m)
                if len(lam) > m:
                    assert c == 0
                else:
                    padded = lam + (0,)*(m-len(lam))
                    cols = [m-1-(r+m-1-i) % m for i, r in enumerate(padded)]
                    inv = sum(x > y for i, x in enumerate(cols) for y in cols[i+1:])
                    assert c == (0 if len(set(cols)) < m else (-1)**inv)
                diagrams += 1
            for ell in range(m+1, m+6):
                if gcd(m, ell) != 1:
                    continue
                top, jones, gap = check(m, ell, n)
                assert gap > 0 and top.denominator == 1
                assert jones == Fraction(m*ell*n*n-(n % 2)*(m-2)*(ell-2), 2)+m*ell*n
                colors += 1
                ranks += m
    print(diagrams, "Adams coefficient checks passed")
    print(colors, "independent-A checks and", ranks, "fixed-rank checks passed")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true", help="覆盖 2<=m<=9, mn<=18, 1<=ell-m<=5")
    if parser.parse_args().extended:
        extended_checks()
        return
    count = rank_count = 0
    print("m ell n  generic_q_degree  Jones_q_degree  gap_to_next_generic_term")
    for m, ell in [(2, 3), (3, 4), (3, 5), (4, 5), (5, 6)]:
        for n in range(1, 16//m + 1):
            print(m, ell, n, *check(m, ell, n))
            count += 1
            rank_count += m
    print(count, "independent-A checks and", rank_count, "fixed-rank checks passed")


if __name__ == "__main__":
    main()
