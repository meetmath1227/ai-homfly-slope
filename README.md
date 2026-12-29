# AI-generated candidate counterexamples to the HOMFLY-PT slope conjecture

**Research record · independent human review pending**<br>
**AI 数学探索记录 · 尚无独立人工复核记录**

OpenAI Codex generated the candidate family, proofs, manuscript and verification code in response to a human research question. The account hosting this repository identifies its maintainer. The manuscript has no named author. No claim of priority or peer review is made.

[Read the six-page draft](paper/manuscript.pdf) · [LaTeX source](paper/main.tex) · [Research and review log / 研究记录](RESEARCH.md) · [Check output](verification/expected.txt)

## Start with one knot

For the closure of the braid $(\sigma_1\sigma_2)^{-4}$, the draft predicts a HOMFLY-PT slope of **16**. The nonzero boundary slope has magnitude **12**. Changing the global sign convention cannot remove this difference.

The question is whether the degree calculation uses exactly the invariant in [van der Veen, Definition 1 and Conjecture 1](https://arxiv.org/abs/1501.00123). For coprime $3 \le m < \ell$, the draft claims that the negative torus knot $T(m,-\ell)$ satisfies

$$
4\mathcal S(T(m,-\ell))=\{2\ell(m-1)\}, \qquad 2\ell(m-1)-m\ell=\ell(m-2)>0.
$$

Here the invariant is zero-framed and unreduced, with symmetric color $(n)$. The scripts measure degrees in $q$, where $Q=q^2$ is the conjecture variable. Divide the printed degrees by two before computing the slope in $Q$.

For $T(3,-4)$ and $n=2$, the rectangle $(2,2,2)$ contributes the highest generic degree. At $A=q^2$ its quantum dimension vanishes because box $(3,1)$ contributes $Aq^{-2}-A^{-1}q^2$. The highest surviving term comes from $(3,3)$.

| Partition | Generic degree in q | Degree in q at rank 2 |
|---|---:|---:|
| (6) | -22 | 22 |
| (5,1) | -6 | 36 |
| (4,1,1) | 10 | vanishes |
| (3,3) | 6 | 48 |
| (3,2,1) | 16 | vanishes |
| (2,2,2) | 22 | vanishes |

## Reproduce the finite checks

Run from the repository root with Python 3.10 or later. Only the standard library is used. Tested with Python 3.12.16.

~~~sh
python verification/run.py
~~~

The runner executes the three checks with assertions enabled and compares their output with the archived transcript. Success ends with **All checks passed and matched expected.txt.**

| Script | Scope |
|---|---|
| [Adams coefficients](verification/verify_adams.py) | With --extended, 3,443 coefficient checks, 105 generic degree checks and 460 fixed-rank checks |
| [Hecke calculation](verification/verify_hecke.py) | Exact two-variable comparisons for colors 1 and 2 of the example knot |
| [Lin–Zheng expansion](verification/verify_lin_zheng.py) | Compares the explicit expansion with the same Hecke implementation and prints leading coefficients |

These checks share code and conventions. They cannot establish the general theorem, the boundary-slope classification or the translation between sources. To rebuild the PDF, run `latexmk -pdf main.tex` in `paper/`.

## How to review

Please [open an issue](https://github.com/meetmath1227/ai-homfly-slope/issues) with a specific equation, convention, earlier reference or reproducible discrepancy. In particular, check the framing shift in (2.2) and the factor of two in (1.2). For a stable reference, link to the exact commit reviewed.

## 中文说明

这是一次由人提出研究问题、由 AI 寻找反例并撰写证明的公开实验。建议先看第 2 页例 1.3 和第 6 页的六项计算，再复核第 2 节中两套变量与零标架的对应。上面的命令可复现有限样本计算。欢迎指出错误或已有文献，尤其是可能改变二次项的归一化差异。
