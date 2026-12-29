# Research record / 研究记录

This is a retrospective summary of the research process. The original conversation and private background materials are excluded.

## 研究路径

1. **人的输入。** 提出 HOMFLY-PT slope 猜想的研究问题，提供双扭结研究背景，指出依赖特定结族解析表达式的推广局限，并要求尝试证明猜想、重新核查反例和检索已有结果。
2. **AI 的候选反例。** Codex 转向负环面结，利用 [Lin–Zheng 定理 5.1](https://arxiv.org/abs/math/0601267) 的 Rosso–Jones 展开寻找最高次项。这个方法仍依赖环面结公式，适用范围限于文稿的假设。
3. **AI 的证明思路。** 用 Cauchy 恒等式在单位根处计算 Adams 系数，限制分拆的行数。再比较平方和、行权重及对角线下方的格子，论证非零项中矩形分拆唯一达到最大次数。若两项并列，就需要另行排除首项抵消。
4. **特化检验。** 固定秩会消去行数超过秩的分拆。第 4 节用移位行长的模条件寻找剩余项的最大值。在秩 2 下，与 [Garoufalidis 第 4.8 节](https://arxiv.org/abs/0911.3627) 对照时需同时处理手性、变量和约化因子。
5. **AI 复核与修订。** 将行权重 B 的定义扩展到任意分拆，使转置分拆也适用。严格次数比较限定于非零 Adams 系数。边界斜率比较取绝对值，参考 [Kalfagianni–Tran 定理 2.2 证明末段](https://arxiv.org/abs/1501.01574v3)。AI 起草并修订了英文稿、脚本及本记录。

## Evidence and limits

The archived run uses exact arithmetic. The extended sweep uses m from 2 to 9, positive n with mn at most 18, coprime ell from m+1 through m+5 and ranks 2 through m+1. The two checks for the three-strand braid share polynomial arithmetic. Their agreement could preserve a shared convention error.

The draft is retained in its original theorem-and-proof form. The statements inside it are AI-generated claims. No human endorsement is implied by publication of these files.

## Independent human review / 人工复核

No independent human verification has been recorded. AI checks do not count as human review.

| Scope | Status | Suggested test |
|---|---|---|
| Variables and framing | Pending | Derive (1.2) and (2.2) from both sources, including writhe and the unknot |
| Maximal term | Pending | Check the strict comparison for nonzero terms, especially n smaller than m |
| Fixed rank | Pending | Check the exchange argument in Theorem 4.1 and the case N=m |
| Topology | Pending | Verify the complete boundary-slope set for the chosen peripheral basis |
| Literature | Open | Identify prior work giving the same counterexamples or a corrected conjecture |

For each future review, record the commit, date, precise scope, method, result and public evidence. Include a reviewer name only with permission.

## Open questions / 待研究

- Does the leading degree stabilize at finite rank for more general knots, and can braid index bound the threshold?
- Which additional hypotheses, if any, would restore the proposed slope inclusion?
- Can the example be derived directly from a state sum in the original variables?

These are questions for investigation. Their novelty has not been established.
