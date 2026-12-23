# 多样性

一个模块 `alpha_diversity`，一个模块 `beta_diversity`。

**alpha_diversity**：丰富度、Chao1、Shannon、Simpson、覆盖度。测序深度不同会造成假差异，所以要处理深度（稀释或按覆盖度标准化，说明为什么这样选），并画稀释曲线让人看出测够没有。两组和多组的检验、多重比较、效应大小；有区组时按区组来。输入不是计数时，依赖计数的指标要写不适用。

**beta_diversity**：Bray-Curtis、Jaccard、Aitchison 距离；PCoA 和 NMDS（报 stress，太高要提醒）；PERMANOVA，必须同时做离散度检验，离散度不同时明确说 PERMANOVA 的显著可能来自离散度；置换要遵守区组；样品太少、置换总数不够达到显著水平时要直接说。数值和 vegan 对照。
