# 第五轮 · 先前工作与本项目的边界

[研究概览](README.md) · [实验对照](../../experiments/kinetic.md)

以下按推导中实际使用的位置组织。对称性起点和实验方法已有文献，后续恒等式、数值界和实现是本项目的推演记录，未作优先权认定。

| 本轮用到的线索 | 核查位置 | 怎样影响本项目 |
|---|---|---|
| Hubbard 模型的赝自旋与 SO(4) | [Yang 与 Zhang，1990](https://doi.org/10.1142/S0217984990000933) · [Zhang，1991 综述](https://scispace.com/papers/so-4-symmetry-of-the-hubbard-model-and-its-experimental-2wsslj1ei7?utm_source=chatgpt&utm_medium=tool) | 固定 $\eta^\pm$ 的交错号和 $U-2\mu$ 这个场的含义 |
| 电流的秩一张量性质 | [Kaneko 等，2019](https://scispace.com/papers/photoinduced-e-pairing-in-the-hubbard-model-15dorro1m9?utm_source=chatgpt&utm_medium=tool) · [预印本 v2](https://arxiv.org/abs/1809.01865v2) 的选择定则和补充材料 | 光激发问题已有 Wigner–Eckart 选态分析。这里用平衡态虚时间迹，保留掺杂时允许的对角分支 |
| 半填充键配对和环流响应的简并 | [Meixner 等，2026](https://scispace.com/papers/on-degeneracies-of-density-magnetic-and-pairing-responses-191h11e1fo2f?utm_source=chatgpt&utm_medium=tool) · [预印本 v1](https://arxiv.org/abs/2606.24755v1) 第 2–3 页及图 1 | 半填充 $d$ 波与相应粒子空穴通道的联系有先例。本文另外处理有限化学势下的热权重、积分半宽和谱窗 |
| $\eta$ 模在中性响应里的谱重 | [Demler、Zhang、Bulut 与 Scalapino](https://scispace.com/papers/a-new-class-of-collective-excitations-of-the-hubbard-model-i-2uqfhbqa3o?utm_source=chatgpt&utm_medium=tool) · [预印本 v2](https://arxiv.org/abs/cond-mat/9512009v2) 第 II 节 | 文献讨论吸引模型中密度激发的极点和配对序。这里的谱窗界使用排斥模型、键探针与有限温正测度，不预设凝聚 |
| 扩展 $s$ 与在位配对的关系 | [Zhang，1990](https://scispace.com/papers/constraints-on-s-wave-pairing-in-the-hubbard-model-1zma770aej?utm_source=chatgpt&utm_medium=tool) | 区分序参量的关系与这里含等时对易子项的静态响应矩阵约束 |
| 局域键电流与动能的读出 | [Impertro 等](https://scispace.com/papers/local-readout-and-control-of-current-and-kinetic-energy-4mc9o340kz4v?utm_source=chatgpt&utm_medium=tool) · [预印本 v1](https://arxiv.org/abs/2312.13268v1) 图 4 | 玻色原子实验给出操作思路。费米模型的频率分辨、全格相干求和与复合算符尚未由此验证 |
| 最近邻一阶相干 | [Zhu 等](https://scispace.com/papers/interference-and-short-range-correlation-in-fermionic-l8ws0pjq4sq5?utm_source=chatgpt&utm_medium=tool) · [预印本 v1](https://arxiv.org/abs/2507.14868v1) 图 5 | 对单带均匀半填充假设下的等权键响应作[条件换算](../../experiments/kinetic.md)。论文没有直接测配对响应 |

**仍需核查**　尚未穷尽所有关于电流、赝自旋以及多点格林函数的 Ward 恒等式，也未建立相同关系在存在同色跃迁和真实多轨道系统中的替代形式。引用只支撑相应背景。表中后续推论的真伪要靠逐式复核和公开计算来判断。
