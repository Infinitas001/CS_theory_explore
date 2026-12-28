# 从中性电流到有误差界的配对积分

[第五轮概览](README.md) · [后来的短推导](thermal.md) · [数值反例](stability.md)

## 1　记号与归一化

用 $L$ 表示站点数，$\hat N$ 表示电子数，$\beta=1/T$。哈密顿量为

$$
H=-\sum_{\langle ij\rangle,\sigma} t_{ij}(c^\dagger_{i\sigma}c_{j\sigma}+c^\dagger_{j\sigma}c_{i\sigma})
+U\sum_i n_{i\uparrow}n_{i\downarrow},\quad K=H-\mu\hat N.
$$

主试验中所有边只计一次，$t_{ij}=1$。分两色标号 $\varepsilon_i=\pm1$，所有非零跳跃都跨色，且为实数。探针矩阵实对称、只连接异色站点，$\sum_{ij} F_{ij}^2=1$。定义

$$
D_F=\sum_{ij}F_{ij}c_{j\downarrow}c_{i\uparrow},\quad
C_F(\tau)=\langle D_F(\tau)D_F^\dagger\rangle_K,\quad
\chi_F=\int_0^\beta C_F(\tau)\,d\tau .
$$

单键两个方向的系数各 $1/\sqrt2$。四格点的 $d$ 源沿环交替取 $\pm1/\sqrt8$，扩展 $s$ 全取正号。六格点的 $\cos k$ 源全取 $1/\sqrt{12}$。分离键取 $01$ 和 $(L/2,L/2+1)$ 的同号、异号组合，均再除以 $\sqrt2$。[实现](../../hubbard/r5_common.py)

写 $g_{ij}(\tau)=\langle c_{i\uparrow}(\tau)c^\dagger_{j\uparrow}\rangle_K$。本题实数、无自旋极化，$g^T=g$。静态泡是 $B_F=\int_0^\beta\mathrm{tr}(F g F g)\,d\tau$。主表用 96 个 Gauss–Legendre 点对单电子部分积分，目标表独立用 128 个点。下文的 11 个时刻只指对分类电流的采样。

## 2　为什么电流能携带配对信息

令 $\eta_z=(\hat N-L)/2,\ \eta^+=\sum_i\varepsilon_i c^\dagger_{i\uparrow}c^\dagger_{i\downarrow},\ \eta^-=(\eta^+)^\dagger$。置 $h=U-2\mu$。由反对易关系和跨色实跃迁，

$$
H_*=H-U\eta_z,\qquad [H_*,\eta_\alpha]=0,\qquad K=H_*+h\eta_z-\mu L .
$$

因此同一多重态 $|a,j,m\rangle$ 的 $K$ 能量为 $E^*_a+hm-\mu L$。这里 $j$ 是总赝自旋，$m$ 是其 $z$ 分量，$a$ 包含其余标签。取球张量分量

$$
T_{-1}=D_F,\quad
T_0=\frac{[\eta^+,D_F]}{\sqrt2}
=\frac1{\sqrt2}\sum_{ij,\sigma}\varepsilon_i F_{ij}c^\dagger_{i\sigma}c_{j\sigma},\quad
T_{+1}=\frac{[\eta^+,T_0]}{\sqrt2}=D_F^\dagger .
$$

$T_0^\dagger=-T_0$，取可观测电流 $J=iT_0$。相邻分量通过升降对易子相连。$h=0$ 时系综和演化都具备赝自旋旋转对称性，所以 $C_J(\tau)=\langle J(\tau)J\rangle=C_F(\tau)$。这一步有明确的[已有工作](literature.md)。一般的次近邻跨同色跃迁、站点势和错误的探针都可能破坏它。

## 3　掺杂时怎样转移分支权重

记 $c_{jk}(m,q)=|\langle jm;1q|k,m+q\rangle|^2$。由 Wigner–Eckart 定理，给定 $a,j$ 和 $b,k$ 的跃迁模方是一个与 $m,q$ 无关的非负数乘 $c_{jk}(m,q)$。初态在关联函数左侧的热迹中。目标相应 $q=+1$，电流相应 $q=0$。有序分支满足 $|k-j|\le1,\ k+j\ge1$，且两者同为整数或同为半奇整数。

每一分支只需一个 $c_{jk}(m_*,0)\ne0$ 的守恒粒子数切片。整数 $j\ne k$ 取 $m_*=0$，整数 $j=k$ 取 $-1$，半奇整数取 $-1/2$。恰好对应 $\hat N=L,L-2,L-1$。数值上先在固定粒子数和自旋投影的空间构造 $\eta^2$，其中 $\eta^+\eta^-$ 可通过双占据与空站交换实现。先按 $\eta^2$ 分块再对角化，防止能量简并导致混合。程序用 `j2,k2,m2` 存标签的两倍。

取 $s=\tau/\beta$、$e_j=\min_{a\in j}E^*_a$、$e_0^{\rm g}=\min_j(e_j-|h|j)$ 和

$$
Z'=\sum_{ajm}\exp[-\beta(E^*_a+hm-e_0^{\rm g})].
$$

偶数站点的全部赝自旋多重态可由 $m=0,-1/2$ 两个中心切片各取一位代表恢复。每条分支保存的非负输入是

$$
S_{jk}(s)=\sum_{a,b} e^{-\beta[(1-s)(E^*_a-e_j)+s(E^*_b-e_k)]}
|\langle b,k,m_*|J|a,j,m_*\rangle|^2.
$$

对所有合法的 $m$ 求和，得到

$$
W_{jk}^{q}(s)=
\frac{\sum_m c_{jk}(m,q)\,
e^{-\beta[(1-s)(e_j+hm)+s(e_k+h(m+q))-e_0^{\rm g}]}}
{Z' c_{jk}(m_*,0)} .
$$

$$
\boxed{C_J(\beta s)=\sum_{jk} W^0_{jk}S_{jk},\qquad
C_F(\beta s)=\sum_{jk} W^1_{jk}S_{jk}.}
$$

上式中所有贡献都非负。计算使用分支自己的能量原点，以免先把稀有支压到舍入噪声里，再乘以巨大的玻尔兹曼因子。[分块、矩阵元和权重](../../hubbard/neutral.py) · [具体输入表](currents_square.csv)

## 4　为什么有限个时刻足以给出严格半宽

以下论证对有限体系的正自关联谱成立，不要求赝自旋对称性。设 $p_a$ 为归一化热权重，$\Delta E=E_b-E_a$ 为加入一对电子的巨正则能量差。对虚时间关于中点取平均。

$$
g_c(u)=\frac{C_F(\beta(1-u)/2)+C_F(\beta(1+u)/2)}2
=\sum_{ab}\sqrt{p_a p_b}\,|D_{ab}|^2\cosh\!\left(\frac{\beta\Delta E\,u}2\right)
=\sum_{r\ge0} A_r u^{2r}.
$$

$A_r\ge0$，$\chi_F=\beta\int_0^1g_c(u)du$。把导数移到端点，

$$
\sum_{r\ge1} 2r A_r=g_c'(1)=\frac{M_1^C}{4T},\quad
M_1^C=\sum_{ab}(p_a-p_b)\Delta E\,|D_{ab}|^2\ge0.
$$

选正权 $w_i$，$\sum w_i=1$。只要对每个整数 $r\ge1$ 都有

$$
\left|\frac1{2r+1}-\sum_i w_i u_i^{2r}\right|\le 2r\kappa_p ,
$$

就能直接逐项相加。

$$
\boxed{Q_p=\frac1T\sum_i w_i g_c(u_i),\qquad
|\chi_F-Q_p|\le\frac{\kappa_p M_1^C}{4T^2}.}
$$

本式用**完整**的 $M_1^C$。直接对扣泡后的有符号谱用同一论证会出错。预测时先从单粒子泡的端点导数算 $M_1^B$，再加上[第四轮式 (4)](../04/README.md)由正常态等时自旋和密度给出的 $M_1^\delta$。减精确泡不改变半宽。数值泡积分、输入误差与浮点舍入另计。

[规则和整数核查器](../../hubbard/time_rule.py)把 $u_i$、$w_i$ 分别量化到 $10^{-9}$、$10^{-15}$，中点权由归一化补齐。先数值搜索近似指数和，再固定节点做非负线性规划。选择只针对幂函数，不使用 Hubbard 数据，也不主张最优。对 $r=1,\ldots,8192$ 用单位 $10^{-28}$ 的整数上下取整夹住各幂，清分母核对不等式。超过此点时两项各自单调下降，它们之差的绝对值不会超过二者较大的那项。数值搜索不参与证明。

| 对称节点 $p$ | 不同时刻数 | $\kappa_p$ 上界 |
|---:|---:|---:|
| 1 | 1 | 0.166666666667 |
| 2 | 3 | 0.00325048 |
| 4 | 7 | 0.0000333714 |
| 6 | 11 | 0.00000128462 |
| 8 | 15 | 0.000000085372 |

## 5　对照和噪声

同一规则分别对普通电流和它的泡求积，记作 $J_6,B_{J6}$。比值法给 $B_F(J_6/B_{J6}-1)$。常数顶角法给 $(B_F^{-1}-B_{J6}^{-1}+J_6^{-1})^{-1}-B_F$，分母非正时不定义。两者没有上述积分证书对跨通道替代的保护。自由泡对照只换掉减数，因此连基准也变了，用来测量对正常自能的依赖。

若每个 $S$ 的相对误差不超过 $\epsilon$，固定其他输入，非负性保证 $|\Delta Q_6|\le\epsilon Q_6$。若给每个时刻的物理分支量 $I_{jk}=W^0 S$ 一个总预算 $\sum|\Delta I_{jk}|\le a$，最坏放大率是该时刻的 $\max_{jk}W^1/W^0$。用同一正权求积得到 `absolute_gain`。把 $|Q_6-B_F|$ 减去半宽和 $10^{-8}$ 后的正余量分别除以两种放大率，就是[预算表](noise.csv)。不确定的化学势、态分类、泡和矩会引入更多误差。

[正常态输入实现](../../hubbard/normal.py) · [估计](../../hubbard/forecast.py) · [直接参照](../../checks/r5_reference.py) · [评分](../../checks/r5_score.py)
