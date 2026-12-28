# 一个键的自旋、密度与跃迁，能同时限制哪两个动力学量

[第六轮](README.md) · [检验前的约定](PLAN.md) · [第四轮定义](../04/README.md) · [比较表](moments.csv) · [复算](../../verification/round6.md)

先把问题缩小。给出一副分成黑白两色的格子，只准电子在两色之间移动。问任意一组实的自旋单态配对源，在很短时间内会比两个互不关联的电子传播得强还是弱。答案由源的两个端点属于哪种颜色决定。即使源上不同键有复杂的正负号，结论也能保留。**这个结论限制高频端。零频需要另外研究。**

## 1　约定和结果

有限图，无向边可带任意实权。$h_{ij}=-t_{ij}$，仅在不同子格之间非零，$\epsilon_i=\pm1$ 为子格号，$E=\operatorname{diag}(\epsilon_i)$。取 $0<\beta<\infty$，巨正则系综，$U>0$，$\mu=U/2$，无外场。略去常数后

$$
K=\sum_{ij\sigma}h_{ij}c^\dagger_{i\sigma}c_{j\sigma}
  +U\sum_i (n_{i\uparrow}-1/2)(n_{i\downarrow}-1/2).
$$

沿用第四轮式 (1)，$D_F=\sum_{ij}F_{ij}c_{j\downarrow}c_{i\uparrow}$，$F$ 实对称、对角元零。$\Delta_F$ 是完整响应减去**同一体系完整单粒子传播子**的泡。$M_1(F)=\lim_{\nu\to\infty}\nu^2\operatorname{Re}\Delta_F(i\nu)$。把源分成 $EFE=rF$ 的两块。$r=-1$ 跨色，$r=+1$ 同色。对连通图和每块非零源，

$$
\begin{aligned}
r=-1\!:\quad &M_1(F)/U > 4\sum_i\left(\sum_j F_{ij}g_{ij}\right)^2 \ \ge 0,\\
r=+1\!:\quad &M_1(F)/U <0,
\qquad g_{ij}=\langle c^\dagger_{i\uparrow}c_{j\uparrow}\rangle .
\end{aligned}
\tag{6.1}
$$

两个子格各 $a,b$ 个站点时，整个无向非在位源空间有 $ab$ 个正、$\binom a2+\binom b2$ 个负、零个零本征值。任意跨色站点都计入，包括没有直接跃迁的两站。断开图保留非严格界。混合两个子空间时两个二次型相加，存在取值恰好为零的非零源，不能把这种抵消理解成矩阵零本征值。

## 2　化为一个站点与一个轨道

两自旋同时作粒子–空穴变换 $c_{i\sigma}\mapsto\epsilon_i c^\dagger_{i\sigma}$ 保持 $K$，且 $D_F\mapsto-rD_F^\dagger$。利用热迹循环性，两个异块源的对称交叉项在 $\tau$ 和 $\beta-\tau$ 互为相反数。泡也满足该关系。故所有余弦投影，特别是静态与高频矩，均无混合项。

对一块固定 $r$ 的源，逐行定义 $\phi_\sigma=\sum_j F_{ij}c_{j\sigma}$，$w=\sum_j F_{ij}^2$。它与 $i$ 正交，只含子格号 $r\epsilon_i$ 的站点。轨道密度、自旋与配对算符均用 $\phi$ 的双线性写成，不除以 $w$。设

$$
c=-4\langle S_i^z S_\phi^z\rangle,\qquad
C=\langle(n_i-1)(n_\phi-w)\rangle,\qquad
g=\langle c^\dagger_{i\uparrow}\phi_\uparrow\rangle.
$$

第四轮式 (4) 和自旋旋转对称性给 $M_1(F)/U=\sum_i(3c-C)/2$。这里 $c,C,g$ 均随行改变。关键在于能同时约束自旋和密度，且不丢掉轨道中的交叉项。

## 3　为何出现两个平方

只对下自旋作粒子–空穴变换。两份单自旋 Fock 空间有相同的实跃迁 $K_0$，相互作用变成 $-U\sum_i d_i\otimes d_i$，$d_i=n_i-1/2$。对实的保粒子数单自旋矩阵 $P,Q$ 写

$$
\mathcal B(P,Q)=Z^{-1}\operatorname{Tr}[(P\otimes Q)e^{-\beta K'}].
$$

Duhamel 展开每阶都把 $\mathcal B(P,P)$ 写成实平方之和。第 $m$ 阶对站点序列和 $0<s_1<\cdots<s_m<\beta$ 求和、积分，权重为 $U^m/Z$，平方内是

$$
\operatorname{tr}
 \left[P e^{-\beta K_0}d_{i_m}(s_m)\cdots d_{i_1}(s_1)\right],
\qquad d_j(s)=e^{sK_0}d_j e^{-sK_0}.
$$

因此 $\mathcal B$ 对称且半正定。取 $P-\mathcal B(P,I) I$ 得
$\mathcal B(P,P)\ge\mathcal B(P,I)^2$。$P$ 可为实反对称矩阵。此处是两个空间之间的双线性型。

**严格性。** 若等号成立，中心化后的每个平方都须在开放时间单形内恒为零。有限维实解析性将零延到任意时刻，可在零时刻分别取导数。所有由 $I,d_i,[K_0,d_i]$ 组成的词都给零迹。它们生成每个固定粒子数块的全矩阵代数，理由如下。

1. 各 $n_i$ 与 $1-n_i$ 的乘积给出每个占据构型的投影。
2. 在 $[K_0,d_i]$ 两侧夹两个只差一次沿非零边跳跃的构型投影，得到相应矩阵单位乘非零常数。
3. 连通图的边交换生成站点的任意置换。在给定占据构型上，交换两个同样占据的站点可跳过。故同粒子数的任意两个构型能由这样的单位相连。真空和满占据已由投影覆盖。

于是中心化矩阵乘 $e^{-\beta K_0}$ 与所有保数矩阵的迹配对为零。热矩阵可逆，$P$ 必为标量。这里用到了有限正温、巨正则、连通性和严格正的 $U$，没有宣称严格间隙在格子增大时保持不变。

取 $A=c_i^\dagger\phi$ 为单自旋跃迁。下自旋变换把 $A$ 变成 $-r A^\dagger$。用自旋和 $\eta$ 赝自旋两种旋转对称性，

$$
S_i^+ S_\phi^-=-A_\uparrow A_\downarrow^\dagger,\quad
\langle S_i^+ S_\phi^-\rangle=-c/2,\quad
\langle A_\uparrow A_\downarrow\rangle
=\langle P_i^\dagger P_\phi\rangle=rC/2,
\qquad P_i=c_{i\downarrow}c_{i\uparrow}.
$$

最后一式可先在同色子格内作实正交基变换，以 $\phi/\sqrt w$ 为其中一轨道。$\sum_j\epsilon_j P_j^\dagger$ 不受此变换影响，再把权重 $w$ 乘回。由此

$$
\mathcal B(A,A)=\mathcal B(A^\dagger,A^\dagger)=-r c/2,\quad
\mathcal B(A,A^\dagger)=-C/2.
$$

定义 $N_\pm=\mathcal B(A\pm A^\dagger,A\pm A^\dagger)=-r c\mp C$。有 $N_+\ge4g^2,\ N_-\ge0$。非零行和连通图给严格不等式。逐行代回，

$$
(3c-C)/2=
\begin{cases}
 N_+ + N_-/2 & r=-1,\\
 -N_+/2-N_- & r=+1 .
\end{cases}
$$

这就得到式 (6.1)。以一条跨色键 $F_{ij}=F_{ji}=1/\sqrt 2$ 为例，$c_{ij}-C_{ij}\ge4g_{ij}^2$ 且 $c_{ij}+C_{ij}\ge0$，下标 $ij$ 此时指原始站点上的量。

## 4　同一约束为何排除严格局域的自能

把单粒子自能写成 $\Sigma(z)=U I/2+S_1/z+S_2/z^2+\cdots$，用 $z$ 表复频率。半填充时 $S_1=U^2 I/4$。令 $\mathcal L X=[X,K]$，$\psi_i=(n_{i\downarrow}-1/2)c_{i\uparrow}$。在反对易子内积下 $\psi$ 与单电子子空间正交，$\mathcal L c=h c+U\psi$。对投影后的 resolvent 展开，或将电子谱矩代入 Dyson 逆矩阵，均得

$$
(S_2)_{ij}=U^2\langle\{[\psi_i,K],\psi_j^\dagger\}\rangle.
$$

具体地，单粒子 $1/z^{m+1}$ 系数记为 $G_m$，$G_0=I,G_1=h$，则
$S_2=G_3-G_2G_1-G_1G_2+G_1^3$。数值核对用这一路径，完全从电子添加、移除谱取矩。

对于 $i\ne j$，相互作用的在位对易子无贡献。写 $d_i=n_{i\downarrow}-1/2$，$[d_i,K]$ 的 $ij$ 部分为 $h_{ij}(c^\dagger_{i\downarrow}c_{j\downarrow}-c^\dagger_{j\downarrow}c_{i\downarrow})$。两种跃迁分别给

$$
(S_2)_{ij}/U^2=h_{ij}\langle d_i d_j+S_j^+S_i^- -P_j^\dagger P_i\rangle
=\tfrac34 h_{ij}(C_{ij}-c_{ij}).
\tag{6.2}
$$

最后一步仅需对 $h_{ij}\ne0$ 使用跨色关系。粒子–空穴对称使对角 $S_2$ 消失。于是任意非零跃迁边有

$$
\boxed{\frac{(S_2)_{ij}}{U^2 t_{ij}}=\tfrac34(c_{ij}-C_{ij})\ge3g_{ij}^2},
\qquad
\frac{M_1(\text{单键})}{U}=c_{ij}+\frac{2(S_2)_{ij}}{3U^2 t_{ij}} .
$$

有限连通图上第一条界严格，即使某条带符号跃迁的 $g_{ij}$ 刚好为零。于是精确自能在高频至少有一个非局域项。用局域自能作近似的数值误差仍要分问题判断。这与无限配位数极限并不矛盾。

### 尺寸无关的较弱下界

假设所有边等价，$t>0$，配位数 $z_c$ 固定，有完美匹配。用 $p=T\log Z$ 表示**全系统**的量。整体跃迁从零放大到 $t$，凸性给 $t p'(t)\ge p(t)-p(0)$，左侧为 $2N z_c t g$。只保留一组不相交的二聚体，恢复其余边时初始导数为零，第二次用凸性得

$$
g\ \ge\ \frac{T}{4 z_c t}\log\frac{Z_{\rm dimer}(t)}{Z_{\rm dimer}(0)} >0 .
$$

每个二聚体在有限温度有非零动能涨落，迹对跃迁是偶函数且严格凸。取固定 $U,T,t,z_c$ 的周期格序列时，这条下界可传给相应的局域关联极限。此论证既不要求有序，也不提供 $T_c$。非均匀图不能把平均动能直接分摊给每条边。

## 5　与已知工作的关系

自旋反射正性、半填充反铁磁符号与自能的谱矩方法已有研究。参见 Tian 的[有限温符号结果](https://doi.org/10.1103/PhysRevB.63.224413)（[题录](https://scispace.com/papers/antiferromagnetic-correlation-in-the-half-filled-strongly-3d1vtn8ftp?utm_source=chatgpt&utm_medium=tool)）及 Herrmann、Nolting 的[谱矩表示](https://arxiv.org/abs/cond-mat/9702022v2)式 (28)–(31)。本页把这些工具用于第四轮定义的**减泡矩阵**，给出逐行界、严格性与单粒子自能限制。尚未完成优先权核查。相关文献范围、数值残差和反例见[本轮记录](README.md)。
