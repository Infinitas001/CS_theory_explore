# 高温超导研究笔记 02　同一张静态散射图，为什么会长出不同的配对态？

**2026 年 12 月 27 日　第二轮研究记录**  
承接 `high_Tc_notebook.md` 第 04、05、07 节。单位为 meV 和 K，二维晶格计算单独取 $t=1$。本文保留全部模型定义，可独立复算。

> **一个反例改变了本轮的研究方向。** 在下面的四区模型里，可以同时保持静态散射矩阵、每个区在每个频率的总散射强度、正常态自能，甚至配对温度不变，却把领先态从 $s_\pm$ 改成 $d$ 波。少掉的信息是同一份散射强度在不同能量上究竟连接了谁。

我把本轮的候选物理命题写成一句可以检验的话。**当排斥型涨落同时产生配对和正常态重整化，且高能谱重有限时，最有利于高温变号配对的分配，是把高能权重优先给连接异号能隙的路径，让连接同号能隙的散射尽量接近准静态。** 这个命题在一个明确的极值问题中几乎达到最优。对真实材料，必须先找出配对核与正常核在多大程度上共用同一组谱。

| 研究记录 | 得到的结果 | 证据性质 |
|---|---|---|
| 01–03 | 用同一个静态核得到不同的配对对称性，构造同温度的双解 | 可复算反例 |
| 04 | 允许每条路径有独立频谱，仍能给出条件性温度上界 | 解析推导与有理数验证 |
| 05 | 真正需要多少高能耦合？给出排除界和几乎触界的构造 | 对一整类模型做极值检验 |
| 06 | 正常态重整化有偏差时，结论能保留多少 | 灵敏度分析 |
| 07 | 在二维方格能带上破坏、再部分恢复动量和能量的关联 | 模型内独立检验，包含失败样本 |
| 08 与附录 | 让独立实验选择理论，并记录关键不等式的复核办法 | 可否证条件、推导、复算代码 |

## 01　先用实验决定该放弃哪个简化

第一轮的四区算例把不同动量上的涨落写成相同频谱乘以不同强度。若 $\chi''(\mathbf q,\omega)=A(\mathbf q)S(\omega)$，做完仪器分辨率和背景修正后，不同能量的动量图只应改变亮度。归一化后的长短轴方向必须相同。

Wang 等对 $\mathrm{Ba}_{0.67}\mathrm K_{0.33}\mathrm{Fe}_2\mathrm{As}_2$ 做了一个很直接的检验 [1]。在 $T_c$ 以上，反铁磁波矢附近的等能图随能量改变。

| 能量 | 自旋激发的动量分布 |
|---|---|
| $5\pm1$ meV | 纵向拉长 |
| $15\pm1$ meV | 近似各向同性 |
| $50\pm10$ meV | 横向拉长 |

这些图给出了舍弃单一乘积形式的实验动机。它们还没有告诉我们投影到不同轨道后的配对顶角。这里的钾含量是 0.33，以下借用拉曼信息的晶体则是 0.40。

另一个容易混淆的地方出现在 $x=0.40$。Christianson 等在 7 K 测得约 14 meV 共振，在 50 K 未见同样的峰 [2]。Zhou 等用共振非弹性 X 射线散射看到了延伸到约 150 meV 的磁激发 [3]。所以本轮给 14 meV 两种用途，一是低能试探模，二是划分高低能权重的人为界线。把它当作全部正常态涨落的最高能量，只适合做排除试验。80 meV 是选来检验算式的能标。

本轮借用的目标温度 $38.6$ K 来自 Böhm 等的表 I，文中给出的转变宽度为 0.4 K [4]。读图所得 $p\simeq0.86,\ q\simeq0.54$ 来自两个次级通道的反演，反演本身带有模型假设。后面将把依赖这两个数的推论同完全不需要它们的推论分开。

## 02　把每条散射路径的频谱放回方程

### 02.1　约定

把费米面划成若干有效区域。取等权区域、宽带、偶频单态配对。第 $r$ 组涨落携带能量 $\Omega_r$，它在零传递频率的无量纲耦合由实对称矩阵 $W^{(r)}$ 描述。先限定元素非负、对角为零。零频耦合指相互作用在传递频率为零时的值，瞬时相互作用则对所有传递频率取相同的值。此处没有另加瞬时项。

$$
W=\sum_r W^{(r)},\quad d_i^{(r)}=\sum_j W^{(r)}_{ij},\quad
d_i=\sum_r d_i^{(r)}>0,\quad D=\operatorname{diag}(d_i).
$$

允许不同的 $W^{(r)}$ 有不同本征向量、不同的行和，乃至彼此不对易。离散模可以换成有限总权重的正谱积分。最关键的物理假设是同一个 $W^{(r)}$ 在配对方程中给出排斥，在正常方程中给出相应的质量重整化。第 06 节专门破坏这一假设。

在正的费米 Matsubara 频率上取 $n,m=0,1,\ldots$，令 $Y_n=2n+1$，对角矩阵沿用同一符号。取 $k_B=0.08617333262$ meV/K，定义

$$
u=\left(\frac{\Omega}{2\pi k_BT}\right)^2,\qquad
h_0=1,\quad h_l(u)=\frac{u}{u+l^2}\quad(l\ge1),
$$

$$
H_{nm}(u)=h_{|n-m|}+h_{n+m+1},\qquad
B_n(u)=1+2\sum_{l=1}^{n} h_l(u).
\tag{1}
$$

$H$ 中的和号来自偶频折叠。正常自能中正负频率相减，求和后恰好留下 $B_n$。$\Omega\to0$ 表示只剩零传递频率的极限，此时 $H=B=I$。

记 $w_{in}$ 为以 $\pi k_BT$ 计量的重整化正频率。把线性化反常自能除以 $w_{in}$ 记作 $F_{in}$。本轮方程为

$$
w_{in}=Y_n+\sum_r d_i^{(r)}B_n(u_r),\qquad
\Lambda w_{in}F_{in}=-\sum_{r,j,m}W^{(r)}_{ij}H_{nm}(u_r)F_{jm}.
\tag{2}
$$

用 $w^{-1/2}$ 对称化后取最大本征值。降温时 $\Lambda_{\max}=1$ 对应线性配对失稳，记作 $T_{\rm pair}$。获得宏观相位相干还要检验相位刚度、竞争序和涨落。本笔记只用 $T_{\rm pair}\ge T_c$ 作为解释实测超导的必要条件。

### 02.2　使零频图和正常态自能逐点相等

沿用四区 $(h_{yz},h_{xz},e_{yz},e_{xz})$，先取空穴区之间和电子区之间的耦合相等。以每行总耦合 $g$ 为单位，定义

$$
G(a,a',b)=
\begin{pmatrix}
0&b&a&a'\\ b&0&a'&a\\ a&a'&0&b\\ a'&a&b&0
\end{pmatrix},\qquad
e=(a,a',b)=\frac{1}{240}(93,77,70).
\tag{3}
$$

$a$ 连接同轨道的电子与空穴，$a'$ 连接异轨道的电子与空穴，$b$ 连接同类载流子的两个轨道。$-G$ 的三个正本征值分别是 $100/240,86/240,54/240$。这一选择精确再现第一轮采用的两个静态比值。它是满足比值的一个例子。

| 通道 | 四区相对符号 | 两端同号、排斥最难利用的路径 |
|---|---|---|
| $s_\pm$ | $(+,+,-,-)$ | $b$ |
| $d_1$ | $(+,-,-,+)$ | $a'$ |
| $d_2$ | $(+,-,+,-)$ | $a$ |

$d_1,d_2$ 在四重旋转下都变号，它们是同一种旋转对称性下的两种内部结构。全同号的第四个向量对应负半定配对核。

选 $\Omega_L=14$ meV、$\Omega_H=80$ meV。把归一化后的低能零频耦合写成向量 $l=(l_a,l_{a'},l_b)$，规定

$$
0\le l_j\le e_j,\qquad \sum_j l_j=\ell=\frac{70}{240},\qquad
W_L=gG(l),\quad W_H=gG(e-l).
\tag{4}
$$

每种分配都有同一个静态矩阵 $gG(e)$。更强的是，每个区域在任一传递频率的行和都是 $g[\ell h_L+(1-\ell)h_H]$，所以整个正常态分母 $w$ 完全相同。仅有路径和能量的对应关系改变了。

三个配对通道分别由其同号路径 $j$ 标识。利用表中的符号，式 (2) 直接化成三个频率矩阵

$$
K_j=g\,w^{-1/2}
\left[(\ell-2l_j)H_L+
\big(1-\ell-2(e_j-l_j)\big)H_H\right]w^{-1/2}.
\tag{5}
$$

把一份低能权重移到同号路径上，就能把同样多的高能权重移到异号路径上。零传递频率项彼此抵消，剩余变化只出现在非零传递频率。这是本轮最干净的对照实验。

### 02.3　一个解析预言，两个竞争通道会等量反向移动

式 (5) 还能说明为什么测量次级通道比只测主态多出信息。记 $L=g w^{-1/2}H_Lw^{-1/2}$，$R=g w^{-1/2}H_Hw^{-1/2}$，$K_*=\ell L+(1-\ell)R$。从共同谱 $l_j=\ell e_j$ 出发，三个通道的核都是 $(1-2e_j)K_*$。因 $e_j<1/2$，它们共享同一个正的单位主本征向量 $v$。

在固定温度、总谱和静态图下，令 $\sum_j\delta l_j=0$。对称矩阵的本征值微扰公式给出

$$
\begin{pmatrix}\delta\Lambda_s\\ \delta\Lambda_{d_1}\\ \delta\Lambda_{d_2}\end{pmatrix}
=\mathcal C
\begin{pmatrix}\delta l_b\\ \delta l_{a'}\\ \delta l_a\end{pmatrix}
+O(\|\delta l\|^2),\qquad
\mathcal C=2v^T(R-L)v>0 .
\tag{5a}
$$

正号来自 $R-L$ 逐元素为正以及 $v>0$。把少量低能权重从 $a'$ 移到 $b$，再用高能权重反向补偿，$s_\pm$ 变强，$d_1$ 以相同的一阶速率变弱，$d_2$ 精确不变。这个相对斜率在共同谱附近不需要先拟合 $g$。它约束固定温度下的配对本征值，实验中的拉曼峰位还须经响应函数换算。

甚至对有限重排，也有 $\sum_jK_j=K_*$，所以

$$
\sum_j\lambda_{\max}(K_j)\ \ge\ \lambda_{\max}(K_*)
=\left.\sum_j\lambda_{\max}(K_j)\right|_{\text{共同谱}}.
\tag{5b}
$$

用 $v$ 在每个通道中同时试探就能证明。共同频谱使三个通道最大本征值的**总和**达到最小。总和的增长可以分给次级通道，领先通道的强度仍可能下降。

在 38.6 K、$g=2$、256 个正频率下，式 (5a) 得 $\mathcal C=2.539164$。把 $10^{-5}$ 从 $a'$ 移到 $b$，差分斜率为 $+2.539173,-2.539154,0$。把移动量从 0.001 放大到 0.01，三者变化之和从 $1.85\times10^{-6}$ 变到 $1.87\times10^{-4}$，符合一阶抵消后从二阶开始增长的预期。若不同轨道的行和随重排而改变，式 (5a) 的推导就要加上分母的变化。


## 03　反例、反演和一次放宽对称性的检查

### 03.1　相同的正常自能，三种领先态

取 $g=2$。下表前三个数是在 38.6 K 求得的通道最大本征值，温度一栏另行求根。用 256 个正频率，正常分母按式 (1) 求和到准确上限。

| 低能权重的去向 | $\Lambda_s$ | $\Lambda_{d_1}$ | $\Lambda_{d_2}$ | $T_{\rm pair}$ / K | 领先态 |
|---|---:|---:|---:|---:|---|
| 按各路径静态强度分配 | 0.71325 | 0.61340 | 0.38516 | 12.632 | $s_\pm$ |
| 全放在 $b$ | 1.25652 | 0.39198 | 0.17390 | 69.897 | $s_\pm$ |
| 全放在 $a'$ | 0.50705 | 1.13528 | 0.17390 | 55.194 | $d_1$ |
| 全放在 $a$ | 0.50705 | 0.39198 | 0.85868 | 21.111 | $d_2$ |

最高与最低配对温度相差 5.53 倍。这个比值是四个构造的比值，不主张它是全局极值。更有意思的是，第一轮的共同频谱在 $g=2$ 时即使全用 80 meV 也只有 $\Lambda\simeq0.834$。本轮用一部分 14 meV 替换它，反而可以越过 1。改变结论的是低能权重放在哪些路径上。

**数值复核。** 由 128 增至 256 个正频率，四个温度的最大变化约 0.00051 K。取 32 和 64 个正频率时，未经通道约化的 $4M$ 维全矩阵与式 (5) 在目标温度下的最大本征值之差均小于 $2\times10^{-12}$。另取 $M=48$，在 5–200 K 间用 70 个对数间隔温度扫描，四种构造各见一次穿越。把两个能标都设为 80 meV，四种分配的差别消失。这些检查没有预设所有可能频谱下的本征值对温度都单调。

### 03.2　连配对温度也相同，能否辨认机制？

式 (5) 对 $l_j$ 仿射。最大本征值是所有单位向量 Rayleigh 商的上确界，所以它对 $l_j$ 为凸函数。这里各 $e_j\ge\ell$，故每个 $l_j$ 单独都能取遍 $[0,\ell]$。一端低于 1 而另一端高于 1 时，低于 1 的区间只有一个右端点。两端都低于 1 时，整个区间都低于 1。

对 $g=2$ 和 38.6 K，数值求得

$$
\begin{aligned}
\Lambda_s\ge1 &\iff l_b/\ell\ \gtrsim\ 0.66953,\\
\Lambda_{d_1}\ge1 &\iff l_{a'}/\ell\ \gtrsim\ 0.82653,\\
\max_{l_a}\Lambda_{d_2}&\simeq0.85868 .
\end{aligned}
\tag{6}
$$

前两个阈值之和超过 1，所以同时达标不可能。这些比例的分母是**全部低能模贡献的静态耦合**。例如第二行换成 $a'$ 路径自身的低能占比，会得到 $l_{a'}/e_{a'}\simeq0.75139$。二者也都不能直接拿中子峰面积代替。

把刚好达标的路径钉住，其余低能权重按另两条路径的静态比例分摊。用 96 个正频率得到以下一对例子。表中 $l$ 只保留八位小数，实际用未舍入的根。

| $(l_a,l_{a'},l_b)$ | $(\Lambda_s,\Lambda_{d_1},\Lambda_{d_2})$ | 求根所得 $T_{\rm pair}$ |
|---|---|---:|
| $(0.05272953,0.04365779,0.19527935)$ | $(1,0.48998,0.24299)$ | 38.600 K |
| $(0.02886713,0.24107158,0.02172795)$ | $(0.55717,1,0.20101)$ | 38.600 K |

**反演的困难可以精确定位。** 这里配对温度是构造条件，因而复现 38.6 K 不计为预测。即便知道完整的正常自能和零频散射矩阵，再补上这个温度，两个解依旧共存。测定能隙相位或次级通道就有机会排除其中一个。若只改 $g$ 至 1.5，式 (6) 的两条阈值即移到约 82.9% 和 98.6%。这些比例没有跨材料的普适性。

### 03.3　解除不同频率共用同一组本征向量的限制

式 (3) 的特殊性是所有空间散射矩阵都能同时按四个符号向量分解。再取 $g=6$，$l=(0.190,0.071666\ldots,0.030)$，把低能电子区之间的 $b$ 减去 0.030，空穴区之间的耦合增加 0.030。高能部分各作相反变化。静态矩阵仍相同，电子和空穴区的动态行和现在可以不同。

低高两矩阵的对易子 Frobenius 范数为 2.1733。全矩阵解在 $M=128$ 给出 $T_{\rm pair}=18.081$ K，在 $M=64$ 得 18.071 K。将解投到

$$
v_n=\frac{1}{\sqrt2}\big(F_{h_{yz},n}-F_{h_{xz},n},
F_{e_{yz},n}-F_{e_{xz},n}\big).
$$

$v_0$ 与 $v_2$ 忽略整体正负后的夹角为 $5.79^\circ$，后者模长约为前者的 21.2%。对整组 $v_n$ 做最佳秩一分解，剩余 Frobenius 范数占 4.26%，对称对照组约为 $10^{-16}$。这里看到的是同一 $d$ 表示内部的轨道组成随虚频改变。四重旋转对称性仍在，不能据此宣称出现 $s+d$ 混合态。

## 04　放开所有路径的频谱，还能否限制配对温度？

上一节说明，仅看静态图无法选出唯一配对态。现在把问题反过来。让每条路径自由选择对自己最有利的频谱，问这样做仍有哪些温度一定够不到。

### 04.1　将配对收益和正常自能放进同一个二次型

记 $\|F\|_D^2=\sum_i d_i\|F_i\|^2$，$F_i$ 是一个区域的频率向量。以式 (2) 的配对分子减去正常分母的二次型，定义 $\mathcal Q$。在有限截断中，存在非零 $F$ 使 $\mathcal Q\ge0$ 等价于最大本征值至少为 1。以下给出的严格负界对任意频率截断一致成立。写 $X_{ij}=F_i-F_j$、$P_{ij}=F_i+F_j$，直接展开有

$$
\begin{aligned}
\mathcal Q={}&-\sum_i \langle F_i,YF_i\rangle\\
&+\frac12\sum_{r,i<j}W_{ij}^{(r)}
\left[\langle X_{ij},(H_r-B_r)X_{ij}\rangle
-\langle P_{ij},(H_r+B_r)P_{ij}\rangle\right].
\end{aligned}
\tag{7}
$$

当涨落完全冻结，异号项的收益核 $H-B$ 恰好为零，同号项的代价核 $H+B$ 为 $2I$。所以把一条同号边降到极低能量仍会留下代价。另一个极限是完全二分的图，所有边都能同时连接异号区域，同号项便可能全部消失。

定义一个静态量，衡量任意符号和幅值安排最多能在多大程度上利用排斥。

$$
\eta=-\lambda_{\min}(D^{-1/2}WD^{-1/2}),\qquad
0<\eta\le1,\qquad
\sum_{i<j}W_{ij}\|X_{ij}\|^2\le(1+\eta)\|F\|_D^2.
\tag{8}
$$

最后一个不等式来自展开 $D-W$。把每个频率乘上 $\sqrt{Y_n}$ 也成立。另有 $\sum_{i<j}W_{ij}(\|X_{ij}\|^2+\|P_{ij}\|^2)=2\|F\|_D^2$。这两条关系只对总图取值，允许每个单独频段的图偏好完全不同的能隙。

### 04.2　条件性上界

设 $\eta\le\eta_0$，$d_i\le g_m$。记 $f=(1+\eta_0)/2$，$\beta=1/(f g_m)$，行和不设上限时取 $\beta=0$。定义

$$
b_\beta(u)=\sup_{\|z\|=1}\langle z,(H(u)-B(u)-\beta Y)z\rangle ,
\tag{9}
$$

上确界取遍有限支撑向量。附录 A、B 给出两项工具，$b_\beta(u)$ 随 $u$ 不减，在 $0\le u\le2$ 有 $H+B\succeq2I$。若全部 $u_r\le u_*\le2$，则

$$
\boxed{\frac{\mathcal Q}{\|F\|_D^2}
\le \max\{-2,\ f b_\beta(u_*)-(1-\eta_0)\}.}
\tag{10}
$$

**证明。** 式 (8) 给出 $\frac{\beta}{2}\sum_{i<j}W_{ij}\langle X_{ij},YX_{ij}\rangle\le\sum_i\langle F_i,YF_i\rangle$。于是可以把 $\beta Y$ 从每个差向量的收益核扣除。令 $t_X=\sum_{i<j}W_{ij}\|X_{ij}\|^2/(2\|F\|_D^2)$，就得到 $0\le t_X\le f$ 和 $\mathcal Q/\|F\|_D^2\le t_X b_\beta-2(1-t_X)$。对这段直线取最大值得式 (10)。

这条界把许多频谱、许多电子区域的问题缩成一个只含频率的谱问题。若所有涨落低于给定能量，**必要条件**为

$$
b_\beta(u_*)\ge\frac{2(1-\eta_0)}{1+\eta_0}.
\tag{11}
$$

### 04.3　数字从哪里来

先不使用拉曼数据。在 38.6 K 且 $\Omega\le14$ meV 时，$u<0.45$。用有理数验证得 $b_0(0.45)<0.579375$，所以任意总耦合下都必须有 $\eta>0.55076$ 才有机会达标。若能从正常态独立测得 $\eta$ 的可信上限，这一版最干净。

现在使用第一轮的附加假设。令两空穴区的耦合为 $c$，两电子区为 $b$，用静态主 $s$ 本征值归一。设两个静态 $d$ 本征值是 $p,q$。对两种轨道的和与差分别化成二阶矩阵即得

$$
b+c=p+q,\quad (b-c)^2+4(a-a')^2=(p-q)^2,\quad
A=a+a'=\sqrt{(1+b)(1+c)}\ge A_*=\sqrt{(1+p)(1+q)}.
$$

归一化后 $s$ 区的正本征值为 $(1+p+q)/[(A+b)(A+c)]$，分母在 $bc$ 最小时最小。$d$ 区用最小行和约束 Rayleigh 商。故

$$
\eta\le\max\left\{\frac{1+p+q}{(A_*+p)(A_*+q)},\
\frac{p}{A_*+q}\right\}\simeq0.421183<0.4212 .
\tag{12}
$$

只有接受 **$p=0.86,q=0.54$ 是静态核的本征值比** 这项映射，式 (12) 才能接上拉曼实验。第 03 节恰好说明为什么这项映射很脆弱。以下以 $\eta_0=0.4212$ 定义一类条件模型，不将其当作实验误差条。

此时式 (11) 右端为 0.81452294。表内的左右端分别用上、下界夹住这一数值。温度上限按左端向外舍入。

| 行和限制 | 已排除的 $u$ 左端及以下 | 左端 $b_\beta$ 上界 | 右端及其 $b_\beta$ 下界 | 若谱止于 14 meV | 若目标是 38.6 K |
|---|---:|---:|---|---|---|
| 不限制 | 0.711 | 0.814253 | 0.712，0.814882 | $T_{\rm pair}<30.665$ K | 最高能量须超过 17.622 meV |
| $g_m=6$ | 1.378 | 0.814468 | 1.379，0.814920 | $T_{\rm pair}<22.027$ K | 最高能量须超过 24.533 meV |

第一轮的单一频谱界为 34.87 K。本轮假设更宽，界反而更紧，原因在于式 (7) 保留了正常自能与同号散射造成的共同代价。右端的 $b_\beta$ 超过目标只意味着这一项排除依据用尽。这里没有推出高温超导的普适温度上限。

**接近等号的例子。** 令每行总耦合为 $g_m$，组间四条边均分异号强度，每行分给它们 $f$。组内边占 $1-f$ 并冻结。以 $(+,+,-,-)\otimes z$ 试探，组间只剩差项，组内只剩和项。对 $\eta_0\ge1/3$，这张图恰有 $\eta=\eta_0$。取 $g_m=6$，数值解式 (11) 的等号得 $u\simeq1.37817248$。对完整图依次用 16、32、64 个正频率，$\Lambda$ 为 0.9998915、0.9999936、0.9999996。另用 240 个行和不等的随机图检验有限维版本，均满足式 (10)。这些浮点试验用于查错，证明依靠前面的不等式。

## 05　本轮核心结果　高能部分至少要有多少？

仅要求谱中出现一个高能峰，哪怕峰弱到可以忽略，也能通过能量上限的检验。现在多问一步。固定 $T=38.6$ K，允许每条路径有任意正谱，只给出总图的 $\eta$、最大行和和谱的最高能量 $E_{\max}$ 的上限。对第 $i$ 区定义

$$
r_i=\frac{\sum_{\Omega_r>14\ \mathrm{meV}}d_i^{(r)}}{d_i},
\qquad \rho=\max_i r_i .
\tag{13}
$$

设 $\rho_*$ 为这类图中能在目标温度达到 $\Lambda\ge1$ 的 $\rho$ 的下确界。这个量要求**至少有一个电子区域**拥有足够的高能零频耦合。约束所有区域的平均值要引入更多信息。高能和低能在这里按玻色谱的支持划分，$14$ meV 本身计入低能。

### 05.1　双向夹逼

表中每个区间的左端都由对任意图成立的不等式排除，右端都有一张图可以达标。取 $\eta\le0.4212$。数值以百分比表示。

| 每区总耦合上限 $g_m$ | $E_{\max}=50$ meV | $E_{\max}=80$ meV | $E_{\max}=150$ meV |
|---|---:|---:|---:|
| 2 | 56.965%–56.969% | 38.905%–38.907% | 26.857%–26.862% |
| 6 | 25.561%–25.564% | **17.003%–17.005%** | 11.376%–11.380% |
| 不限制 | 8.000%–8.004% | 4.881%–4.885% | 2.843%–2.853% |

如何解读中间一格？若 $d_i\le6$，所有模式都在 80 meV 以内，且每个区的高能占比都不超过 17.003%，即使任意重排不同能量的散射路径，仍无法在 38.6 K 失稳。另有一张图在每区占比 17.005% 就能达标。两端之差为 0.002 个百分点，只表示这个数学优化问题夹得很紧。真实样品的参数远没有这样的精度。

**对照第一轮的同一张静态图。** 式 (3) 固定后 $\eta=5/12$，把证明中的 $\eta_0$ 换成该精确数值即可。构造中把所有异号边按 $93:77$ 分摊，故静态图也精确匹配。

| 静态图为 $gG(e)$，$E_{\max}=80$ meV | 第 01 册共同频谱，仅两模 14 和 80 meV | 本轮任意路径频谱，允许准静态极限 |
|---|---:|---:|
| $g=2$ | 整段混合比例都不能达标 | 39.123%–39.126% |
| $g=6$ | 约 82.21% | 17.200%–17.204% |
| $g$ 不设上限 | 强耦合极限约 49.59% | 5.036%–5.043% |

第二列的数字是第一轮固定两模并按相同比例混合后的结果。第三列额外允许同号边向零能移动，且允许每条边选不同的谱。**两个自由度同时放开**，因此不能把 82.21% 与 17.20% 的全部差值归因于路径与能量的关联。只改变这项关联的干净对照在第 03 节。

### 05.2　证明下界的关键是共用一个频率试探序列

对低能和高能分别取最大本征值会丢失信息，因为两者须作用于同一个 $F$。保留一条对所有路径都相同的正序列 $z_n$。要求它不增、离散凸，并从某处起等于一个正常数。记

$$
C_n(u)=\frac{[(H(u)-B(u))z]_n}{z_n}.
$$

由 $2x_nx_m\le x_n^2 z_m/z_n+x_m^2 z_n/z_m$ 和非负的非对角元，可得

$$
\langle x,(H-B)x\rangle\le \sum_n C_n(u)x_n^2 .
\tag{14}
$$

这只需 $x$ 有限支撑，无需 $z$ 平方可和。对 $1\le l\le n$，$h_l$ 在 $C_n$ 中的系数为 $(z_{n-l}+z_{n+l}-2z_n)/z_n\ge0$。对 $l>n$，系数为 $(z_{l-1-n}+z_{n+l})/z_n>0$。因此 $C_n$ 随 $u$ 不减且非负。

令 $L_n=C_n(u_{14})$，$R_n=C_n(u_{E_{\max}})$，其中 $u_E=(E/2\pi k_BT)^2$。所有低能边可用 $H+B\succeq2I$，所有高能边至少可用 $H+B\succeq I$，后者只用到 $H\succeq0,\ B\succeq I$。先把每条边都当作低能边取界。再把高能边多出来的收益和少付的代价补回去。对每个频率，该补偿至多为

$$
\frac12\sum_{i<j}W_{ij}^{>}\!
\left[(R_n-L_n)X_{ij,n}^2+P_{ij,n}^2\right]
\le \rho\max\{R_n-L_n,1\}\sum_i d_i F_{in}^2 .
$$

这里 $W^>$ 为高能路径之和。最后一步使用了 $X^2+P^2=2(F_i^2+F_j^2)$。代入总图的式 (8)，令 $N_n=\sum_i d_iF_{in}^2$，得

$$
\boxed{
\mathcal Q\le\sum_n N_n
\left[\max\{(f-\rho)L_n+\rho R_n,\ f L_n+\rho\}
-(1-\eta_0)-Y_n/g_m\right].}
\tag{15}
$$

代入某个候选上限 $\rho_0$ 时，只要 $\rho\le\rho_0$，就可把式 (15) 中的 $\rho$ 换成 $\rho_0$。表中全部 $\rho_0<f$，故可将 $L_n,R_n$ 都向上舍入。如果方括号对所有频率严格负且有统一余量，该上限就不够配对。

**无限频率怎么检查？** 对 $n\ge M$ 取 $z_n=z_M$，则

$$
C_n=S(u)-B_n+\sum_{j<M}H_{nj}(z_j/z_M-1),\qquad
S(u)=1+2\sum_{l=1}^{\infty}h_l.
\tag{16}
$$

此时 $C_n$ 单调不增，$Y_n$ 增大。只需检查第 0 至第 $M$ 行。程序以 $M=96$ 合并尾列，找一个候选正向量，乘 $10^{14}$ 后取整。重新检查正性、单调性、凸性和式 (15)。$S$ 在第 512 项截断，余项上界 $2u/512$。将 $\pi$ 包在两个十进制有理数之间，再把 $u$ 向外取整到 $10^{-7}$。浮点本征向量只负责提出候选，最终符号用有理数运算判定。

### 05.3　反向构造

按第 04 节的两组异号构造，每行把 $1-f$ 放在组内零能边，$f-\rho$ 放在组间 14 meV 边，$\rho$ 放在组间 $E_{\max}$ 边。取 $(+,+,-,-)$ 乘以上述整数序列的前 96 项，尾部截为零。相对于 $\|F\|_D^2$，只需验证下式的二次型为正。

$$
(f-\rho)(H_{14}-B_{14})+\rho(H_{E_{\max}}-B_{E_{\max}})
-(1-\eta_0)I-Y/g_m .
\tag{17}
$$

两能量的 $u$ 在这里向下取整，理由是附录 A 的单调性。不限制 $g_m$ 时给构造取有限值 $10^7$。若坚持所有能量严格为正，式 (17) 留下的正余量和连续性允许把零能改为充分小的正能。这个构造是数学上的有利情形，尚未证明近冻结磁性可以在实际晶体里不引发磁有序或额外破对。

以 80 meV、$g_m=6$、$\eta_0=0.4212$ 为例，17.003% 代入式 (15) 的最小负余量约 $9.04\times10^{-6}$，17.005% 的构造用式 (17) 得正余量约 $3.42\times10^{-5}$。另对固定四区图的 39.124% 试验，尾和保守估计后曾留下约 $3.6\times10^{-7}$ 的未决误差。改用 39.123% 后，排除余量约 $2.63\times10^{-5}$。未通过的数值没有用作结论。

## 06　正常态自能若被算大了，结论多快失效？

把式 (2) 的正常分母改为 $Y_n+\kappa\sum_r d_i^{(r)}B_n$，其余不动。若 $\kappa<1$，$\mathcal Q$ 增加 $(1-\kappa)\sum_{i,r} d_i^{(r)}\langle F_i,B_r F_i\rangle$。

先只考察 38.6 K、谱止于 14 meV、$\eta_0=0.4212$。此时 $u<0.45$，$B_n\le\pi\sqrt u\coth(\pi\sqrt u)<2.18$。用 $b_0<0.579375$，式 (10) 留下至少 $1-\eta_0-f\cdot0.579375\simeq0.167096$ 的负余量。保留裸频率项还可多扣 $1/g_m$。因此要推翻这条保守排除界，正常重整化贡献至少要削弱约 7.66%，若 $g_m=6$，至少约 15.31%。

这是排除界能承受的改动。直接求第 04 节极端构造的临界 $\kappa$，取 256 个正频率，在 $g=6$ 得 0.60553，在 $g=10^6$ 得 0.85622。低于这些值，该构造可以越过阈值。所需的实际改动可以比保守界大很多。

这项检验只改变一个标量，无法代表所有顶角修正。第 05 节的百分比也只适用于 $\kappa=1$ 的匹配核。如果正常谱与配对谱的矩阵结构不同，必须把差额重新加到式 (7) 中。

## 07　回到二维能带，检查同一种信息损失会造成多大误差

四区反例经过有意设计。为了判断它暴露的问题会不会出现在一条连续能带上，我回到第一轮的二维方格模型。这里正常核和配对核不同，所以只检验频谱关联的重要性，不套用第 04、05 节的界。

### 07.1　数值实验

用 $t=1$，以 $T$ 表示以 $t$ 为单位的热能。令

$$
\xi_{\mathbf k}=-2(\cos k_x+\cos k_y)+\cos k_x\cos k_y-\mu .
$$

按自由电子填充数定 $\mu$。用每自旋 Lindhard 响应，$\delta=\xi_{\mathbf k+\mathbf q}-\xi_{\mathbf k}$，$\nu_l=2\pi Tl$，晶格有 $N_k$ 个动量点，

$$
\chi_0(\mathbf q,i\nu_l)=\frac1{N_k}\sum_{\mathbf k}
\frac{[n_F(\xi_{\mathbf k})-n_F(\xi_{\mathbf k+\mathbf q})]\delta}
{\delta^2+\nu_l^2},\qquad
\chi_{s,c}=\frac{\chi_0}{1\mp U\chi_0}.
$$

静态零分母用导数极限。保留随机相位近似（RPA）的自旋和电荷响应，以及一次正常自能 [8, 9]。

$$
V_p=U+U^2(3\chi_s/2-\chi_c/2),\qquad
V_n=U^2(3\chi_s/2+\chi_c/2-\chi_0).
$$

$\Sigma=V_n*G_0$，卷积带因子 $T/N_k$。令 $Z=1-\operatorname{Im}\Sigma/\omega_n$，$P=[(Z\omega_n)^2+\xi^2]^{-1/2}$。在偶频、偶宇称子空间求算符 $x\mapsto-P[V_p*(Px)]$ 的最大本征值。这里没有把 $\operatorname{Re}\Sigma$ 反馈到色散，也没有自洽更新粒子数和不可约顶角。接近磁不稳定处的 RPA 误差尤其需要关注。

**操作。** 保持 $\chi_c,\chi_0$ 不动，把非零动量划分为互不相交的组 $\mathcal B$。在组内只保留一条共同的频率曲线。

$$
\widetilde\chi_s(\mathbf q,i\nu_l)=
\chi_s(\mathbf q,0)
\frac{\sum_{\mathbf p\in\mathcal B}\chi_s(\mathbf p,i\nu_l)}
{\sum_{\mathbf p\in\mathcal B}\chi_s(\mathbf p,0)} .
\tag{18}
$$

每一个动量的静态值和每个频率的组内总和严格不变。$\mathbf q=0$ 单独保留，避免给总自旋的非零频率响应引入虚假贡献。所有非零动量放在同一组时，动量与频率的关联被最大程度抹平。这里的改变是一项人工干预，改后的 $\widetilde\chi_s$ 不再由原有的 $\chi_0$ 经同一个 RPA 公式生成。

### 07.2　先把误差定位，再寻找便宜的近似

取填充 $n_e=0.85$、$U=1.7$，每个方向 96 点。表中 $M$ 表示一侧费米频率的数目。

| $T$ | $M$ | 原始动态核 | 仅配对核换共同谱，固定 $Z$ | 配对和正常核一起换共同谱 |
|---|---:|---:|---:|---:|
| 0.04 | 32 | 0.286143 | 0.366525 | 0.405902 |
| 0.02 | 48 | 0.425848 | 0.565996 | 0.630499 |

以第一行为例，固定 $Z$ 已高估 28.1%，同时更新 $Z$ 后高估 41.9%。三个解在交换 $k_x,k_y$ 时变号，在反射 $k_x$ 时不变，均与 $d_{x^2-y^2}$ 对称性一致。本组计算均未越过配对阈值。

为什么会高估？在静态磁响应最大的动量上，原本 $\chi_s(\mathbf q,i2\pi T)/\chi_s(\mathbf q,0)=0.2500$。统一频谱把它抬到 0.6143。于是最强的静态散射路径在第一个非零传递频率上被人为增强了约 2.46 倍。更换成 $64^2$ 网格后，原始值和共同谱值分别为 0.286423、0.406816。只在 $|\mathbf q|>0.5\pi$ 的区域做替换，$64^2$ 上仍得到 0.446237。

据此定义一个只需第一个非零虚频的分组变量

$$
r_{\mathbf q}=\frac{\chi_s(\mathbf q,i2\pi T)}{\chi_s(\mathbf q,0)}.
\tag{19}
$$

若响应有非负谱表示且静态值有限，则 $r_{\mathbf q}$ 是以 $\chi''_s(\mathbf q,\Omega)/\Omega$ 为权重的 $\Omega^2/[\Omega^2+(2\pi T)^2]$ 的平均。它衡量一个动量的散射有多少能延伸到第一个非零虚频，能从实频谱积分得到。

把 $[0,1]$ 等宽分箱，然后在每个箱中用式 (18)。对照组用 $\chi_s(\mathbf q,0)/\max_{\mathbf p}\chi_s(\mathbf p,0)$ 等宽分箱。每次都重算正常自能。在 $96^2,M=32,T=0.04$，得到

| 保留的信息 | $\Lambda_{\max}$ |
|---|---:|
| 完整动量与频率依赖 | 0.286143 |
| 一组共同谱 | 0.405902 |
| 按静态强度分 8 组 | 0.259237 |
| 按 $r_{\mathbf q}$ 分 2 组 | 0.311645 |
| 按 $r_{\mathbf q}$ 分 4 组 | 0.299605 |
| 按 $r_{\mathbf q}$ 分 8 组 | 0.285594 |
| 按 $r_{\mathbf q}$ 分 16 组 | 0.282804 |
| 每个动量只用一个匹配 $r_{\mathbf q}$ 的极点 | 0.252060 |

分组数增加没有给出单调收敛。8 组是探索后保留下来的候选，在下一批算例中不再调节。**分组仍需要每组的平均动态谱**。仅知道静态值和 $r_{\mathbf q}$，还无法还原式 (18)。

最后一行是一次有用的失败。令 $s=\Omega^2/[\Omega^2+(2\pi T)^2]$，则第 $l$ 个非零虚频的归一化响应是 $s/[l^2-(l^2-1)s]$ 的平均。该函数对 $0\le s\le1$ 为凸函数，故 Jensen 不等式给出

$$
\frac{\chi_s(\mathbf q,i\nu_l)}{\chi_s(\mathbf q,0)}
\ge\frac{r_{\mathbf q}}{l^2-(l^2-1)r_{\mathbf q}},\qquad l\ge1.
$$

单极点恰好取这个下界，它倾向于漏掉更高虚频处的响应。这个不等式作用在磁响应上，无法直接推出配对本征值的同方向不等式，因为配对波函数会变号，$Z$ 也会改变。

### 07.3　36 组额外参数和最差案例

固定 $40^2$ 网格、$M=20$，交叉取 $n_e=0.6,0.7,0.8,0.9,1.0,1.1$，$T=0.03,0.06$，$U\max\chi_0=0.55,0.80,0.94$。最后一个参数决定每个算例的 $U$。逐行数据在 `round2_transfer.csv` 中。误差为 $100|\Lambda_{\rm approx}/\Lambda_{\rm reference}-1|$，参考值由同一近似框架中的完整动态核给出。

| 方法 | 中位误差 | 平均误差 | 最大误差 |
|---|---:|---:|---:|
| 全部共用一条谱 | 18.08% | 21.44% | 78.17% |
| 按静态值分 8 组 | 12.97% | 14.50% | 38.67% |
| 按低频比分 8 组 | **1.65%** | **2.96%** | **13.06%** |

低频比分组在 28/36 组里优于共同谱，在 36/36 组里优于静态分组。还有 8 组比共同谱差。所查的两种反射特征在三种替换下均未改变。这里只比较两个对称性指标，不能据此断言节点位置和轨道结构也一致。

取表现一差一好的两个例子，加密网格时保持 $U$ 固定。下表是低频比分 8 组的绝对相对误差。

| $(n_e,T,U)$ | $40^2,M=20$ | $64^2,M=32$ | $96^2,M=32$ |
|---|---:|---:|---:|
| $(0.60,0.03,1.295899)$ | 13.06% | 14.05% | 14.42% |
| $(0.90,0.03,1.953755)$ | 0.829% | 0.266% | 0.129% |

第一行的参考本征值只有约 0.044，小的绝对变化也会造成可观的百分比误差。加密后参考值接近 0.04379，近似却约为 0.03747。误差确实保留下来。这个反例阻止我把一个低频比晋升为普适参数。36 组是同一类能带的数值测试，不代表 36 种实测材料。

## 08　理论如何继续接受检验

### 08.1　能把两个家族放在一起的部分

铁基四区的符号竞争和二维方格能带的 $d$ 波可以在同一算符语言中描述。前者允许不同的散射路径分别偏爱不同配对结构。后者的静态磁峰很强，却未必能在关键的非零传递频率上保持强度。两者共同指出，**对某个候选能隙，必须把散射的能量分布同它连接的两端能隙相位一起记录。**

自旋涨落、竞争波矢、频率依赖和自能的作用早有深入研究 [5–10]。本轮把问题具体化为两个可复核的判断。给定相同的一粒子与静态数据，配对态能否唯一反演？若容许最有利的谱重排，一个受限的涨落理论最低需要多少高能耦合？前者已有反例，后者在式 (2) 的条件下有上下两侧的数值证明。

### 08.2　一个先验写下来的实验判据

先在同一成分、同一应变和接近 $T_c$ 的正常态做动量分辨散射与电子谱分析。用独立的轨道投影、费米速度和正常态自能标定顶角。若写成 $W_{ij}(i\nu)=\int_0^\infty 2\Omega\,\mathcal B_{ij}(\Omega)/(\Omega^2+\nu^2)\,d\Omega$，那么式 (13) 应用到 $2\mathcal B_{ij}(\Omega)/\Omega$ 的积分。这里 $\mathcal B$ 包含顶角和电子相空间，不能等同于裸中子散射强度。

1. **先查能不能排除。** 若独立数据把 $\eta,d_i,E_{\max}$ 的上限分别压到 0.4212、6、150 meV，同时每个区在 14 meV 以上的有效耦合占比上限都小于 11.376%，式 (2) 就无法解释 38.6 K。没有测到的高能尾需要有上界，仅凭仪器截止不能执行这个检验。
2. **再查能不能分辨。** 在式 (3)–(6) 的两模条件下，若 $b$ 承担的低能份额不及 66.95%，$s_\pm$ 在目标温度不能达标。若 $a'$ 承担超过 82.66%，$d_1$ 达标且排斥另一个解。两条数值预测只在固定 $g=2,\ell=70/240$ 时使用。先确定这些正常态参数，再看相位敏感实验和次级拉曼通道。
3. **检验有没有遗漏物理。** 同一套方程若能复现能隙符号，却持续低估测得的正常自能，或只在设置极大近冻结谱重后才能解释温度，就要独立检查瞬时交换、轨道选择性、顶角修正和磁有序。不能继续用同一个 $T_c$ 选择新参数并把拟合当成独立验证。

本轮没有获得同一块晶体上经绝对标定的完整顶角，也没有从微观哈密顿量算出实际晶体的 $T_c$。它给高温变号配对提出了一项更强的要求。**一套成功的机制需要解释，电子结构为何自发地把不同能量的涨落分配到特定路径上，以及这样的分配为何能够在没有先形成磁有序的情况下维持。** 最有价值的下一次计算，是在一个会自行产生这些频谱的多轨道模型中冻结全部正常态参数，再预言次级通道随掺杂交换次序的位置。

---

## 附录 A　为什么式 (9) 对能量单调，如何控制无穷尾项

给定任一频率截断，将长度为 $M$ 的非负不增向量在 $M$ 之后补零，再关于 $-1/2$ 反射到整数轴。$H$ 的作用等于用偶核 $h_{|l|}$ 卷积再取前 $M$ 项。两个关于各自中心对称且往外不增的非负序列，其卷积仍有这种性质。可以把两个序列逐层分解为区间指示函数，卷积就是两个区间的重叠长度。

给 $H-B-\beta Y$ 加充分大的单位阵后，额外对角元非负且不增，整个矩阵保持上述锥。$u>0$ 时矩阵正，从全一向量作幂迭代，最大本征向量可取非负不增。$u=0$ 直接由对角阵处理。对任一这样的零延拓向量，$h_l$ 在二次型中的系数是

$$
2\sum_{n\ge0}z_{n+l}(z_n-z_{n+l})
+\sum_{n=0}^{l-1}z_nz_{l-1-n}\ge0,\qquad l\ge1.
$$

每个 $h_l$ 随 $u$ 增大，所以有限截断的最大值不减。再对截断取上确界即得式 (9) 的单调性。同样的论证应用于式 (17) 中截断的试探向量。

**式 (11) 的数值认证。** 取前 48 项正整数，令其余 $z_n=z_{48}>0$ 且不超过前面任何一项。将式 (14) 的逐行上界减去 $\beta Y_n$，第 48 行以后的尾项由式 (16) 控制。上界计算将 $S$ 在第 256 项截断，余和至多 $2u/256$。下界取前 48 项的有限 Rayleigh 商。在上述步骤里从浮点运算得到整数向量后，用 `Fraction` 重新计算分子、分母和每个不等号。代码 `b_certificate` 对应这一步。它不要求第 05 节中跨能量共用的离散凸性。

## 附录 B　为什么低能区有 $H+B\succeq2I$

不能从矩阵逐元素非负直接推出这个结论。在 $u=3$，取 100 个正频率已经找到 $H+B$ 的最小本征值约 1.966825。下面只认证 $0\le u\le2$，高能区的式 (15) 用了较弱的界。

**第一步，压住第 3 行以后的整个尾块。** $u=0$ 时等号成立。对 $u>0$ 定义 $J=(H+B-2I)/u$，$a_0=0$，$a_l=1/(l^2+u)$。有

$$
J_{nm}=a_{|n-m|}+a_{n+m+1}+2\delta_{nm}\sum_{l=1}^n a_l .
$$

与附录 A 相同的反射把 $H$ 实现为整数轴卷积在偶延拓子空间上的限制。卷积的傅里叶符号为

$$
\sum_{l\in\mathbb Z} h_{|l|}e^{il\theta}
=\pi\sqrt u\,\frac{\cosh((\pi-|\theta|)\sqrt u)}{\sinh(\pi\sqrt u)},
\quad -\pi\le\theta\le\pi .
$$

将右端对余弦逐项积分即可核对系数。它处处为正，最小值在 $\pi$，等于 $1+2u\sum_{l\ge1}(-1)^la_l$。在 $n\ge3$ 上，$B_n\ge B_3$。所以 $J$ 的尾块至少是

$$
\frac{B_3+\min H-2}{u}I
=\left(4a_2+2\sum_{l\ge4}(-1)^la_l\right)I
\succeq\frac4{4+u}I .
$$

这里 $\min H$ 记卷积符号的最小值。剩余交错和从正项开始。

**第二步，把耦合到尾块的误差变成有限矩阵。** 记 $K=J_{0:2,0:2}$，$C=J_{0:2,3:\infty}$，下标两端均计入。取 $P=\sum_{j=3}^{42} C_{\cdot j}C_{\cdot j}^{T}$，列按原下标编号。因 $j\ge43$ 时 $|C_{ij}|\le 2/(j-2)^2$，剩余部分的迹不超过 $12\sum_{k=41}^\infty k^{-4}\le4/40^3$。故 $CC^T\preceq P+(4/40^3)I$。

**第三步，用连续区间覆盖代替有限抽点。** $K,P$ 的每个元素均随 $u$ 不增。令 $u\in[l,r]$，$t=4/(4+r)$，$\mathcal D(M)=\operatorname{diag}(M\mathbf1)$。由 $2|x_ix_j|\le x_i^2+x_j^2$，若一个实对称误差矩阵各元素的绝对值不超过非负矩阵 $M$ 的对应元素，它的二次型便夹在 $\pm\mathcal D(M)$ 之间。因此 Schur 补有如下下界

$$
K_r-\mathcal D(K_l-K_r)
-\frac{P_l+\mathcal D(P_l-P_r)+(4/40^3)I}{t}.
$$

在 $[0,1]$、$[1,1.8]$、$[1.8,1.9]$、$[1.9,2]$ 四段，分别以 $1/40,1/100,1/200,1/500$ 为步长。共 190 个闭区间。`certify_A` 用有理数检查全部三阶对称矩阵的顺序主子式。三个最小值约为 $0.272743,\ 2.20645\times10^{-4},\ 5.79457\times10^{-5}$，均严格为正。尾块正定且 Schur 补正定，得到所需结论。这是带精确区间检查的计算机辅助证明。

## 参考文献与数据位置

1. M. Wang 等，[Doping dependence of spin excitations and its correlations with high-temperature superconductivity in iron pnictides](https://doi.org/10.1038/ncomms3874)，*Nature Communications* **4**, 2874 (2013)。正常态等能图见图 3d–f 及正文。
2. A. D. Christianson 等，[Unconventional superconductivity in Ba₀.₆K₀.₄Fe₂As₂ from inelastic neutron scattering](https://doi.org/10.1038/nature07625)，*Nature* **456**, 930–932 (2008)。7 K 与 50 K 的谱图。
3. K. J. Zhou 等，[Persistent high-energy spin excitations in iron-pnictide superconductors](https://doi.org/10.1038/ncomms2428)，*Nature Communications* **4**, 1470 (2013)。[预印本](https://arxiv.org/abs/1301.1289) 图 3。
4. T. Böhm 等，[Microscopic origin of Cooper pairing in the iron-based superconductor Ba₁₋ₓKₓFe₂As₂](https://doi.org/10.1038/s41535-018-0118-z) (2018)。[预印本 PDF](https://arxiv.org/pdf/1703.07749) 表 I、图 3b 空心符号及图 11。第一轮沿用的反演采用 $\lambda_s=0.7$、$\lambda_z=0$ 等条件。
5. D. J. Scalapino，[A common thread: The pairing interaction for unconventional superconductors](https://doi.org/10.1103/RevModPhys.84.1383) (2012)。变号配对的物理背景。
6. R. M. Fernandes、A. J. Millis，[Suppression of Superconductivity by Néel-Type Magnetic Fluctuations in the Iron Pnictides](https://doi.org/10.1103/PhysRevLett.110.117004) (2013)。不同散射波矢的竞争和配对抑制。
7. [Spin-fluctuation glue disfavors high-critical temperature of superconductivity?](https://doi.org/10.1088/1367-2630/acf23f) (2023)。排斥散射、相位挫折和自抑制。
8. [Pairing in the two-dimensional Hubbard model from weak to strong coupling](https://doi.org/10.1103/PhysRevResearch.2.013108) (2020)。二维能带和配对顶角的近似背景。
9. Y. Yanase 等，[Theory of Superconductivity in Strongly Correlated Electron Systems](https://arxiv.org/abs/cond-mat/0309094) (2003)。FLEX 方法背景，本笔记第 07 节仅作一次正常自能更新。
10. M. K.-H. Kiessling、B. L. Altshuler、E. A. Yuzbashyan，[Bounds on $T_c$ in the Eliashberg theory of Superconductivity II](https://arxiv.org/abs/2409.00532) (2025)。电子–声子谱的变分界背景。本笔记的图约束、式 (10)、式 (15) 及具体区间在此独立推导，未作优先权判定。

## 复算说明

本次环境为 Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0。程序需要 Python 3.10 或更新版本。画图另需 Matplotlib 和中文字体。请保持断言开启。

| 命令 | 用途 |
|---|---|
| `python3 pairing_round2.py` | 四区反例、频率截断、阈值反演、区间证明、随机检查及 12 组高能权重的双向验证 |
| `python3 pairing_round2.py --full` | 追加二维模型、36 组测试及网格复核，写入 `round2_transfer.csv` |
| `python3 pairing_round2.py --plot` | 重算图中的实验和 36 组数据，写入 CSV 及 `round2_results.png` |

`tail certificate` 每行依次给出 $\eta_0$、行和上限（0 表示不设限）、最高能量、排除端点、构造端点、排除余量、构造余量。端点用小数比例。CSV 的 `Lambda_reference`、`Lambda_shared`、`Lambda_r8`、`Lambda_static8` 分别表示完整动态核、共同谱、低频比分 8 组、静态分 8 组。`err_` 列为百分数。`sym_change_` 列标记两种反射指标相对参考解是否有超过 0.1 的改变。

配套图见同目录的 `round2_results.png`。图 A、B 用 128 个正频率，正文主表用 256 个，图示精度下一致。图 C、D 的误差参考是第 07 节的近似动力学方程。完整运行已通过全部断言，重复计算的 CSV 与先前独立运行所得文件逐字节一致。

<details>
<summary>展开完整 Python 复算程序</summary>

```python
"""高温超导研究 02。运行 python3 pairing_round2.py 或使用 --plot 生成图。
除图外仅依赖 Python 3.10+、NumPy、SciPy。图模型用 meV、K，方格电子带以 t 为单位。
"""
import os,sys
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
from math import pi,sqrt
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from scipy.linalg import eig, eigh
from scipy.optimize import brentq
KB=0.08617333262
EDGE=np.array([93.,77.,70.])/240   # a,a',b=c，均除以每区总耦合
LOW=EDGE[2]
CASES={"shared":LOW*EDGE,"slow_b":LOW*np.eye(3)[2],
       "slow_ap":LOW*np.eye(3)[1],"slow_a":LOW*np.eye(3)[0]}
MODE=['s+-','d1','d2']

def graph(a,ap,b,c):
    return np.array([[0,c,a,ap],[c,0,ap,a],[a,ap,0,b],[ap,a,b,0.]])
W0=graph(*EDGE,EDGE[-1])
def graphs(v,g=2.,asym=0.):
    a,ap,b=v
    slow=graph(a,ap,b-asym,b+asym)
    fast=W0-slow
    assert min(fast.min(),slow.min())>=-1.e-13
    return g*slow,g*fast

def HBY(u,m):
    n=np.arange(m)
    h=np.ones(2*m)
    h[1:]=u/(np.arange(1,2*m)**2+u)
    H=h[np.abs(n[:,None]-n)]+h[n[:,None]+n+1]
    return H,2*np.cumsum(h[:m])-1,2*n+1.
def hz(Om,T,m):
    return HBY((Om/(2*pi*KB*T))**2,m)
def top(A,vec=False):
    i=A.shape[0]-1
    val,y=eigh(A,subset_by_index=(i,i),driver='evr',check_finite=False)
    return (val[0],y[:,0]) if vec else val[0]

# 标量约化解。允许每条边拥有自己的两能标比例。
@lru_cache(4)
def blocks(T,g=2.,m=96,slow=14.,fast=80.,ell=LOW):
    H0,B0,Y=hz(slow,T,m)
    H1,B1,_=hz(fast,T,m)
    w=Y+g*(ell*B0+(1-ell)*B1)
    z=1/np.sqrt(w)
    return g*H0*z[:,None]*z,g*H1*z[:,None]*z

def branch(T,j,x,g=2.,m=96,slow=14.,fast=80.,ell=LOW):
    L,R=blocks(T,g,m,slow,fast,ell)
    return top((ell-2*x)*L+(1-ell-2*(EDGE[j]-x))*R)
def levels(T,v,g=2.,m=96,slow=14.,fast=80.):
    return np.array([branch(T,j,v[j],g,m,slow,fast,float(sum(v))) for j in [2,1,0]])
def full(T,Mats,Oms,m,vec=False):
    # 未使用四面片对称性，所有区和正频率一起显式求解。 
    k=len(Mats[0])
    A=np.zeros((m*k,m*k))
    Z=np.tile(2.*np.arange(m)+1,(k,1))
    for mat,om in zip(Mats,Oms,strict=True):
        H,B,Y=hz(om,T,m)
        A-=np.kron(mat,H)
        Z+=mat.sum(1)[:,None]*B
    z=Z.ravel()**(-.5)
    val,h=top(A*z[:,None]*z,True)
    if vec: return val,(h*z).reshape(k,m),Z
    return val
def crossing(v,m,slow=14.,fast=80.,g=2.):
    def f(T):return np.max(levels(T,v,g,m,slow,fast))-1
    return brentq(f,5.,175.,xtol=1.e-8)

def fixed_cases():
    print('Temperature, layout, eigenvalues at 38.6 K, root in K, leading channel')
    for m in [32,64,128,256]:
        for name,v in CASES.items():
            val=levels(38.6,v,m=m)
            tc=crossing(v,m)
            if m<=64:
                assert abs(full(38.6,graphs(v),[14,80],m)-max(val))<2e-12
            print(m,name,np.round(val,7),round(tc,6),MODE[np.argmax(levels(tc,v,m=m))])
    # 用对数温度扫描检查根的次序；不凭此断言任意外推都单调
    for name,v in CASES.items():
        grid=np.geomspace(5.,200.,70)
        y=np.array([max(levels(t,v,m=48)) for t in grid])
        print(name,"bracket count",sum((y[1:]-1)*(y[:-1]-1)<0))
    # 两个能标相同或总图不变的退化极限
    ref=levels(38.6,CASES['slow_a'],slow=80)
    for v in CASES.values():
        np.testing.assert_allclose(levels(38.6,v,slow=80),ref,atol=5e-14)

def swap_rule():
    # 共同谱附近交换低能权重，三个通道的一阶变化之和为零。
    for m in (64,128,256):
        L,R=blocks(38.6,m=m)
        t,y=top(LOW*L+(1-LOW)*R,True)
        c=2*y@(R-L)@y
        v=CASES["shared"]
        base=levels(38.6,v,m=m)
        assert abs(sum(base)-t)<1e-11 and c>0
        for w in CASES.values():
            assert sum(levels(38.6,w,m=m))>=t-1e-11
        for h in (1.e-5,.001,.01):
            delta=levels(38.6,v+h*np.array([0.,-1.,1.]),m=m)-base
            print("swap M, slope, step, change, sum",m,c,h,delta,sum(delta))
            assert sum(delta)>-1e-11 and abs(delta[2])<1e-11
            if h<1.e-4:
                assert np.max(abs(delta/h-[c,-c,0]))<2e-5

def inverse(T=38.6,m=128,g=2.,slow=14.,fast=80.):
    # 每个通道的最大本征值是一个凸函数。由端点判定是否能达到阈值。
    roots=[]
    for j in [2,1,0]:
        F=lambda x:branch(T,j,x,g,m,slow,fast)-1
        lower=max(0.,LOW+EDGE[j]-1.)
        upper=min(LOW,EDGE[j])
        assert F(lower)<0
        roots.append(brentq(F,lower,upper) if F(upper)>0 else np.nan)
    return np.array(roots)

def test_inverse():
    print("threshold, slow fraction within edge, share of all slow scattering")
    for m in [64,128,256]:
        x=inverse(m=m)
        print(m,x,x/EDGE[::-1],x/LOW)
    for g in [1.5,2.,2.5,3.,6.]:
        print('g',g,'cut',inverse(m=96,g=g)/LOW)
    for om in [50,65,80,100,150]:
        print('high',om,'cut',inverse(m=96,fast=om)/LOW)
    z=inverse(m=96)
    for j in [2,1]:
        amount=z[2-j]
        tail=LOW-amount
        # 选择一种未用到另一通道阈值的分配
        v=tail*EDGE/(1-EDGE[j])
        v[j]=amount
        print("same threshold",v, levels(38.6,v,m=96),crossing(v,96))
    print("sum of two required slow fractions",sum(z[:2])/LOW)

def mixed(T,v,asym=.06,m=96,om=(14.,80.),g=2.):
    L,R=graphs(v,g,asym)
    val,F,Z=full(T,[L,R],om,m,True)
    # 以原始的 F 为坐标，在同一表示的两份拷贝内看频率旋转
    x=np.array([F[0]-F[1],F[2]-F[3]])/np.sqrt(2)
    norm=np.linalg.norm(x,axis=0)
    if np.linalg.norm(x)<.5*np.linalg.norm(F):
        return np.array([val,0,0,0,0,0,0])
    sv=np.linalg.svd(x,compute_uv=False)
    relative=sv[1]/np.linalg.norm(sv)
    # 给出 n=0 和 n=2 的轨道向量夹角，均对整体符号不敏感
    theta=np.degrees(np.arccos(min(1.,abs(x[:,0]@x[:,2])/(norm[0]*norm[2]))))
    return np.array([val,relative,theta,norm[2]/norm[0],x[1,0]/x[0,0],x[1,2]/x[0,2],np.linalg.norm(L@R-R@L)])

# 整个半无限频率轴的界限。Q 是任意精度有理数。
def minors(A):
    a,b,c=A[0]
    _,d,e=A[1]
    _,_,f=A[2]
    return a,a*d-b*b,a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b

@lru_cache(None)
def schur_data(u):
    # n=0,1,2；与 n=3..42 的耦合显式计算，余项以迹控制
    inv=[Q(0)]+[1/(j*j+u) for j in range(1,46)]
    F=[[inv[abs(i-j)]+inv[i+j+1]+(2*sum(inv[1:i+1]) if i==j else 0)
        for j in range(43)] for i in range(3)]
    K=[row[:3] for row in F]
    P=[[sum(F[i][k]*F[j][k] for k in range(3,43)) for j in range(3)] for i in range(3)]
    return K,P

def certify_A():
    # 区间 [0,2] 的连续覆盖。检查 3x3 下界的顺序主子式。
    lows=[Q(100)]*3
    pts=[Q(0)]
    for end,step in [(Q(1),Q(1,40)),(Q(9,5),Q(1,100)),
                     (Q(19,10),Q(1,200)),(Q(2),Q(1,500))]:
        while pts[-1]<end: pts.append(pts[-1]+step)
        assert pts[-1]==end
    tail=Q(4,40**3)
    for left,right in zip(pts,pts[1:]):
        A,P=schur_data(left)
        B,R=schur_data(right)
        t=4/(4+right)
        M=[[B[i][j]-P[i][j]/t for j in range(3)] for i in range(3)]
        for i in range(3):
            M[i][i]-=sum(A[i])-sum(B[i])+(sum(P[i])-sum(R[i])+tail)/t
        mm=minors(M)
        assert min(mm)>0
        lows=list(map(min,lows,mm))
    print("exact Schur intervals",len(pts)-1,"min leading minors",list(map(float,lows)))

def b_float(u,beta=0.,m=96):
    H,B,Y=HBY(u,m)
    return top(H-np.diag(B+beta*Y))
def b_certificate(u,beta=Q(0),M=48,length=256):
    """上界用常尾正序列作 Schur 检验，下界用截断 Rayleigh 商。
    浮点向量只用来寻找正试探序列，所有不等式都由有理数重新检验。
    """
    assert isinstance(u,Q) and isinstance(beta,Q) and u>0 and beta>=0
    H,B,Y=HBY(float(u),M+1)
    x=pi*sqrt(float(u))
    H[:,-1]=x/np.tanh(x)-H[:,:-1].sum(axis=1)
    d,F=eig(H-np.diag(B+float(beta)*Y))
    z=abs(F[:,d.real.argmax()].real)
    z=[int(round(a*1.e12)) for a in z/z[0]]
    assert min(z)>=z[-1]>0
    h=[u/(u+k*k) for k in range(max(length+1,2*M+2))]
    # 对 l>length 的尾和用 u/length 上界
    S=1+2*sum(h[1:length+1])+2*u/length
    upper=[]
    low=Q(0)
    for n in range(M+1):
        row=[h[abs(n-j)]+h[n+j+1] for j in range(M)]
        shift=1+2*sum(h[1:n+1])+beta*(2*n+1)
        head=sum(row[j]*z[j] for j in range(M))-shift*z[n]
        upper.append((head+(S-sum(row))*z[M])/z[n])
        if n<M: low+=z[n]*head
    return low/sum(a*a for a in z[:M]),max(upper)

def check_certificates():
    certify_A()
    eta=Q(4212,10000)
    # 第一轮 p=0.86,q=0.54 对应的 eta* 严格小于此有理数
    p,q=Q(86,100),Q(54,100)
    root=Q(1692453,1000000)
    assert root**2 < (1+p)*(1+q)
    assert max((1+p+q)/((root+p)*(root+q)),p/(root+q))<eta
    target=2*(1-eta)/(1+eta)
    print("target",float(target))
    for g,l,r in [(0,711,712),(6,1378,1379)]:
        beta=2/((1+eta)*g) if g else Q(0)
        left,right=Q(l,1000),Q(r,1000)
        L=b_certificate(left,beta)
        R=b_certificate(right,beta)
        print("g reciprocal limit if zero",g,"u",float(left),float(right),"beta",float(beta))
        print("b interval",list(map(float,L)),list(map(float,R)))
        assert L[1]<target<R[0]
        print("Omega strict threshold",2*pi*KB*38.6*sqrt(float(left)),"upper K for 14",14/(2*pi*KB*sqrt(float(left))))
    bl,bu=b_certificate(Q(45,100))
    print("b(0.45)",float(bl),float(bu),"eta necessary",float((2-bu)/(2+bu)))
    # 最简单的 A>=2 推论不能延伸到很高能标
    H,B,_=HBY(3.,100)
    print("minimum of H+B at u=3",np.linalg.eigvalsh(H+np.diag(B))[0])

# 二维电子带的对照。沿用第一轮的色散、显式 Lindhard 求和、补零卷积。
from scipy.special import expit
from scipy.sparse.linalg import LinearOperator, eigsh
@lru_cache(2)
def bare(n,T,fill,tp):
    k = 2*np.pi*np.arange(n)/n
    X,Y = np.meshgrid(np.cos(k),np.cos(k),indexing='ij')
    en = -2*(X+Y)-4*tp*X*Y
    mu = brentq(lambda m: 2*expit((m-en)/T).mean()-fill,-9,9)
    xi = en-mu
    f = expit(-xi/T)
    chi=np.zeros_like(en)
    # 对称性仅用于节省 Lindhard 求和的时间
    for i in range(n//2+1):
        for j in range(i+1):
            d = np.roll(xi,(i,j),(0,1))-xi
            df = f-np.roll(f,(i,j),(0,1))
            z = np.divide(df,d,out=f*(1-f)/T,where=abs(d)>1e-11).mean()
            for a,b in ((i,j),(j,i)):
                for aa in (a,-a):
                    for bb in (b,-b):
                        chi[aa,bb]=z
    assert np.isclose(chi[0,0],(f*(1-f)/T).mean())
    P = np.divide(np.tanh(xi/(2*T)),2*xi,out=np.full_like(xi,1/(4*T)),where=abs(xi)>1e-12)
    w = np.sqrt(P)
    return mu,X,Y,chi,w

from scipy.fft import rfftn,irfftn
@lru_cache(1)
def spectrum(n,nf,T,fill):
    mu,X,Y,chi0,_=bare(n,T,fill,-.25)
    xi=-2*(X+Y)+X*Y-mu
    f=expit(-xi/T)
    m=2*nf
    chi=np.zeros((m,n,n))
    chi[0]=chi0
    nu2=(2*np.pi*T*np.arange(1,m))[:,None]**2
    for i in range(n//2+1):
        for j in range(i+1):
            d=(np.roll(xi,(i,j),(0,1))-xi).ravel()
            df=(f-np.roll(f,(i,j),(0,1))).ravel()
            z=((df*d)[None,:]/(d[None,:]**2+nu2)).mean(axis=1)
            for a,b in ((i,j),(j,i)):
                for aa in (a,-a):
                    for bb in (b,-b):
                        chi[1:,aa,bb]=z
    ww=((2*np.arange(-nf,nf)+1)*np.pi*T)[:,None,None]
    return xi,chi,ww

def convolver(V):
    m,n,_=V.shape
    size=(2*m,n,n)
    # 负的频率差排在末端，中间留空，禁止频率环绕
    vv=np.concatenate([V,np.zeros_like(V[:1]),V[:0:-1]],axis=0)
    kernel=rfftn(vv)
    def conv(y):
        return irfftn(kernel*rfftn(y,s=size),s=size)[:m]
    return conv

def test_conv():
    rng=np.random.default_rng(173)
    shape=(6,4,4)
    z,w=(rng.normal(size=shape) for _ in range(2))
    ind=np.indices(shape).reshape(3,-1)
    i,j,k=ind[:,:,None]-ind[:,None,:]
    direct=z[np.abs(i),j,k]@w.ravel()
    e=max(abs(direct-convolver(z)(w).ravel()))
    print("frequency FFT absolute error",e)
    assert e<1.e-10

def compare_band(n,nf,T,U,fill=.85,protect=0,compress=False,short=False):
    xi,chi,w=spectrum(n,nf,T,fill)
    assert U*chi.max()<1.
    s,c=chi/(1-U*chi),chi/(1+U*chi)
    L=2*nf*n*n
    idx=(-np.arange(n))%n
    q=np.minimum(np.arange(n),idx)*2./n
    mask=q[None,:]**2+q[:,None]**2>protect**2
    if protect>=1: raise ValueError("q cutoff in units of pi")
    sep=s.copy()
    sep[:,mask]=s[0,mask][None,:]*s[:,mask].mean(axis=1)[:,None]/s[0,mask].mean()
    assert np.allclose(sep[0],s[0]) and np.allclose(sep.sum((1,2)),s.sum((1,2)))
    assert np.max(abs(sep[1:,0,0]))==0
    g=T/(n*n)
    def normal(S):
        N=U**2*(1.5*S+.5*c-chi)
        return 1-g*convolver(N)(-w/(w*w+xi**2))/w
    Z0=normal(s); Z1=normal(sep)
    assert min(Z0.min(),Z1.min())>0
    v0=np.random.default_rng(151).normal(size=L)
    def solve(S,z):
        pair=convolver(U+U**2*(1.5*S-.5*c))
        r=1/np.sqrt((z*w)**2+xi**2)
        def mv(x):
            xx=x.reshape(r.shape)
            xx=(xx+xx[::-1])/2
            xx=(xx+xx[:,idx,:][:,:,idx])/2
            return (-g*r*pair(r*xx)).ravel()
        op=LinearOperator((L,L),matvec=mv,dtype=float)
        vals,X=eigsh(op,k=1,which='LA',tol=1.e-8,v0=v0,ncv=12)
        v=X[:,0]
        assert np.linalg.norm(mv(v)-v*vals[0])<2.e-7
        vv=v.reshape(r.shape)
        exch=(vv*vv.swapaxes(1,2)).sum()
        refl=(vv*vv[:,idx,:]).sum()
        return [vals[0],exch,refl]
    if compress:
        assert protect==0
        outputs=[]
        methods=['full','single','r8','static8'] if short else ['full','single','r2','r4','r8','r16','static8','pole']
        for method in methods:
            v=s.copy()
            r=s[1]/s[0]
            if method=='pole':
                l=np.arange(1,len(s))[:,None,None]
                v[1:]=s[0]*r/(r+(1-r)*l*l)
                assert np.allclose(v[1],s[1]) and np.max(v[1:]-s[1:])<1.e-8
            elif method!='full':
                if method=='single': index=np.zeros_like(s[0],dtype=int)
                elif method=='static8': index=np.minimum(7,(8*s[0]/s[0].max()).astype(int))
                else:
                    count=int(method[1:])
                    index=np.minimum(count-1,(count*r).astype(int))
                for b in np.unique(index[mask]):
                    subset=mask & (index==b)
                    v[:,subset]=s[0,subset]*s[:,subset].sum(axis=1)[:,None]/s[0,subset].sum()
                assert np.allclose(v[0],s[0]) and np.allclose(v.mean((1,2)),s.mean((1,2)))
            result=solve(v,normal(v))
            outputs.append(result)
        outputs=np.array(outputs)
        return outputs[:,0],outputs[:,1:]
    out=np.array([solve(s,Z0),solve(sep,Z0),solve(sep,Z1)])
    ix=np.unravel_index(np.argmax(s[0]),s[0].shape)
    freq=s[1][ix]/s[0][ix],sep[1][ix]/sep[0][ix]
    return np.r_[out[:,0],freq,np.max(np.abs(Z0-Z1)),out[:,1],out[:,2]]

def band_suite():
    test_conv()
    print("n nf T U filling q0 | native sepPair sepBoth chi1/chi0 chi1sep/chi0 MaxDZ swap[3] refl[3]")
    for a in [(48,16,.04,1.7,.85,0),(64,16,.04,1.7,.85,0),
              (64,32,.04,1.7,.85,0),(64,32,.04,1.7,.85,.25),(64,32,.04,1.7,.85,.5),
              (64,32,.04,1.4,.85,0),(64,32,.04,1.85,.85,0),
              (96,32,.04,1.7,.85,0),(64,48,.02,1.7,.85,0),(96,48,.02,1.7,.85,0)]:
        print(*a,np.round(compare_band(*a),7),flush=True)

def compression_test():
    print('n nf T U filling | full common L2 L4 L8 L16 static8 pole | possible changes of symmetry')
    for pars in [(48,24,.04,1.7,.85),(64,32,.04,1.7,.85),(64,32,.04,1.4,.85),
                 (64,32,.04,1.85,.85),(64,32,.02,1.7,.85),(64,32,.04,1.7,.75),
                 (64,32,.04,1.45,.95),(64,32,.04,1.4,1.05),(96,32,.04,1.7,.85)]:
        out,sym=compare_band(*pars,compress=True)
        diff=np.where(np.max(np.abs(sym-[-1,1]),axis=1)>1e-6)[0]
        print("test",*pars,np.round(out,7),diff,flush=True)

# 扩展检验。定义网格后固定分箱数，不以新结果调整它。
def transfer():
    rows=[]
    for f in (.60,.70,.80,.90,1.,1.10):
        for T in (.03,.06):
            n,m=40,20
            cmax=bare(n,T,f,-.25)[3].max()
            for pole in (.55,.8,.94):
                U=pole/cmax
                y,s=compare_band(n,m,T,U,f,compress=True,short=True)
                diff=np.any(abs(s[1:]-s[0])>.1,axis=1)
                rows.append([f,T,pole,U,*y,*diff])
                print('hold',f,T,pole,*np.round(y,7),diff.astype(int),flush=True)
    data=np.array(rows)
    err=100*abs(data[:,5:8]/data[:,4,None]-1)
    print('hold summary: median, mean, max, symmetry changes')
    print(np.median(err,axis=0),np.mean(err,axis=0),err.max(axis=0),data[:,8:].sum(axis=0))
    print("lower error than common or static8",(err[:,1]<err[:,0]).sum(),(err[:,1]<err[:,2]).sum())
    print('worst: ',data[np.argmax(err[:,1])])
    return np.column_stack((data[:,:8],err,data[:,8:]))

def mismatch():
    eta=.4212
    loss=1-eta-(1+eta)*.579375/2
    print('margins',loss,loss/2.18,(loss+1/6)/2.18)
    for m in (64,128,256):
        H,B,Y=hz(14.,38.6,m)
        f=(1+eta)/2
        normal=f*B+(1-f)
        pair=f*H-(1-f)*np.eye(m)
        z=normal**(-.5)
        for g in [6.,1.e6]:
            r=top((pair-np.diag(Y/g))*z[:,None]*z)
            print("normal vertex threshold",g,m,r)
    b=2/((1+eta)*6)
    u=brentq(lambda u:b_float(u,b,192)-2*(1-eta)/(1+eta),1.,1.6)
    for m in [16,32,64]:
        # 4 个区，A–B 之间的四条边均分反号强度，A、B 内各有一条冻结边
        frozen=graph(0.,0.,1-f,1-f)
        active=graph(f/2,f/2,0.,0.)
        val=full(38.6,[6*frozen,6*active],[0.,2*pi*KB*38.6*sqrt(u)],m)
        print("saturation",m,u,val)

def test_rotation():
    v=np.array([.190,LOW-.220,.030])
    for m in [32,64,96,128]:
        g=6.
        L,R=graphs(v,g,asym=.03)
        T=brentq(lambda t:full(t,[L,R],[14.,80.],m)-1,9.,70.)
        val,F,Z=full(T,[L,R],[14.,80.],m,True)
        assert np.linalg.norm(F[0]+F[1])+np.linalg.norm(F[2]+F[3])<1.e-8
        print("mixed",m,T,mixed(T,v,.03,m,g=g))
    # 对称与不对称图各一，对称时无频率旋转
    print("symmetric check",mixed(38.6,CASES['slow_ap'],0.,64,g=2.))

def bound_random():
    rng=np.random.default_rng(1213)
    margin=[]
    for _ in range(240):
        k=int(rng.integers(3,9));m=12
        mats=[rng.uniform(.01,1.,(k,k)) for i in range(4)]
        mats=[r+r.T-np.diag(np.diag(r+r.T)) for r in mats]
        u=rng.uniform(0.,2.,4)
        S=sum(mats)
        d=S.sum(1)
        eta=-np.linalg.eigvalsh(S/np.sqrt(d[:,None]*d[None,:]))[0]
        beta=2/((1+eta)*d.max())
        bb=b_float(u.max(),beta,m)
        A=np.zeros((k*m,k*m))
        Z=np.tile(2.*np.arange(m)+1,(k,1))
        for U,W in zip(u,mats):
            H,B,_=HBY(U,m)
            A-=np.kron(W,H)
            Z+=W.sum(1)[:,None]*B
        z=np.repeat(d**(-.5),m)
        test=top((A-np.diag(Z.ravel()))*z[:,None]*z)
        limit=max(-2,(1+eta)*bb/2-(1-eta))
        margin.append(limit-test)
    print('random margin',len(margin),min(margin))
    assert min(margin)>-1.e-10
def mesh_transfer():
    for f in (.60,.90):
        for n,m in [(40,20),(64,32),(96,32)]:
            T=.03
            U=(.55 if f==.60 else .94)/bare(40,T,f,-.25)[3].max()
            Y,_=compare_band(n,m,T,U,f,compress=True,short=True)
            print("mesh",f,U,n,m,Y,100*np.abs(Y[1:]/Y[0]-1),flush=True)

def write_results():
    data=transfer()
    header='filling,kBT_over_t,Uchi0_max,U_over_t,Lambda_reference,Lambda_shared,Lambda_r8,Lambda_static8,err_shared_pct,err_r8_pct,err_static8_pct,sym_change_shared,sym_change_r8,sym_change_static8'
    np.savetxt('round2_transfer.csv',data,delimiter=',',header=header,comments='',fmt='%.12g')
    return data

# 频谱有高能尾时，给出所需的最小高能静态权重。这部分与四区反例的固定 W 不同。
# 在 eta <= .4212 的整类图中给出必要条件，另构造满足该条件的极端例子。
def joint_trial(ul,uh,rho,g,eta,M):
    # 末列合并 n>=M 的试探序列。浮点运算只用于寻找候选向量。
    f=(1+eta)/2
    A=np.zeros((M+1,M+1))
    for u,w in [(ul,f-rho),(uh,rho)]:
        H,B,Y=HBY(float(u),M+1)
        x=pi*sqrt(float(u))
        H[:,-1]=x/np.tanh(x)-H[:,:-1].sum(1)
        A+=float(w)*(H-np.diag(B))
    A-=np.diag(Y/g+float(1-eta))
    val,z=eig(A)
    v=z[:,val.real.argmax()].real
    z=[int(round(a*1.e14)) for a in v/v[0]]
    assert z[-1]>0 and all(a>=b for a,b in zip(z,z[1:]))
    assert all(a-2*b+c>=0 for a,b,c in zip(z,z[1:],z[2:]))
    return z

def row_bounds(u,z,L=512):
    # C_n = [(H-B) z]_n / z_n。返回半无限问题的逐行有理上界及截断二次型。
    M=len(z)-1
    h=[u/(u+k*k) for k in range(max(L+1,2*M+2))]
    S=1+2*sum(h[1:L+1])+2*u/L
    upper=[]
    low=Q(0)
    for n in range(M+1):
        row=[h[abs(n-j)]+h[n+j+1] for j in range(M)]
        head=sum(row[j]*z[j] for j in range(M))-(1+2*sum(h[1:n+1]))*z[n]
        upper.append((head+(S-sum(row))*z[M])/z[n])
        if n<M: low+=z[n]*head
    return upper,low

def joint_certificate(g,om,rlo,rhi,M=96,eta=Q(4212,10000)):
    # rlo、rhi 为百分比的千分位，g=0 表示行和不设上限
    f=(1+eta)/2
    r=Q(rlo,100000)
    s=Q(rhi,100000)
    assert 0<r<s<f
    # pi 的外包值，k_B 取程序开头的十进制数
    def interval(E):
        c=Q(E)/(2*Q('0.08617333262')*Q('38.6'))
        fac=10**7
        return (Q((c**2*fac)//Q('3.14159265358980')**2,fac),
                Q((c**2*fac)//Q('3.14159265358979')**2+1,fac))
    a,b=interval(14)
    c,d=interval(om)
    assert b<=2
    z=joint_trial(b,d,r,g or np.inf,eta,M)
    X,_=row_bounds(b,z)
    Y,_=row_bounds(d,z)
    assert min(X)>0
    # 若所有区的高能占比 <=r，任意 F 的 Q 按频率逐项严格为负
    terms=[max((f-r)*x+r*y,f*x+r)-(1-eta)-(Q(2*n+1,g) if g else 0)
           for n,(x,y) in enumerate(zip(X,Y))]
    margin=-max(terms)
    # 反向构造。用同一个 z 的前 M 项作有限试探向量，冻结同号边。
    _,L=row_bounds(a,z)
    _,H=row_bounds(c,z)
    norm=sum(t*t for t in z[:-1])
    excess=((f-s)*L+s*H-sum((1-eta+Q(2*n+1,g or 10**7))*t*t
                              for n,t in enumerate(z[:-1])))/norm
    print("tail certificate",eta,g,om,float(r),float(s),float(margin),float(excess),flush=True)
    assert margin>0 and excess>0
def joint_suite():
    for args in [(2,80,38905,38907),(6,80,17003,17005),(0,80,4881,4885),
                 (2,50,56965,56969),(6,50,25561,25564),(0,50,8000,8004),
                 (2,150,26857,26862),(6,150,11376,11380),(0,150,2843,2853)]:
        joint_certificate(*args)

    # 固定原始四区图的更窄一类。反向构造的所有异号边按 a:a' 分摊。
    for args in [(2,80,39123,39126),(6,80,17200,17204),(0,80,5036,5043)]:
        joint_certificate(*args,eta=Q(5,12))

def main():
    if '--plot' in sys.argv:
        draw(write_results())
        return
    fixed_cases()
    swap_rule()
    test_inverse()
    check_certificates()
    test_rotation()
    mismatch()
    bound_random()
    joint_suite()
    if '--full' in sys.argv:
        band_suite()
        compression_test()
        write_results()
        mesh_transfer()

def draw(data):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Noto Sans CJK SC','Noto Sans CJK JP','SimHei','Microsoft YaHei','DejaVu Sans'],'axes.unicode_minus':False,'mathtext.fontset':'dejavusans','font.size':11})
    navy='#152F45';green='#037C6B'; red='#B3422B'; shade='#526B7A';line='#DDE6EB';purple='#6856A3'
    fig=plt.figure(figsize=(13.8,9.6),facecolor='white')
    fig.text(.055,.938,'高低能涨落连接哪些电子区域，会改变配对结果',color=navy,fontsize=23,weight='bold')
    fig.text(.055,.892,'研究笔记 02   /   A、B 固定零频散射和正常自能，C、D 检验二维电子模型中的频谱近似',color=shade,fontsize=12)
    ax1=fig.add_axes([.088,.548,.37,.245])
    ax2=fig.add_axes([.567,.52,.386,.282])
    ax3=fig.add_axes([.088,.155,.37,.234])
    ax4=fig.add_axes([.577,.155,.37,.234])
    for pos,title in [((.055,.827),'A   同一静态模型的配对温度'),((.55,.827),'B   38.6 K 时，低能谱重如何分配？'),
                      ((.055,.427),'C   共同频谱使配对倾向偏高'),((.55,.427),'D   36 组参数的相对误差')]:
        fig.text(*pos,title,fontsize=14,color=navy,weight='bold')
    for ax in (ax1,ax3,ax4):
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color(line)
        ax.tick_params(length=0,colors=shade,pad=6,labelsize=10)
        ax.grid(axis='y',color=line,lw=.85)
        ax.set_axisbelow(True)
        ax.yaxis.label.set_color(shade)
    vals=[crossing(v,128) for v in CASES.values()]
    colors=[green,green,red,purple]
    ax1.bar(range(4),vals,color=colors,width=.58)
    for i,(t,label) in enumerate(zip(vals,[r'$s_{\pm}$',r'$s_{\pm}$',r'$d_1$',r'$d_2$'])):
        ax1.text(i,t+2,f'{t:.1f}   '+label,ha='center',color=colors[i],fontsize=11)
    ax1.axhline(38.6,linestyle='--',color=shade,linewidth=1.15)
    ax1.set(ylim=(0,82),xticks=range(4),xticklabels=['按比例分配','集中在 b','集中在 a′','集中在 a'],ylabel='配对温度（K）')
    # 三个顶点分别代表全部低能谱重落在一个边族
    ax2.axis('off')
    vertices=np.array([[.5,.925],[.07,.11],[.93,.11]])
    ax2.add_patch(Polygon(vertices,fc='#EEF2F5',ec='#9FB3BE',lw=1.1))
    cuts=inverse(m=128)/LOW
    for j,col in [(0,green),(1,red)]:
        q=vertices[j]; other=np.delete(vertices,j,axis=0)
        seg=q*cuts[j]+other*(1-cuts[j])
        ax2.add_patch(Polygon(np.vstack((q,seg)),facecolor=col,edgecolor='none'))
        ax2.plot(*seg.T,color=navy,lw=1)
    ax2.text(.5,.95,'b',ha='center',va='bottom',color=navy,weight='bold')
    ax2.text(.062,.043,'a′',ha='center',color=navy,weight='bold')
    ax2.text(.934,.043,'a',ha='center',color=navy,weight='bold')
    ax2.text(.5,.735,r'$s_{\pm}$',ha='center',color='white',fontsize=14)
    ax2.text(.164,.133,r'$d_1$',ha='center',color='white',fontsize=11)
    ax2.annotate('b 占比 ≥ 67.0%',xy=(.62,.658),xytext=(.70,.735),arrowprops={'arrowstyle':'-','color':green},color=green,fontsize=10)
    ax2.annotate('a′ 占比 ≥ 82.7%',xy=(.134,.225),xytext=(.012,.43),arrowprops={'arrowstyle':'-','color':red},color=red,fontsize=10)
    ax2.text(.5,.46,'未达到配对阈值',color=shade,ha='center',fontsize=11)
    dot=EDGE[::-1]@vertices
    ax2.scatter(*dot,s=32,c=navy)
    ax2.text(dot[0],dot[1]-.085,'按比例分配',color=navy,ha='center',fontsize=10)
    ax2.set(xlim=(0,1),ylim=(0,1.04))
    base,_,_=compare_band(96,32,.04,1.7)[:3]
    y1,_=compare_band(96,32,.04,1.7,compress=True,short=True)
    assert abs(y1[0]-base)<1e-7
    order=[0,1,3,2]
    ax3.bar(range(4),y1[order],width=.59,color=[navy,red,shade,green])
    for j,v in enumerate(y1[order]):
        ax3.text(j,v+.012,f'{v:.4f}',ha='center',color=navy)
    ax3.axhline(base,ls='--',lw=1,color=navy,alpha=.7)
    ax3.set(ylim=(0,.49),xticks=range(4),xticklabels=['完整动量谱','共同频谱','按静态值分组','按低频比分组'],ylabel='最大配对本征值')
    ax3.text(.99,.945,r'$U/t=1.70$',ha='right',va='top',color=shade,transform=ax3.transAxes)
    rng=np.random.default_rng(38)
    for j,(k,color) in enumerate(zip([8,10,9],[red,shade,green])):
        Y=data[:,k]
        ax4.scatter(j+rng.uniform(-.17,.17,len(Y)),Y,c=color,alpha=.55,s=19,edgecolor='none')
        med=np.median(Y)
        ax4.plot([j-.22,j+.22],[med,med],color=color,lw=3.2)
        ax4.text(j+.235,med+1,f'{med:.2f}%',ha='left',color=color,fontsize=10,weight='bold')
    ax4.set(xlim=(-.35,2.85),ylim=(-2,83),xticks=[0,1,2],xticklabels=['共同频谱','按静态值分 8 组','按低频比分 8 组'],ylabel='绝对相对误差（%）')
    ax4.text(.98,.90,'横线表示中位数',color=shade,ha='right',transform=ax4.transAxes,fontsize=10)
    fig.text(.055,.058,'A、B 取总耦合 g = 2，能标为 14 和 80 meV。三角形各顶点代表低能谱重全部分配到一类散射路径。',color=shade,fontsize=10)
    fig.text(.055,.031,'C、D 的参考值来自保留完整动量和频率依赖的近似计算。所有温度、阈值和误差都属于模型，未用于拟合材料。',color=shade,fontsize=10)
    fig.savefig('round2_results.png',dpi=170,bbox_inches='tight',pad_inches=.24)
    plt.close(fig)

if __name__=='__main__':
    main()
```

</details>
