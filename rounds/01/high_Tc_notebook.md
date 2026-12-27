# 高温超导研究笔记 01　为什么算对了配对对称性，仍会算错转变温度？

**2026 年 12 月 27 日　｜　理论建模、精确对角化与文献数据对照　｜　第一轮**

> **这轮最有用的结果是一个失败。** 在同一个二维电子模型中，三次计算都给出 $d_{x^2-y^2}$ 波。若只看相互作用的零频值，配对本征值为 1.267。保留频率依赖后只有 0.610，再计入一次正常自能后只有 0.286。阈值是 1。理论可以连续三次给出相同的能隙对称性，同时对给定温度下有没有配对不稳定性作出相反判断。

我把这份记录写成可以重算和修订的研究笔记。记录中的“实验”专指有来源的已发表测量。格点计算、随机矩阵和假想扰动各自单列。文末保留了复算方法和全部代码。

## 这一轮究竟想解释什么

设有一组材料，已知它们进入超导态后的能隙形状。理想的微观理论应该能从正常态出发，预言三个量。

1. 最先失稳的配对波函数，包括它在哪些动量、轨道或能带之间变号。
2. 离它最近的其他配对态，以及外界扰动使这些态混入基态的程度。
3. 在这些结构下，配对所获得的能量是否足以抵消正常电子传播受到的损害，并在实验温度下形成宏观相干。

第一项有相当成功的理论。第二项给出鉴别不同理论的机会。第三项最容易被过强的近似掩盖。

**本轮工作假说**　对于一部分由排斥性散射主导的超导体，决定配对温度的关键有两个。其一，主导散射过程能否同时连接能隙异号的电子态。其二，产生这些散射的涨落是否具有足够的非零频率谱重，使配对增益超过同一批涨落带来的自能代价。

这两个条件可以分别用矩阵和频率谱检验。我先尝试最小模型，保留它失败的情形。铜氧化物提供第一组检验，铁基材料提供可量化的竞争通道，双层镍基材料检验同一思路能否外推。高压氢化物以电子–声子吸引为主，适合作为适用范围的边界 [1–3]。

### 阅读顺序

| 研究记录 | 核心结果 | 证据性质 |
|---|---|---|
| 01　四格点 | 显著的 $d$ 波跃迁可以和负的空穴结合能共存 | 有限系统精确计算 |
| 02　二维方格 | 同一对称性下，配对本征值对频率和自能很敏感 | 指定近似下的数值解 |
| 03　铁基材料 | 两个次级通道能约束主能隙权重和轨道选择性 | 四区模型内的代数关系 |
| 04　频率与动量 | 一个差平方恒等式和一个配对温度上界 | 约化模型内的推导 |
| 05　数据对照 | 单一 14 meV 频率尺度与一组反演结果不能同时满足要求 | 有条件的相容性检验 |
| 06　双层镍基 | 单独增强层间散射，无法唯一选择 $s_\pm$ | 可检验的模型推论 |
| 07　后续判据 | 哪些测量足以淘汰模型，哪些仍有歧义 | 实验与理论方案 |

## 00　定义和证据边界

通常用线性化粒子–粒子方程描述配对不稳定性。令 $K=(\mathbf k,i\omega_n,\text{内部指标})$，省略指标收缩，写为

$$
\lambda(T)\Phi(K)=-\frac{k_BT}{N}
\sum_{K'}\Gamma^{pp}(K,K')G(K')G(-K')\Phi(K').
\tag{1}
$$

$G$ 是正常态电子格林函数，$\Gamma^{pp}$ 是粒子–粒子不可约顶角，$\Phi$ 是反常自能的初始形状。用 $\Lambda$ 表示最大的配对本征值。在本笔记的线性模型里，$\Lambda=1$ 定义 $T_{\rm pair}$。本征向量可以任意整体归一化。

对一个精确求解的多体问题，发散的配对响应与真正的相变有紧密联系。在下文的梯形求和或平均场近似中，$\Lambda=1$ 仅给出配对失稳尺度。相位涨落、竞争相与维度可改变实际 $T_c$。用实测 $T_c$ 检验配对温度上界时，额外采用 $T_c\le T_{\rm pair}$。如果所用近似本身漏掉新的增益机制，这个比较只能淘汰该近似组合。

下文温度进入方程时按能量计，数值计算取 $k_B=1$。恢复单位时 $k_B=0.08617333$ meV/K。晶格常数取 1。参考文献用方括号标记。标为“推导”的内容给出了成立条件，不主张文献首创性。

---

## 01　把猜想放到可以精确求解的小系统里

### 问题

如果两电子跃迁已经具有很清楚的 $d$ 波结构，能否据此判断存在成对的能量收益？先把二者定义成两个可独立计算的量。

取一个孤立正方形，四个角按顺时针编号为 0、1、2、3，每条边只计一次，两条对角线的跃迁为 $t'$。研究排斥型 Hubbard 模型

$$
H=-t\sum_{\langle ij\rangle,\sigma}(c^\dagger_{i\sigma}c_{j\sigma}+{\rm h.c.})
-t'\sum_{\mathrm{diag},\sigma}(c^\dagger_{i\sigma}c_{j\sigma}+{\rm h.c.})
+U\sum_i n_{i\uparrow}n_{i\downarrow}.
$$

设 $E_N$ 是 $N$ 个电子的基态能量。两块相互独立的小正方形上各放一个空穴，能量为 $2E_3$。把两个空穴移到同一块上，能量为 $E_4+E_2$。因此

$$
B=2E_3-E_4-E_2 .
$$

$B>0$ 才表示在这个比较中空穴集中有利。定义键单态移除算符与两个跃迁权重

$$
P_{ij}=\frac{c_{j\downarrow}c_{i\uparrow}-c_{j\uparrow}c_{i\downarrow}}{\sqrt2},
\qquad P_{s,d}=\frac{P_{01}\ \pm P_{12}+P_{23}\ \pm P_{30}}{2},
\qquad W_\alpha=|\langle 2|P_\alpha|4\rangle|^2 .
$$

上号为扩展 $s$ 波，下号为 $d$ 波。$W$ 是谱权重，不能直接当成凝聚比例或跳跃速率。孤立方块的配对性质已有相关研究 [4]，这里用独立代码重算。

### 实算

对 8 个自旋轨道按总电子数分块。$N=2,3,4$ 分块维数分别为 28、56、70，完整对角化，不截断低能态。$t'=0$ 时得到

| $U/t$ | $B/t$ | $W_d$ | $W_s$ |
|---:|---:|---:|---:|
| 0.50 | 0.006006 | 0.99323 | $<10^{-20}$ |
| 1.00 | 0.018001 | 0.97653 | $<10^{-20}$ |
| 2.45 | 0.039435 | 0.90493 | $<10^{-20}$ |
| 4.00 | 0.016983 | 0.82498 | $<10^{-20}$ |
| 4.58 | 0.000126 | 0.79778 | $<10^{-20}$ |
| 6.00 | −0.049299 | 0.73917 | $<10^{-20}$ |
| 8.00 | −0.121125 | 0.67458 | $<10^{-20}$ |
| 12.00 | −0.236745 | 0.59047 | $<10^{-20}$ |

数值极大点在 $U/t\simeq2.45665$，$B_{\max}/t\simeq0.039436$。非零的结合能变号点在 $U/t\simeq4.583999$。在这里 $W_d$ 依然接近 0.8。

改变一项微观参数，检查这个数有多稳固。

| 对角线跃迁 $t'/t$ | $U/t=4$ 时 $B/t$ | 扫描到的正根 $U_*/t$ |
|---:|---:|---:|
| −0.20 | −0.02721 | 3.32699 |
| 0 | 0.01698 | 4.58400 |
| +0.20 | 0.04611 | 6.22736 |

**记录修正**　删除“看到强 $d$ 波跃迁即可推出局域结合”的假设。选择定则与形成配对的能量收益是独立问题。这个反例只涉及有限系统。无限系统的 Cooper 不稳定性并不要求孤立方块先产生一个束缚对。

自检包括自由极限 $E_2=E_3=E_4=-4t$、矩阵厄米性及两侧基态的非简并性。$U=0$ 的四电子基态有简并，因此没有在表中用任意选取的向量计算 $W_d$。

---

## 02　让二维电子自己选择配对形状

### 02.1　只从一个能带和排斥出发

取二维方格的单轨道模型，作为铜氧面的一种简化。下列数值是测试点，未对某个真实样品做拟合。

$$
\xi_{\mathbf k}=-2t(\cos k_x+\cos k_y)-4t'\cos k_x\cos k_y-\mu,\quad
t'/t=-0.25,\quad n=0.85 .
$$

各温度重新求 $\mu$，使每格点总电子数为 0.85。这里 $n$ 包含两种自旋。记 $\delta=\xi_{\mathbf{k+q}}-\xi_{\mathbf k}$，每自旋的裸响应为

$$
\chi_0(\mathbf q,i\nu)=\frac1N\sum_{\mathbf k}
\frac{[f(\xi_{\mathbf k})-f(\xi_{\mathbf{k+q}})]\delta}
{\delta^2+\nu^2}.
$$

$\nu=\delta=0$ 时取 $-f'(\xi)$。先取静态二阶形式 $V_2=U+U^2\chi_0(\mathbf q,0)$。对偶宇称态，动量转移 $\mathbf k-\mathbf k'$ 和 $\mathbf k+\mathbf k'$ 的对称化给出同一作用。静态配对泡与对称核为

$$
P_{\mathbf k}=\frac{\tanh(\xi_{\mathbf k}/2T)}{2\xi_{\mathbf k}},
\qquad K_{\mathbf{kk'}}=-\sqrt{P_{\mathbf k}}\,
V(\mathbf k-\mathbf k')\,\sqrt{P_{\mathbf k'}}/N .
$$

只投影到偶宇称空间。计算前没有指定 $d$ 波基函数。计算后再用变换性质分类，并检查主本征向量和 $\sqrt P(\cos k_x-\cos k_y)$ 的归一化重叠。二阶与随机相位近似的背景见 [5]。

| $k_BT/t$ | 网格 | $U/t$ | $\Lambda_1$ | $\Lambda_2$ | 与最近邻 $d$ 波重叠 |
|---:|---:|---:|---:|---:|---:|
| 0.080 | $128^2$ | 1 | 0.022484 | 0.004060 | 0.9959 |
| 0.040 | $64^2$ | 1 | 0.031732 | 0.006619 | 0.9928 |
| 0.040 | $192^2$ | 1 | 0.031705 | 0.006645 | 0.9928 |
| 0.020 | $256^2$ | 1 | 0.040797 | 0.008984 | 0.9910 |

主本征向量在 $k_x\leftrightarrow k_y$ 下变号、在 $k_x\to-k_x$ 下不变，符合 $B_{1g}$。在测试温度上，二阶结果距离失稳阈值仍很远。这里没有用有限温度数据外推零温相图。

### 02.2　对照计算，一次只改变一项近似

在同一色散上，取 $U/t=1.70,\ k_BT/t=0.040$。定义随机相位近似（RPA）中的自旋响应、荷响应和单态配对相互作用

$$
\chi_s=\frac{\chi_0}{1-U\chi_0},\qquad
\chi_c=\frac{\chi_0}{1+U\chi_0},\qquad
V_p=U+\frac32 U^2\chi_s-\frac12 U^2\chi_c .
$$

**计算 A**　把 $V_p(\mathbf q,0)$ 用在所有转移频率上。这个操作等价于把零频峰的强度延展成瞬时相互作用。

**计算 B**　保留 $V_p(\mathbf q,i\omega_n-i\omega_m)$。费米频率为 $\omega_n=(2n+1)\pi T$，对称化因子改为 $(\omega_n^2+\xi_{\mathbf k}^2)^{-1/2}$，求和带 $T/N$。取偶频、偶宇称，仍允许不同晶体表示竞争。

**计算 C**　再用同一裸响应生成一次正常自能。取 [6] 中常用的组合

$$
V_n=U^2(3\chi_s/2+\chi_c/2-\chi_0),\quad
\Sigma_1=\frac{T}{N}\sum_{K'} V_n(K-K')G_0(K'),\qquad
Z(K)=1-\frac{\operatorname{Im}\Sigma_1(K)}{\omega_n}.
$$

分母改为 $(Z\omega_n)^2+\xi^2$。此处 $Z$ 是乘在费米频率上的重整化因子。在费米液体的低频极限，准粒子残数对应其倒数。为隔离这一项，保持原费米面不变，忽略实部位移，也不把新 $G$ 送回去重算 $\chi$。这一步是一次自能检验，未实现自洽 FLEX 或顶角修正。

| 同一 $96^2$ 网格 | A　零频值延展 | B　动态相互作用 | C　动态相互作用加一次自能 |
|---|---:|---:|---:|
| 主本征值 | 1.26702 | 0.60978 | 0.28614 |
| 交换 $x,y$ 的本征值 | −1 | −1 | −1 |
| 对 $x$ 反射的本征值 | +1 | +1 | +1 |
| 此温度是否越过线性阈值 | 是 | 否 | 否 |

B、C 使用 32 个正频率和 32 个负频率。C 在最低正频率的 $Z$ 范围为 1.221–1.899。这里的 A/C 约为 4.43，**这个比值属于配对本征值，不能解释成转变温度高估了 4.43 倍**。

### 02.3　结果是否由截断造成

| $k_BT/t$ | 动量边长 | 正频率数 | B | C |
|---:|---:|---:|---:|---:|
| 0.04 | 32 | 16 | 0.57902 | 0.28572 |
| 0.04 | 48 | 16 | 0.60968 | 0.28854 |
| 0.04 | 64 | 8 | 0.61106 | 0.29140 |
| 0.04 | 64 | 32 | 0.61160 | 0.28642 |
| 0.04 | 64 | 48 | 0.61161 | 0.28621 |
| 0.04 | 96 | 32 | 0.60978 | 0.28614 |
| 0.02 | 64 | 48 | 0.90521 | 0.42925 |
| 0.02 | 96 | 48 | 0.87625 | 0.42585 |

频率方向使用补零卷积，保留频率差，不让最高频率绕回最低频率。小矩阵直接乘法校验的绝对误差约 $1.4\times10^{-14}$。动量方向按晶格周期卷积。较低温时 B 对网格更敏感，因此只引用趋势，不用这些点宣称收敛的 $T_c$。

又做了一次加强 $U$ 的测试。在 $96^2$、32 个正频率、$k_BT/t=0.04$ 下，把 $U/t$ 从 1.70 增至 1.95，B 从 0.610 升到 2.568，C 仅从 0.286 升到 0.367。后者的最低频率 $Z$ 最大值约为 4.55。此时 $U\max\chi_0\simeq0.983$，已靠近 RPA 磁极点，最不适合把近似当作定量材料理论。

**保留的问题**　同一批涨落可以增强配对顶角，也会增大自能。能不能在一个明确可解的极限中，把有利项和代价分开，并用实验限制二者？

---

## 03　铁基材料给出的约束：除了主配对态，还有多少信息可用？

### 03.1　舍弃一个过于简单的假设

在 $\mathrm{Ba_{0.6}K_{0.4}Fe_2As_2}$ 中，Böhm 等报告两条 $B_{1g}$ 对称性的窄峰，分析为两个次级 $d$ 波配对通道的 Bardasis–Schrieffer 集体模 [7]。另一个实验中，Chen 等用单轴应变与角分辨光电子谱观测到，主要含 $d_{yz}$ 的电子和空穴部分能隙同时增大，$d_{xz}$ 部分同时减小。区中心和区边缘的调制都在约 2–3 meV 的量级 [8]。

最简单的尝试是在原 $s$ 波上加一项 $\epsilon(\cos k_x-\cos k_y)$。对区中心小口袋，它只从 $O(k^2)$ 开始，对区边缘则是 $O(1)$。这很难同时解释相近的调制幅度和轨道选择性。实验作者也讨论了这一困难。舍弃这个**单一晶格谐波**的近似。允许多轨道后，仍然可以出现整体按 $B_{1g}$ 变换的修正。

### 03.2　最小四区模型

按轨道及空穴、电子属性划分四个有效区，顺序为 $(h_{yz},h_{xz},e_{yz},e_{xz})$。每个区可以是费米面的一部分。真实材料的外侧 $d_{xy}$ 口袋在这里没有独立自由度，这是一项可疑但可检验的压缩。

令 $\phi_i=\sqrt{N_i}\Delta_i$，$N_i$ 是每自旋费米面态密度权重，包含区宽与 $1/v_F$ 权重。以下关系针对对称化后的静态核，要求各区可提取共同的温度因子。先保留区间排斥，令区内对角项为零。晶体的四重旋转同时交换两对轨道。取

$$
K=-W=-\begin{pmatrix}
0&c&a&a'\\
c&0&a'&a\\
a&a'&0&b\\
a'&a&b&0
\end{pmatrix},\qquad a,a',b,c\ge0.
\tag{2}
$$

$a,a'$ 分别连接同轨道和异轨道的电子–空穴区，$c,b$ 分别连接两个空穴区和两个电子区。所有参数均含权重。把同一类中的两轨道取和、差，得到

$$
K_s=\begin{pmatrix}-c&-A\\-A&-b\end{pmatrix},\qquad
K_d=\begin{pmatrix}c&-D\\-D&b\end{pmatrix},\qquad
A=a+a',\quad D=a-a'.
$$

这里的 $s,d$ 表示四重旋转下的变换性质，轨道标签也随旋转变换。只写一个空穴区和两个电子区时，反对称子空间只有一维，不能容纳两个独立的 $d$ 型配对本征向量。这是引入第四区的直接动机。

以下把 $K$ 除以主 $s$ 波本征值，令其为 1。两个次级 $d$ 通道本征值记为 $p\ge q>0$，取 $p<1$。把主本征向量写作 $(H,-E)$，$H,E>0$。定义

$$
R=\frac{H^2}{E^2}
=\frac{\sum_{h} N_i|\Delta_i|^2}{\sum_{e} N_i|\Delta_i|^2},
\qquad \sigma=\frac{R-1}{R+1},\qquad
\zeta=\frac{a-a'}{a+a'} .
$$

$R$ 需要临界点附近的**相对能隙平方和态密度**。拿两条最大能隙相除，或拿应变诱导的 2–3 meV 变化量相除，都得不到 $R$。

### 03.3　推导一条可以反驳模型的关系

主通道和两个次级通道各给出一组约束。

$$
A^2=(1+b)(1+c),\qquad R=\frac{1+b}{1+c},
\qquad b+c=p+q,\qquad (b-c)^2+4D^2=(p-q)^2.
$$

因而 $b-c=(2+p+q)\sigma$，$4A^2=(2+p+q)^2(1-\sigma^2)$。消去四个散射参数后得到

$$
\boxed{\displaystyle
\sigma^2+(1-\sigma^2)\zeta^2=
\left(\frac{p-q}{2+p+q}\right)^2 .}
\tag{3}
$$

特别地，

$$
\boxed{\displaystyle
\frac{1+q}{1+p}\le R\le\frac{1+p}{1+q},\qquad
|\zeta|\le\frac{p-q}{2+p+q}.}
\tag{4}
$$

这是本轮最希望用实际材料推翻或支持的关系。两个次级配对通道越接近，模型所允许的主能隙权重差与区间散射不对称就越小。若 $p=q$，则同时要求 $R=1$ 和 $a=a'$。

**逆问题也能求解。** 给定 $p,q,R$，记 $S=p+q$，则

$$
b,c=\frac{S\pm(2+S)\sigma}{2},\quad
D=\pm\sqrt{bc-pq},\quad
a,a'=\frac{\sqrt{(1+b)(1+c)}\pm D}{2}.
$$

第一组正号给 $b$，最后一组正号给 $a$。满足式 (4) 的 $R$ 使 $D$ 为实数，且 $A>|D|$。因此 $R$ 的范围既必要又充分。配对本征值和主能隙权重都不能确定 $D$ 的正负。主态相同的两套相互作用还可以有明显不同的应变响应。

### 03.4　用应变区分两个分支

先考察一种特定的扰动。只令同轨道的两条边分别由 $a$ 变为 $a+\epsilon$ 和 $a-\epsilon$。$\epsilon$ 是核的变化量，和真实应变之间可以有未知比例。它不等于应变仪读数。假设态密度权重不变，或已把能带随应变的变化扣除。定义

$$
X_h=\frac12\frac{\partial}{\partial\epsilon}
\ln\frac{|\Delta_{h,yz}|}{|\Delta_{h,xz}|},\qquad
X_e=\frac12\frac{\partial}{\partial\epsilon}
\ln\frac{|\Delta_{e,yz}|}{|\Delta_{e,xz}|}.
$$

在 $\epsilon=0$，一阶修正满足 $(I-K_d)(\delta H,\delta E)^T=\epsilon(E,-H)^T$。所以

$$
\begin{pmatrix}X_h\\X_e\end{pmatrix}
=\frac{1}{(1-p)(1-q)}
\begin{pmatrix}
(1-b)/\sqrt R+D\\
(1-c)\sqrt R+D
\end{pmatrix}.
\tag{5}
$$

若 $D\ge0$，两项均为正。同一轨道在电子区和空穴区的幅值响应同向。式 (5) 还预言，当 $R>1$ 时 $X_h<X_e$。通过取两者之比可消去共同的应变换算系数。若应变同时强烈修改 $a',b,c$ 或轨道混合，这个简化就会失效。

**可复算的假想判别实验**　取 $p=0.86,q=0.54$，假定独立测得 $R=1.10$。最后这个数是用于展示分辨能力的假设值。

| 分支 | $a$ | $a'$ | $b$ | $c$ | $X_h$ | $X_e$ | $X_h/X_e$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 同轨道较强 | 0.9180 | 0.7800 | 0.7810 | 0.6190 | 5.386 | 8.347 | 0.645 |
| 异轨道较强 | 0.7800 | 0.9180 | 0.7810 | 0.6190 | 1.100 | 4.061 | 0.271 |

两个模型的完整本征值都为 $(-2.40,0.54,0.86,1)$。两者甚至都给出同向调制。只凭现有定性事实无法区分它们。式 (5) 在两个通道接近简并时要求更小的应变，应在 $\epsilon\to0$ 外推，不可直接套用大应变数据。

### 03.5　故意破坏模型，寻找仍然成立的结论

给 $W$ 增加对角元 $(u,u,v,v)$，$u,v\ge0$。这对应各区内部的排斥。记 $\tilde c=c-u,\ \tilde b=b-v$。现在

$$
R=\frac{1+\tilde b+2v}{1+\tilde c+2u},\qquad
\tilde b+\tilde c=p+q,\quad
(\tilde b-\tilde c)^2+4D^2=(p-q)^2.
$$

令 $p=0.86,q=0.54,u=0.35,v=0,\tilde b=0.80,\tilde c=0.60$，按上式恢复 $A,D$。直接对角化得到 $R=0.78261$，低于式 (4) 的下限 0.82796。**主能隙权重界没有通过这次扩展。**

然而 $A^2=(1+\tilde b+2v)(1+\tilde c+2u)\ge(1+\tilde b)(1+\tilde c)$。同一 $D$ 对应的 $|\zeta|$ 只能变小，所以式 (4) 的第二个界仍成立。若 $R$ 越界，还能对这类修正的大小给出必要条件

$$
u+v\ \ge\
\max\left(0,\frac{|\sigma|(2+p+q)-(p-q)}{2(1-|\sigma|)}\right).
$$

这是从 $(2+p+q+2u+2v)\sigma=\tilde b-\tilde c+2(v-u)$ 直接得到的。其他轨道、频率依赖和非对角正常传播也会造成越界，不能据此唯一识别区内排斥。

### 03.6　代数与数值独立核验

直接在 $[0.01,1.5]$ 均匀抽取 20,000 组 $(a,a',b,c)$，固定随机种子 20261227。按“$s$ 主导、两个 $d$ 通道为正、$p<0.9999$”保留 3,168 组。没有按式 (3) 反向制造样本。

- 式 (3) 左右两侧最大绝对偏差 $4.4\times10^{-16}$。
- 逆向重构参数的最大绝对误差 $2.1\times10^{-13}$。
- 对 $p<0.95$ 的样本以 $10^{-6}$ 为步长作中心差分，式 (5) 的最大误差按 $|\mathrm{差值}|/(1+|X|)$ 计为 $2.6\times10^{-9}$ 以下。
- 加入随机非负对角排斥后，对仍满足通道排序的样本未见 $|\zeta|$ 界被打破。

这组核验排查公式和程序错误。随机矩阵没有材料代表性，接受率也不是超导材料出现的概率。

---

## 04　同一批涨落什么时候有利于超导？

记录 02 的数值计算采用不同的正常核、配对核和有限带宽。为把问题变成可证明的命题，本节另取一个简化极限。不能把前一节的数直接当作本节定理的验证。

### 04.1　把“希望能隙变号”写成可计算的量

把每个有效区视作顶点，非负对称矩阵 $W$ 表示区间的排斥性散射强度。以下假设这些有效区有等价的相空间权重，或采用已明确给定的对称核与相应行和自能。设 $d_i=\sum_j W_{ij}>0,\ \mathcal D=\operatorname{diag}(d_i)$。定义

$$
\eta=-\lambda_{\min}(\mathcal D^{-1/2}W\mathcal D^{-1/2})
=1-\min_{f\ne0}\frac{\sum_{ij}W_{ij}(f_i+f_j)^2}
{2\sum_i d_i f_i^2}.
\tag{6}
$$

第二个等号只需展开平方。它是归一化无符号拉普拉斯矩阵的 Rayleigh 商。下面考虑有配对吸引方向的情况 $0<\eta\le1$。$\eta$ 衡量各条排斥性散射通道的变号要求能否同时满足。

- 两个区域之间只有互相散射，取 $f=(1,-1)$，$\eta=1$。
- 三个区域之间两两等强排斥，至少有一对无法同时满足理想的反号条件，$\eta=1/2$。
- 整个连通网络能分成两组、每条非零边都跨组时，$\eta=1$。奇数边构成的闭合回路会妨碍这种分组。

这种挫折效应在自旋涨落理论中已有研究 [9]。这里要检验的是，能否由它和频率结构共同约束温度。

### 04.2　写出一组较强、明确而可修改的假设

采用宽带、区内常态密度、偶频单态的线性 Eliashberg 型模型。把能量垂直于费米面的积分先做掉。正常重整化与排斥性单态散射使用相同的 $W$ 与相同的非负频率核。先取单洛伦兹形式

$$
h_l=\frac{\Omega^2}{\Omega^2+(2\pi k_BT l)^2},\qquad
H^-_{nm}=h_{|n-m|},\qquad H^+_{nm}=h_{n+m+1},\qquad n,m\ge0 .
$$

$\Omega$ 是能量。$H^-$ 来自同号费米频率，$H^+$ 来自把负频率折到正半轴。按 $\pi k_BT$ 归一化重整化频率，

$$
w_{in}=2n+1+d_i B_n,\qquad
B_n=\sum_{m\ge0}(H^-_{nm}-H^+_{nm})=1+2\sum_{l=1}^n h_l.
$$

令 $F_{in}$ 为线性化反常自能除以重整化频率。线性方程变成

$$
\Lambda w_{in}F_{in}=-\sum_{jm} W_{ij}(H^-_{nm}+H^+_{nm})F_{jm}.
\tag{7}
$$

本节 $W$ 的绝对尺度可变，和记录 03 里把主本征值设为 1 的单位不同。暂不加入独立的瞬时交换、不同动量上的不同频谱、顶角修正或相位涨落。前两项是非常值得放松的假设。与量子临界配对、Eliashberg 上下界有关的既有背景见 [9–11]。

### 04.3　一个差平方恒等式

将式 (7) 乘以 $F_{in}$ 后求和，把右侧的正常态贡献移过来，交换 $(i,n)$ 和 $(j,m)$ 做对称化。对实本征向量得到

$$
\begin{aligned}
(\Lambda-1)\sum_{in} w_{in} F_{in}^2
={}&-\sum_{in}(2n+1) F_{in}^2\\
&-\tfrac12\sum_{in,jm}W_{ij}H^-_{nm}(F_{in}+F_{jm})^2\\
&+\tfrac12\sum_{in,jm}W_{ij}H^+_{nm}(F_{in}-F_{jm})^2 .
\end{aligned}
\tag{8}
$$

三项各有明确含义。

1. 第一项是非零温度下最低费米频率带来的代价。
2. 第二项度量同号频率之间不能同时满足反号条件的损失。能隙幅值不匹配也有代价。
3. 第三项是跨越正负费米频率的配对收益。主导散射连接异号区域时它会增大。

**极限检验**　若涨落完全冻结，只剩 $h_l=\delta_{l0}$，则 $H^+=0$。对任何非零试函数，右侧都严格为负。有限耦合下无法出现 $\Lambda=1$。即使 $\eta=1$、每条边都恰好变号，也只能消掉第二项。

这恰好能区分两个容易混淆的“静态”极限。把 $V(\mathbf q,0)$ 用于所有频率转移，对应时间上的瞬时相互作用。只保留零频率转移，对应时间上冻结的涨落。前者可产生配对，后者在式 (7) 的匹配自能模型中不能独立产生配对。

代码用一致有限截断求和直接验证式 (8) 的二次型版本。随机试函数两侧差约 $1.1\times10^{-13}$。无限和公式可先取有限支撑的试函数，再取极限。

### 04.4　一个能直接代入实验能量的上界

记 $H=H^-+H^+$。利用

$$
h_l=\int_0^\infty e^{-s}\cos(2\pi k_BT ls/\Omega)\,ds
$$

以及和差化积，$H_{nm}$ 可写成半整数频率余弦函数的 Gram 矩阵，所以 $H$ 半正定。由式 (6) 得 $-W\preceq\eta\mathcal D$，可与 $H$ 作张量积而保持矩阵序。

令 $y_n=2n+1$，定义单个频率矩阵的最大本征值

$$
L(g,T)=\lambda_{\max}\!\left[
\frac{H_{nm}}{\sqrt{(y_n/g+B_n)(y_m/g+B_m)}}
\right] .
$$

用上述矩阵序约束广义 Rayleigh 商，并以归一化散射矩阵的最负本征向量乘一个频率试函数构造下界，可得

$$
\eta L(d_{\min},T)\ \le\ \Lambda(T)\ \le\ \eta L(d_{\max},T).
\tag{9}
$$

具体地，下界取 $F_{in}=v_i f_n$，$-Wv=\eta\mathcal D v$。因 $\sum_i v_i^2\le\sum_i d_i v_i^2/d_{\min}$，分母有上界。上界利用 $y_n+d_iB_n\ge d_i(y_n/d_{\max}+B_n)$。当每行和都等于 $g$ 时，两边相等，动量本征问题和频率本征问题恰好分离。

每行的频率和满足 $\sum_m H_{nm}=\sum_{l=-\infty}^{\infty}h_l=x\coth x$，其中 $x=\Omega/(2k_BT)$。又因 $y_n\ge1,B_n\ge1$，得到更松但更易用的界

$$
\boxed{\displaystyle
\Lambda(T)\le \eta\,\frac{d_{\max}}{1+d_{\max}}\ x\coth x,
\qquad x=\frac{\Omega}{2k_BT}.}
\tag{10}
$$

只要右侧小于 1，给定温度就过高。给定 $\eta<1$ 后，即使令总耦合无限大，仍然有一个有限的 $k_BT_{\rm pair}/\Omega$ 上界。对 $\eta=1$ 则不能用这个极限给出有限界。**这是一条对模型的约束，不适用于所有超导体。**

### 04.5　数值解和极限

固定 $g$，在正频率数为 64、128、256、512 的截断上求解 $\eta L=1$。正常态频率求和使用上文解析的 $B_n$。以下均为无量纲温度 $k_BT_{\rm pair}/\Omega$。

| 每行总耦合 $g$ | $\eta$ | 式 (10) 上限 | 128 个正频率 | 512 个正频率 |
|---:|---:|---:|---:|---:|
| 2 | 1.0000 | 0.38825 | 0.211741 | 0.211741 |
| 2 | 0.8000 | 0.28263 | 0.135052 | 0.135052 |
| 2 | 0.5000 | 0.16752 | 0.041716 | 0.041716 |
| 2 | 0.4167 | 0.13910 | 0.022493 | 0.022493 |
| 6 | 0.4167 | 0.17996 | 0.053459 | 0.053459 |
| $\infty$ | 0.4167 | 0.21210 | 0.084522 | 0.084522 |

最后三行实际输入为 $\eta=1/2.4$。最后一行直接取 $1/g=0$，展示方程内的数学极限。真实晶格的强耦合极限未必保持这组假设。

把每行和相等的条件去掉。再抽取 300 个非等行和、3–7 个区域的散射矩阵，直接对角化完整的区域–频率矩阵。固定 10 个正频率，检验相同截断的式 (9) 及解析式 (10)，没有发现越界。证明来自矩阵序，数值检验用来排查归一化、转置和频率折叠错误。

**对工作假说的第一次量化**　同样取 $g=2$，把 $\eta$ 从 1 降至 0.5，模型中的配对温度下降约 5.08 倍。只有总耦合强度这个数还不够。

---

## 05　把理论放到具体数据面前

### 05.1　哪些是测量，哪些是反演

材料为 $\mathrm{Ba_{1-x}K_xFe_2As_2}$。表中前两列和转变宽度取自 [7] 的预印本表 I。$p,q$ 是我按该预印本图 3(b) 空心符号读取的近似比值，保留两位小数方便复算。其余三列是本模型计算。图 3(a) 在 $x=0.40$ 附近显示两条窄峰，正文给出约 75 和 140 cm$^{-1}$。峰位本身不等于配对本征值。

| $x$ | $T_c$ / K | 转变宽度 / K | $p$ | $q$ | $1/(1+p+q)$ | 式 (4) 的 $R$ 区间 | $\lvert\zeta\rvert$ 上界 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.35 | 38.9 | 0.9 | 0.82 | 0.45 | 0.441 | 0.797–1.255 | 0.113 |
| 0.40 | 38.6 | 0.4 | 0.86 | 0.54 | 0.417 | 0.828–1.208 | 0.094 |
| 0.43 | 36.7 | 1.3 | 0.92 | 0.63 | 0.392 | 0.849–1.178 | 0.082 |
| 0.48 | 34.3 | 1.1 | 0.96 | 0.68 | 0.379 | 0.857–1.167 | 0.077 |

**最重要的不确定性**　文献 [7] 用了主通道耦合约 0.7、粒子–空穴参数取零等条件从峰位估计比值，见其图 11。这里还要求这些比值能代表临界点附近四区静态核的本征值比。对不同能隙、不同自能的多带系统，这一步需要单独验证。若某个峰是粒子–空穴集体模或混合模，不能直接套用这张表。转变宽度也不等于测量标准差。

还有一个实质性困难。[7] 的表 II 拟合了五个口袋和明显的能隙各向异性。[8] 的应变实验没有分辨出外层 $d_{xy}$ 口袋的全部响应。现有来源不足以直接给出式 (3) 所需、同一样品同一组临界态的 $R$ 和 $\zeta$。所以表中的区间是供检验的预测，尚未得到独立确认。

### 05.2　一次失败的简化：只改变通道分配就能解释掺杂曲线吗？

四区矩阵的迹为零。恢复主本征值 $s_0$ 的绝对大小后，$-W$ 的四个本征值是 $s_0(1,p,q,-1-p-q)$。于是 $W$ 的 Perron 本征值 $\rho=s_0(1+p+q)$。若各行和相等，$\eta=1/(1+p+q)$。行和不等时，这两个比例必须区分。

先单独检验一个瞬时、共同截止能量 $\Omega_c$ 的 BCS 型模型。令 $\rho$ 和截止在这四个掺杂点保持不变，允许通道分配改变。再暂取实测 $T_c$ 等于配对温度。记 $B_x=1+p_x+q_x$，则

$$
B_x=\rho I(T_x),\qquad
I(T)=\int_0^{\Omega_c}\frac{\tanh[\xi/(2k_BT)]}{\xi}\,d\xi.
$$

$T I(T)$ 随 $T$ 单调增加，因为对 $y>0$，$\tanh y-y\,{\rm sech}^2y>0$。因此以 $x_0=0.35$ 为基准，若 $T_x<T_0$，则

$$
T_x < T_0\frac{B_0}{B_x}.
\tag{11}
$$

这个比较不需要指定截止，适用于该有限截止积分，不依赖对数渐近式。

| $x$ | 式 (11) 上限 / K | 实测 / K | 实测减上限 / K | 若只放开 $\rho$，所需 $\rho_x/\rho_0$ 下限 |
|---:|---:|---:|---:|---:|
| 0.40 | 36.79 | 38.6 | +1.81 | 1.049 |
| 0.43 | 34.63 | 36.7 | +2.07 | 1.060 |
| 0.48 | 33.45 | 34.3 | +0.85 | 1.025 |

中心值全部越界。允许 $\rho$ 变化时，表中最后一列由 $T_xB_x/(T_0 B_0)$ 给出。

为考查这个结论有多脆弱，给每个反演比值都加上最不利方向的 $\pm0.02$ 扰动。最后一列变成 1.014、1.025、0.992。再把各样品的温度向最不利方向移动半个转变宽度，三者变为 0.997、0.995、0.965。**所以现有数据不能稳健地排除这一简化。** 这是压力测试，不是统计置信区间。

再以 [7] 图 11 讨论的近似 $p_i=\sqrt{1-\Omega_{{\rm BS},i}/\Omega_{\rm PB}}$ 替换反演，用图 3(a) 的读数重算。三个上限约为 37.11、34.70、33.18 K，中心值偏差的方向相同。由于原反演本身采用共同主耦合作校准，检验只是估计假设之间的张力。严格拟合需直接用原始拉曼谱联合反演，不能把校准后的 $p,q$ 视为与 $T_c$ 完全独立的证据。

### 05.3　更强的检验：让总耦合任意大，只限制涨落的频率

约 14 meV 的共振见于该成分的超导态谱学研究 [12]。**超导态的共振可以是超导形成后的反馈。** 下面故意检验一个强假设，即使把这个峰当作正常态中唯一的洛伦兹频率尺度，模型有没有足够的配对能力？该假设不属于实验结论。

先放松等行和，在式 (2) 的零对角四区模型中限制 $\eta$。单位仍取主 $s$ 本征值为 1。两种行和分别为 $A+c,A+b$。记

$$
A_*=\sqrt{(1+p)(1+q)}.
$$

由 $b+c=p+q,\ b,c\in[q,p]$ 可知 $A\ge A_*$。归一化矩阵在 $s$ 区中的正配对本征值为 $(1+p+q)/[(A+b)(A+c)]$。分母 $A^2+(p+q)A+bc$ 在 $bc$ 最小时最小。$d$ 区由 Rayleigh 商给出不超过 $p/(A_*+q)$ 的界。因此

$$
\eta\le\eta_*=
\max\left\{\frac{1+p+q}{(A_*+p)(A_*+q)},
\frac{p}{A_*+q}\right\}.
\tag{12}
$$

需要特别说明，行和不等时，自能可以使动态配对态偏离静态本征向量。这里把拉曼给出的 $p,q$ 当作式 (2) 的静态比值，再约束式 (7) 中同一个散射矩阵。两者是否可以这样对应，必须由多带动态谱验证。

在 $p=0.86,q=0.54$ 时，$\eta_*=0.42118$。将式 (10) 中 $d_{\max}/(1+d_{\max})$ 放大到 1，就给了配对尽量宽松的条件。取 $\Omega=14$ meV，$T=38.6$ K，有

$$
x=2.1044,\quad x\coth x\simeq2.16795,\qquad
\Lambda(38.6\,{\rm K})\le 0.42118\times2.16795\simeq0.913<1 .
$$

反求阈值得

$$
\boxed{T_{\rm pair}\le34.87\ {\rm K}\quad\text{或在目标温度要求}\quad
\Omega\ge15.50\ {\rm meV}.}
$$

把 $p,q$ 都减小 0.02 时，对应温度上界约为 35.53 K。这里的能量门槛只是必要条件。真实磁涨落具有宽谱，实验中 14 meV 的峰也没有给出正常态频谱的最高能量。

**本次能排除的组合**　接受两峰反演和临界核之间的映射、接受零对角四区压缩、接受正常与配对核相同且对所有动量共用单一 14 meV 频谱、接受配对先于或同时发生于宏观相干，四项合起来与 38.6 K 不相容。放弃任意一项，都需要重新计算。这个结果不排除自旋涨落配对。

### 05.4　修订实验：让谱有两个能量尺度

先考虑更一般的模型。每组涨落 $r$ 有各自的非负对称矩阵 $W^{(r)}$、行和 $d_i^{(r)}$、符号匹配程度 $\eta_r$ 和频率 $\Omega_r$。若这些通道在正常核、配对核中仍逐项匹配，各自的张量积不等式可相加，得到

$$
\Lambda(T)\le\max_i
\frac{\sum_r d_i^{(r)}\eta_r x_r\coth x_r}
{1+\sum_r d_i^{(r)}},\qquad x_r=\frac{\Omega_r}{2k_BT}.
\tag{13}
$$

若某区在某个通道的行和是零，就只在该通道的非零支撑上定义归一化。只含非负本征值的散射矩阵在上界中可取 $\eta_r=0$。这条界的一个含义是，增加高能散射只有在其动量结构也合适时才有明显帮助。不同通道偏好的能隙还可能不一致，所以右侧常会高估配对。

直接生成 120 组含三种不同频率和三套散射矩阵的例子。按每区 12 个正频率对角化，全部满足式 (13)，最小的上界余量约为 0.0605。

下面把图固定为等行和，$\eta=1/2.40$，把零频耦合总量 $g$ 的比例 $w$ 从 14 meV 转移到较高的 $\Omega_H$。用

$$
h_l=(1-w)h_l(14\ {\rm meV})+w h_l(\Omega_H)
$$

在式 (7) 中同时修改正常项和配对项。对 $T=38.6$ K 重新求最大本征值。80 和 160 meV 是假想的高能尺度。$w$ 计量零频耦合占比，不能直接等同于中子散射峰面积。

| $g$ | $\Omega_H$ / meV | $\Lambda(w=0)$ | $\Lambda(w=1)$ | 达到 1 的一个 $w$ |
|---:|---:|---:|---:|---:|
| 2 | 80 | 0.395 | 0.834 | 两端未夹住根 |
| 2 | 160 | 0.395 | 1.021 | 0.9605 |
| 6 | 80 | 0.519 | 1.087 | 0.8221 |
| 6 | 160 | 0.519 | 1.327 | 0.5282 |
| $\infty$ | 80 | 0.625 | 1.284 | 0.4959 |
| $\infty$ | 160 | 0.625 | 1.563 | 0.2929 |

使用 256 个正频率求根。三个有限耦合的有根算例用 512 个正频率重算，按五位小数输入 $w$ 后，$|\Lambda-1|<4\times10^{-6}$。第一行只作端点报告。这里还可由广义 Rayleigh 商证明，任一固定试向量的商是 $w$ 的两个仿射函数之比，只要分母为正，极大值必在端点。故第一行在这个线性混合模型的整个区间都没有根。

一个值得保留的教训是界有多松。以 $g=6,\ \Omega_H=80$ meV 为例，式 (13) 只要求 $w\gtrsim0.064$，而解完整频率矩阵需要约 0.822。满足必要条件离解释实验温度仍然很远。

### 05.5　什么数据能把这个试验变成真正的材料检验？

要在同一样品或成分与应变已匹配的同批样品上取数。先根据正常态的动量分辨散射与电子谱约束函数 $W(\mathbf q,\nu)$，把轨道矩阵元、裸带速度和自能不确定度一同传播。再保留超导拉曼谱、应变引起的能隙变化与 $T_c$ 作为独立检验。若直接拿 $T_c$ 去选 $\Omega_H$ 和 $w$，上面的表就只能说明模型有足够的调参自由度。

---

## 06　双层镍基提供一次外推检验

### 问题

在 $\mathrm{La_3Ni_2O_7}$ 相关研究中，层间磁交换和层间配对受到重视。中子散射支持强层间磁耦合的解释，双轨道数值研究也找到了层间自旋涨落驱动的 $s_\pm$ 候选态 [13,14]。两个研究的条件并不相同，不能把低压磁交换常数直接当作超导压力下的有效配对散射。

**层间散射强，是否足以唯一选出层间变号的 $s$ 波？**

以 $(+,X),(+,Y),(-,X),(-,Y)$ 四个有效区为例，$+,-$ 指成键和反键，$X,Y$ 是互为四重旋转的动量区。它们是模型标签，不预设真实样品恰有四个等权口袋。定义三个非负数

- $j_x$ 只改变 $X,Y$ 标签。
- $j_b$ 只改变成键、反键标签。
- $j_\times$ 两种标签都改变。

这相当于式 (2) 中 $b=c=j_x,\ a=j_b,\ a'=j_\times$。两个交换操作彼此对易，因此可以直接列出四个本征值。

| 配对函数 | 在 $X,Y$ 之间 | 在 $+,-$ 之间 | 配对本征值 |
|---|---|---|---|
| $s_{++}$ | 同号 | 同号 | $-j_x-j_b-j_\times$ |
| $s_\pm$ | 同号 | 反号 | $-j_x+j_b+j_\times$ |
| $d_{++}$ | 反号 | 同号 | $j_x-j_b+j_\times$ |
| $d_\pm$ | 反号 | 反号 | $j_x+j_b-j_\times$ |

三种变号方式各有一类排斥通道不能满足。因此最优方案让最弱那一条失配。在此模型中

$$
\boxed{s_\pm\ \text{严格领先}\ \Longleftrightarrow\
j_x<\min(j_b,j_\times).}
\tag{14}
$$

固定 $j_b=1.2,\ j_x=0.5$，只改 $j_\times$，数值对角化复现下表。

| $j_\times$ | $s_\pm$ | $d_{++}$ | $d_\pm$ | 领先者 |
|---:|---:|---:|---:|---|
| 0.2 | 0.9 | −0.5 | 1.5 | $d_\pm$ |
| 0.5 | 1.2 | −0.2 | 1.2 | 简并 |
| 0.8 | 1.5 | 0.1 | 0.9 | $s_\pm$ |

层间耦合一直最大，领先态却变了。两通道的劈裂 $\lambda_{s_\pm}-\lambda_{d_\pm}=2(j_\times-j_x)$ 根本不含 $j_b$。这提示实验需要同时分辨面内动量转移和层间奇偶响应。若只能测到积分后的层间交换能，无法单独确定这一选择。

**可证伪外推**　若压力路径确实连续改变 $j_\times-j_x$ 的符号，且 $j_b$ 维持最大、轨道投影近似成立，应先看到两个配对通道趋近，再发生主导对称性更替。可以结合偏振拉曼、面内应变与相位敏感 Josephson 干涉检验 [14]。接近简并时，四次自由能项才决定是否形成 $s+id$、实混合或一级转变。线性方程对此没有答案。

---

## 07　研究结论、漏洞和下一轮判据

### 目前最有解释力的部分

**第一，配对对称性可以比配对温度稳定得多。** 四格点的选择定则与结合能、二维体系的本征向量与本征值展示了同一逻辑，但它们测量不同对象。即使某个近似准确给出 $d$ 波，它仍可能严重误判配对的绝对尺度。

**第二，近邻竞争态能让原本不可区分的理论产生定量差别。** 式 (3)–(5) 把某种四区模型变成可由能隙、拉曼与应变联合否定的假说。两个本征值、一个权重比和一组轨道响应比，信息量已经超过简单的主态对称性。

**第三，强涨落只有一部分有利于配对。** 在正常自能和配对核匹配的极限中，式 (8) 把同号频率的损失项和异号频率的收益项分开。式 (10) 与式 (13) 进一步要求同时指定动量结构和频率尺度。只增加低频散射强度会遇到自能代价。

### 可能最先失败的三个地方

| 假设 | 已知风险 | 失败后如何修改 |
|---|---|---|
| 少数区域和固定轨道权重足够 | 真实材料有额外口袋、自旋轨道混合和谱重转移 | 增加 $d_{xy}$ 区，保留角分辨权重。先独立确定新参数再重做检验 |
| 正常与异常核的散射强度相同 | RPA/FLEX 的自旋、荷和双计数扣除项不同 | 保留两套核，分别用正常态谱和配对响应约束。式 (8) 应增加不匹配项 |
| 谱在动量和频率上可分离 | 高频自旋激发可能连接另一组动量区域 | 用式 (13) 逐频带约束，再对完整非可分离核求本征值 |

若正常频率分母由 $w_{in}$ 改为 $w_{in}+\delta w_{in}$ 而配对核保持不变，则式 (8) 左侧使用新的分母，右侧多出 $-\sum\delta w_{in}F_{in}^2$。符号不再预先确定。这个检查给出了上界失效的一条具体路径。

### 下一轮优先检验的命题

1. **检验铁基的四区近似。** 在同一成分、相同应变标定下，先提取接近 $T_c$ 时的轨道分辨能隙和态密度。将实验误差随同反演传播到 $(p,q,R)$。若 $R$ 的可信区间与式 (4) 彻底分开，淘汰零对角版。若同轨道与异轨道的有效散射差异还超过第二条界，单纯补对角排斥也不能挽救它。
2. **检验能标的必要性。** 用正常态频谱先给出 $\Omega_r,d_i^{(r)}$ 的允许范围。如果即便在最利于配对的误差边界上式 (13) 仍小于 1，淘汰匹配的涨落核。独立检验瞬时超交换、顶角修正或与其他媒介的协同。若只在一个通道补常数拟合 $T_c$，不能把拟合成功作为验证。
3. **检验铜基费米面近似。** 从记录 02 的相同参数出发，用保持粒子数的自洽重整化和受独立数值结果约束的顶角替换一次自能。分别跟踪 $\Lambda_1,\Lambda_2$、反节点谱重和相位刚度。若 $d$ 波稳定而绝对值仍不足，须定位高频或不可约顶角中遗漏的贡献。若对称性也改变，则缩小工作假说的适用掺杂范围。
4. **保留真正的预测。** 在选定训练材料后，冻结所有公共参数，把另一掺杂点的应变响应方向和次级通道次序先写下来，再与独立数据比对。本文使用过的四个掺杂点不能再次当作盲测样本。

### 本轮终点

目前得到了一个对**变号配对**有解释力的候选框架、几条模型内可证明的约束，以及两个明确失败的简化。尚未由微观哈密顿量独立算出某个真实铜基、铁基或镍基材料的绝对 $T_c$，也没有从该框架推导出赝能隙、奇异金属和超导穹顶的共同起源。

我会把最值得继续检验的物理命题写在这一页末尾。

> 若正常态的同一组电子涨落既决定散射又产生配对，那么一个好的微观理论必须同时解释正常电子损失了多少相干性、超导序参量如何变号，以及最接近的竞争态为什么没有取胜。三项使用同一组参数，才有机会从已有材料上作出真正的预言。

---

## 文献与可追踪的数据位置

1. D. J. Scalapino, [A common thread: The pairing interaction for unconventional superconductors](https://doi.org/10.1103/RevModPhys.84.1383), *Reviews of Modern Physics* **84**, 1383 (2012)。自旋涨落与变号配对的共同框架。
2. C. C. Tsuei 与 J. R. Kirtley, [Pairing symmetry in cuprate superconductors](https://doi.org/10.1103/RevModPhys.72.969), *Reviews of Modern Physics* **72**, 969 (2000)。铜基相位敏感实验。另见[同主题综述](https://www.sciencedirect.com/science/article/pii/S0921453400014866)。
3. [A perspective on conventional high-temperature superconductors at high pressure](https://doi.org/10.1016/j.physrep.2020.02.003), *Physics Reports* **856**, 1–78 (2020)。氢化物的电子–声子机制。
4. A. M. Rey 等，[Preparation and detection of d-wave superfluidity in two-dimensional optical superlattices](https://arxiv.org/abs/0806.0166)。另见 [Superconductivity in inhomogeneous Hubbard models](https://arxiv.org/abs/cond-mat/0601113)。孤立方块和耦合团簇的先前工作。
5. [Pairing in the two-dimensional Hubbard model from weak to strong coupling](https://doi.org/10.1103/PhysRevResearch.2.013108)，[预印本](https://arxiv.org/abs/1909.00627)。不同近似下的配对顶角。记录 02 自选参数，未照搬文中结论。
6. Y. Yanase 等，[Theory of Superconductivity in Strongly Correlated Electron Systems](https://arxiv.org/abs/cond-mat/0309094)，关于 FLEX 的小节。记录 02 只取一次正常态自能。
7. T. Böhm 等，[Microscopic origin of Cooper pairing in the iron-based superconductor Ba₁₋ₓKₓFe₂As₂](https://doi.org/10.1038/s41535-018-0118-z) (2018)。本笔记实际读数取自[预印本 PDF](https://arxiv.org/pdf/1703.07749) 第 4 页图 3(a,b)、第 9 页表 I、第 12 页图 11 及第 13 页表 II，页码以该 PDF 为准。预印本题名与期刊版不同。
8. L. Chen 等，[Orbital-dependent modulation of the superconducting gap in uniaxially strained Ba₀.₆K₀.₄Fe₂As₂](https://doi.org/10.1103/PhysRevB.104.L060502) (2021)。[预印本 PDF](https://arxiv.org/pdf/2108.08986) 第 3–4 页及图 5。关于应变混合的理论背景，另见 [Nematicity as a probe of superconducting pairing](https://arxiv.org/abs/1306.1125)。
9. [Spin-fluctuation glue disfavors high-critical temperature of superconductivity?](https://doi.org/10.1088/1367-2630/acf23f) (2023)。配对相位挫折、瞬时相互作用与涨落自抑制。
10. [Interplay between superconductivity and non-Fermi liquid at a quantum critical point in a metal, II](https://arxiv.org/abs/2006.02968)。量子临界配对中频率依赖的背景。
11. M. K.-H. Kiessling、B. L. Altshuler、E. A. Yuzbashyan，[Bounds on Tc in the Eliashberg theory of superconductivity I](https://arxiv.org/abs/2409.00533)。变分与谱界方法背景。本文式 (3)–(14) 的具体条件和推导在正文给出，未把它们归为引文原结论。
12. L. Shan 等，[扫描隧穿谱中约 14 meV 的模](https://doi.org/10.1103/PhysRevLett.108.227002) (2012)。另见 A. D. Christianson 等，[非弹性中子散射](https://doi.org/10.1038/nature07625) (2008)。该谱学研究与 [7] 的 38.6 K 晶体并非同一块样品。
13. [Strong interlayer magnetic exchange coupling in La₃Ni₂O₇₋δ revealed by inelastic neutron scattering](https://www.sciencedirect.com/science/article/pii/S2095927324005164), *Science Bulletin* **69**, 3221–3227 (2024)。
14. [Interlayer pairing in bilayer nickelates](https://doi.org/10.1038/s41535-026-00849-9) (2026)。另见 [Discriminating gap symmetries of superconducting La₃Ni₂O₇](https://doi.org/10.1016/j.scib.2026.10.051) (2026)。

## 复算附录

使用 Python 3.10 或以上版本、NumPy 和 SciPy，作图另需 Matplotlib 与中文字体。这里实际使用 NumPy 2.3.5、SciPy 1.17.0、Matplotlib 3.10.8。代码不联网，不下载外部数据。图 3 的读数直接列在 `DATA` 中。运行时间取决于网格大小和本地硬件。可跳过耗时较长的 `test_dynamics`，其他各节仍能独立运行。

```bash
python3 verify_pairing.py
python3 verify_pairing.py --plot
```

程序默认以单线程运行常见 BLAS 后端。输出中 `n` 为动量网格边长，`nf` 为正频率数，`lambda` 是配对本征值。图 B 的静态、动态和一次自能数据使用相同的 $96^2$ 网格。图 D 的点是式 (12) 的最宽松允许值，非独立测得的材料参数。

<details>
<summary>展开完整 Python 源码，单独保存这份 Markdown 也能复算</summary>

```python
"""高温超导研究笔记 01 的可复算检验。Python 3.10+, numpy, scipy。无须联网。
运行  python3 verify_pairing.py     作图  python3 verify_pairing.py --plot
示例中能量以 t 为单位。输入的拉曼耦合比是从原论文图 3b 读取的近似量。
"""
import sys, os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit
from scipy.sparse.linalg import LinearOperator, eigsh
from functools import lru_cache

# 1. 四格点正方形，每条边计一次。自旋轨道编号 2*i + spin。
EDGES = [(0,1),(1,2),(2,3),(3,0)]
def apply_op(mask, actions):
    sign = 1
    for orbital, create in actions:  # 算符实际作用的先后顺序
        bit = 1 << orbital
        if bool(mask & bit) == create:
            return 0, 0
        if (mask & (bit-1)).bit_count() % 2:
            sign = -sign
        mask ^= bit
    return mask, sign

@lru_cache(None)
def basis(n):
    return {x:i for i,x in enumerate(m for m in range(256) if m.bit_count()==n)}

@lru_cache(None)
def blocks(n):
    B = basis(n)
    T,W,V = (np.zeros((len(B),len(B))) for _ in range(3))
    for m,j in B.items():
        V[j,j] = sum(((m>>(2*i)) & 3) == 3 for i in range(4))
        for mat,bonds in ((T,EDGES),(W,[(0,2),(1,3)])):
            for k,l in bonds:
                for a,b in ((k,l),(l,k)):
                    for s in (0,1):
                        v,sign = apply_op(m,[(2*b+s,False),(2*a+s,True)])
                        if sign:
                            mat[B[v],j] -= sign
    for mat in (T,W,V):
        assert np.array_equal(mat,mat.T)
    return T,W,V

def eig(n,U,tp=0):
    T,W,V = blocks(n)
    return np.linalg.eigh(T+tp*W+U*V)

def binding(U,tp=0):
    e2,e3,e4 = (eig(n,U,tp)[0][0] for n in (2,3,4))
    return 2*e3-e4-e2

@lru_cache(None)
def pair(op):
    B2,B4 = basis(2),basis(4)
    C = np.zeros((len(B2),len(B4)))
    for j,(a,b) in enumerate(EDGES):
        for spin in (0,1):
            for m,i in B4.items():
                v,sign = apply_op(m,[(2*a+spin,False),(2*b+1-spin,False)])
                if sign:
                    C[B2[v],i] += sign*(-1)**spin*(1 if op=="s" else (-1)**j)
    return C/np.sqrt(8)

def weights(U):
    e2,u2=eig(2,U)
    e4,u4=eig(4,U)
    assert min(e2[1]-e2[0],e4[1]-e4[0]) > 1e-8
    return [abs(u2[:,0] @ pair(sym) @ u4[:,0])**2 for sym in ('s','d')]

def check_plaquette():
    for n in (2,3,4):
        assert abs(eig(n,0)[0][0]+4)<1e-10
    print("U/t, B/t, Ws, Wd")
    for u in [.5,1,2,2.45,4,4.58,6,8,12]:
        s,d = weights(u)
        print(f'{u:6.2f} {binding(u): .8f} {s:.2e} {d:.7f}')
        assert s<1e-20
    peak=minimize_scalar(lambda u:-binding(u),bounds=(0.5,4.5),method='bounded')
    print("maximum",peak.x,-peak.fun)
    for tp in (-.2,0,.2):
        grid=np.linspace(.1,10,100)
        vals=[binding(u,tp) for u in grid]
        roots=[brentq(binding,x,y,args=(tp,)) for x,y,a,b in
               zip(grid,grid[1:],vals,vals[1:]) if a*b<0]
        print("tprime, B(U=4), zeros in scan",tp,binding(4,tp),roots)

# 2. 正方晶格，全布里渊区静态二阶顶角模型。每自旋一份 Lindhard 函数。
@lru_cache(2)
def bare(n,T,fill,tp):
    k = 2*np.pi*np.arange(n)/n
    X,Y = np.meshgrid(np.cos(k),np.cos(k),indexing='ij')
    en = -2*(X+Y)-4*tp*X*Y
    mu = brentq(lambda m: 2*expit((m-en)/T).mean()-fill,-9,9)
    xi = en-mu
    f = expit(-xi/T)
    iq = (-np.arange(n)) % n
    rev = lambda m: m[np.ix_(iq,iq)]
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

def lattice(n,T=.04,fill=.85,tp=-.25,U=1.0,rpa=False):
    mu,X,Y,chi,w = bare(n,T,fill,tp)
    iq = (-np.arange(n)) % n
    rev = lambda m: m[np.ix_(iq,iq)]
    v = U+U*U*chi
    if rpa:
        assert U*chi.max()<1.
        v=U+U**2*chi*(1.5/(1-U*chi)-.5/(1+U*chi))
    vk = np.fft.fft2(v)
    def mv(x):
        a = x.reshape(n,n)
        ax = w*(a+rev(a))*.5
        return (-w*np.fft.ifft2(vk*np.fft.fft2(ax)).real/(n*n)).ravel()
    rng=np.random.default_rng(221)
    vec0=rng.normal(size=n*n)
    if n<=16: # 独立的稠密矩阵
        ix,iy=np.indices((n,n)).reshape(2,-1)
        mat=-w.ravel()[:,None]*w.ravel()[None,:]*v[ix[:,None]-ix,iy[:,None]-iy]/(n*n)
        iv=vec0.reshape(n,n)
        assert np.allclose(mv(vec0),mat@((iv+rev(iv))/2).ravel(),atol=1e-12)
    mat=LinearOperator((n*n,n*n),matvec=mv,dtype=float)
    vals,vecs=eigsh(mat,k=4,which='LA',tol=1.e-10,v0=vec0)
    x=vecs[:,-1]
    err=np.linalg.norm(mv(x)-vals[-1]*x)
    assert err<1e-8
    psi=x.reshape(n,n)
    parity=(np.sum(psi*psi.T),np.sum(psi*psi[iq,:]))
    d=w*(X-Y)
    overlap=abs(np.sum(d*psi))/np.linalg.norm(d)
    return mu,chi.max(),vals[-1],vals[-2],*parity,overlap,err

def lattice_test():
    print("n T mu maxChi lambda1 lambda2 swap flip dOverlap residual")
    for n,T in [(16,.04),(32,.04),(64,.04),(96,.04),(128,.04),(192,.04),
                (128,.08),(128,.02),(192,.02),(256,.02)]:
        print(n,T,*[f"{v:.7g}" for v in lattice(n,T)], flush=True)

# 3. 四区模型。所有参数除以主 s 通道本征值。a 为同轨道，ap 为异轨道。
def four(a,ap,b,c,eps=0.,u=0.,v=0.):
    return -np.array([[u,c,a+eps,ap],[c,u,ap,a-eps],
                      [a+eps,ap,v,b],[ap,a-eps,b,v]])

def inverse(p,q,R,branch=1):
    assert 0<q<=p<1 and R>0 and abs(branch)==1
    S=p+q
    z=(R-1)/(R+1)
    b,c=(S+(2+S)*z)/2,(S-(2+S)*z)/2
    A=np.sqrt((1+b)*(1+c))
    if b*c<p*q-1.e-13:
        raise ValueError("incompatible spectral weights")
    D=branch*np.sqrt(max(0.,b*c-p*q))
    return (A+D)/2,(A-D)/2,b,c

def leading(K):
    ev,F=np.linalg.eigh(K)
    y=F[:,-1]
    return ev,np.dot(y[:2],y[:2])/np.dot(y[2:],y[2:])

def strain_numerical(args,h=1.e-6):
    def asym(eps):
        _,V=np.linalg.eigh(four(*args,eps=eps))
        y=np.log(np.abs(V[:,-1]))
        return (y[::2]-y[1::2])/2
    return (asym(h)-asym(-h))/(2*h)

def strain_prediction(p,q,R,args):
    a,ap,b,c=args
    D=a-ap
    return np.array([(1-b)/np.sqrt(R)+D,(1-c)*np.sqrt(R)+D])/((1-p)*(1-q))

def test_model():
    rng=np.random.default_rng(20261227)
    err=np.zeros(6)
    checks=0
    # 直接抽取原始相互作用，按谱筛选，并非仅由逆映射生成
    for _ in range(20000):
        a,ap,b,c=rng.uniform(.01,1.5,4)
        M=four(a,ap,b,c)
        ev,R=leading(M)
        s=ev[-1]
        if not (ev[1]>0 and abs(s-np.linalg.eigvalsh([[-c,-a-ap],[-a-ap,-b]])[1])<1e-10):
            continue
        p,q=ev[2]/s,ev[1]/s
        if p>=.9999: continue
        checks+=1
        inv=inverse(p,q,R,1 if a>=ap else -1)
        z=(R-1)/(R+1)
        w=(a-ap)/(a+ap)
        errors=[abs(z*z+(1-z*z)*w*w-((p-q)/(2+p+q))**2),
                abs(-ev[0]/s-1-p-q),np.max(np.abs(np.array(inv)-np.array([a,ap,b,c])/s)),0.,0.,0.]
        if p<.95:
            pred=strain_prediction(p,q,R,inv)
            obs=strain_numerical(inv)
            errors[3]=np.max(abs(pred-obs)/(1+abs(pred)))
            errors[4]=max(0.,z*(pred[0]-pred[1]))
        # 附加轨道区内的对角排斥，检查普适于该扩展的界
        u,v=rng.uniform(0,.2,2)
        Nd=np.array([[c-u,-a+ap],[-a+ap,b-v]])
        S=np.linalg.eigvalsh([[-c-u,-a-ap],[-a-ap,-b-v]])[1]
        Q,P=np.linalg.eigvalsh(Nd)
        if S>P>Q>0:
            errors[5]=max(0.,abs(w)-(P-Q)/(2*S+P+Q))
        err=np.maximum(err,errors)
    assert checks>500 and np.max(err)<1e-6
    print("accepted, max errors",checks,err)
    for side in [1,-1]:
        args=inverse(.86,.54,1.10,side)
        res=strain_numerical(args)
        print("example",args,"eigs,R",leading(four(*args)),
              "strains",res,"ratio",res[0]/res[1])
    # 同一 p、q 下增加局域对角排斥，构成 R 界的反例
    p,q=.86,.54
    u,v=.35,0.
    c,b=.60+u,.80+v
    D=np.sqrt((c-u)*(b-v)-p*q)
    A=np.sqrt((1+c+u)*(1+b+v))
    K=four((A+D)/2,(A-D)/2,b,c,u=u,v=v)
    print("diagonal counterexample",leading(K))
    assert leading(K)[1]<(1+q)/(1+p)

# 4. 数据取自 Böhm 等 arXiv:1703.07749, Table I 和 Fig.3a,b 的空心符号。
# 每行 x, Tc, transition width, p, q, PB/kTc, BS1/kTc, BS2/kTc
DATA=np.array([[.35,38.9,.9,.82,.45,6.34,3.15,5.45],
               [.40,38.6,.4,.86,.54,6.50,2.90,5.24],
               [.43,36.7,1.3,.92,.63,6.44,2.18,4.68],
               [.48,34.3,1.1,.96,.68,6.22,1.52,4.17]])
def tests_data():
    x,T,width,p,q,pb,o1,o2=DATA.T
    B=1+p+q
    d=(p-q)/(2+p+q)
    print("x B eta contrast Rmin Rmax T-bound growthmin growthmax")
    print(np.column_stack([x,B,1/B,d,(1+q)/(1+p),(1+p)/(1+q),
                           T[0]*B[0]/B,T*B/(T[0]*B[0]),B/B[0]]))
    for delta in [.01,.02,.03,.05]:
        print("per ratio stress",delta,T[1:]*(B[1:]-2*delta)/(T[0]*(B[0]+2*delta)))
    print("±half-width + ±.02", (T[1:]-width[1:]/2)*(B[1:]-.04)/((T[0]+width[0]/2)*(B[0]+.04)))
    alt=1+np.sqrt(1-o1/pb)+np.sqrt(1-o2/pb)
    print("alternate mapping B, common-scale ceilings",alt,T[0]*alt[0]/alt)
    print("equal per-ratio error to cross 1",(T[1:]*B[1:]-T[0]*B[0])/(2*(T[1:]+T[0])))
    # 固定截止、固定强度假设的有限截止数值独立检查，积分变量为 xi/(2 kB T)
    from scipy.integrate import quad
    def L(y):
        return quad(lambda z:np.tanh(z)/z if z else 1.,0,y,epsabs=1.e-11)[0]
    print("cutoff/kBT0, predicted T")
    for y in [.001,1,5,20,100]:
        calc=np.array([T[0]*brentq(lambda r:L(y/2/r)/L(y/2)-b/B[0],1e-4,1.1) for b in B])
        print(y,calc)
        assert (calc[1:]<T[0]*B[0]/B[1:]).all()

def rpa_test():
    print("RPA: n T U U*maxchi lambda, second and symmetry checks")
    for n,T in [(96,.04),(192,.04),(192,.02),(256,.02)]:
        ch=bare(n,T,.85,-.25)[3].max()
        for U in [1,1.5,1.7,1.8,1.85]:
            obs=lattice(n,T,U=U,rpa=True)
            print(n,T,U,*[round(z,7) for z in (ch*U,*obs[2:7])])
        threshold=brentq(lambda U:lattice(n,T,U=U,rpa=True)[2]-1,1.1,.995/ch)
        print("threshold, U*maxchi",threshold,threshold*ch)

def bilayer():
    print("cross-scattering, eigenvalues: s+-, d++, d+-")
    for j in [.2,.5,.8]:
        levels=[-.5+1.2+j,.5-1.2+j,.5+1.2-j]
        print(j,levels)
        assert np.allclose(sorted(levels),np.linalg.eigvalsh(four(1.2,j,.5,.5))[1:])

# 5. 恢复传递频率。全频率轴截断为 -nf,...,nf-1，n 是单边动量点数。
from scipy.fft import rfftn,irfftn
@lru_cache(1)
def spectrum(n,nf,T):
    mu,X,Y,chi0,_=bare(n,T,.85,-.25)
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

def dynamic(n,nf,T,U):
    xi,chi,w=spectrum(n,nf,T)
    assert U*chi.max()<1
    s,c=chi/(1-U*chi),chi/(1+U*chi)
    g=T/(n*n)
    W=U**2*(1.5*s+.5*c-chi)
    Z=1-g*convolver(W)(-w/(w*w+xi*xi))/w
    assert np.min(Z)>0 and np.allclose(Z,Z[::-1])
    pair=convolver(U+U**2*(1.5*s-.5*c))
    l=2*nf*n*n
    idx=(-np.arange(n))%n
    out=[]
    v0=np.random.default_rng(151).normal(size=l)
    for z in (1.,Z):
        r=1/np.sqrt((z*w)**2+xi**2)
        def mv(x):
            xx=x.reshape(r.shape)
            xx=(xx+xx[::-1])/2
            xx=(xx+xx[:,idx,:][:,:,idx])/2
            return (-g*r*pair(r*xx)).ravel()
        op=LinearOperator((l,l),matvec=mv,dtype=float)
        vals,X=eigsh(op,k=1,which='LA',tol=2e-9,v0=v0,ncv=12)
        v=X[:,0]
        assert np.linalg.norm(mv(v)-v*vals[0])<1.e-7
        vv=v.reshape(r.shape)
        exch=(vv*vv.swapaxes(1,2)).sum()
        refl=(vv*vv[:,idx,:]).sum()
        out.append((vals[0],exch,refl))
    return np.array(out),[Z[nf].min(),Z[nf].max()]

def test_dynamics():
    test_conv()
    print("n nf T U, dynamic lambda/exchange/reflection, dressed lambda/exchange/reflection, Z extremes at piT")
    for n,nf,T,us in [(32,16,.04,[1.7]),(48,16,.04,[1.7]),(64,8,.04,[1.7]),
            (64,16,.04,[1.7]),(64,32,.04,[1.5,1.7,1.85,1.92,1.95]),
            (96,32,.04,[1.7,1.95]),(64,48,.04,[1.7]),
            (64,48,.02,[1.7,1.85]),(96,48,.02,[1.7,1.85])]:
        for U in us:
            out,rng=dynamic(n,nf,T,U)
            print(n,nf,T,U,np.round(out.ravel(),7),np.round(rng,4),flush=True)

# 6. 宽带、固定频谱、相同正常与异常核。T 表示 kBT/Omega。
from scipy.linalg import eigvalsh as sev
def lorentz(T,m):
    n=np.arange(m)
    h=1/(1+(2*np.pi*T*np.arange(2*m))**2)
    H=h[np.abs(n[:,None]-n[None,:])]+h[n[:,None]+n[None,:]+1]
    # 自能部分的 Matsubara 求和不截断
    B=2*np.cumsum(h[:m])-1
    return H,B,2*n+1

def regular(T,g,m):
    H,B,y=lorentz(T,m)
    r=1/np.sqrt(y/g+B)
    return sev(H*r[:,None]*r[None,:],subset_by_index=[m-1,m-1])[0]

def transition(g,eta,m):
    return brentq(lambda T:eta*regular(T,g,m)-1,1.e-5,20.,xtol=2e-12)
def cap(g,eta):
    k=(1+1/g)/eta
    return .5/brentq(lambda z:z/np.tanh(z)-k,1e-8,2*k)
def test_bounds():
    rng=np.random.default_rng(80)
    # 随机非等度图，不预设方阵分块；可变号本征向量也不预设
    err=[]
    for _ in range(300):
        N=int(rng.integers(3,8))
        m=10
        T=10**rng.uniform(-1.8,.4)
        r=rng.random((N,N))*10**rng.uniform(-1.5,.6)
        W=r+r.T
        np.fill_diagonal(W,0.)
        d=W.sum(1)
        eta=-np.linalg.eigvalsh(W/np.sqrt(d[:,None]*d[None,:]))[0]
        H,B,y=lorentz(T,m)
        D=(y[None,:]+d[:,None]*B[None,:]).ravel()
        A=-np.kron(W,H)/np.sqrt(D[:,None]*D[None,:])
        eig=np.linalg.eigvalsh(A)[-1]
        lb=eta*regular(T,min(d),m)
        ub=eta*regular(T,max(d),m)
        X=.5/T
        loose=eta*max(d)/(1+max(d))*X/np.tanh(X)
        assert lb<=eig+1e-10 and eig<=ub+1e-10 and ub<=loose+1e-10
        err.append((eig-lb,ub-eig,loose-ub))
    print("minimum margins for 300 graphs",np.min(err,axis=0))
    # 用相同截断的求和验证文中差平方恒等式
    n=np.arange(m); h=lambda j:1/(1+(.7*j)**2)
    minus=np.kron(W,h(n[:,None]-n[None,:]))
    plus=np.kron(W,h(n[:,None]+n[None,:]+1))
    w0=np.tile(2*n+1,N)
    w=w0+(minus-plus).sum(axis=1)
    f=rng.normal(size=N*m)
    left=-f@(minus+plus)@f-w@(f*f)
    right=-w0@(f*f)-.5*np.sum(minus*(f[:,None]+f)**2)+.5*np.sum(plus*(f[:,None]-f)**2)
    print("quadratic form absolute error",abs(left-right))
    assert np.isclose(left,right,rtol=1e-12)
    for g,eta in [(2,1),(2,.8),(2,.5),(2,1/2.4),(6,1/2.4),(np.inf,1/2.4)]:
        vals=[transition(g,eta,m) for m in (64,128,256,512)]
        print("g eta ceiling, Tc/Omega @64,128,256,512, energy meV for 38.6 K",g,eta,cap(g,eta),vals,38.6*.08617333262/vals[-1])
        assert vals[-1]<cap(g,eta)+1.e-10
    print("single-mode test at 14 meV")
    for eta in (1/2.40,1/2.36):
        print("eta",eta,"Tmax at 14meV",14*cap(np.inf,eta)/.08617333262,
              "Omega floor",38.6*.08617333262/cap(np.inf,eta))

def graph_cap(p,q):
    A=np.sqrt((1+p)*(1+q))
    return max((1+p+q)/((A+p)*(A+q)),p/(A+q))

def two_scales(g,eta,high,weight,m=256):
    # 在目标温度处测试 lambda，二种洛伦兹谱的零频强度占比分别为 1-w 和 w
    T=.08617333262*38.6
    H1,B1,y=lorentz(T/14,m)
    H2,B2,_=lorentz(T/high,m)
    z=1/np.sqrt(y/g+(1-weight)*B1+weight*B2)
    H=(1-weight)*H1+weight*H2
    return eta*sev(H*z[:,None]*z[None,:],subset_by_index=[m-1,m-1])[0]

def energy_tests():
    for p,q in [(.86,.54),(.84,.52),(.88,.56)]:
        eta=graph_cap(p,q)
        print("graph limit",p,q,eta,14*cap(np.inf,eta)/.08617333262)
        for r in np.geomspace((1+q)/(1+p),(1+p)/(1+q),101):
            W=-four(*inverse(p,q,r))
            d=W.sum(1)
            assert -np.linalg.eigvalsh(W/np.sqrt(d[:,None]*d[None,:]))[0]<=eta+1e-11
    for g in [2.,6.,np.inf]:
        for high in [80,160]:
            def F(w): return two_scales(g,1/2.4,high,w)-1
            print("g,high,lambda(0),lambda(1),one root",g,high,1+F(0),1+F(1),
                  brentq(F,0,1) if F(0)*F(1)<0 else None)

def additional_checks():
    kbT=.08617333262*38.6
    print("single mode energy lower bound",kbT/cap(np.inf,graph_cap(.86,.54)))
    x1,x2=14/(2*kbT),80/(2*kbT)
    f1,f2=x1/np.tanh(x1),x2/np.tanh(x2)
    print("eq13 necessary w (g=6)",(2.4*(1+1/6)-f1)/(f2-f1))
    for g,high,w in [(2,160,.96049),(6,80,.82211),(6,160,.52818)]:
        err=abs(two_scales(g,1/2.4,high,w,512)-1)
        print("512-frequency root check",g,high,w,err)
        assert err<4.e-6
    # 不同散射矩阵、不同能标同时存在的情况。直接检查式 (13)。
    rng=np.random.default_rng(831)
    margins=[]
    for _ in range(120):
        m,n=12,5
        A=np.zeros((n*m,n*m))
        D=np.tile(2*np.arange(m)+1.,(n,1))
        denom=np.ones(n)
        numerator=np.zeros(n)
        for _ in range(3):
            r=rng.random((n,n))
            W=r+r.T
            np.fill_diagonal(W,0.)
            d=W.sum(1)
            eta=-np.linalg.eigvalsh(W/np.sqrt(d[:,None]*d[None,:]))[0]
            temp=10**rng.uniform(-1.,.5)
            h,b,_=lorentz(temp,m)
            A-=np.kron(W,h)
            D+=d[:,None]*b[None,:]
            x=.5/temp
            denom+=d
            numerator+=eta*d*x/np.tanh(x)
        v=D.ravel()**(-.5)
        eig=np.linalg.eigvalsh(A*v[:,None]*v[None,:])[-1]
        margins.append(np.max(numerator/denom)-eig)
    print("120 multi-mode bounds: minimum margin",min(margins))
    assert min(margins)>=-1.e-10

def figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager as fm
    import matplotlib.ticker as mt
    plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Noto Sans CJK SC","Noto Sans CJK JP","SimHei","Microsoft YaHei","DejaVu Sans"],"axes.unicode_minus":False,"font.size":11,"axes.labelsize":11,"mathtext.fontset":"dejavusans"})
    ink,sea,red,grey,light="#102F43","#08756F","#B94628","#4D6676","#DCE6E8"
    fig=plt.figure(figsize=(13.3,9.1),facecolor="white")
    fig.text(.057,.93,"配对的形状与转变温度，能否由同一个模型解释？",fontsize=22,weight="bold",color=ink)
    fig.text(.058,.883,"高温超导研究笔记  01     /     模型计算与条件性检验",color=grey,fontsize=12)
    ax1=fig.add_axes([.083,.555,.38,.227])
    ax2=fig.add_axes([.575,.555,.376,.227])
    ax3=fig.add_axes([.083,.16,.38,.226])
    ax4=fig.add_axes([.575,.16,.376,.226])
    for ax,title in zip([ax1,ax2,ax3,ax4],["A   四格点的双空穴结合能","B   同样选出 d 波，配对强度差多少？","C   相同总耦合下的配对温度","D   单一能标假设的检验"]):
        ax.set_title(title,loc='left',color=ink,fontweight='bold',fontsize=13,pad=15)
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color(light)
        ax.tick_params(length=0,colors=grey,pad=5,labelsize=10)
        ax.grid(axis='y',color=light,lw=.8)
        ax.set_axisbelow(True)
        ax.xaxis.label.set_color(grey)
        ax.yaxis.label.set_color(grey)
    us=np.linspace(.12,8,125)
    b=np.array([binding(u) for u in us])
    ax1.axhline(0,color=ink,lw=1)
    ax1.fill_between(us,b,0,where=b>0,color=sea,alpha=.12)
    ax1.plot(us,b,color=sea,lw=2.8)
    ax1.plot([4.584],[0],marker='o',color=red)
    ax1.text(4.81,.013,"4.584 处变号",color=red,fontsize=10)
    ax1.text(.2,-.102,"结合能转负时，d 波跃迁仍然存在",color=grey,fontsize=10)
    ax1.set(xlim=(0,8.1),ylim=(-.13,.054),xlabel=r"$U/t$",ylabel=r"$B/t$")
    ax1.yaxis.set_major_locator(mt.MultipleLocator(.05))
    ds=dynamic(96,32,.04,1.7)[0][:,0]
    vv=[lattice(96,.04,U=1.7,rpa=True)[2],*ds]
    ax2.bar([0,1,2],vv,color=[ink,sea,sea],width=.5)
    ax2.axhline(1,color=red,lw=1.2,ls='--')
    ax2.text(2.36,1.04,"配对阈值",color=red,ha='right',fontsize=10)
    ax2.set(ylim=(0,1.54),ylabel="最大本征值",xticks=[0,1,2],xticklabels=["静态 RPA","保留频率依赖","再加一次自能"])
    for i,v in enumerate(vv):
        ax2.text(i,v+.045,f"{v:.3f}",color=ink,ha='center',weight='bold')
    ax2.text(.98,.9,r"$U/t=1.7,\quad k_BT/t=0.04$",ha='right',transform=ax2.transAxes,color=grey,fontsize=10)
    eta=np.linspace(.4,1,39)
    ax3.plot(eta,[cap(2,e) for e in eta],ls='--',color=grey,lw=2,label='解析上界')
    ax3.plot(eta,[transition(2,e,96) for e in eta],color=sea,lw=2.8,label='频率矩阵计算')
    ax3.scatter([1/2.4,1],[.022493,.21174],color=sea,zorder=3)
    ax3.legend(frameon=False,loc='upper left',labelcolor=ink,fontsize=10)
    ax3.set(xlim=(.38,1.02),ylim=(0,.41),ylabel=r"$k_B T_{pair}/\Omega$",xlabel="符号匹配程度  η     （每区总耦合 g = 2）")
    ratios=np.linspace(.37,.56,110)
    ax4.plot(ratios,[14*cap(np.inf,e)/.08617333262 for e in ratios],color=sea,lw=2.8)
    ax4.axhline(38.6,color=red,lw=1.4,ls='--')
    ax4.text(.374,39.35,"样品转变温度 38.6 K",color=red,fontsize=10)
    ge=graph_cap(.86,.54)
    ax4.scatter(ge,14*cap(np.inf,ge)/.08617333262,s=44,color=ink,zorder=5)
    ax4.annotate("条件性上界 34.9 K", (ge,34.8677),(.448,32.1),color=ink,fontsize=10,arrowprops=dict(arrowstyle='-',lw=.9,color=ink))
    ax4.set(xlim=(.37,.56),ylim=(29,50),xlabel="符号匹配程度  η     （单一能标 14 meV）",ylabel="温度上界（K）")
    ax4.xaxis.set_major_locator(mt.MultipleLocator(.04))
    fig.text(.056,.041,"A、B 为不同近似层次的模型检验。C、D 使用同一个频率核。D 的黑点取自拉曼耦合比的条件性反演，14 meV 是待检验的假设。",color=grey,fontsize=10)
    fig.savefig('pairing_results.png',dpi=170,bbox_inches='tight',pad_inches=.24)
    plt.close(fig)

if __name__=="__main__":
    if "--plot" in sys.argv:
        figure()
    else:
        check_plaquette()
        lattice_test()
        rpa_test()
        test_dynamics()
        test_model()
        tests_data()
        bilayer()
        test_bounds()
        energy_tests()
    additional_checks()
```

</details>
