# 高温超导研究笔记 03　当电子谱比自能谱更宽，涨落交换还够用吗？

**2026 年 12 月 27 日　第三轮研究记录**  
承接第 02 册的频谱分配假说。除四区算例外，能量以跃迁振幅 $t$ 为单位，温度用 $k_BT/t$ 表示，公式取 $k_B=1$。本册包含勘误、推导、计算协议和完整程序。

> **本轮改变了研究方向。** 上一轮让高低能涨落自由选择散射路径。这一轮让电子自己产生频谱，发现即使给出精确的正常电子传播子和自旋响应，一个既想解释全部正常自能、又想预测配对的简单交换模型也会失败。失败可以从正常态单独判定。强关联时，作为散射中间态的电子处在什么局域占据状态，可能和传递了多少动量与能量同样重要。

## 00　先记下更正

| 前两轮的判断 | 本轮检验 | 修订 |
|---|---|---|
| 按第一个非零虚频的响应比分组，能很好地近似配对本征值 | 旧主算例在反铁磁波矢处只保留了正确高频矩的 15.47% | 保留数值误差报告，撤回把小误差视为保留关键动力学的依据 |
| 固定零频矩阵和总谱后，不同分配能选择不同配对态 | 原两模构造改变了每条路径的能量加权矩。固定这个矩后，两模分配已唯一 | 用四模重新构造。再固定等时权重，仍有同温度的 $s_\pm$ 和 $d$ 两个解 |
| 高频谱集中到连接异号能隙的路径，对配对有利 | 当路径强度可自由设计时可以做到。二维模型的磁峰越强，归一化谱反而越软 | 将它保留为条件优化规则，不再据此推断它会自然发生 |
| 可以先假设同一批正谱涨落承担全部自能和配对，再反演谱 | 精确有限系统及强耦合不等式都能排除这类闭合方式的全频版本 | 正常态须先通过两条必要条件。允许低能有效理论、高能关联和顶角分别接受检验 |

第 02 册的 30.665 K 和 17.003% 等数值仍是其假设内的约束。它们没有成为材料常数。本册第 02–04 节排除的是一类**使用完整电子传播子、覆盖全部频率的正常自能模型**。第 02 册的宽带模型、一次裸传播子自能、低能有效模型及带顶角的理论，不能不加区分地一并排除。

### 阅读路线

- 想看这次最重要的物理结果，读第 01–04 节。关键是式 (5) 和式 (10)。
- 想复查第一、二轮中哪个假设失败了，读第 05–07 节。
- 想复算或继续发展模型，读第 08 节与附录。图表为 `round3_results.png`，数据按三类计算分别保存。

## 01　先拿一个可以彻底算清的小系统检验

### 01.1　物理问题与假说

考虑平移不变、顺磁、粒子数守恒的单带 Hubbard 模型。令 $K=H-\mu N$，

$$
K=\sum_{ij\sigma}t_{ij}c^\dagger_{i\sigma}c_{j\sigma}
 +U\sum_i n_{i\uparrow}n_{i\downarrow}-\mu N,\qquad
p=\langle n_{i\bar\sigma}\rangle=n_e/2,\quad v=p(1-p).
$$

设 $0<p<1$、$U>0$。$G$ 是完整的单粒子格林函数。正常自能反映电子传播过程中其余电子带来的能量变化和散射。把常量 Hartree 项 $Up$ 单独取出。由运动方程或高频矩展开 [1]，

$$
G_k(z)=\int \frac{dA_k(\epsilon)}{z-\epsilon},\qquad
\Sigma_k(z)=Up+\mathcal M\int\frac{dP_k(E)}{z-E},
\quad \mathcal M=U^2v,\qquad
\int dA_k=\int dP_k=1.
\tag{1}
$$

实频的两种谱都取正测度。$A_k$ 是增加和移走一个电子的谱，$P_k$ 是动态自能的谱除以总权重后的概率分布。以下的谱宽用中心方差定义，不能拿谱峰的半高宽直接代替。

**受检验的假说 H。** 全部动态自能都能写成完整电子传播子与某种正谱涨落的交换，

$$
\Sigma_k(i\omega_n)-Up
=\frac{T}{N_s}\sum_{k',m} W_{kk'}(i\omega_n-i\omega_m)\,G_{k'}(i\omega_m).
\tag{2}
$$

$N_s$ 是格点数。允许 $W_{kk'}$ 随两个动量任意变化，允许无限多个正谱模，也允许冻结模。要求每对动量的核在虚频上是 $\Omega^2/(\Omega^2+\nu^2)$ 的非负叠加，且等时权重有限。零能模取 $\delta_{\nu,0}$。顶角不能另行依赖入射电子的频率。对内线使用实际完整的 $G$，要求式 (2) 在全频率上成立。

这组假设比指定一个 $g^2\chi_s$ 宽得多。任何满足它的配对理论，都得先通过正常态检验。反过来，推翻式 (2) 也不等于推翻自旋涨落对配对的重要性。文献 [2, 3] 的自旋响应表示与这里的严格全频等式有不同目标。

### 01.2　出乎意料的第一个数

四个站点组成一个正方形，每条边只计一次，跃迁为 $-t$。动量为 $\Gamma,X,Y,Q$，单粒子能量依次为 $-2t,0,0,2t$。用巨正则全空间的 256 个状态求热平均。取 $n_e=1$、$U/t=4$ 和 $T/t=0.125$。由 Lehmann 表示直接算得

$$
\max_k[-\operatorname{Im}G_k(i\pi T)]\simeq0.19873/t,\qquad
\frac{-\operatorname{Im}\Sigma_X(i\pi T)}{\mathcal M}\simeq1.1598/t.
$$

第二个量是第一个量的 **5.836 倍**。下一节证明式 (2) 要求这个比值至多为 1。调大耦合也无效，因为式 (1) 已固定自能总谱重。

## 02　两条可以直接否定假说 H 的必要条件

### 02.1　最低虚频检验

记 $\omega_m=(2m+1)\pi T$，$h_l=W_{kk'}(i2\pi Tl)$，暂时固定 $k,k'$。$h_l$ 在非负下标上不增。折叠正负费米频率，外频取 $i\pi T$，式 (2) 对于这条路径贡献的负虚部正比于

$$
T\sum_{m\ge0}(h_m-h_{m+1})\,u_{k'm},\qquad
u_{km}=-\operatorname{Im}G_k(i\omega_m).
$$

由 $u_{km}=\int \omega_m\,dA_k(\epsilon)/(\omega_m^2+\epsilon^2)$，可得 $0\le u_{km}\le(2m+1)u_{k0}$。另一方面，

$$
\sum_{m\ge0}(2m+1)(h_m-h_{m+1})=h_0+2\sum_{m\ge1}h_m.
$$

右侧乘 $T$ 就是这条路径的等时权重。所有路径求平均后得到 $\mathcal M$，也可由下一节的实频表示验证。因此

$$
\boxed{
R_k=\frac{-\operatorname{Im}\Sigma_k(i\pi T)}
{\mathcal M\,\max_{k'}[-\operatorname{Im}G_{k'}(i\pi T)]}\le1 .
}
\tag{3}
$$

这一检验只需最低虚频及已知的 $U,p$。它避免了从虚频数据重建实频谱。在四格点的 $n_e=0.85,U/t=6$ 算例，$\max R_k$ 降至 0.079，已经无法用式 (3) 排除 H。通过必要条件不能确认 H，于是转向独立的高频检验。

### 02.2　谱宽检验

设 $m_j(k)=\int\epsilon^j dA_k(\epsilon)$。把 Dyson 方程在大 $z$ 展开，得 $m_1=\epsilon_k-\mu+Up$，且

$$
\operatorname{Var}(A_k)=m_2-m_1^2=\mathcal M.
\tag{4}
$$

对假说 H 取一条固定的 $k'$ 路径和一个玻色能量 $\Omega$。归一化后，可以用如下随机变量表示这一项对自能谱的贡献。先按 $A_{k'}$ 抽取电子能量 $\epsilon$，再取 $E=\epsilon+s\Omega$，其中 $s=\pm1$ 的条件概率为

$$
\Pr(s=\pm1\mid\epsilon,\Omega)=
\frac{1\pm\tanh(\epsilon/2T)\tanh(\Omega/2T)}2 .
$$

**热因子核对。** 在 $0<\tau<1/T$，将玻色关联中的 $[1+n_B(\Omega)]e^{-\Omega\tau}$ 和 $n_B(\Omega)e^{+\Omega\tau}$ 分别乘上电子的 $[1-n_F(\epsilon)]e^{-\epsilon\tau}$。重新写成费米谱后，两项系数分别正比于 $1+n_B-n_F$ 与 $n_B+n_F$，总和为 $1+2n_B$，与 $\epsilon$ 无关。对单位静态耦合，总谱重为 $(\Omega/2)\coth(\Omega/2T)$，零能极限为 $T$。所以混合中每个模抽到电子能量的边缘分布确实是原来的 $A_{k'}$。

令 $B=s\Omega$。条件均值 $\mathbb E[B\mid\epsilon]=\Omega\tanh(\Omega/2T)\tanh(\epsilon/2T)$ 随 $\epsilon$ 不减。因此 $\operatorname{Cov}(\epsilon,B)\ge0$。取两个独立同分布的能量，展开它们的差乘以条件均值之差，即可直接证明这个符号。于是

$$
\operatorname{Var}(\epsilon+B)
=\mathcal M+\operatorname{Var}(B)+2\operatorname{Cov}(\epsilon,B)\ge\mathcal M.
$$

对不同的路径和能量做正权混合，只会再加上各分量均值之间的方差。最终得到

$$
\boxed{\operatorname{Var}(P_k)\ge U^2p(1-p)\quad\text{对每个 }k.}
\tag{5}
$$

直观地说，若每次散射都从完整电子谱开始，再独立选一个涨落模，热占据使正能电子更偏向获得正的能量位移，负能电子反之。这样的组合无法生成比原电子谱更窄的归一化自能谱。尤其在一个电子谱分裂成上下 Hubbard 带、自能却集中在中间的系统中，困难很明显。

**原子极限查错。** 当跃迁全为零，$G=(1-p)/(z+\mu)+p/(z+\mu-U)$，而 $\Sigma-Up=\mathcal M/[z+\mu-U(1-p)]$。此时自能归一化谱只有一个点，方差为零，直接违反式 (5)。本轮需要进一步证明，开启跃迁后这种矛盾还会存在。

### 02.3　给“最多能解释多少”一个有条件的定义

若将动态自能分解成两个分别具有正谱的部分，第一部分严格服从式 (2)，占总自能谱重的比例为 $\alpha_k$。第二部分的谱形任意。由混合方差公式，

$$
\alpha_k\le\min\left(1,\frac{\operatorname{Var}(P_k)}{\mathcal M}\right).
\tag{6}
$$

这仅仅是**指定动量处正常自能总谱重**的条件界。存在相消、带符号的图形分解或交叉顶角时，未必能作这种正谱拆分。它不表示自旋涨落贡献了多少凝聚能，也不能据此估算它贡献了多少 $T_c$。

## 03　把小系统的矛盾推到任意大小的晶格

### 03.1　允许中间电子记住另一种自旋的占据

引入复合费米算符

$$
\psi_i=(n_{i\bar\sigma}-p)c_{i\sigma},\qquad
(A|B)=\langle\{A^\dagger,B\}\rangle,\qquad
\mathcal L A=[A,K].
$$

平衡态下 $\mathcal L$ 对这个内积自伴。$\psi_i$ 与所有 $c_{j\sigma}$ 正交，且 $(\psi_i|\psi_j)=v\delta_{ij}$。记 $\mathcal P$ 为到所有 $c_{j\sigma}$ 的正交投影，$\mathcal Q=1-\mathcal P$。采用算符投影方法 [4]，将 $z-\mathcal L$ 按这两部分作 Schur 补，得到精确表示

$$
\Sigma_k(z)-Up
=U^2(\psi_k|(z-\mathcal Q\mathcal L\mathcal Q)^{-1}|\psi_k).
\tag{7}
$$

这里的 $\psi_k$ 用 $1/\sqrt{N_s}$ 归一化。它不是一个额外的基本粒子。它记录移走或加入电子时，同一位点上另一种自旋的占据偏离平均值多少。式 (7) 说明自能谱对应的是这类复合激发在投影空间中的演化。

把 $\mathcal L$ 分成跃迁部分 $\mathcal L_t$ 和局域部分。利用 $n^2=n$ 直接计算，

$$
[\psi_i,H_U-\mu N]=[U(1-p)-\mu]\psi_i+Uv\,c_{i\sigma}.
\tag{8}
$$

第二项被投影消去，第一项只平移谱的中心。令 $\Pi_k$ 为投影到 $\psi_k$ 的算符。由归一化谱方差等于去掉平行分量后的演化向量模平方，得到

$$
\operatorname{Var}(P_k)
=\frac{\|(1-\Pi_k)\mathcal Q\mathcal L_t\psi_k\|^2}{v}.
\tag{9}
$$

这个等式的物理含义很强。$U$ 仍能通过平衡态改变相关函数，但自能谱方差中显式的局域 $U^2$ 项消失了。电子谱方差则恰有这样的项。

### 03.2　一个只依赖跃迁与占据的充分排除条件

把常数在位能移入 $\mu$，取 $\tau_t^2=\sum_{j\ne i}|t_{ij}|^2$。若 $\tau_t>0$，定义归一化邻居轨道 $d_{i\sigma}=\sum_{j\ne i}t_{ij}c_{j\sigma}/\tau_t$。则

$$
\mathcal L_t\psi_i=\tau_t
\left[(n_{i\bar\sigma}-p)d_{i\sigma}
 +(c^\dagger_{i\bar\sigma}d_{i\bar\sigma}
   -d^\dagger_{i\bar\sigma}c_{i\bar\sigma})c_{i\sigma}\right].
$$

第一项在方括号中的模平方为 $v$。第二项中令 $J=c^\dagger d-d^\dagger c$，有 $J^\dagger=-J$，$-J^2=n_c(1-n_d)+(1-n_c)n_d\preceq1$。因它由另一自旋的偶数个算符组成，第二项的模至多为 1。用三角不等式、投影不增范数和 Parseval 等式，

$$
\boxed{
\frac1{N_s}\sum_k\operatorname{Var}(P_k)
\le\tau_t^2(1+1/\sqrt v)^2 .
}
\tag{10}
$$

若式 (2) 对全部动量成立，式 (5) 也必须对动量平均成立。两边合并可知

$$
\boxed{
U>\tau_t\,\frac{1+\sqrt v}{v}
\quad\Longrightarrow\quad
\text{假说 H 不能精确覆盖全部正常自能。}}
\tag{11}
$$

这是一个充分排除条件。对半填充的最近邻正方晶格，$v=1/4$，$\tau_t=2|t|$，所以 $U>12|t|$ 一定触发矛盾。该数值来自保守的三角不等式，既不是相变点，也不是超导消失的边界。晶格大小没有出现在推导中。对无限系统，取平移不变的热力学极限且相关谱矩存在时，同一界继续成立。

式 (5) 和式 (10) 的组合是本轮最值得独立复核的理论结果。算符投影与高频矩有长期文献背景。本笔记给出这组具体不等式的推导，没有作首创性判定。

## 04　三种有限晶格的精确对角化

### 04.1　不重建实频谱，直接用矩

从完整 Lehmann 表示计算 $G_k$ 的前四阶能量矩。由 Dyson 级数相除，

$$
\begin{aligned}
b_k&=\mathbb E_{P_k}E=(m_3-2m_1m_2+m_1^3)/\mathcal M,\\
\operatorname{Var}(P_k)&=
\frac{m_4-2m_1m_3-m_2^2+3m_1^2m_2-m_1^4}{\mathcal M}-b_k^2 .
\end{aligned}
\tag{12}
$$

同时用两种方法独立检查。第一种在 $T/t=0.125,n_e=0.85$ 的复核点上，于 Lehmann 跃迁向量空间直接去掉 $c_k$ 和 $\psi_k$ 方向，用剩余向量的模平方验证式 (9)。另算热平均的 $\|\mathcal L_t\psi_i\|^2$。第二种把基底改为上、下自旋各自的粒子数扇区，重建哈密顿量和全部湮灭矩阵元。两套程序在四格点上交叉检验，再将第二套推广至六格点环和六格点三棱柱。三棱柱含三角回路，提供了非二分晶格的检查。

计算中曾出现两个问题。动能求和最初漏掉四格点的每自旋归一化因子，双对易子检查立即失败，现已改为 $(2/4)\sum_k n_{k\sigma}(\epsilon_{k+q}-\epsilon_k)$。另外，半填充强耦合时密度对化学势极不敏感，在二分晶格上按粒子–空穴对称性取 $\mu=U/2$ 后，两套实现的低频比通过了同一精度检验。三棱柱仍用数值求根。

### 04.2　低频与高频可以给出不同结论

下表取 $T/t=0.125$。表格中的 $V_{\min}$ 表示 $\min_k\operatorname{Var}(P_k)/\mathcal M$。它必须至少为 1，另一列 $R_{\max}$ 必须不超过 1。

| 晶格 | $n_e$ | $U/t$ | $V_{\min}$ | $R_{\max}$ | 排除依据 |
|---|---:|---:|---:|---:|---|
| 四格点方形 | 1.00 | 2 | 7.663 | 0.935 | 两项均未排除 |
| 四格点方形 | 1.00 | 4 | 0.989 | 5.836 | 两项 |
| 四格点方形 | 0.85 | 4 | 1.515 | 0.070 | 两项均未排除 |
| 四格点方形 | 0.85 | 6 | 0.630 | 0.079 | 方差 |
| 四格点方形 | 0.85 | 8 | 0.365 | 0.071 | 方差 |
| 六格点环 | 0.85 | 8 | 0.367 | 0.155 | 方差 |
| 六格点三棱柱 | 0.85 | 8 | 0.534 | 0.161 | 方差 |

具体看四格点、$U/t=8$、$n_e=0.85$。电子谱方差为 $15.64t^2$，$\Gamma$ 点的自能归一化谱方差仅 $5.705t^2$。在式 (6) 允许的正谱分解下，这个动量处至多约 36.5% 的动态自能总谱重可以来自式 (2)。与之相对，$X$ 点的方差为 $10.942t^2$，上限是约 70.0%。用最小值替整个费米面下结论会犯错。

四格点扫描覆盖 11 个 $U$、3 个温度、5 个密度，共 165 行。去掉 15 个 $U=0$ 对照，在 150 个相互作用算例中，方差排除 49 个，低频排除 16 个，合并排除 52 个。这是人为网格上的计数。另有 45 行跨几何检查，其中四格点的 15 行是交叉复查。两个六格点系统各有 $4^6=4096$ 个多体基矢，均包含全部粒子数扇区。这里的“精确”指给定有限系统内的完整对角化，数值使用双精度。

## 05　正常态的失败会怎样传到配对问题？

### 05.1　把配对响应留作独立检验

回到四格点。定义 $X=(\pi,0)$、$Y=(0,\pi)$、$Q=(\pi,\pi)$，采用归一化的配对湮灭算符

$$
D_d=\frac{c_{X\downarrow}c_{X\uparrow}-c_{Y\downarrow}c_{Y\uparrow}}{\sqrt2},
\qquad
\chi_d=\int_0^\beta d\tau\,\langle D_d(\tau)D_d^\dagger(0)\rangle .
$$

直接用全部本征态计算

$$
\chi_d=\sum_{ab}\frac{p_a-p_b}{E_b-E_a}|\langle a|D_d|b\rangle|^2,
$$

其中 $E$ 为含化学势的能量，$p_a$ 为热概率，简并极限取 $\beta p_a$。再给 $K$ 加 $-h(D_d+D_d^\dagger)$，用巨势的 $-\frac12\partial_h^2$ 独立核对。$U/t=4$、$n_e=0.85$、$T/t=0.125$ 时，两个结果分别是 $1.17795024/t$ 和 $1.17795036/t$。

将完整单粒子传播子组成的配对泡记为 $\chi_d^{GG}=T\sum_n |G_X(i\omega_n)|^2$。这保留了所有单粒子重整化，却没有加入配对顶角。$\chi_d/\chi_d^{GG}$ 衡量这一对称性下相对于传播子泡的增强。它既不等于配对本征值，也没有给出有限温度相变。

自旋算符取 $S_q=\sum_j e^{iqr_j}(n_{j\uparrow}-n_{j\downarrow})/\sqrt{2N_s}$，响应 $\chi_s$ 从同一批本征态直接计算。检验它的最低虚频、动能矩和局域等时和规则，

$$
\frac{T}{N_s}\sum_{q,l}\chi_s(q,i\nu_l)=p-d,\qquad
d=\langle n_{i\uparrow}n_{i\downarrow}\rangle .
$$

有限系统的简并对静态项有贡献，代码直接取等时矩阵元平方求和。总自旋守恒要求 $\chi_s(0,i\nu_{l\ne0})=0$。从 $X$ 到 $Y$ 的变号散射转移动量 $Q$，同一区域内为 0。这提供了一个由微观哈密顿量自己产生的频率差别。$U/t=4,n_e=0.85,T/t=0.125$ 时，$\chi_s(Q,0)=3.1232/t$，$\chi_s(0,0)=0.7670/t$，$Q$ 处第一个虚频比为 0.13182，0 处为零。异号路径的非零频率响应确实比同号路径更强。此处 $q=0$ 的特殊性来自守恒律，真实费米面上同号路径通常还包括许多非零动量。

### 05.2　一个标量耦合能否同时解释正常与配对？

先试一个可被淘汰的简单模型。正常动态交换核与配对排斥核都取 $g^2\chi_s$，动量无关的瞬时 $U$ 在此 $d$ 通道中抵消。让 $\chi_s$ 和内线 $G$ 都来自精确解，只近似顶角。用正常态两种独立的标定法，

$$
g_\infty^2=\frac{\mathcal M}{p-d},\qquad
g_{\rm low}^2=\frac{\operatorname{Im}\Sigma_X(i\pi T)}
{\operatorname{Im}[(\chi_s*G)_X(i\pi T)]}.
\tag{13}
$$

卷积含 $T/N_s$。第一种准确匹配自能总谱重，第二种只匹配最低虚频的虚部。两者都没有使用 $\chi_d$。

令 $S_l=\chi_s(Q,i\nu_l)-\chi_s(0,i\nu_l)$，$u_n=|G_X(i\omega_n)|$，$n\ge0$。折叠到正频率，得到一个无自旋因子歧义的约定，

$$
K^{(d)}_{nm}=\frac{Tg^2}{4}u_n(S_{|n-m|}+S_{n+m+1})u_m,\qquad
\chi_d^{\rm ladder}=2T\,u^T(I-K^{(d)})^{-1}u .
\tag{14}
$$

下表在 $n_e=0.85$、$T/t=0.125$ 下比较。耦合平方单位为 $t^2$，响应单位为 $1/t$。最后一列 $g_{\rm fit}^2$ 用精确配对响应反演，仅诊断模型误差。

| $U/t$ | 精确 $\chi_d$ | $\chi_d^{GG}$ | $g_\infty^2$ | $g_{\rm low}^2$ | 低频定参后的 $\chi_d$ | $g_{\rm fit}^2$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.48770 | 1.36472 | 0.81371 | 0.48916 | 1.43080 | 0.87128 |
| 2 | 1.34638 | 1.00046 | 2.96908 | 1.09037 | 1.15619 | 2.02551 |
| 4 | 1.17795 | 0.65638 | 10.58855 | 2.32916 | 0.93278 | 3.34524 |
| 6 | 0.90553 | 0.48807 | 22.51389 | 3.50875 | 0.76209 | 4.36519 |
| 8 | 0.68162 | 0.38928 | 38.81226 | 4.42653 | 0.59575 | 5.33460 |

**最有判别力的算例是 $U/t=4$。** 两个一般性必要条件在这个掺杂点都没有排除 H。但高频定参使式 (14) 的最大本征值达到 1.62160，近似已经越过失稳点，有限晶格的精确响应仍为有限正数。低频定参得到 $\Lambda=0.35670$，响应偏低约 20.8%。把 $g^2$ 调到 3.34524 可以命中配对响应，却同时失去原来的两种正常态标定。只靠一个常数顶角解释三项观测，在这里失败了。

**还要分开看两个趋势。** 从 $U/t=2$ 到 6，$\chi_d/\chi_d^{GG}$ 从 1.346 升至 1.855，绝对响应却从 1.346 降至 0.906。强关联增加了配对顶角带来的相对增强，也削弱了可参与配对的单粒子传播。在这个固定温度上，后一个效应占了上风。凭增强倍数上升就判断超导更强，会得到错误的趋势。

**数值检查。** $U=0$ 时精确响应与泡一致。式 (14) 的求逆只在本征值小于 1 时报告。对频率截断外的传播子泡补上 $1/\omega^2$ 和 $1/\omega^4$ 两项。由单边 128 增加到 512 个频率，上述 $U/t=4$ 算例的低频定参响应从 0.93277791 变为 0.93277795。提高截断无法补回 0.245 的差额。

## 06　修补第二轮的四区反例

第 02 册把三个路径族 $a,a',b$ 的静态权重固定为 $e=(93,77,70)/240$。在两个频率间搬动权重，确实保住了正常自能，但若一条路径还要固定静态总量和 $\Omega^2$ 矩，两个未知数就已由两个方程决定。原反例不能直接外推到这组更强的约束。

为检查结论是否幸存，仍用四区矩阵

$$
G_{\rm edge}(a,a',b)=\begin{pmatrix}
0&b&a&a'\\ b&0&a'&a\\ a&a'&0&b\\ a'&a&b&0
\end{pmatrix}.
$$

用 $T_0=38.6$ K，$k_B=0.08617333262$ meV/K，总耦合 $g=6$。选了四个试探能量 $\Omega=(2,60,145,300)$ meV，保留 300 meV 是为了构造可行例子。能标经过探索选择，不能据此推断铁基材料存在这些模式。

取矩阵的三行分别为 $1,\Omega^2,\Omega\coth(\Omega/2k_BT_0)$，求非零零空间向量。把正负部分分别归一，得到两个非负谱模板，

$$
P=(0.45886177,0,0.54113823,0),\quad
R=(0,0.90996219,0,0.09003781).
$$

两者的零频强度、能量加权矩、$T_0$ 时的等时权重一致。第一个非零虚频比分别为 0.53429 与 0.90110。给第 $j$ 族第 $r$ 个模式分配归一化权重

$$
w_{rj}=P_r y_j+R_r(e_j-y_j),\qquad 0\le y_j\le e_j,\quad
\sum_j y_j=\ell=70/240.
$$

实际散射矩阵为 $gG_{\rm edge}(w_{ra},w_{ra'},w_{rb})$。每一族的上述三项均固定。每个模式的行和也固定，因此完整正常自能相同。

为便于独立复算，令 $h_{rl}=\Omega_r^2/[\Omega_r^2+(2\pi k_BT l)^2]$，$H_{r,nm}=h_{r,|n-m|}+h_{r,n+m+1}$，$B_{rn}=1+2\sum_{l=1}^nh_{rl}$。令 $w_r=\sum_j w_{rj}$，$D_n=(2n+1)/g+\sum_r w_rB_{rn}$。通道 $j$ 的对称核为 $D^{-1/2}\sum_r(w_r-2w_{rj})H_rD^{-1/2}$。$s_\pm,d_1,d_2$ 的同号路径依次为 $b,a',a$。

| $y=(y_a,y_{a'},y_b)$ | $\Lambda_s$ | $\Lambda_{d_1}$ | $\Lambda_{d_2}$ | 领先态 |
|---|---:|---:|---:|---|
| $(0.10597500,0.10597500,0.07971667)$ | 1.00000 | 0.87458 | 0.53647 | $s_\pm$ |
| $(0.02327898,0.24510872,0.02327898)$ | 0.95284 | 1.00000 | 0.47033 | $d_1$ |

表中用 512 个正频率，实际使用未舍入的根。64、128 个正频率又用未分块的全矩阵验证。128 个正频率下，7–350 K 对数扫描各见一次穿越，且在 $T_0\pm0.2$ K 处跨过阈值。等时权重相等只要求在 $T_0$ 成立。这里匹配的是有效边矩，真实多轨道顶角未必满足与单带自旋响应完全相同的求和规则。

**保留的结论。** 即使静态信息、等时信息、一个高频矩和配对温度都匹配，仍可能有不同对称性的解。能区分本例两解的额外观测，是分路径的非零频率响应。这个构造同样没有预测 38.6 K，该温度是预先给定的约束。

## 07　回到二维能带，修正频谱压缩方法

### 07.1　原方法漏掉了哪条约束？

取 $\epsilon_k=-2t(\cos k_x+\cos k_y)-4t'\cos k_x\cos k_y$。按每自旋响应的约定，Hubbard 在位项与局域纵向自旋密度对易。由双对易子得到能量加权求和规则 [1]，

$$
A_q=\lim_{|\nu|\to\infty}\nu^2\chi_s(q,i\nu)
=\frac1{N_s}\sum_k n_{k\sigma}
 [\epsilon_{k+q}+\epsilon_{k-q}-2\epsilon_k].
\tag{15}
$$

这里 $A_q$ 是磁响应的一个标量系数，与第 02 节的单电子谱 $dA_k$ 分开使用。精确模型用相互作用后的 $n_{k\sigma}$。对第 02 册的裸 Lindhard 加随机相位近似（RPA）计算，右侧必须用同一裸费米分布。因为 $\chi_s=\chi_0/(1-U\chi_0)$，在高频的第一项与 $\chi_0$ 相同。修正后的近似保留这一基准的矩，尚未把裸占据数升级成精确占据数。

第二轮把同组动量的动态响应换成公共曲线，同时保留每个动量的静态值、每个虚频的组内总和。经过这个变换，

$$
\widetilde A_q=\chi_s(q,0)
\frac{\sum_{p\in\mathcal B}A_p}{\sum_{p\in\mathcal B}\chi_s(p,0)} .
$$

除非组内 $A_q/\chi_s(q,0)$ 恰好为常数，否则会改变逐动量约束。在 $96^2$、$n_e=0.85$、$T/t=0.04$、$U/t=1.7$、$t'/t=-0.25$，反铁磁波矢 $Q=(\pi,\pi)$ 的参考值为 $A_Q=3.12681t$。下表比较原先的三个替换。

| 方法 | $\sum_q\lvert\widetilde A_q-A_q\rvert/\sum_q A_q$ | $\widetilde A_Q/A_Q$ | 违反下文式 (16) 上界的动量点数 |
|---|---:|---:|---:|
| 共同频谱 | 48.04% | 2.61863 | 120 |
| 按静态值分 8 组 | 32.20% | 1.06715 | 136 |
| 按低频比分 8 组 | 26.03% | 0.15474 | 16 |
| 原动态响应 | 0 | 1 | 0 |

计数时用原始动能矩检验，$\mathbf q=0$ 独立保留。原低频比分组的配对本征值为 0.285594，参考值 0.286143，误差只有约 0.19%。**一个接近的本征值可以掩盖一张明显错误的谱。** 这正是需要更正的物理解读。

### 07.2　让涨落自己产生时，强路径会不会自动变硬？

以静态耦合归一化，令 $X=(\Omega/2\pi T)^2$，$r_l=\chi_s(q,i\nu_l)/\chi_s(q,0)$，$\bar x=A_q/[(2\pi T)^2\chi_s(q,0)]$。正谱意味着存在一个概率测度 $dP$，使

$$
\mathbb E X=\bar x,\qquad
r_l=\mathbb E\frac{X}{X+l^2}
\le\frac{\bar x}{\bar x+l^2},\qquad l\ge1 .
\tag{16}
$$

不等号来自凹函数的 Jensen 不等式。冻结成分可放在 $X=0$。当 $A_q$ 固定而静态峰升高，归一化谱的二阶能量矩必然下降。以裸响应 $c_l=\chi_0(q,i\nu_l)$ 为例，RPA 还给出

$$
r_1^{(s)}=\frac{c_1}{c_0}\frac{1-Uc_0}{1-Uc_1},\qquad
\partial_U r_1^{(s)}
=\frac{c_1}{c_0}\frac{c_1-c_0}{(1-Uc_1)^2}\le0 .
\tag{17}
$$

这一步固定了裸能带、温度和密度。在主算例的 $Q$ 处，$r_1^{(s)}=0.24997$，上界为 0.93339。式 (16) 并不总紧。式 (17) 说明接近磁极点时，同一波矢的静态值可以比非零频率值增长快得多。第二轮推崇的高能分配在自由设计中有利，微观动力学却可能沿相反的方向演化。绝对非零频率响应仍可能增加，不能把归一化软化等同于配对一定减弱。

### 07.3　少量虚频能恢复多少信息？

**修订方法。** 只给每个动量的静态响应、式 (15) 的矩和四个虚频下标 $1,2,4,8$ 的响应值。要求所有谱重非负。在 RPA 比较中，先重建裸 $\chi_0$，然后统一计算自旋、荷响应和正常自能。其余频率上的原始 $\chi_0$ 全部留作参照。这样避免只近似自旋响应却把原动态核从别的项带回。

这可化为正测度的有理插值和高斯求积问题 [5]。选 $2s-2$ 个不同的正虚频下标 $l_j$，置 $a_j=l_j^2$，$D(x)=\prod_j(x+a_j)$。对 $d\rho=dP/D$ 做 $s$ 点高斯求积。

1. 部分分式把 $\int x^h d\rho$ 化成 $r_{l_j}$ 的组合。通过 $\int dP=1$ 和 $\int x\,dP=\bar x$ 得到最后两项，总共知道 $h=0,\ldots,2s-1$ 的矩。
2. 记高斯节点为 $x_i$，权重为 $b_i$。原测度的离散表示取 $p_i=b_iD(x_i)$。所有 $p_i$ 非负。恢复的响应为 $\widehat r_l=\sum_i p_ix_i/(x_i+l^2)$。
3. 因为 $D,xD$ 及 $xD/(x+a_j)$ 的次数均不超过 $2s-1$，原始输入被准确复现。这里 $s=3$ 对应四个非零虚频，$s=2$ 的对照只使用下标 1、2。极点数描述虚频函数的求积节点，不能把每个节点认作实测玻色峰。

还可以得到一对逐频率界。对 $x\,dP/D$ 作 $s-1$ 点求积，用它积分 $D(x)/(x+y)$。前一种求积积分的是 $xD(x)/(x+y)$，其中 $y=l^2>0$。长除后两个余项分别为 $D(-y)/(x+y)$ 和 $-yD(-y)/(x+y)$。高斯公式对正半轴上的 $1/(x+y)$ 低估积分。取正交多项式 $p_m$，其误差恰好为 $\int p_m(x)^2/(x+y)\,d\rho(x)/p_m(-y)^2\ge0$，对另一测度同理。两个余项符号相反，故两次结果的较小和较大值夹住真实虚频响应。支撑退化时应先降低求积秩，程序对 $q=0$ 单独处理。

### 07.4　逐频率界怎么传递到配对方程？

用 $s=\chi_0/(1-U\chi_0)$、$c=\chi_0/(1+U\chi_0)$，保留上一轮的

$$
V_p=U+U^2(3s/2-c/2),\quad
V_n=U^2(3s/2+c/2-\chi_0),\quad
Z=1-\operatorname{Im}(V_n*G_0)/\omega_n.
$$

卷积含 $T/N_s$，$G_0=(i\omega-\xi)^{-1}$，$\xi=\epsilon-\mu$。在 $0\le U\chi_0<1$，两种 $V$ 均随裸响应单调增加。先用区间端点给出 $V_p,V_n$ 的中点及半宽。以 $\delta V_n*|\operatorname{Im}G_0|/|\omega_n|$ 界住 $\delta Z$。

注意配对波函数会变号，不能把上下两个响应分别代入求本征值就当作本征值界。令 $P_c=[(Z_c\omega)^2+\xi^2]^{-1/2}$，将中点配对算符对称化成 $K_c=-P_c V_{p,c}*P_c$，这里星号表示对乘过 $P_c$ 的向量做卷积。令 $E$ 是用正的 $\delta V_p$ 做相同卷积产生的非负误差矩阵。真实的广义本征值分母是对角阵 $H=P_c^2[(Z\omega)^2+\xi^2]$，用 $h_- I\preceq H\preceq H_+$ 逐点包住。

若 $v_c$ 为中点归一化主向量，$\lambda_c>0$，且下界分子为正，则

$$
\frac{\lambda_c-|v_c|^TE|v_c|}{v_c^T H_+ v_c}
\le\Lambda_{\max}\le\frac{\lambda_c+\max_i(Ex)_i/x_i}{h_-},
\qquad x_i>0 .
\tag{18}
$$

下界用同一试探向量，上界用非负矩阵的行比值。程序也处理下界分子为负的情形。有限网格内的中点本征值用双精度迭代求出，所以数值区间是条件性的浮点核验，不是第 02 册那样的有理数证明。它没有涵盖 RPA 的物理系统误差、频率截断误差及实验噪声。

主算例 $96^2$、每侧 32 个费米频率，参考本征值 0.286143。两极点得到 0.295352，对应保守区间约 $[0.20192,0.64533]$。三极点得到 **0.286323**，误差 0.0630%，区间缩至约 $[0.27868,0.30221]$。同例将三极点求积直接用于自旋响应，同先重建裸响应再做 RPA 的结果逐点相差至多约 $1.7\times10^{-11}$。

### 07.5　换一批参数，故意找方法失败的地方

两批均取 $40^2$ 网格、单侧 20 个费米频率，选择 $U$ 令 $U\max_q\chi_0(q,0)$ 等于表列数。未用配对本征值拟合极点。旧组用第 02 册同一组参数。新组改变次近邻跃迁的符号、密度和温度。它们是模型中的检验点，没有实测样品参与。

| 网格 | $t'/t$ | $n_e$ | $T/t$ | $U\max\chi_0$ |
|---|---|---|---|---|
| 原 36 组 | −0.25 | 0.60 至 1.10，步长 0.10 | 0.03，0.06 | 0.55，0.80，0.94 |
| 新 36 组 | −0.40，0，0.20 | 0.65，0.90，1.07 | 0.018，0.080 | 0.60，0.94 |

| 方法 | 原组中位误差 | 原组最大误差 | 新组中位误差 | 新组最大误差 |
|---|---:|---:|---:|---:|
| 第 02 册按低频比分 8 组 | 1.654% | 13.064% | 未测 | 未测 |
| 两极点 | 4.743% | 13.719% | 6.650% | 51.781% |
| 三极点 | **0.101%** | **0.365%** | **0.170%** | **1.607%** |

三极点在原组中 35/36 次优于此前低频比分组。两组共 72 个参考本征值都落入式 (18) 的数值区间，全部上端低于 1。这个样本因而只检验了失稳前的本征值，无法验证提取 $T_c$ 的精度。三极点在相同网格上没有改变交换和反射两个对称性指标。两极点改变了一例。

**失败记录一，粗网格会伪装成对称性成功。** 对 $t'/t=-0.4,n_e=0.65,T/t=0.018,U/t=1.157267$，在 $40^2$ 上参考态与三极点态都在交换 $x,y$ 下为正、反射 $x$ 下为负。加密到 $64^2$ 和 $96^2$ 后，两者都变成交换负、反射正。三极点误差也由 0.256% 增至 3.33% 和 3.57%。因此上表 1.607% 仅是指定网格上的样本最大值。

**失败记录二，精确矩问题对输入噪声敏感。** 在 $40^2$ 的主参数算例，给四个非零输入频率各乘独立的均匀扰动因子，同一个频率对所有动量用同一因子。静态值和高频矩不变。每个幅度试 16 次。相对半宽 $10^{-6},10^{-4},10^{-3}$ 时，分别有 0、11、14 次无法通过正矩阵或复算检查。任何一个动量失败就记整次失败。直接把这种无噪声重建用于实验并不可靠，需要误差区间和带约束的拟合。

**失败记录三，不能从高精度推出微观机制正确。** 第 07 节的误差是与原始 RPA 加一次自能计算的距离。两者都未加入完整不可约顶角，也没有把实部自能反馈到能带。第 04–05 节恰好展示了这种闭合在强关联下可能遗漏的部分。

## 08　从正常态的复合算符走向配对

### 08.1　一个更具体的候选自由度

第 03 节的复合算符给出了一个自然的分解，

$$
c_{i\sigma}=a_{i\sigma}+b_{i\sigma},\qquad
a_{i\sigma}=(1-n_{i\bar\sigma})c_{i\sigma},\qquad
b_{i\sigma}=n_{i\bar\sigma}c_{i\sigma}.
\tag{19}
$$

$a$ 作用时，同一位置没有另一种自旋。$b$ 作用时，移去的电子原本属于一个双占据格点。它们是同一电子在两类局域环境中的分量，不能当成两个独立正则费米子。事实上 $\psi=(1-p)b-pa$。一个值得检验的配对理论应当知道两个电子在被散射前后各处于哪种环境。

把四格点的 $D_d$ 写成 $D_0+D_1+D_2$。下标 $r$ 表示湮灭一个电子对时减少的双占据数。$D_0$ 含 $aa$，$D_1$ 含 $ab+ba$，$D_2$ 含 $bb$。程序在占据基底中用初末双占据数之差直接分解配对矩阵，在求热平均时再转回精确能量基底。哈密顿量从未删除任何含双占据的状态。

定义 $C_{rs}=\int_0^\beta\langle D_r(\tau)D_s^\dagger(0)\rangle d\tau$。则 $\chi_d=\sum_{rs} C_{rs}$。用式 (19) 的完整 $2\times2$ 单粒子传播矩阵对相同两条腿作泡收缩，定义 $B_{rs}$。于是 $\sum B_{rs}=\chi_d^{GG}$。记

$$
\Delta_{rs}=C_{rs}-B_{rs},\quad
\delta_r=\sum_s\Delta_{rs},\qquad
\delta=\sum_r\delta_r=\chi_d-\chi_d^{GG}.
$$

这个分解固定了泡的约定。因为 $a,b$ 本身含密度算符，分项可以相消。只有合计的 $\delta$ 对应通常用电子传播子定义的顶角修正，单项不能直接理解为某种机制的概率。

### 08.2　一个配对响应恒等式

四格点的 $X,Y$ 轨道具有相同且为零的裸能量，所以 $[D_d,H_t]=0$。注意这里的能量零点已经固定。局域相互作用按双占据数对角，故

$$
[D_d,K]=\sum_{r=0}^2(Ur-2\mu)D_r.
$$

在 Lehmann 和中对第一条腿作用一次运动方程，能量差与分母相消，

$$
\sum_{rs}(Ur-2\mu)C_{rs}=\langle[D_d,D_d^\dagger]\rangle=1-2n_{X\uparrow}.
\tag{20}
$$

**泡也满足同一收缩。** 对 $X$ 或 $Y$ 的某个单粒子跃迁，定义 $e=E_j-E_i$，$z_{ij}=(p_i+p_j)|\langle i|c_X|j\rangle|^2$。由于 $[c_X,K]=-\mu c_X+Ub_X$，$a,b$ 相对于 $c$ 的跃迁振幅系数分别为 $1-h,h$，$h=(e+\mu)/U$。这两个数可以超出 $[0,1]$。将两条跃迁相乘，求和一端的 $s$ 指标后，在另一端乘 $Ur-2\mu$ 并求和，就得到 $U(h+h')-2\mu=e+e'$。它与静态费米泡

$$
\frac{1-n_F(e)-n_F(e')}{e+e'}
$$

的分母相消，剩下同一个 $1-2n_{X\uparrow}$。$e+e'=0$ 时采用连续极限。由完整响应减去泡，得到

$$
\boxed{\delta_1+2\delta_2=\frac{2\mu}{U}\,\delta .}
\tag{21}
$$

该关系要求使用同一个哈密顿量产生的单粒子和两粒子响应。它不需要假定相互作用媒介，也没有把任何未知常数调到配对数据上。

**直接后果。** 在半填充、$\mu=U/2$ 时必有 $\delta_0=\delta_2$。离开半填充，只要 $\mu\delta\ne0$，就不能在保留原配对算符及泡定义的同时，把所有改变双占据数的行都设为零。定量地，$|\delta_1|+|\delta_2|\ge|\mu\delta/U|$。低能投影仍然可以使用，但投影时必须相应变换物理算符，并匹配被消去的高能贡献。

### 08.3　让恒等式接受数值检验

取 $n_e=0.85$、$T/t=0.125$。下表所有响应以 $1/t$ 为单位。

| $U/t$ | $\delta$ | $\delta_0$ | $\delta_1$ | $\delta_2$ | $2\mu/U$ |
|---|---:|---:|---:|---:|---:|
| 1 | 0.12298 | 0.15314 | −0.12341 | 0.09325 | 0.51304 |
| 2 | 0.34592 | 0.26990 | −0.01212 | 0.08814 | 0.47453 |
| 4 | 0.52157 | 0.38195 | 0.07603 | 0.06360 | 0.38963 |
| 6 | 0.41746 | 0.31901 | 0.06055 | 0.03789 | 0.32659 |
| 8 | 0.29235 | 0.23358 | 0.03530 | 0.02347 | 0.28128 |
| 12 | 0.13606 | 0.11676 | 0.00860 | 0.01070 | 0.22049 |

在 $U/t=4$，$\delta_1+2\delta_2\simeq0.20322/t$，约为总修正的 38.96%。这是按双占据数加权后的数。若只保留对角项 $\Delta_{00},\Delta_{11},\Delta_{22}$，会丢掉总修正的约 34.88%。两种百分比描述的量不同。$U/t=1$ 时第二行分量为负，表明相消也很重要。

对 150 个 $U>0$ 的算例，式 (21) 最大绝对残差为 $4.22\times10^{-13}/t$ 以内。直接以有限跃迁谱对泡求和，并与第 05 节加了尾项的 Matsubara 求和比较，差均小于 $2\times10^{-6}/t$。这些小误差验证了定义、归一化和程序之间的一致性。它们没有验证某个新的近似一定正确。

### 08.4　离开四格点以后可以留下什么？

设偶色散下的配对源为 $D_f=\sum_k f_k c_{k\downarrow}c_{-k\uparrow}$，用相同的 $a,b$ 定义三行，令 $\delta_{g,f}$ 表示源 $D_g$ 与 $D_f^\dagger$ 的完整静态响应减去相应的泡。对一般能带，$[D_f,H_t]=2D_{\epsilon f}$。每条电子腿的关系变为 $h_k=(e-\epsilon_k+\mu)/U$。将式 (20) 的推导逐动量重做，得到

$$
\boxed{
U(\delta_{1,f}+2\delta_{2,f})
=2\mu\,\delta_{f,f}-2\delta_{\epsilon f,f}.}
\tag{22}
$$

这里 $\delta_{r,f}$ 表示第一条腿取 $D_f$ 的第 $r$ 分量、另一条腿取完整 $D_f^\dagger$ 时的差。改变裸能量零点，$\epsilon_k$ 和 $\mu$ 同时平移，右侧不变。式 (22) 是运动方程推论。本轮对配对矩阵的独立数值检查只覆盖 $\epsilon f=0$ 的四格点 $d$ 波。六格点做的是第 04 节的正常态检验。

**本轮提出的新假说。** 在强关联、有限空穴掺杂的变号配对中，低能单占据之间的配对增强，可能与改变双占据数的虚跃迁通过交叉响应相耦合。把所有过程压进一个常数耦合乘以仅依赖传递动量和频率的响应函数，会丢失这部分信息。下一版模型应保留 $a,b$ 两条电子腿的矩阵结构，或者在消去它们时生成依赖入射能量的顶角。

这个猜想比式 (21) 强。恒等式只约束一个线性组合，无法说明哪些分量导致超导。要否定这个猜想，可在更大格点上独立求出矩阵 $\Delta_{rs}$ 和混合源响应 $\delta_{\epsilon f,f}$。若合乎式 (22) 的低能投影在不同掺杂下无须保留显式交叉响应，也能同时预测单粒子自能、配对响应与通道次序，那么显式保留三类配对自由度就没有必要。若引入矩阵顶角后仍不能通过这些检验，也应放弃这一候选近似。

## 09　本轮终点

最值得保留的变化有三项。

1. **正常态可以先淘汰一类理论。** 式 (3) 和式 (5) 测试完整电子谱与正常自能是否容许纯正谱交换解释。式 (11) 说明强耦合下必有不相容的区域。它没有限制由其他顶角产生的超导温度。
2. **把频谱精确算对仍然不够。** 第 07 节用极少虚频重现了一个近似方程的计算。第 05 节反过来给了精确的传播子与自旋响应，简单标量顶角仍不能同时解释正常和配对响应。
3. **明确下一次要测量或计算的对象。** 把电子对按改变双占据数分解，测出响应矩阵，同时检查式 (22)。这给“电子处在怎样的局域环境中”赋予了可以被计算、比较和否定的含义。

本轮的解析限制针对单带 Hubbard 模型和特定正谱交换表示。多轨道轨道选择性、自旋轨道耦合、不可约顶角、相位刚度与真实材料的绝对 $T_c$ 均未被这一组结果解决。所有有限体系结果均为平衡态计算，未把有限晶格的配对响应换算成转变温度。

---

## 文献与公式来源

1. Y. M. Vilk、A.-M. S. Tremblay，[Non-Perturbative Many-Body Approach to the Hubbard Model and Single-Particle Pseudogap](https://arxiv.org/abs/cond-mat/9702188) (1997)。[全文](https://arxiv.org/pdf/cond-mat/9702188) 附录 A 的自能高频系数、式 (A25) 的 $f$ 求和规则、式 (A26)–(A27) 的守恒问题。本文自旋密度含 $1/\sqrt2$，按每自旋归一。
2. T. A. Maier 等，[Spin susceptibility representation of the pairing interaction for the two-dimensional Hubbard model](https://doi.org/10.1103/PhysRevB.75.134519) (2007)。用数值团簇结果检验自旋响应表示。
3. [Systematic analysis of a spin-susceptibility representation of the pairing interaction in the 2D Hubbard model](https://arxiv.org/abs/0706.0241) (2007)。利用单粒子自能约束有效顶角的思路。第 05 节选用四格点 $X$ 点，不能用它直接否定更大团簇的节点定参结果。
4. S. Onoda、M. Imada，[Operator projection method applied to the single-particle Green's function in the Hubbard model](https://arxiv.org/abs/cond-mat/0012376) (2001)。投影与复合算符背景。
5. [正交有理函数、Gaussian-type 求积与多点 Padé 逼近](https://nalag.cs.kuleuven.be/papers/ade/orfr/preprint.pdf)，第 5 节。参见 [Quadrature on the half line and two-point Padé approximants to Stieltjes functions](https://www.sciencedirect.com/science/article/pii/S0377042797001805) (1998)。第 07 节用此类方法处理虚频正谱和误差传播。
6. T. A. Maier、M. S. Jarrell、D. J. Scalapino，[Structure of the pairing interaction in the two-dimensional Hubbard model](https://doi.org/10.1103/PhysRevLett.96.047005) (2006)。配对顶角与磁交换通道的数值背景。

以上文献支撑所用的物理和数学方法。第 02–04 节的具体判据、第 06 节的构造、第 07 节的误差表和第 08 节的拆分检验在本册列出推导或程序，不将本册计算值归于引文作者。

## 复算与数据说明

环境为 Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0。画图另用 Matplotlib 和中文字体。保留 Python 断言，运行不需要网络。脚本不依赖前两轮程序。截断外的响应、外场差分和数值矩检查都有精度限制，表中超出显示位数的数字以 CSV 为准。

| 命令 | 产生的结果 |
|---|---|
| `python3 pairing_round3.py` | 四模反例、四格点精确解、三种几何的对照、占据分解 |
| `python3 pairing_round3.py --full` | 再做原组和新增组的能带计算、网格与输入扰动检验 |
| `python3 pairing_round3.py --plot` | 已有计算表时生成 `round3_results.png` |

| 数据文件 | 行数 | 核心字段 |
|---|---:|---|
| `round3_plaquette.csv` | 165 | `Mass` 为 $\mathcal M$，`Var0,VarX,VarQ` 为归一化自能谱方差。`pair_exact,bubble,pair_hi,pair_lo` 用于配对检验 |
| `round3_clusters.csv` | 45 | `minVarianceRatio` 与 `maxLowRatio` 对应图 A、B。二维边长为 2 时同一条键只计一次 |
| `round3_band.csv` | 72 | `ref,pole2,pole3` 为本征值，`lower,upper` 为式 (18) 的数值区间，`error2,error3` 以百分数计 |
| `round3_pair_channels.csv` | 150 | `Cij,Bij,Dij` 分别是 $C,B,\Delta$ 的上三角元，`delta0,delta1,delta2` 为行和，`residual` 为式 (21) 的带符号残差 |

`nan` 表示该项无定义、未满足稳定性条件，或没有在所用非负耦合区间内反演。$U=0$ 时无法用归一化的自能谱或式 (21) 的除法形式。四区模型用 meV 和 K，其余模型用跃迁能量作单位。各自的数字应在对应表内比较。本轮在新目录再运行了数值检查，四份 CSV 与原计算逐字节相同。

<details>
<summary>完整复算程序，可另存为 pairing_round3.py</summary>

```python
"""研究笔记 03，Python >=3.10，需要 NumPy 和 SciPy，画图另需 Matplotlib。
python3 pairing_round3.py --full   重建数据表
python3 pairing_round3.py --plot   从已生成的表画图
"""
import os, sys, csv
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq
from scipy.special import expit
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.fft import rfftn, irfftn
from functools import lru_cache
from math import pi, sqrt
KB=.08617333262
def write_table(fn,rows):
    with open(fn,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

# 通过每个动量的静态值、能量加权矩以及少量非零虚频重建正谱
def gauss(mom,k):
    ix=np.add.outer(np.arange(k),np.arange(k))
    H=mom[:,ix]; J=mom[:,ix+1]
    d=np.sqrt(H.diagonal(axis1=1,axis2=2))
    C=np.linalg.cholesky(H/(d[:,None,:]*d[:,:,None]))
    inv=np.linalg.inv(d[:,:,None]*C)
    op=inv@J@inv.swapaxes(1,2)
    x,v=np.linalg.eigh((op+op.swapaxes(1,2))*.5)
    assert x.min()>-1e-8
    return np.maximum(x,0.),mom[:,0,None]*v[:,0,:]**2

def quadrature(c0,A,T,samples,length,bracket=False):
    """samples 是 {正整数频率下标: 响应数组}。A 为高频系数。静态零能项独立处理。"""
    ell=np.array(sorted(samples))
    m=len(ell); k=m//2+1
    assert m>0 and m%2==0 and ell[0]>=1
    mask=(A>1e-14)&(c0>1e-14)
    r=np.array([samples[j][mask]/c0[mask] for j in ell],dtype=np.longdouble)
    a=ell.astype(np.longdouble)**2
    mu=(A[mask]/c0[mask])/(2*pi*T)**2
    den=np.array([np.prod(np.delete(a,u)-a[u]) for u in range(m)])
    s=[((1-r)/(a*den)[:,None]).sum(0)]
    # D(x)=prod(x+a_j)。用部分分式算 dP/D 的矩，最后一项用精确一阶矩
    s+=[(r*((-a)**(u-1)/den)[:,None]).sum(0) for u in range(1,m+1)]
    D=np.polynomial.polynomial.polyfromroots(-a)
    s.append(mu-sum(D[h-1]*s[h] for h in range(1,m+1)))
    s=np.array(s,dtype=float).T
    x,p=gauss(s,k)
    p*=np.prod(x[:,:,None]+a.astype(float),axis=-1)
    np.testing.assert_allclose(p.sum(1),1,atol=2e-8)
    np.testing.assert_allclose((p*x).sum(1),mu,rtol=1e-7,atol=1e-9)
    out=np.zeros((length,*c0.shape));out[0]=c0
    for h in range(1,length):out[h,mask]=c0[mask]*(p*x/(x+h*h)).sum(1)
    for h in ell: np.testing.assert_allclose(out[h],samples[h],atol=1e-9,rtol=1e-7)
    if not bracket:return out
    # 对 x dP/D 作 k-1 节点求积，构成另一侧界
    y,b=gauss(s[:,1:],k-1)
    b*=np.prod(y[:,:,None]+a.astype(float),axis=-1)
    other=np.zeros_like(out);other[0]=c0
    for h in range(1,length):other[h,mask]=c0[mask]*(b/(y+h*h)).sum(1)
    for h in ell:np.testing.assert_allclose(other[h],samples[h],atol=1e-9,rtol=1e-7)
    return out,np.minimum(out,other),np.maximum(out,other)

def poles(C,A,T,idx=(1,2,4,8),bracket=False):
    return quadrature(C[0],A,T,{j:C[j] for j in idx},len(C),bracket)

def audit(s,A,T):
    ix=np.unravel_index(np.argmax(s[0]),A.shape)
    mask=A>1.e-14
    mu=A/s[0]
    bound=mu/(mu+(2*pi*T)**2)
    print('peak',ix,'value, A, mu, r, Jensen',s[0][ix],A[ix],mu[ix],(s[1]/s[0])[ix],bound[ix])
    for label,r in [('shared',0*s[0]),('static8',s[0]/s[0].max()),('r8',s[1]/s[0])]:
        d=A.copy()
        v=s[1].copy()
        bins=np.minimum(7,(8*r).astype(int))
        for i in np.unique(bins[mask]):
            ss=(bins==i)&mask
            w=s[0,ss]/s[0,ss].sum()
            v[ss]=w*s[1,ss].sum()
            d[ss]=w*A[ss].sum()
        print(label,'normalised moment L1, peak ratio, overshoots',
              abs(d-A).sum()/A.sum(),d[ix]/A[ix],np.sum((v/s[0]>bound+1e-10)&mask))
    print('actual overshoots',np.sum((s[1]/s[0]>bound+1.e-10)&mask))

# 与第二轮相同的动量周期、频率补零约定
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
def spectrum(n,nf,T,fill,tp=-.25):
    mu,X,Y,chi0,_=bare(n,T,fill,tp)
    xi=-2*(X+Y)-4*tp*X*Y-mu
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
    A=4*(f*X).mean()*(2-X-Y)-8*tp*(f*X*Y).mean()*(X*Y-1)
    for i,j in [(0,0),(1,0),(n//2,n//2),(n//4,n//3)]:
        direct=(f*(np.roll(xi,(i,j),(0,1))+np.roll(xi,(-i,-j),(0,1))-2*xi)).mean()
        assert abs(A[i,j]-direct)<1e-11
    return xi,chi,ww,A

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

def vertices(C,U):
    assert U*C.max()<1.
    s=C/(1-U*C); c=C/(1+U*C)
    return U+U**2*(1.5*s-.5*c),U**2*(1.5*s+.5*c-C)
def eig_pair(vp,P,g):
    pair=convolver(vp)
    n=P.shape[1];idx=(-np.arange(n))%n
    def mv(x):
        xx=x.reshape(P.shape)
        xx=(xx+xx[::-1])/2
        xx=(xx+xx[:,idx,:][:,:,idx])/2
        return (-g*P*pair(P*xx)).ravel()
    L=P.size;op=LinearOperator((L,L),matvec=mv,dtype=float)
    vals,F=eigsh(op,k=1,which='LA',tol=1.e-9,v0=np.random.default_rng(151).normal(size=L),ncv=14)
    v=F[:,0]
    assert np.linalg.norm(mv(v)-v*vals[0])<5.e-8
    v=v.reshape(P.shape)
    return vals[0],v,(v*v.swapaxes(1,2)).sum(),(v*v[:,idx,:]).sum()

def solve_band(xi,w,C,U,T):
    vp,vn=vertices(C,U)
    g=T/xi.size
    z=1+g*convolver(vn)(w/(w*w+xi*xi))/w
    assert z.min()>0
    P=1/np.sqrt((z*w)**2+xi**2)
    l,v,a,b=eig_pair(vp,P,g)
    return l,a,b

def band_bound(xi,w,lo,hi,U,T):
    g=T/xi.size
    V1,N1=vertices(lo,U);V2,N2=vertices(hi,U)
    assert np.min(V2-V1)>-1e-10 and np.min(N2-N1)>-1e-10
    v=(V1+V2)*.5;vn=(N1+N2)*.5
    e=convolver(np.maximum(0,V2-V1)*.5)
    u=w/(w*w+xi*xi)
    z=1+g*convolver(vn)(u)/w
    dz=g*convolver(np.maximum(0,N2-N1)*.5)(abs(u))/abs(w)
    P=1/np.sqrt((z*w)**2+xi**2)
    hmin=(((np.maximum(z-dz,0)*w)**2+xi**2)*P**2).min()
    hmax=((z+dz)**2*w**2+xi**2)*P**2
    assert hmin>0
    l,v,_,_=eig_pair(v,P,g)
    # 非负误差包络的谱半径上界
    def env(x):return g*P*e(P*x)
    f=P.copy()
    for _ in range(9):
        t=env(f)
        if t.max()<1.e-16:break
        f=t/t.max()+1.e-9
    ub=(env(f)/f).max()
    low=l-(abs(v)*env(abs(v))).sum()
    return (low/(v*v*hmax).sum() if low>=0 else low/hmin),(l+ub)/hmin,l,ub,hmin

def test_case(n,nf,T,fill,U,tp=-.25,idx=(1,2,4,8)):
    xi,C,w,A=spectrum(n,nf,T,fill,tp)
    print('case',n,nf,T,fill,U,tp,'Stoner',U*C.max())
    v=solve_band(xi,w,C,U,T);print('reference',v,flush=True)
    for nodes in [(1,2),idx]:
        B,lo,hi=poles(C,A,T,nodes,True)
        s=C/(1-U*C)
        assert (lo-C).max()<1e-7 and (C-hi).max()<1e-7
        match=np.max(abs(poles(s,A,T,nodes)-B/(1-U*B)))
        ratio=solve_band(xi,w,B,U,T)
        bd=band_bound(xi,w,lo,hi,U,T)
        print(nodes,'err %',100*(ratio[0]/v[0]-1),'lambda',ratio,'range',bd,'commutation',match,flush=True)
        assert bd[0]-1e-7<v[0]<bd[1]+1e-7

def band_run():
    test_conv()
    n,nf=40,20
    rows=[]
    for tag,tps,fills,temps,st in [
          ('old',[-.25],[.60,.70,.80,.90,1.,1.10],[.03,.06],[.55,.80,.94]),
          ('new',[-.4,0.,.2],[.65,.90,1.07],[.018,.08],[.60,.94])]:
        for tp in tps:
            for fill in fills:
                for T in temps:
                    xi,C,w,A=spectrum(n,nf,T,fill,tp)
                    B=poles(C,A,T,(1,2))
                    H,lo,hi=poles(C,A,T,(1,2,4,8),True)
                    assert (lo-C).max()<1e-7 and (C-hi).max()<1e-7
                    for a in st:
                        U=a/C[0].max()
                        l,x,y=solve_band(xi,w,C,U,T)
                        b,x2,y2=solve_band(xi,w,B,U,T)
                        h,x3,y3=solve_band(xi,w,H,U,T)
                        v1,v2,_,_,_=band_bound(xi,w,lo,hi,U,T)
                        assert v1-1e-7<l<v2+1e-7
                        print(tag,tp,fill,T,a,'full,p2,p3,lo,hi',np.round([l,b,h,v1,v2],7),flush=True)
                        rows.append(dict(grid=tag,tp=tp,fill=fill,T=T,Stoner=a,U=U,ref=l,
                                     pole2=b,pole3=h,error2=100*abs(b/l-1),error3=100*abs(h/l-1),
                                     lower=v1,upper=v2,swap=x,reflection=y,change2=int(max(abs(x-x2),abs(y-y2))>.1),
                                     change3=int(max(abs(x-x3),abs(y-y3))>.1)))
        for k in ['error2','error3']:
            errors=np.array([a[k] for a in rows if a['grid']==tag])
            print(tag,k,'median,mean,max',np.median(errors),np.mean(errors),np.max(errors),flush=True)
    write_table('round3_band.csv',rows)
# 4 站点正方形 ED。各条边只计一次，k=0,X,Y,Q，t=1。全粒子数扇区。
from scipy.special import zeta
phase=np.array([[1,1,1,1],[1,-1,-1,1],[1,1,-1,-1],[1,-1,1,-1]],float)
ener=np.array([-2.,0.,0.,2.])
def plaquette_ops():
    c=np.zeros((4,2,256,256))
    for i in range(8):
        for m in range(256):
            if (m>>i)&1:c[i//2,i%2,m-(1<<i),m]=(-1)**((m%(1<<i)).bit_count())
    ck=np.einsum('ab,bsij->asij',.5*phase,c)
    site=np.array([[(np.arange(256)>>(2*i+s))&1 for s in range(2)] for i in range(4)])
    spin=phase@(site[:,0]-site[:,1])/np.sqrt(8.)
    num=site.sum((0,1))
    V=(site[:,0]*site[:,1]).sum(0)
    pair=(ck[1,1]@ck[1,0]-ck[2,1]@ck[2,0])/np.sqrt(2.)
    H0=sum(ener[k]*ck[k,s].T@ck[k,s] for k in (0,3) for s in (0,1))
    siteH=-sum(c[i,s].T@c[(i+1)%4,s]+c[(i+1)%4,s].T@c[i,s] for i in range(4) for s in (0,1))
    assert np.allclose(H0,siteH)
    return ck,spin,num,V,pair,H0
plaquette_ops=lru_cache(1)(plaquette_ops)

@lru_cache(2)
def transitions(U):
    ck,spin,num,V,pair,H0=plaquette_ops()
    E=np.zeros(256);B=np.zeros_like(H0)
    H=H0+np.diag(U*V)
    for n in range(9):
        ix=np.where(num==n)[0]
        E[ix],B[np.ix_(ix,ix)]=np.linalg.eigh(H[np.ix_(ix,ix)])
    assert np.max(abs(H@B-B*E))<3e-12
    def compact(w):
        i,j=np.where(abs(w)>5e-13)
        return i,j,w[i,j]**2
    Z=[compact(B.T@op@B) for op in ck[:,0]]
    S=[compact(B.T@(s[:,None]*B)) for s in spin]
    return E,num,(V@(B*B))/4,Z,S,compact(B.T@pair@B)
def state(E,N,T,fill):
    def weights(mu):
        a=E-mu*N
        p=np.exp(-(a-a.min())/T)
        return a,p/p.sum()
    mu=float(E[N==8][0])/8 if fill==1. else brentq(lambda x:N@weights(x)[1]/4-fill,-20.,35.,xtol=1.e-13)
    assert abs(N@weights(mu)[1]/4-fill)<1.e-10
    return mu,*weights(mu)

def ed_data(U,T,fill,M,checkfield=False):
    E,N,V,Z,S,D=transitions(U)
    mu,a,p=state(E,N,T,fill)
    double=p@V
    def boson(op):
        i,j,z=op; e=a[j]-a[i]
        v=np.divide(p[i]-p[j],e,out=.5*(p[i]+p[j])/T,where=abs(e)>1.e-9)*z
        return v,e
    v,e=boson(D)
    exact=v.sum()
    if checkfield:
        # 以实源场耦合 D+D†，巨势二阶差分检验静态配对响应的因子
        _,_,_,V0,op,H0=plaquette_ops()
        def grand(h):
            t=np.linalg.eigvalsh(H0+np.diag(U*V0-mu*N)-h*(op+op.T))
            return t.min()-T*np.log(np.exp(-(t-t.min())/T).sum())
        h=1.e-4
        fd=(2*grand(0)-grand(h)-grand(-h))/(2*h*h)
        assert abs(fd-exact)<3.e-6
        print('source test',U,T,fill,exact,fd,flush=True)
    w=pi*T*(2*np.arange(M)+1.)
    nw2=(2*pi*T*np.arange(1,2*M))**2
    G=np.zeros((4,M),complex); chi=np.zeros((4,2*M))
    nks=[];ms=[];et=[];A=[]
    for k,op in enumerate(Z):
        i,j,z=op;e=a[j]-a[i];r=z*(p[i]+p[j])
        assert abs(r.sum()-1)<1e-10
        nks.append(z@p[j])
        # 精确的费米子谱矩
        m1,m2=(r@(e**u) for u in (1,2))
        assert abs(m1-(ener[k]-mu+U*fill/2))<1e-9 and abs(m2-m1*m1-U**2*fill/2*(1-fill/2))<1.e-8
        ms.append((m1,m2))
        use=r>1.e-19
        G[k]=np.sum(r[use]/(1j*w[:,None]-e[use]),axis=1)
    nks=np.array(nks)
    assert abs(2*nks.mean()-fill)<1.e-10
    for q,op in enumerate(S):
        i,j,z=op;v,e=boson(op)
        et.append(z@p[i]);A.append(v@(e*e))
        kinetic=.5*nks@(ener[np.arange(4)^q]-ener)
        assert abs(kinetic-A[-1])<1e-9
        chi[q,0]=v.sum()
        use=(v>1e-19)&(abs(e)>1e-9)
        chi[q,1:]=(1/(nw2[:,None]+e[use]**2))@(v[use]*e[use]**2)
    assert np.max(abs(chi[0,1:]))<1.e-11
    assert abs(np.mean(et)-(fill/2-double))<1e-10
    assert np.max(abs(G[1]-G[2]))<1e-10
    m1,m2=ms[1]
    # 正负费米频率在截断外的 GG 尾和，保留至 omega^-4
    tail=2*T*(zeta(2,M+.5)/(2*pi*T)**2+(m1*m1-2*m2)*zeta(4,M+.5)/(2*pi*T)**4)
    return mu,double,exact,w,G,chi,tail,np.array(A),np.array(et),nks

def ladder_base(T,G,chi):
    M=G.shape[1]; n=np.arange(M)
    s=chi[3]-chi[0]
    H=s[abs(n[:,None]-n)]+s[n[:,None]+n+1]
    u=abs(G[1])
    return T*.25*H*u[:,None]*u,u
def low_g2(T,G,chi):
    M=G.shape[1]
    A=1j*pi*T-1/G[1,0]
    den=(T/4)*np.sum((chi[:,:M]-chi[:,1:M+1])*G[1^np.arange(4)].imag)
    return A.imag/den
def calc_ed(U,T,fill,M=128,checkfield=False):
    mu,double,exact,w,G,C,tail,A,et,occ=ed_data(U,T,fill,M,checkfield)
    K,u=ladder_base(T,G,C)
    val,b=eigh(K)
    wt=2*T*(b.T@u)**2
    P=wt.sum()+tail
    def response(g2):
        return (wt/(1.-g2*val)).sum()+tail if g2*val[-1]<1 else np.nan
    high=U**2*(fill/2)*(1-fill/2)/(fill/2-double)
    low=low_g2(T,G,C) if U else 0.
    if not U:assert abs(P-exact)<5.e-8
    lam0=val[-1]
    fit=brentq(lambda g:response(g)-exact,0,(1.-1e-10)/lam0) if P<exact and lam0>0 else np.nan
    return dict(U=U,T=T,fill=fill,M=M,mu=mu,D=double,C0=C[0,0],CQ=C[3,0],
       A_Q=A[3],r_Q=C[3,1]/C[3,0],S_Q=et[3],Gabs1=u[0],pair_exact=exact,bubble=P,
       enhancement=exact/P,g2_high=high,g2_low=low,g2_fit=fit,lambda_hi=lam0*high,
       lambda_lo=lam0*low,pair_hi=response(high),pair_lo=response(low))

def moment_test(U,T,fill,check=False):
    # 由 G 的四阶能量矩独立提取归一化自能的均值和方差，避免实频解析延拓
    E,N,V,ops,_,_=transitions(U)
    mu,a,p=state(E,N,T,fill)
    u=fill/2;v=u*(1-u);M=U**2*v
    first=[];var=[];G=[]
    for i,j,z in ops:
        e=a[j]-a[i];r=z*(p[i]+p[j])
        m1,m2,m3,m4=[r@(e**h) for h in range(1,5)]
        assert abs(m2-m1*m1-M)<5.e-10
        b=(m3-2*m1*m2+m1**3)/M
        c=(m4-2*m1*m3-m2*m2+3*m1*m1*m2-m1**4)/M
        first.append(b)
        var.append(c-b*b)
        G.append(r@(1./(1j*pi*T-e)))
    G=np.array(G);first=np.array(first);var=np.array(var)
    R=-(1j*pi*T-1/G).imag/(M*(-G.imag).max())
    if check:
        # 不用 Dyson 级数，直接把算符的 Lehmann 向量投影到 c 和 psi 的正交补
        var2=[]
        for k,(i,j,z) in enumerate(ops):
            e=a[j]-a[i];w=np.sqrt(z*(p[i]+p[j]))
            b=w*(e-ener[k]+mu-U*u)/np.sqrt(M)
            np.testing.assert_allclose([w@b,b@b],[0,1],atol=2e-9)
            y=e*b
            assert abs(b@y-first[k])<1.e-8
            y-=w*(w@y)+b*(b@y)
            var2.append(y@y)
        np.testing.assert_allclose(var,var2,atol=3e-7,rtol=1e-8)
        # 热平均中的局域算符范数，独立检查强耦合上界
        ck,spin,num,d,op,H0=plaquette_ops()
        h=H0+np.diag(U*d);B=np.zeros_like(h)
        for n in range(9):
            ind=np.where(num==n)[0]
            B[np.ix_(ind,ind)]=np.linalg.eigh(h[np.ix_(ind,ind)])[1]
        c0=ck.sum(0)/2
        psi=(c0[1].T@c0[1]-u*np.eye(256))@c0[0]
        Y=psi@H0-H0@psi
        norm=((Y@B)**2+(Y.T@B)**2).sum(0)@p
        assert abs(norm/v-np.mean((first-U*(1-u)+mu)**2)-var.mean())<1.e-7
        assert norm<=2*(1+np.sqrt(v))**2+1.e-7
    return M,first,var,R

def ed_run():
    rows=[]
    for U in [0,.05,.1,.5,1.,2.,4.,5.,6.,8.,12.]:
        for T in [.125,.25,.5]:
            for fill in [.65,.75,.85,.95,1.]:
                r=calc_ed(U,T,fill,M=128,checkfield=(U==4. and T==.125 and fill in [.85,1.]))
                if U>0:
                    M,b,var,R=moment_test(U,T,fill,check=(T==.125 and fill==.85))
                else:
                    M=0.;b=var=R=np.full(4,np.nan)
                r.update(Mass=M,SigMean0=b[0],SigMeanX=b[1],SigMeanQ=b[3],
                        Var0=var[0],VarX=var[1],VarQ=var[3],VarMean=var.mean(),
                        minVarianceRatio=min(var)/M if U else np.nan,
                        maxLowRatio=max(R),XLowRatio=R[1])
                rows.append(r)
        print('plaquette done U',U,flush=True)
    write_table('round3_plaquette.csv',rows)
    for U,fill in [(4.,1.),(4.,.85),(6.,.85),(8.,.85)]:
        for m in (64,128,256,512):
            r=calc_ed(U,.125,fill,m)
            print("ED convergence",U,fill,m,*(round(r[k],9) for k in
                    ('pair_exact','bubble','g2_high','g2_low','g2_fit','lambda_hi','lambda_lo','pair_lo')),flush=True)

# 四区图。每种路径各固定零频值、二阶能量矩和指定温度的等时权重
EDGE=np.array([93.,77.,70.])/240.
ELL=70./240
EPS=np.array([2.,60.,145.,300.])
T0=38.6
def weights_4():
    x=EPS
    A=np.array([np.ones(4),x*x/x[-1]**2,x/np.tanh(x/(2*KB*T0))/x[-1]])
    v=np.linalg.svd(A)[2][-1]
    if v[0]<0:v=-v
    a=np.maximum(v,0.);b=np.maximum(-v,0.)
    a/=a.sum();b/=b.sum()
    np.testing.assert_allclose(A@a,A@b,atol=1e-13)
    return a,b

@lru_cache(8)
def build_4(T,M):
    a,b=weights_4()
    n=np.arange(M)
    h=EPS[:,None]**2/(EPS[:,None]**2+(2*pi*KB*T*np.arange(2*M))**2)
    hh=h[:,np.abs(n[:,None]-n)]+h[:,n[:,None]+n+1]
    w=(2*n+1)/6+(ELL*a+(1-ELL)*b)@(2*np.cumsum(h[:,:M],axis=1)-1)
    k=hh/np.sqrt(w[:,None]*w[None,:])
    return np.einsum('i,ijk->jk',a,k),np.einsum('i,ijk->jk',b,k),k

def level(A):
    return eigvalsh(A,subset_by_index=[len(A)-1]*2,check_finite=False)[0]
def l4(T,M,j,y):
    a,b,_=build_4(T,M)
    return level((ELL-2*y)*a+(1-ELL-2*(EDGE[j]-y))*b)
def states4(T,M,y):
    return np.array([l4(T,M,j,y[j]) for j in [2,1,0]])
def full4(M,y):
    a,b=weights_4()
    w=a[:,None]*y+b[:,None]*(EDGE-y)
    assert w.min()>=-1e-13
    np.testing.assert_allclose(w.sum(1),ELL*a+(1-ELL)*b)
    np.testing.assert_allclose(w.sum(0),EDGE)
    np.testing.assert_allclose(EPS**2@w,((EPS**2)@a)*EDGE)
    c=EPS/np.tanh(EPS/(2*KB*T0))
    np.testing.assert_allclose(c@w,(c@a)*EDGE)
    _,_,K=build_4(T0,M)
    mat=np.zeros((4*M,4*M))
    for (z,p,r),F in zip(w,K):
        mat-=np.kron([[0,r,z,p],[r,0,p,z],[z,p,0,r],[p,z,r,0]],F)
    return level(mat)
def test4():
    a,b=weights_4()
    h=EPS**2/(EPS**2+(2*pi*KB*T0)**2)
    print('templates',a,b,'r1',h@a,h@b)
    for m in (64,128,256,512):
        for j in (2,1):
            c=brentq(lambda z:l4(T0,m,j,z)-1,0,ELL)
            # 其余两族平均分摊
            y=np.full(3,(ELL-c)/2)
            y[j]=c
            v=states4(T0,m,y)
            print('four',m,j,y,v, 'above and below', max(states4(T0+.2,m,y)),max(states4(T0-.2,m,y)))
            assert abs(max(v)-1)<1e-10 and np.argmax(v)==2-j
            if m<=128:assert abs(full4(m,y)-1)<1e-10
            if m==128:
                ts=np.geomspace(7.,350.,65)
                z=np.array([max(states4(t,m,y))-1 for t in ts])
                print('crossings',sum(z[1:]*z[:-1]<0))

def meshchecks():
    x,C,w,A=spectrum(96,32,.04,.85)
    audit(C/(1-1.7*C),A,.04)
    test_case(96,32,.04,.85,1.7)
    for tp,fill,T,st in [(-.4,.65,.018,.60),(.2,.65,.018,.94),(-.25,.60,.03,.55)]:
        U=st/bare(40,T,fill,tp)[3].max()
        for n,nf in [(40,20),(64,32),(96,48)]:
            x,C,w,A=spectrum(n,nf,T,fill,tp)
            if U*C.max()>=1:
                print('magnetic pole',n,tp,U*C.max());continue
            B=poles(C,A,T,(1,2))
            H=poles(C,A,T)
            L=np.array([solve_band(x,w,c,U,T) for c in (C,B,H)])
            print('mesh',tp,fill,T,st,U,n,nf,'Stoner',U*C.max(),'levels and sym',L.ravel(),
                  'err pct',abs(L[1:,0]/L[0,0]-1)*100,flush=True)

def noise_test():
    n,nf,T,fill=40,20,.04,.85
    xi,C,w,A=spectrum(n,nf,T,fill)
    rng=np.random.default_rng(762)
    U=1.7
    true=solve_band(xi,w,C,U,T)[0]
    for noise in [1e-6,1e-4,1e-3]:
        failed=[];r=[]
        for j in range(16):
            samples={h:C[h]*(1+noise*rng.uniform(-1,1)) for h in [1,2,4,8]}
            try:
                H=quadrature(C[0],A,T,samples,len(C))
            except (AssertionError,np.linalg.LinAlgError):
                failed.append(j);continue
            r.append(abs(solve_band(xi,w,H,U,T)[0]/true-1)*100)
        print('noise stress',noise,'failed',len(failed),'of 16, max error of accepted',max(r,default=None),flush=True)

# 独立实现。用自旋分解的粒子数扇区检查多种小晶格的正常态矩
from itertools import product
def independent_cluster(nx,ny,U,T,fills):
    sites=list(product(range(nx),range(ny)));n=len(sites)
    bonds=set()
    for i,(x,y) in enumerate(sites):
        for dst in [((x+1)%nx,y),(x,(y+1)%ny)]:
            j=sites.index(dst)
            if i!=j:bonds.add(tuple(sorted((i,j))))
    zdeg=2*len(bonds)/n
    phases=np.array([[np.exp(-2j*pi*(k*x/nx+h*y/ny)) for x,y in sites]
                     for k,h in sites])/np.sqrt(n)
    masks=[[x for x in range(1<<n) if x.bit_count()==m] for m in range(n+1)]
    hopping=[np.zeros((1,1))]
    ck=[None]
    for m in range(1,n+1):
        ann=np.zeros((n,len(masks[m-1]),len(masks[m])))
        for j,b in enumerate(masks[m]):
            for i in range(n):
                if (b>>i)&1:
                    r=masks[m-1].index(b-(1<<i))
                    ann[i,r,j]=(-1)**((b%(1<<i)).bit_count())
        h=-sum(ann[i].T@ann[j]+ann[j].T@ann[i] for i,j in bonds)
        hopping.append(h)
        ck.append(np.einsum('ki,iab->kab',phases,ann))
    ek=(phases@hopping[1]@phases.conj().T).diagonal().real
    vec={};ind={};ee=[];ns=[]
    for a,b in product(range(n+1),repeat=2):
        double=[(i&j).bit_count() for i in masks[a] for j in masks[b]]
        H=np.kron(hopping[a],np.eye(len(masks[b])))+np.kron(np.eye(len(masks[a])),hopping[b])+np.diag(U*np.array(double))
        e,v=np.linalg.eigh(H)
        ind[a,b]=slice(len(ee),len(ee)+len(e))
        vec[a,b]=v
        ee.extend(e);ns.extend([a+b]*len(e))
    E,N=np.array(ee),np.array(ns);assert len(E)==4**n
    data=[]
    for fill in fills:
        def thermo(mu):
            a=E-mu*N;p=np.exp(-(a-a.min())/T);return a,p/p.sum()
        mu=U/2 if fill==1. and (nx%2==0 and (ny==1 or ny%2==0)) else brentq(lambda x:N@thermo(x)[1]/n-fill,-25,35,xtol=1.e-13)
        assert abs(N@thermo(mu)[1]/n-fill)<1.e-10
        data.append((mu,*thermo(mu)))
    # 将全部动量的谱矩和 G(i pi T) 同时求出
    results=np.zeros((len(fills),n,7))
    for a,b in product(range(1,n+1),range(n+1)):
        idx,jdx=ind[a-1,b],ind[a,b]
        A=vec[a-1,b];B=vec[a,b]
        W=[]
        for C in ck[a]:
            op=(C@B.reshape(len(masks[a]),-1)).reshape(len(A),len(B))
            W.append(abs(A.T@op).ravel()**2)
        W=np.array(W)
        for r,(mu,eps,p) in enumerate(data):
            de=(eps[jdx][None,:]-eps[idx][:,None]).ravel()
            pp=(p[idx][:,None]+p[jdx][None,:]).ravel()
            gf=1/(1j*pi*T-de)
            k=np.stack([pp,pp*de,pp*de**2,pp*de**3,pp*de**4,pp*gf.real,pp*gf.imag])
            results[r]+=W@k.T
    out=[]
    for r,fill in enumerate(fills):
        mu=data[r][0];v=fill/2*(1-fill/2);M=U**2*v
        m0,m1,m2,m3,m4,gr,gi=results[r].T
        np.testing.assert_allclose(m0,1.,atol=2.e-10)
        np.testing.assert_allclose(m1,ek-mu+U*fill/2,atol=3.e-9)
        np.testing.assert_allclose(m2-m1*m1,M,atol=3.e-9)
        b=(m3-2*m1*m2+m1**3)/M
        var=(m4-2*m1*m3-m2*m2+3*m1*m1*m2-m1**4)/M-b*b
        R=-(1j*pi*T-1/(gr+1j*gi)).imag/(M*(-gi).max())
        assert var.mean()<=zdeg*(1+1/sqrt(v))**2+1e-7
        if nx==ny==2:
            _,b0,v0,r0=moment_test(U,T,fill)
            np.testing.assert_allclose(var,v0,atol=1e-8)
            np.testing.assert_allclose(R,r0,atol=1e-9)
        out.append(dict(nx=nx,ny=ny,U=U,T=T,fill=fill,mu=mu,M=M,Var_min=var.min(),
                 Var_mean=var.mean(),Var_max=var.max(),upper_bound=zdeg*(1+1/sqrt(v))**2,
                 minVarianceRatio=var.min()/M,maxLowRatio=R.max()))
    return out

def clusters():
    rows=[]
    for nx,ny in [(2,2),(6,1),(3,2)]:
        for U in [2.,4.,6.,8.,12.]:
            rr=independent_cluster(nx,ny,U,.125,[.75,.85,1.])
            rows.extend(rr)
            print('cluster',nx,ny,U,[[round(a[x],5) for x in ('fill','minVarianceRatio','maxLowRatio')] for a in rr],flush=True)
    write_table('round3_clusters.csv',rows)

# 由湮灭一个 d 波对时改变的双占据数分解静态响应
@lru_cache(1)
def occupation_basis(U):
    _,_,N,V,D,H0=plaquette_ops()
    H=H0+np.diag(U*V)
    E=np.zeros(256);B=np.zeros_like(H)
    for n in range(9):
        ix=np.where(N==n)[0]
        E[ix],B[np.ix_(ix,ix)]=np.linalg.eigh(H[np.ix_(ix,ix)])
    r=V[None,:]-V[:,None]
    Ds=np.array([D*(r==i) for i in range(3)])
    assert np.max(abs(Ds.sum(0)-D))<1e-13
    assert np.max(abs(D@H0-H0@D))<1e-13
    return np.array([B.T@op@B for op in Ds]),E,N

def occupation(U,T,fill,ref):
    Ds,E,N=occupation_basis(U)
    mu,a,p=state(E,N,T,fill)
    d=a[None,:]-a[:,None]
    w=np.divide(p[:,None]-p[None,:],d,out=.5*(p[:,None]+p[None,:])/T,where=abs(d)>1e-9)
    C=np.einsum('ijk,ljk,jk->il',Ds,Ds,w)
    assert abs(C.sum()-ref)<1e-11
    assert np.linalg.eigvalsh(C).min()>-1e-10
    _,_,_,ops,_,_=transitions(U)
    i,j,z=ops[1];occ=z@p[j]
    factor=U*np.arange(3)-2*mu
    assert abs(factor@C.sum(1)-(1-2*occ))<1.e-10
    return C,occ

def mixed_bubble(U,T,fill):
    # X 点拆成两种费米算符，湮灭时双占据数减 0 或 1
    E,N,_,ops,_,_=transitions(U)
    mu,a,p=state(E,N,T,fill)
    i,j,z=ops[1];r=z*(p[i]+p[j]); de=a[j]-a[i]
    h=(de+mu)/U
    keep=r>1e-16
    r,de,h=r[keep],de[keep],h[keep]
    # 等能跃迁合并以加速静态泡的双重 Lehmann 和
    _,ix=np.unique(np.round(de,10),return_inverse=True)
    w=np.bincount(ix,r);de=np.bincount(ix,r*de)/w;h=(de+mu)/U
    l=np.stack([1-h,h])
    z=np.einsum('an,bn,n->abn',l,l,w)
    np.testing.assert_allclose(z.sum(-1),np.diag([1-fill/2,fill/2]),atol=1e-10)
    s=de[:,None]+de[None,:]
    f=expit(-de/T)
    y=np.divide(1-f[None,:]-f[:,None],s,out=(f[:,None]*(1-f[:,None])/T)+np.zeros_like(s),where=abs(s)>1e-9)
    out=np.zeros((3,3))
    for a,b,c,d in product(range(2),repeat=4):
        out[a+b,c+d]+=z[a,c]@y@z[b,d]
    return out

def occupancy_table():
    rows=[]
    for U in [.05,.1,.5,1.,2.,4.,5.,6.,8.,12.]:
        for T in [.125,.25,.5]:
            for fill in [.65,.75,.85,.95,1.]:
                mu,_,ref,_,G,_,tail,*_=ed_data(U,T,fill,128)
                full,occ=occupation(U,T,fill,ref)
                bub=mixed_bubble(U,T,fill)
                assert abs(bub.sum()-(2*T*(abs(G[1])**2).sum()+tail))<2.e-6
                diff=full-bub
                r=diff.sum(1)
                error=r[1]+2*r[2]-2*mu*diff.sum()/U
                assert abs(error)<1.e-8
                row=dict(U=U,T=T,fill=fill,mu=mu,occ_X=occ,chi_d=ref,bubble_exact=bub.sum(),
                         delta=diff.sum(),delta0=r[0],delta1=r[1],delta2=r[2],residual=error)
                for k,a in zip(['C','B','D'],(full,bub,diff)):
                    for i,j in zip(*np.triu_indices(3)):
                        row[k+str(i)+str(j)]=a[i,j]
                rows.append(row)
    print('pair identity max residual',max(abs(r['residual']) for r in rows))
    write_table('round3_pair_channels.csv',rows)

def draw():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Noto Sans CJK SC','Noto Sans CJK JP','SimHei','Microsoft YaHei','DejaVu Sans'],
       'font.size':11,'axes.unicode_minus':False,'mathtext.fontset':'dejavusans'})
    def loadcsv(name):
        return np.genfromtxt(name,delimiter=',',names=True,dtype=None,encoding='utf-8')
    c=loadcsv('round3_clusters.csv');p=loadcsv('round3_plaquette.csv');b=loadcsv('round3_band.csv')
    navy='#132F46';red='#AE3E2F';teal='#007969';purple='#6753A2';gray='#506879';line='#DCE4EA'
    fig=plt.figure(figsize=(14.6,10.9),facecolor='white')
    fig.text(.06,.937,'强关联下，正谱涨落交换能否解释全部电子自能？',size=23,weight='bold',color=navy)
    fig.text(.06,.893,'高温超导研究笔记 03     /     A–C 为有限晶格的精确对角化检验，D 为二维能带近似的误差',size=13,color=gray)
    panels=[fig.add_axes([x,y,.367,.236]) for y in [.538,.147] for x in [.103,.582]]
    for ax,x,y,title in zip(panels,[.06,.545,.06,.545],[.831,.831,.438,.438],
         ['A   自能谱方差比，填充数 0.85','B   最低虚频自能比，半填充','C   只用正常态定参，能否预言配对增强？','D   少量虚频输入下的配对本征值误差']):
        fig.text(x,y,title,weight='bold',size=14,color=navy)
        ax.spines[['left','right','top']].set_visible(False)
        ax.spines['bottom'].set_color(line)
        ax.set_axisbelow(True);ax.grid(axis='y',color=line);ax.tick_params(which='both',length=0,pad=6,colors=gray)
        ax.yaxis.label.set_color(navy);ax.xaxis.label.set_color(gray)
    a,d,e,h=panels
    for ax,f,field,limits,yt,txt in [(a,.85,'minVarianceRatio',(.08,23),[.1,.3,1,3,10],'低于 1 即违反必要条件'),
                                  (d,1.,'maxLowRatio',(.055,280),[.1,1,10,100],'高于 1 即违反必要条件')]:
        ax.set_yscale('log');ax.set_ylim(*limits)
        ax.set_yticks(yt);ax.yaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'))
        ax.set_xlim(1.55,12.45);ax.set_xticks([2,4,6,8,12])
        ax.set_xlabel(r'$U/t$')
        ax.axhline(1,ls='--',color=red,lw=1.3)
        if ax is a:ax.axhspan(limits[0],1,color='#FCF0EC',zorder=-2)
        else:ax.axhspan(1,limits[1],color='#FCF0EC',zorder=-2)
        ax.text(.57 if ax is d else .97,.91 if ax is d else .065,txt,ha='right',va='center',transform=ax.transAxes,color=red,fontsize=10)
        for n,col,name,marker in [(2,navy,'四格点方形','o'),(6,teal,'六格点环','s'),(3,purple,'六格点三棱柱','^')]:
            sl=c[(c['fill']==f)&(c['nx']==n)]
            ax.plot(sl['U'],sl[field],label=name,c=col,marker=marker,lw=1.85,ms=6,mfc='white',mew=1.5)
    a.set_ylabel('最小方差比（对数刻度）');d.set_ylabel('最大低频比（对数刻度）')
    for ax in [a,d]:
        ax.legend(loc='upper left' if ax is d else 'upper right',fontsize=9.6,frameon=False,
                  labelcolor=navy,borderpad=.08,handlelength=1.7)
    z=p[(p['T']==.125)&(p['fill']==.85)&(p['U']>=.5)&(p['U']<=8)]
    e.plot(z['U'],z['enhancement'],marker='o',color=navy,lw=2.3,label='精确配对响应')
    e.plot(z['U'],z['pair_lo']/z['bubble'],marker='s',color=teal,lw=2,label='用最低虚频自能定参')
    e.set_xticks([.5,1,2,4,5,6,8]);e.set_ylim(.96,2.06)
    e.set_xlabel(r'$U/t$');e.set_ylabel('静态 d 波响应 / 传播子泡')
    e.text(.98,.065,'四格点，填充数 0.85',color=gray,ha='right',transform=e.transAxes,fontsize=10)
    e.legend(loc='upper left',frameon=False,fontsize=10,labelcolor=navy)
    h.set_yscale('log');h.set_ylim(.001,170)
    h.set_yticks([.001,.01,.1,1,10,100])
    h.yaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'))
    h.set_ylabel('绝对相对误差（%，对数刻度）')
    h.set_xticks([0,1,2.4,3.4],['两极点','三极点','两极点','三极点'])
    h.set_xlim(-.48,4.24)
    rng=np.random.default_rng(1776)
    for group,base in [('old',0.),('new',2.4)]:
        s=b[b['grid']==group]
        for x,k,color in [(base,'error2',gray),(base+1,'error3',teal)]:
            val=s[k];med=np.median(val)
            h.scatter(x+rng.uniform(-.135,.135,len(val)),val,alpha=.44,c=color,s=18)
            h.plot([x-.18,x+.18],[med,med],color=color,lw=3)
            h.text(x+.19,med*1.2,f'{med:.2f}%',fontsize=10,weight='bold',color=color,va='center')
    h.axvline(1.75,color=line,lw=1)
    h.text(.205,-.206,'原 36 组',transform=h.transAxes,ha='center',color=gray)
    h.text(.744,-.206,'新增 36 组',transform=h.transAxes,ha='center',color=gray)
    fig.text(.06,.046,'A–C 取温度 kBT/t = 0.125。A、B 的红色区域排除正文指定的模型，落在其余区域仅表示通过了这项必要条件。',color=gray,fontsize=10)
    fig.text(.06,.022,'D 中横线为中位数，比较基准是同一网格的完整动态 RPA 计算。小系统配对增强不能直接换算成材料的转变温度。',color=gray,fontsize=10)
    fig.savefig('round3_results.png',dpi=170,bbox_inches='tight',pad_inches=.23)
    plt.close(fig)

def main():
    if '--plot' in sys.argv:
        draw();return
    test4()
    ed_run()
    clusters()
    occupancy_table()
    if '--full' in sys.argv:
        band_run()
        meshchecks()
        noise_test()

if __name__=='__main__':
    main()
```

</details>
