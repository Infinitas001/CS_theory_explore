# 复算手册、勘误与数据字典

[项目首页](../README.md) · [研究结论](../research/README.md) · [归档规则](../archive/README.md) · [实验数据](../experiments/README.md)

第五轮的正常态冻结输入、独立参照、误差证书和后续数值压力测试见[第五轮复算与字段](round5.md)。

## 先选验证深度

在仓库根目录运行。参考环境是 Linux、CPython 3.12.14、NumPy 2.3.5、SciPy 1.17.0、Matplotlib 3.10.8。原笔记中另有当时的环境记录。使用 Python 3.12 虚拟环境，安装 `python -m pip install -r requirements.txt`。查表和核对原件只依赖 Python 标准库。

| 想验证的内容 | 命令 | 参考用时 |
|---|---|---|
| 查看第四轮已存数据，列出网格 | `python -m hubbard`、`python -m hubbard --list` | 少于 1 秒 |
| 原件、代码块、ZIP、历史答复 | `python -m checks.archive` | 少于 1 秒 |
| 公式、数值点、极限、历史表和新表的一致性 | `python -m unittest discover -v` | 数秒 |
| 第三轮 150 个配对算例和 45 个团簇记录的独立实现 | `python -m checks.crosscheck` | 约 1–3 分钟 |
| 另一种基底的第四轮变号反例 | `python -m checks.spectral` | 数秒 |
| 围绕变号反例做 27 点扰动复核 | `python -m checks.sensitivity` | 数秒，CSV 写到标准输出 |
| 两条分离键的对照 | `python -m checks.disjoint` 或追加 `--nodes 128` | 约 2–5 分钟，CSV 写到标准输出 |
| 外加配对场和独立的虚频求和 | `python -m checks.field` | 约 1 分钟，CSV 写到标准输出 |
| 重读拉曼与冷原子数据，重做小团簇外推 | `python -m checks.literature` | 数秒 |
| 重跑原程序的某一轮 | `python -m checks.reproduce --round 02` | 约 1–8 分钟，也可选 01、03 |
| 原三轮全量，逐字节核对 CSV 并重绘 | `python -m checks.reproduce --exact --plots` | 本次连续约 9 分钟 |
| 第四轮全量及重绘 | `python -m hubbard.round4 --plot` | 约 2–4 分钟 |
| 第四轮加密积分 | `python -m hubbard.round4 --nodes 128` | 约 2–4 分钟 |
| 单独重画第四轮或输出两张小表 | `python -m hubbard.figure`、`python -m hubbard.experiment`、`python -m checks.spectral --csv` | 后两者写到标准输出 |

- 两个全量入口均创建唯一的 `runs/` 子目录，不覆盖论文附件或以前的试验。`checks.reproduce` 保留每轮的 `run.log` 与可选的 `plot.log`。计算过程不下载数据。历史脚本依赖断言，勿用 `python -O`。
- 第一轮默认执行全部计算，第二、三轮加 `--full`。重绘另外执行 `--plot`。第二轮重绘会重算并写 CSV，包装程序前后各核对一次。第三轮从表绘图。
- 原程序和计算入口均限制 BLAS 线程。需要重画时推荐安装 Noto Sans CJK SC 或 JP。不同字体或图形库可改变 PNG 字节。若缺字请先装字体，或省略绘图选项做数字核验。
- [比对逻辑](../checks/reproduce.py)优先检查文件字节。默认可接受数值明细 $\lvert x-y\rvert\le\max(10^{-8},10^{-7}\max(|x|,|y|))$，表头、顺序、分类字段及 NaN 位置必须一致。`--exact` 只控制历史 CSV。近零符号、恒等式和反例另有更严格的单元测试，不能只靠表格容差。
- 源文件级检查仅说明数据未改动。跑同一程序说明可重现。更换求解方法和基底才能检验部分实现偏差。是否能解释真实物质要看[独立实验对照](../experiments/README.md)。

## 2026-12-27 复核结果

| 项目 | 核对结果 | 存档 |
|---|---|---|
| 第一轮 | 重现双空穴结合能零点、三层近似、3,168 个有效四区样本和温度界。没有原始 CSV | [标准输出](01.txt) |
| 第二轮 | 1 张 CSV 与上传原件逐字节一致。190 个有理数区间及 12 组尾部界检查通过 | [标准输出](02.txt) |
| 第三轮 | 4 张 CSV 与 ZIP 逐字节一致。重画图也与 ZIP 内原图逐字节一致 | [标准输出](03.txt) |
| 独立精确对角化 | 新基底逐条核验 150 组 $C,B,C-B$ 上三角元，最大绝对差小于 $7.61\times10^{-12}$。使用原 $\mu$ 时，45 组 $V_{\min},R_{\max}$ 最大差分别小于 $3.47\times10^{-13},3.15\times10^{-12}$ | [复核与对照](crosscheck.txt) |
| 第四轮 | 96 节点两次运行 4 张表和图逐字节相同。128 节点再算，频率表中 $\Delta_F$ 的最大差小于 $1.01\times10^{-13}/t$ | [网格与残差](04.txt) · [另算长频率尾](spectral.txt) · [文献核验](literature.txt) |
| 事后选择的邻近参数 | 在 27 点中有 18 点保留三极点排除判据。两种基底所得的前三点修正与一阶矩相差都小于 $6\times10^{-14}$，取 $t=1$ | [逐点输出](sensitivity.csv) · [计算](../checks/sensitivity.py) |
| 分离键 | 两个源的高频矩相同。四格点 43/150、六格点环 4/15 的相互作用点有异号静态修正。两套积分网格判断相同，另用配对场和虚频求和复核 4 个符号 | [证明](../rounds/04/disjoint.md) · [全部点](disjoint.csv) · [外场结果](field.csv) |

前三轮每轮保存一次全量控制台输出，重放时三份日志相同。第四轮日志摘录去掉了本机路径。新图、标注的试验与原始文件的来源见[会话索引](../archive/README.md)。

## 勘误　半填充三棱柱的化学势

第三轮第 04 节已经注意到二分晶格在半填充的不可压缩平台。三棱柱含奇环，不能直接取 $\mu=U/2$。在 $T/t=0.125$ 的半填充条件下，直接以 $\langle N\rangle/L-1$ 求根，会因两个极接近的数相减损失精度。即使输出的密度看似恰为 1，化学势也可能有明显偏差。

[新的求法](../hubbard/ed.py)令 $q=N-nL$，$Z_N=\sum_{a\in N}e^{-E_a/T}$，先去掉 $q=0$ 扇区，再以对数求和平衡正负电荷偏差。

$$
\log\sum_{q>0}q Z_N e^{\mu q/T}
=\log\sum_{q<0}(-q)Z_N e^{\mu q/T}.
$$

| $U/t$ | 原 $\mu/t$ | 修正 $\mu/t$ | 原 $R_{\max}$ | 修正 $R_{\max}$ |
|---:|---:|---:|---:|---:|
| 8 | 4.177349435742 | 4.177349435487 | 28.681540522 | 28.681540525 |
| 12 | 6.170135720 | 6.170822961 | 118.916910 | 118.837592 |

固定原表 $\mu$ 时，独立程序可以重现旧比值。换稳定求根后，45 条记录关于 $V_{\min}<1$ 和 $R_{\max}>1$ 的判断都不变。快速测试另用 50 位十进制累加核查 $U=12$ 的电荷平衡，输入仍是双精度本征能。原表和旧图均保留，引用数值时以上述修正为准。

## 独立实现做了什么

- [hubbard/ed.py](../hubbard/ed.py) 把自旋向上位放在低位、自旋向下位放在高位，按 $(N_\uparrow,N_\downarrow)$ 对角化所有扇区。四边图沿环傅里叶变换，其两条零能轨道因几何对称而等价。配对源直接在实空间取交替键号。三棱柱取两层三角形加层间同站跃迁。
- 正常自能不做不稳定的实频解析延拓。单电子谱中心矩为 $c_j$ 时，$c_2=\mathcal M=U^2p(1-p)$。由 Dyson 展开计算 $\operatorname{Var}(P_\Sigma)=c_4/c_2-c_2-(c_3/c_2)^2$，再直接用 $G(i\pi T)$ 求低频比。
- 配对响应按双占据数变化分块作 Lehmann 求和。泡从实空间局域投影 $a,b$ 的完整单粒子格林矩阵积分，第三轮原程序则用 $X$ 轨道的跃迁能关系。第四轮 [moment.py](../hubbard/moment.py) 再分别核对端点导数、等时自旋和密度关联，以及动能混合行。核验程序 [spectral.py](../checks/spectral.py) 切回原基底做双谱求和。

## 字段与连接方式

四区模型用 meV、K，Hubbard 表中 $t=1,\ k_B=1$。`fill` 或 `filling` 是每站两自旋合计的平均占据。表头大小写有意义。`nan` 通常表示比值无定义、越过梯形图近似的稳定范围或不能在指定范围反演，不能替换成 0。图号和脚本名可从[首页](../README.md)查到。

### 初始五表共 468 行

| 文件与行数 | 键与核心列 |
|---|---|
| [02 transfer](../rounds/02/round2_transfer.csv) · 36 | `filling,kBT_over_t,Uchi0_max` 为键，`U_over_t` 由磁不稳定性距离选定。`Lambda_reference` 和三个替代值对应基准、共用谱、低频比 8 组、静态 8 组。`err_*_pct` 为绝对相对误差百分数，`sym_change_*` 为对称性变化标志 |
| [03 band](../rounds/03/round3_band.csv) · 72 | `grid,tp,fill,T,Stoner` 为键。`grid=old` 对应上表的同 36 点，`ref` 可交叉核验。`pole2,pole3` 为核本征值，`error2,error3` 单位是 %。`lower,upper` 是浮点条件区间，`swap,reflection` 是参考态交换和反射指标 |
| [03 plaquette](../rounds/03/round3_plaquette.csv) · 165 | `U,T,fill` 为键。`M` 是频率截断，`Mass` 才是 $\mathcal M$。`D` 为双占据，`pair_exact,bubble` 是静态响应与加尾项的传播子泡。`g2_high,g2_low` 为正常态定参，`g2_fit` 使用配对答案反演。`pair_hi,pair_lo` 为模型响应 |
| [03 clusters](../rounds/03/round3_clusters.csv) · 45 | `nx,ny,U,T,fill` 为键，`2,2` 是正方形，`6,1` 是环，`3,2` 是三棱柱。这里 `M` 是 $\mathcal M$。`minVarianceRatio` 与 `maxLowRatio` 是第三轮两条必要条件的极值。15 个四格点也在上一表 |
| [03 pair channels](../rounds/03/round3_pair_channels.csv) · 150 | 四格点表中 $U>0$ 的同一批点。`Cij,Bij,Dij` 为完整、泡与差的上三角元。`delta0..2` 为差的行和，`residual` 是式 (21) 带符号残差。`bubble_exact` 用跃迁谱而非频率截断 |

不要把 468 行相加当作独立观测。包括同一参数上的不同方法、不同观测量、重复格点和控制点。

### 第四轮四表

| 文件与行数 | 键与核心列 |
|---|---|
| [moments](../rounds/04/moments.csv) · 539 | `lattice,source,U,T,fill` 为键。源名 `d,s_ext,bond,cos,triangle,rung` 依次代表四格点交替键、同号键、单键、环上同号边、三棱柱三角边和层间边。`spin,charge_quarter` 已包含轨道权重，后者已除以 4。`m0` 是等时对易子，`m1_normal,m1_direct,m1_matrix` 是一阶矩的三种求法。`chi,bubble,delta` 是零频值。`eq22` 为动能项在内的残差。`offdiag` 为前三类差的非对角和 |
| [frequencies](../rounds/04/frequencies.csv) · 9,163 | 在上表键上加 `l`，每组有 0 到 16 共 17 点。`nu` 为 $2\pi T\ell$。`chi_even,bubble_even,delta_even` 是完整响应、泡与差的虚频实部 |
| [tail](../rounds/04/tail.csv) · 133 | 只取正方形 $d$ 波，$U=12,T=0.125,n=0.65$。下标为 0–128、256、512、1024、4096。`nu2_delta` 应趋向 `m1`。前 17 点可与上表核对 |
| [bond bounds](../rounds/04/bond_bounds.csv) · 8 | `minus_C1,singles` 是从[原图坐标](../experiments/mazurenko_fig4b.csv)换算的输入，`bar_*` 为误差棒半宽。`low,high` 是无量纲 $M_1/U$ 区间，`_1bar,_2bar` 为压力测试 |

第四轮的 `Cij,Bij` 仍只存对称矩阵上三角，索引 0、1、2 是原三项，3 才是附加动能源。还原时复制下三角，求和时普通电子对只取前三行前三列。每出现一次动能源就多一个能量因子，不能把 16 个元素直接相加。第四轮正方形 `source=d`、$U>0$ 的 150 点与第三轮配对表用 `U,T,fill` 连接。

### 补充扫描与查表

[扰动表](sensitivity.csv)的键为 `U,T,fill`，体系固定为四格点 $d$ 波。`d_l0,d_l1,d_l2` 为差响应实部，`m1` 为高频矩。`same_pattern=1` 表示负、正、负、正的符号组合。`minimax_floor` 为式 (7) 中至多三个极点时的最大绝对误差下界。该列为 0 只说明这一论证没有给出正的下界。`method_diff_delta,method_diff_m1` 为两种算法的最大绝对差。

[分离键表](disjoint.csv)沿用主表中四格点和六格点环单键的 `lattice,U,T,fill`。每行含同号与异号两个源，以 `_plus` 和 `_minus` 区分。`cross_delta` 是静态修正差的一半。`opposite` 表示二者绝对值均超过 $10^{-9}/t$ 且异号。[配对场表](field.csv)以格点数 `L`、相对符号 `sign` 标识两组例子，固定 $U/t=6,\ k_BT/t=0.125$。`change_Richardson` 为外推差，`bubble_256` 只含前 256 个正费米频率及对应的负频率，`delta_truncated` 未加尾和，误差估计见[推导](../rounds/04/disjoint.md)。[测试](../checks/test_disjoint.py)会另算四格点例子并与表中计算交叉核对。

`python -m hubbard --lattice ring --source cos` 查询环上的已存数据。`--frequencies` 追加前 17 个虚频，变号算例还会显示长表中的第 69、70、4096 项。单独用 `--disjoint` 查询两条分离键的静态量。入口只读已存表格，无插值。通过 `--list` 查看各几何下可用的源和参数。

### 快速定位

[历史测试](../checks/test_legacy.py)检查早期刚度和竞争态估算、结合能、反演、配对核退化极限、谱矩与数据连接。[第四轮测试](../checks/test_round4.py)检查每个静态矩阵、频率符号、热权重平台、实验区间及跨轮恒等式。[归档测试](../checks/test_archive.py)检查原件、链接和数值比较器的失败路径。
