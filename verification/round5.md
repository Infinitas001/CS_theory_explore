# 第五轮复算与字段

[总手册](README.md) · [研究笔记](../rounds/05/README.md) · [开算条件](../rounds/05/PLAN.md)

沿用根目录的 Python 3.12 与 [requirements.txt](../requirements.txt)。从仓库根目录运行，数值计算只需要本仓库的数据。下列命令的输入依赖不同，按需选择。

## 从轻到重

```bash
python -S -m hubbard.report --case H05
python -S -m hubbard.time_rule
python -m unittest checks.test_round5 -v
python -m hubbard.forecast --replay
python -m checks.r5_score
python -m hubbard.figures 5
```

前两项只需标准库。`--replay` 从已提交的正常态输入和节点重建预测，不重跑对角化。积分证书逐项使用整数。若要看节点如何选出，可选运行 `python -m checks.r5_rule_search`。参考系统重现 2、4、6、8 组的全部整数节点和权重。其他优化器版本可能得到不同的近似候选，最终以 `time_rule` 的整数证明为准。

## 回到模型逐步重算

```bash
python -m hubbard.forecast
python -m checks.r5_reference --nodes 96
python -m checks.r5_reference --nodes 128
python -m checks.r5_score
```

这几项分别写到新的 `runs/` 子目录，输出位置在控制台。程序末尾比较仓库基准。`forecast` 先生成输入再从新表估计。`r5_reference` 与 `r5_score` 按提交 `1e13adc` 检查 [prediction.csv](../rounds/05/prediction.csv) 的 SHA-256，固定值为 `70eba4c00282dd5c70dcd1bc04387cff31e9638633cc6b7a470212ed3923be6c`。正式表的参照节点数为 128。评分从冻结预测和已归档参照读取，不能把独立输出中的结果误当成下一条命令的输入。在参考双核环境中，完整预测约几十秒，一轮直接参照约一两分钟。系统负载和线性代数库会改变用时。

第六轮把 `moment.correlations` 中的均匀密度替换成逐站点值，原因是给方形加一条对角线后两类站点密度不同。前五轮原始表保持不动。用新实现重算本轮，两张电流表逐字节一致，正常态与估计表在原有比较容差内一致。若要追溯完全一致的封存程序，请查看上面的 Git 提交。

## 补充推导

以下工具输出到标准输出，建议放入新的临时目录保存。各工具运行时都对关键一致性条件做检查，刻意保留数值失败的表只记录误差。

```bash
mkdir -p runs
audit=$(mktemp -d runs/r5-extra-XXXXXX)
python -m checks.r5_casimir > "$audit/casimir.csv"
python -m checks.r5_stress > "$audit/stress.csv"
python -m checks.r5_kms > "$audit/kms.csv"
python -m checks.r5_ward > "$audit/ward.csv"
python -m checks.r5_experiment > "$audit/zhu_response.csv"
```

- [r5_casimir.csv](r5_casimir.csv) 包括 108 行。`classified` 是分支法六节点的完整响应估计，`combined` 和 `filtered` 为两种代数重组。`cancellation` 是绝对项之和与分类结果的比值。病态相消产生的巨大数值会随环境变化。
- [r5_stress.csv](r5_stress.csv) 包括 14 个四格点温度及 4 个梯子源与温度组合。`quadrature_error` 与精确静态积分比较，`unfiltered_error,filtered_error` 与同样节点的分类结果比较。
- [r5_kms.csv](r5_kms.csv) 包括 426 行。H 为 108 项已见留出结果，S 为 90 个低温压力项，P 为 15 个自由或半填充对照，每项两种窗宽。`curve_error` 与直接带电迹在 29 个时刻比较，`uncut_error` 对 $h/T\ge150$ 不运行，记为 `nan`。`ordinary+mixed` 对应第二条静态积分公式，`W_pair,W_rebuilt` 是直接谱与混合谱重建，`cap_size,cap_weighted` 是两条上限，`frac_low_chi` 以完整响应为分母。
- [r5_ward.csv](r5_ward.csv) 检查十种图与热状态，`residual` 是三条矩阵等式最大元素残差，`lower_slack` 是下界差最小本征值。`omitted_field` 故意忽略化学势项。`curvature,drift,flux_gap` 只在做相位扰动的环上填写。
- [zhu_response.csv](../rounds/05/zhu_response.csv) 从图中坐标换算，[标定方法和限制](../experiments/kinetic.md)单列。`nan` 表示对应横坐标没有红菱形。

## 主表数据字典

每条配对量按 `case,source` 联合索引。`square` 是无向四边形，`ring` 是六站环，`plus,minus` 指分离键。$t=k_B=1$。

| 表 | 主要字段与用途 |
|---|---|
| [design](../rounds/05/design.csv) | H01–H24 的几何、$U,T,n$。`fill` 为每站电子数 |
| [normal](../rounds/05/normal.csv) | 化学势、场、配分函数原点、完整泡和自由泡，`m1_delta` 为差谱矩，`m1_C` 为完整谱矩。`BJ_*` 为普通电流泡在中点及右半时间的值 |
| [currents_square](../rounds/05/currents_square.csv) · [currents_ring](../rounds/05/currents_ring.csv) | 分类迹和两组权重。`j2,k2,m2` 是赝自旋标签的两倍。`time_id` 对应 $s=(1+\mathrm{id}/10^9)/2$。各源列存 `S`，使用时分别乘 `current_weight` 或 `transfer_weight`。合并所有规则共有 33 个时刻，六节点方案只取其中 11 个 |
| [prediction](../rounds/05/prediction.csv) | `J,BJ` 是普通电流和泡的六节点积分。`ratio,vertex,bare` 对应三种对照。`delta6,radius6` 是主估计与半宽，数字后缀为对称节点数。`relative_gain,absolute_gain` 用于噪声预算 |
| [reference](../rounds/05/reference.csv) | `chi,bubble,delta` 表示完整静态响应、泡和差。三个一阶矩由直接端点和跃迁求得。`eq22` 为第三轮运动方程误差 |
| [scores](../rounds/05/scores.csv) · [summary](../rounds/05/summary.csv) | 972 行逐方法结果，27 行分组。`decided_sign=0` 为未定。没有解析半宽的对照用 `nan` |
| [ranking](../rounds/05/ranking.csv) · [noise](../rounds/05/noise.csv) | 前表 432 行，比较两源的差，分离键再除以二得到交叉项。后表给出在其他输入精确时仍能保证符号的相对与绝对误差预算 |
