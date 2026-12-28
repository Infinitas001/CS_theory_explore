# 高温超导理论探索

**能否只看电子在正常态中怎样运动、怎样关联，就预言它们会不会配对、以什么形状配对、最终在多高的温度下实现相干？**

本项目希望发展能回答这些问题、能被实验推翻的新理论。我们先用可以精确求解的小系统寻找反例，再把能留下来的关系带到更大的模型和真实实验中。**截至 2026 年 12 月 28 日，已完成第五轮，第六轮正在检验非局域自能与二维适用性。还没有从正常态独立预测真实材料的转变温度。**

| 想做什么 | 从哪里开始 |
|---|---|
| 我想看懂研究为什么走到这里 | [研究脉络与修订](research/README.md) · [第五轮研究笔记](rounds/05/README.md) |
| 我想知道实验是否支持这些主张 | [实验对照与读图数据](experiments/README.md) |
| 我是接手研究的新会话 | **[当前进度、最小算例、下一步](research/NEXT.md)** · [仓库约定](AGENTS.md) |
| 我想核查计算或追溯原文 | [复算手册与数据字典](verification/README.md) · [原会话与附件索引](archive/README.md) |

## 电流怎样透露配对信息

第四轮发现，只看极短时间的电子自旋和密度关联，无法确定一对电子受到增强还是抑制。第五轮改用**电流随时间怎样变化**来追问低频信息。

在四格点和六格点的 24 个新参数点，先保存 108 条估计，再计算配对响应。知道电流连接哪两类赝自旋态，加上完整单电子传播子等输入，11 个虚时间就判对了全部 108 个静态修正的符号和 48 对排序。直接把普通电流的增强比例移到配对上，判错 18 个符号。这里用到额外的全体系分类，属于有条件重建。

![第五轮概览，有限节点估计、低温错误和电流谱上界](rounds/05/round5_results.png)

[从一个例子看计算](rounds/05/README.md) · [式子和限制](rounds/05/thermal.md) · [实验换算](experiments/kinetic.md) · [第六轮已写下的检验条件](rounds/06/PLAN.md)

## 各轮工作留下了什么

| 轮次 | 使研究转向的证据 | 记录和计算 |
|---|---|---|
| [01　形状与强度](rounds/01/high_Tc_notebook.md) | 主态同为 $d$ 波，引入动力学和一次自能后本征值从 1.267 降到 0.286 | [图](rounds/01/pairing_results.png) · [程序](rounds/01/verify_pairing.py) · [日志](verification/01.txt) |
| [02　动量与能量](rounds/02/high_Tc_notebook_02.md) | 相同静态作用和正常自能下，改变谱的分配即可改变配对温度和通道 | [图](rounds/02/round2_results.png) · [程序](rounds/02/pairing_round2.py) · [数据](rounds/02/round2_transfer.csv) |
| [03　正常自能与局域占据](rounds/03/high_Tc_notebook_03.md) | 发现上一轮遗漏频谱矩。给出全频正谱交换假说的必要条件，并分解配对过程 | [图](rounds/03/round3_results.png) · [程序](rounds/03/pairing_round3.py) · [原始数据和笔记](rounds/03/) |
| [04　正常态能预言多少](rounds/04/README.md) | 用正常态约束配对矩阵，发现三次变号与小团簇外推失败 | [计算](hubbard/moment.py) · [539 组矩阵](rounds/04/moments.csv) · [9,163 行虚频数据](rounds/04/frequencies.csv) |
| [05　电流能预言多少](rounds/05/README.md) | 用分类电流重建低频响应。普通电流给出一条可检验但有时很松的上界 | [预先方案](rounds/05/PLAN.md) · [预测](rounds/05/prediction.csv) · [参照](rounds/05/reference.csv) · [复算](verification/round5.md) |

### 怎样判断可信度

- 前三轮来自原会话。三份笔记、五份数据表和第三轮 ZIP 原样保留。原程序全量复算与 5 份 CSV 逐字节一致。前两张图从笔记所附代码重建。
- 第四轮与独立复核在本仓库完成。[更正记录](verification/README.md)保留了强耦合三棱柱的数值修正。[有限谱推论](research/finite-H.md)说明通过两个必要条件仍不足以确认模型。
- 配对本征值达到 1 的模型温度 $T_{\rm pair}$、有限体系的响应增强、材料相位相干的 $T_c$ 是三个不同问题。报告中的 38.6 K 在反例中是预设目标。

## 一分钟查到自己的对照点

在仓库根目录用 Python 3.12 即可查表，不需要安装数值库。先看第五轮的 H05 或 H14。

```bash
python -S -m hubbard.report --case H05
python -S -m hubbard.report --case H14
```

下列命令依次显示第四轮的典型算例、分离键、虚频变号和全部参数。

```bash
python -m hubbard
python -m hubbard --disjoint --u 6 --fill .65
python -m hubbard --u 12 --fill 0.65 --source d --frequencies
python -m hubbard --list
```

第三条命令看最后一列，比较第 0、1、2、69、70 个虚频的符号。[附近 27 个参数点](verification/sensitivity.csv)中有 18 个保留了排除三极点的符号组合。占据数升到 0.67 后，9 个点都不再满足这项判据。[看推导及适用范围](rounds/04/README.md)

## 本地复算

使用 Python 3.12，从仓库根目录运行。安装后计算可以离线完成。

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m checks.archive
python -m unittest discover -v
```

快速测试只需数秒。全量复算前三轮用 `python -m checks.reproduce`，第四轮用 `python -m hubbard.round4`，第五轮见[独立复算手册](verification/round5.md)。输出写入独立的 `runs/` 子目录。[精确比对、重画、独立验证和字段说明](verification/README.md)
