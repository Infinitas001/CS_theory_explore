# 高温超导理论探索

**能否只看电子在正常态中怎样运动、怎样关联，就预言它们会不会配对、以什么形状配对、最终在多高的温度下实现相干？**

本项目希望发展能回答这些问题、能被实验推翻的新理论。我们先用可以精确求解的小系统寻找反例，再把能留下来的关系带到更大的模型和真实实验中。**截至 2026 年 12 月 27 日，已完成第四轮。还没有从正常态独立预测真实材料的转变温度。**

| 想做什么 | 从哪里开始 |
|---|---|
| 我想看懂研究为什么走到这里 | [研究脉络与修订](research/README.md) · [第四轮研究笔记](rounds/04/README.md) |
| 我想知道实验是否支持这些主张 | [实验对照与读图数据](experiments/README.md) |
| 我是接手研究的新会话 | **[当前进度、最小算例、下一步](research/NEXT.md)** · [仓库约定](AGENTS.md) |
| 我想核查计算或追溯原文 | [复算手册与数据字典](verification/README.md) · [原会话与附件索引](archive/README.md) |

## 这次弄清了什么

把一个电子对放入系统，计算它引起的响应。再算一遍只用两条单电子传播子能得到的部分。**两者相减，就可以问，电子之间额外的关联究竟让配对增强了多少。** 在指定的单带 Hubbard 模型中，我们推导了一个关系。正常态的自旋和密度关联决定了这个差值在高频下怎样衰减。

高频结果能否直接预言静态配对？一个四格点例子让两种排序完全相反。取 $U/t=4$、平均每站 0.85 个电子、$k_BT/t=0.125$。

| 配对形状 | 正常态给出的高频矩 $M_1/t$ | 直接算出的静态修正 $t\delta$ |
|---|---:|---:|
| $d$ 波，相邻方向异号 | 1.484 | **+0.522** |
| 扩展 $s$ 波，相邻方向同号 | **2.516** | +0.021 |

**即使高频矩完全相同，静态修正也可以一正一负。** 换到 $U/t=6$、每站 0.65 个电子、$k_BT/t=0.125$。在四格点的两条对边上只改变配对探针的相对符号，$M_1/t$ 都为 1.80231，$t\delta$ 却分别为 +0.06829 和 −0.05128。原因在于高频矩看不到两条分离键之间的交叉项。六格点环也有这样的例子。[读证明和独立配对场检验](rounds/04/disjoint.md)

在另一组参数下，同一个 $d$ 波的修正随虚频至少三次变号。**下一轮要找出正常态中的哪些低频信息，能补足静态响应的符号和大小。**

![第四轮概览。高频矩与静态配对的排序、虚频变号、冷原子实验的约束。](rounds/04/round4_results.png)

**实验先告诉了我们哪里会错。** 把四格点按论文的名义参数直接代入，单占据率为 0.931，与冷原子实验相近，但最近邻反铁磁关联幅度为 0.411，实验约为 0.283。小系统的数值不能原样外推。图 D 是利用实验输入推导的区间，实验没有直接测出配对高频矩。[读图和温度校准的限制](experiments/README.md)

## 四轮工作各留下什么

| 轮次 | 使研究转向的证据 | 记录和计算 |
|---|---|---|
| [01　形状与强度](rounds/01/high_Tc_notebook.md) | 主态同为 $d$ 波，引入动力学和一次自能后本征值从 1.267 降到 0.286 | [图](rounds/01/pairing_results.png) · [程序](rounds/01/verify_pairing.py) · [日志](verification/01.txt) |
| [02　动量与能量](rounds/02/high_Tc_notebook_02.md) | 相同静态作用和正常自能下，改变谱的分配即可改变配对温度和通道 | [图](rounds/02/round2_results.png) · [程序](rounds/02/pairing_round2.py) · [数据](rounds/02/round2_transfer.csv) |
| [03　正常自能与局域占据](rounds/03/high_Tc_notebook_03.md) | 发现上一轮遗漏频谱矩。给出全频正谱交换假说的必要条件，并分解配对过程 | [图](rounds/03/round3_results.png) · [程序](rounds/03/pairing_round3.py) · [原始数据和笔记](rounds/03/) |
| [04　正常态能预言多少](rounds/04/README.md) | 用正常态约束配对矩阵，发现三次变号与小团簇外推失败 | [计算](hubbard/moment.py) · [539 组矩阵](rounds/04/moments.csv) · [9,163 行虚频数据](rounds/04/frequencies.csv) |

### 怎样判断可信度

- 前三轮来自原会话。三份笔记、五份数据表和第三轮 ZIP 原样保留。原程序全量复算与 5 份 CSV 逐字节一致。前两张图从笔记所附代码重建。
- 第四轮与独立复核在本仓库完成。[更正记录](verification/README.md)保留了强耦合三棱柱的数值修正。[有限谱推论](research/finite-H.md)说明通过两个必要条件仍不足以确认模型。
- 配对本征值达到 1 的模型温度 $T_{\rm pair}$、有限体系的响应增强、材料相位相干的 $T_c$ 是三个不同问题。报告中的 38.6 K 在反例中是预设目标。

## 一分钟查到自己的对照点

在仓库根目录用 Python 3.12 即可查表。以下命令依次显示首页算例、分离键对照、虚频变号例和全部可选参数。不需要安装数值库。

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

快速测试只需数秒。全量复算前三轮用 `python -m checks.reproduce`，第四轮用 `python -m hubbard.round4`。输出写入独立的 `runs/` 子目录。[精确比对、重画、独立验证和字段说明](verification/README.md)
