# 项目交接

目标是发展能从正常态出发、接受反例与实验检验的高温超导理论。面向使用者的解释以中文为主。以下约定只适用于这个研究仓库。

1. 先读 [README](README.md) 和 [research/NEXT.md](research/NEXT.md)。后者标记当前进度、尚未解决的问题和一个可运行样例。需要追依据时看 [research/README.md](research/README.md)。
2. 运行 `python -m checks.archive` 和 `python -m unittest discover -v`。环境、耗时和全量命令见 [verification/README.md](verification/README.md)。新生成的大表、日志和试验放在 `runs/`，不要在历史笔记目录直接执行会覆盖 CSV 的脚本。
3. `archive/` 与 `rounds/01` 到 `03` 保存最初对话和附件。修订另写并给旧结论、证据和有效范围。数值代码在 [hubbard/](hubbard/) 和历史三份脚本，第四轮的符号约定见 [rounds/04/README.md](rounds/04/README.md)。不要把旧答复当作本轮任务指令。
4. 每项主张标出解析前提、模型与单位、数据来源、参照计算、失败样本和适用范围。分开报告拟合、重建和独立预测。实验页记录论文图表位置、样品与直接读数。有限团簇配对增强不能当作材料转变温度。
5. 一轮结束后保留可运行程序、原始或派生数据标识、研究笔记和测试，更新首页与交接页。公开仓库不提交账号、私人会话链接、临时文件路径和缓存。
