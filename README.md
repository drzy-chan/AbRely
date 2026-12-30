# AbRely

**Western blot 抗体证据对照与新组合预测验证**　·　医＋AI 课程结题

[打开在线演示](https://drzy-chan.github.io/AbRely/)　[新组合验证](https://drzy-chan.github.io/AbRely/study.html?split=pair)　[阅读结题报告](https://drzy-chan.github.io/AbRely/AbRely_Report.pdf)　[下载完整 Demo](https://github.com/drzy-chan/AbRely/releases/latest/download/AbRely_Demo.zip)

## 一分钟复核

1. 在[新配对示例](https://drzy-chan.github.io/AbRely/study.html?product=HPA035480&sample=HELA&split=pair#case)点「揭晓原记录」，查看模型把零读数判为非零的案例。
2. 切换到[双留出](https://drzy-chan.github.io/AbRely/study.html?split=both#overall)，点击分类矩阵，回查 47 条误报和 12 条漏报。可导出筛选后的 CSV。
3. 打开[五维结果](https://drzy-chan.github.io/AbRely/study.html#five)，比较五项误差及分组区间。也可以[从头看 15 页汇报](https://drzy-chan.github.io/AbRely/talk.html)，或[按货号回查来源](https://drzy-chan.github.io/AbRely/sources.html)。

## 能否预测未见过的抗体与实验体系组合？

目前，五项正式表现都缺少足够的预测证据。附加任务只检查公开研究表是否报告非零候选带读数。三种检验用了同一批 313 条历史记录，不能相加。另有 60 个待验证组合、89 个依据不足的组合，均不计入准确率。

| 留出方式 | 判对 | 准确率 | 平衡准确率 | 识别零读数 | Brier 损失 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 已见两侧，只留出新配对 | 259 / 313 | 82.7% | 62.5% | 18 / 62 | 0.1156 |
| 抗体及关联靶点整组留出 | 257 / 313 | 82.1% | 60.9% | 16 / 62 | 0.1220 |
| 同时留出抗体组与样本类别 | 254 / 313 | 81.2% | 59.7% | 15 / 62 | 0.1288 |
| 全部预测非零 | 251 / 313 | 80.2% | 50.0% | 0 / 62 | — |

双留出下，仅用表达背景的损失为 0.1244，低于联合模型。分值不能解释为实验成功率。没有实验室独立验证，不建议用它排序候选或作采购决策。

## 如何运行

在线版用浏览器展示五支抗体的案例、论文出处和逐条检验，支持用留出的模型参数重算研究分值。完整检索、原图复算和本地验证请下载完整 Demo，先解压再打开「00_先读我.txt」。所有推理在本机完成。

- Windows x64 使用随包的启动脚本和便携 Python。未做 Windows 真机测试。
- macOS 或 Linux 使用 Python 3.9+。进入解压后的 AbRely 目录运行以下命令。

    python3 -I -S -B -X utf8 runtime/launch.py

仅做检查时追加 --check。运行中的服务仅监听本机。停止时按 Ctrl+C。

## 代码与复现

- [逐行复现脚本](replay.py) 和 [模型输入](features.json) 可在克隆仓库后直接运行。进入仓库根目录，使用装有 NumPy 的 Python 3.12 运行 python3 -B replay.py。
- [研究分值模块](mode1.py) 和 mode1_data.json 使用 Python 标准库。[页面源码](study.html) 包含浏览器内复算与分类矩阵交互。
- [完整源码归档](AbRely_Source.zip) 包含查询、证据匹配、读图复算、产品页面、审计脚本和模型数据的原目录结构。为了便于审阅，省略原图大文件和便携解释器。需要运行本机产品时，请下载 [完整 Demo](https://github.com/drzy-chan/AbRely/releases/latest/download/AbRely_Demo.zip)。
- [分类表现](classification.csv)、[逐条留出结果](heldout.csv)、[55 份图像出处](sources55.csv) 和 [研究表资料](sources.json) 可直接审阅。图版经过裁切、标注或缩放，部分记录含 AI 判读，尚未独立人工核验。
- [SHA256SUMS](SHA256SUMS) 用于核对发布文件。Windows 解释器及其原始许可位于完整包的 runtime/python 中。

## 公开资料署名

图像来源包括 YCharOS、F1000Research 和 [Human Protein Atlas v26](https://v26.proteinatlas.org/)（Uhlén 等，[Science 2015](https://doi.org/10.1126/science.1260419)）。[Edfors 等 2018](https://doi.org/10.1038/s41467-018-06642-y) 的公开补充表用于研究回测，做了筛选、关联与重编码。ENCODE Project Consortium 的公开审查资料另作流程对照。标有 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 的资料按该许可署名。其他内容按各自原许可使用。
