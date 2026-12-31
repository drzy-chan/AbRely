# AbRely v1.1.0

**[打开在线演示](https://drzy-chan.github.io/AbRely/) · [阅读 12 页结题报告](https://drzy-chan.github.io/AbRely/AbRely_Report.pdf) · [下载完整 Demo](https://github.com/drzy-chan/AbRely/releases/download/v1.1.0/AbRely_Demo.zip)**

AbRely 是一个医＋AI 课程项目。它把 Western blot 一抗的公开原图、测量条件、图面读数和研究分值分开呈现。老师用浏览器即可查看汇报、切换检验、揭晓原始记录和下载 CSV，无需登录或安装依赖。

## 一分钟复核

1. 打开[第 13 页演示](https://drzy-chan.github.io/AbRely/talk.html#doublecheck)，切换「只留样本」和「双留出」。两种情境都判对 254 条，误报和漏报的数量不同。
2. 在[高分误报案例](https://drzy-chan.github.io/AbRely/study.html?product=HPA035480&sample=HELA&split=sample#case)点击「揭晓原记录」。模型给 HeLa 的分值是 0.909，表 5 第 105 行却是零。可在浏览器用对应轮次的权重复算。
3. 打开[可信度分析](https://drzy-chan.github.io/AbRely/trust.html?split=both)，对比仅表达和联合模型。点「误差分布」，再选最高分箱，200 条高分记录中有 14 条为零。切到「数据覆盖」查看拒答原因。
4. [查看 15 页汇报](https://drzy-chan.github.io/AbRely/talk.html) · [回查公开图版与出处](https://drzy-chan.github.io/AbRely/sources.html) · [核对五维结果](https://drzy-chan.github.io/AbRely/study.html#five)

## 模型能否预测未见过的抗体与实验体系组合？

**现有证据不足以支持可靠预测。** 五项表现的内部留组误差改善区间都包含零。下表只问 Edfors 等人的补充数据 5 中是否有非零候选带读数。四种检验共用同一批 313 条记录。体系变化仅指人源样本类别，预测时仍可使用公开表达背景。

| 联合模型的检验情境 | 判对 | 准确率 | 平衡准确率 | 识别零读数 | Brier 损失 | 仅表达损失 |
|---|---:|---:|---:|---:|---:|---:|
| 已见抗体与样本，只留新配对 | 259 / 313 | 82.7% | 62.5% | 18 / 62 | 0.1156 | 0.1207 |
| 已见抗体，只留样本类别 | 254 / 313 | 81.2% | 59.1% | 14 / 62 | 0.1199 | 0.1219 |
| 留出抗体组，已见样本类别 | 257 / 313 | 82.1% | 60.9% | 16 / 62 | 0.1220 | 0.1225 |
| 同时留出抗体组和样本类别 | 254 / 313 | 81.2% | 59.7% | 15 / 62 | 0.1288 | 0.1244 |
| 全部判非零 | 251 / 313 | 80.2% | 50.0% | 0 / 62 | — | — |

- 联合模型相对仅表达的四个靶点等权改善区间均含零。双留出误报 47 条、漏报 12 条。分值未经过独立校准，不能解释为实验成功率或用来给抗体排序。
- 当抗体已在训练集中出现时，可另看产品或靶点的历史对照。只留样本时，两者的 Brier 损失为 0.11021、0.11017。现有资料无法区分这两种历史的作用。
- 398 条扩展分析包含主分析的 313 条。其余 85 条来自同一研究，缺失长度仅用训练折均值填补。不同来源的候选清单含 36 个待复核靶点，报告计数共 333，均未进入训练或终测。
- v1.1.0 保留既有产品模型和五维结果，新增分组验证、适用范围和误差复核。新检验是在已有结果公开后提出的事后分析，未进行跨实验室或独立人工终测。

## 离线运行

从 [Releases](https://github.com/drzy-chan/AbRely/releases/tag/v1.1.0) 选择 **AbRely_Demo.zip**，完整解压后先读 00_先读我.txt。直接打开 01 看汇报、03 看逐支检验、04 查来源、05 看可信度。GitHub 自动生成的 Source code 压缩包用于阅读代码，完整图像库和便携解释器在 Demo 中。

Windows x64 可用 02_完整演示_Windows.cmd，未在 Windows 真机验收。macOS 或 Linux 使用 Python 3.9+，在解压后的 AbRely 目录中执行以下命令。服务仅监听本机，按 Ctrl+C 结束。

```sh
python3 -I -S -B -X utf8 runtime/launch.py
```

## 代码与复现

仓库根目录直接运行下列命令可重复验证。使用 Python 3.12 与 NumPy 2.3.5 测试。复算只读取公开派生数据，原始工作簿核验另需 openpyxl。

```sh
python3 -B replay.py
python3 -B verify.py
python3 -B test_invariance.py
```

| 资料 | 用途 |
|---|---|
| [回测实现](benchmark.py) · [数值计算](core.py) · [复算检查](verify.py) · [隔离测试](test_invariance.py) | 核对 809 个划分、2,844 次逐行评估和 19,908 个方法分值，重复评估不能累加为新样本 |
| [验证说明](VALIDATION.md) · [数据范围](support.csv) · [原表检查](source_check.py) | 42 × 11 个位置中，313 条可核对、60 条待验证、89 条拒答 |
| [各方法指标](metrics.csv) · [逐次预测](predictions.csv) · [分组清单](partitions.csv) · [分值分箱](reliability_bins.csv) | 以 cohort、split、原始行号定位结果 |
| [同条件配对](same_context.csv) · [外部清单](candidate_inventory.csv) · [初筛代码](screen_candidates.py) | 复核扩展分析和外部资料的适用范围 |
| [五维及基线复算](replay.py) · [逐行记录](heldout.csv) · [分类结果](classification.csv) · [研究分值](mode1.py) | 核对五个维度及独立的非零读数问题 |
| [完整源码归档](AbRely_Source.zip) · [校验值](SHA256SUMS) | 归档保留产品查询、页面、公式、测试和数据目录，省略大图与 Windows 解释器。正式运行使用完整 Demo |

## 公开资料署名

[55 份图版资料](sources55.csv)来自 YCharOS 与 F1000Research。另有 [Human Protein Atlas v26](https://v26.proteinatlas.org/) 图谱（[Uhlén 等，2015](https://doi.org/10.1126/science.1260419)）。公开图版经过裁切、缩放或标注，部分图面记录由 AI 辅助判读，尚未独立人工核验。

[Edfors 等，2018](https://doi.org/10.1038/s41467-018-06642-y) 的补充资料用于关联、筛选和重编码。[配对输入划分方法](https://doi.org/10.1093/bib/bbu010)用于设计四种检验。[Ayoubi 等的图 1 源数据 1](https://elifesciences.org/articles/91645/figures) 仅用于候选元数据。ENCODE 审查记录另作流程对照。[研究表来源](validation_sources.json)列出文件摘要。标有 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 的资料按照该许可署名，其余资料遵循原许可。
