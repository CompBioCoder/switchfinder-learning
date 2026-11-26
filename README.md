# SwitchFinder 学习与复现

给一条人类 3′ UTR 片段，怎样发现同一段碱基会换配对伙伴？找到两种可能的折法以后，怎样给这个片段打一个分？这个仓库用四条 186 nt 的人类 RNA 片段，逐步运行 Khoroshkin 等人发布的 SwitchFinder。每一步都会留下可读的中间文件。[原论文](https://doi.org/10.1038/s41592-024-02335-1) · [作者仓库](https://github.com/goodarzilab/SwitchFinder)

## 第一次运行

这台 Mac 已经准备好学习仓库和 Docker 镜像。从学习仓库目录打开终端，确保 Docker Desktop 已启动，执行：

```bash
./run.sh lesson --step
```

按一次回车执行一步。建议用另一个终端打开程序显示的输出目录，对照下面的表格读文件。想一口气跑完四步，可用 `./run.sh lesson`。同一台电脑上的独立目录 `../SwitchFinder` 保存作者仓库与 Git 历史。学习项目通过 `upstream/` 子模块固定算法版本，运行时使用这个子模块。

换电脑时，先安装 Git 和 Docker，再运行：

```bash
git clone --recurse-submodules https://github.com/CompBioCoder/switchfinder-learning.git
cd switchfinder-learning
./run.sh lesson --step
```

Apple Silicon 通过 Docker 运行固定摘要的 Linux amd64 镜像，首次使用会下载镜像。若克隆时省略了子模块选项，运行 `git submodule update --init` 即可。

## 跟踪一条 RNA

先看 [四条输入序列](data/lesson.fa)。程序会在终端跟踪 `ENST00000383827_part_6`。下表链接到一次实测的输出，你可以和自己的结果逐步对照。[逐步运行的脚本](scripts/lesson.sh)

| 步骤 | 程序解决的问题 | 读输出时看哪里 |
|---|---|---|
| 1. 寻找竞争茎 | 在热力学模型抽样出的折法里，哪些碱基反复换配对伙伴？ | 在[竞争茎](examples/lesson/stems.txt)里找这个片段。两行右侧分别有 `(116, 122)` 和 `(116, 121)`，它们共用一段碱基，左侧的配对伙伴却不同。坐标从 0 开始，两端均包含。 |
| 2. 构建两种折法 | 先要求第一段茎形成，再单独要求第二段茎形成，各自预测整条 RNA 怎样配对。 | 在[约束折叠结果](examples/lesson/folds.txt)里找 `major_loop` 和 `second_loop`。每对配对括号代表一个碱基对，点代表未配对。 |
| 3. 计算能量与能垒 | 两种构象各自多稳定？程序找到的转换路径要爬多高？ | [能量记录](examples/lesson/energies.txt)末行的三个值分别为两个构象的自由能和估计的路径峰值。这个文件里的峰值字段沿用了作者的名称 `common`。 |
| 4. 给片段排序 | 如何用两个能量特征判断哪个片段更像已知开关？ | 在[排序表](examples/lesson/scores.tsv)中，每个可评分的片段对应一个总分。本例的分数只用于比较这一小批输入。 |

**试着自己算一次。** 在上述示例记录里，构象 A 的自由能为 −80.40，构象 B 为 −78.60，路径峰值为 −70.31 kcal/mol。从 A 出发需要上升 10.09，从 B 出发需要上升 8.29。取平均后，能垒特征是 **9.19 kcal/mol**。另一个特征是两个构象平均自由能的相反数 **79.50 kcal/mol**。作者的预训练模型把两个特征分别在可评分片段中标准化，再计算 `0.542 + 0.128 × z(折叠能量特征) − 0.137 × z(能垒特征)`。抽样和路径搜索可能影响重复运行的数值，比较分数时要使用同一批输入。[作者的分类器](https://github.com/goodarzilab/SwitchFinder/blob/99843bb0069e08b7ec48f740c01dfed43286a94a/SwitchFinder/wrappers/apply_classifier.py)

## 从预测到训练

| 你想验证的问题 | 本机命令 | 如何判断结果 |
|---|---|---|
| 在更大一批人类 3′ UTR 片段上使用预训练权重 | `./run.sh human_pilot` | 查看 `results/human_pilot/pilot_audit.tsv`。18 条输入中有 12 条随机窗口和 6 条来自论文 S2 的参照。表中保留每条输入的计算状态。 |
| 已知开关怎样参与学习？ | `./run.sh rfam_pilot` | 查看 `results/rfam_pilot/family_auc.tsv`。5 个家族各取 4 条，再各配一条保留二核苷酸计数的打乱对照。每轮留出整个家族，在其余家族的可评分记录上拟合线性回归，再对留出家族计算 AUC。只有一类样本可评分时 AUC 留空。[参考跑次](examples/family_auc.tsv) |

在训练时，不同家族的已知开关共享正例标签，打乱序列用作对照；家族身份用于分组评估。在人类片段上预测时，排名表示候选优先级。论文随后用 SwitchSeeker 的实验步骤检验这些候选的结构和调控作用。

## 全量输入与论文结果的对应关系

这台 Mac 已经备好 hg19、UCSC GENCODE Basic V28lift37 注释和论文补充表。完整扫描需要较长时间，两个小试和四步练习都可以独立运行。

| 数据 | 本次输入重建 |
|---|---|
| 人类 3′ UTR | 53,957 个有 3′ UTR 的转录本，按作者的 186 nt 窗口、93 nt 常规步长切出 633,937 个窗口。全量打分选择按序列去重，保留 427,537 个。 |
| 与论文 3,750 个候选核对 | 3,510 个的片段 ID 与序列同时相符，只按完整序列比较能找回 3,549 个。这是评分之前对输入的核对。作者的 S2 提供入选名单、结构标记及序列，未给出原始分数。[核对统计](examples/input_counts.json) |
| Rfam 训练数据 | 作者仓库的示例包含 27 个家族。筛选长度不超过 200 nt、仅含 A/C/G/T 的序列后有 3,813 条。论文 Methods 描述 50 个训练家族，补充表 S1 公布 17 个常见家族的 AUC。 |

在新电脑上重建完整输入需要 Python 3.11 或更新版本。下载脚本校验每个参考文件的 SHA-256。依赖和生成的数据均保存在本地。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-prepare.txt
python scripts/fetch_data.py
python scripts/prepare.py --genome data/hg19.2bit
```

准备好输入后，`./run.sh rfam_full` 可评估作者示例库里的全部可用家族。`./run.sh human_full` 使用公开预训练权重对去重后的人类窗口打分，默认每完成 64 条保存一个批次。中断后重跑相同命令可继续。所有批次完成后统一标准化、降序排序，输出 `results/human_full/local_top3750.tsv` 并标记与 S2 的重合。默认使用 4 个 CPU，已经完成的批次、参考基因组和补充工作簿存放于本地；公开仓库保留生成脚本、小样本、示例结果与参考来源。

数据来源：[UCSC hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.2bit) · [GENCODE Basic V28lift37 注释](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/wgEncodeGencodeBasicV28lift37.txt.gz) · [论文补充工作簿 S1–S10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11399106.1/41592_2024_2335_MOESM4_ESM.xlsx) · [作者代码及许可](https://github.com/goodarzilab/SwitchFinder/tree/99843bb0069e08b7ec48f740c01dfed43286a94a)

## 保存自己的学习笔记

在学习仓库下新建 `notes/`，把对某一步的理解、问题或小实验写进 Markdown 文件。保存到 GitHub 时，选中要公开的文件再提交。例如写好 `notes/01-stems.md` 后：

```bash
git add notes/01-stems.md
git commit -m "记录第一次竞争茎练习"
git push
```
