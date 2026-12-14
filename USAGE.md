# 使用方法

以下命令假定二进制已经在 `PATH`。

## 1. 例子

使用 80 bp 参考序列与注释，生成 100 个 A2G 转换分子。在此用 Python 3 生成一个固定 Q40 的人工质量分布文件用于演示流程，实际测序模拟应使用第 2 节的 ART 质量分布文件。

```bash
mkdir -p demo
python3 - <<'PY'
from pathlib import Path
text = ''.join(f'. {i} 40\n. {i} 1\n' for i in range(40))
Path('demo/q40.txt').write_text(text)
PY

alignmark simulate \
  --genome crates/alignmark/tests/fixtures/tiny.fa \
  --annotation crates/alignmark/tests/fixtures/tiny.gtf \
  --out-dir demo --prefix sample \
  --num-molecules 100 --seed 1 \
  --layout r2-only --read-len 40 --insert-len 40 \
  --conversion A2G --conversion-rate 0.98 \
  --uniform-modified-fraction 0.3 \
  --art-r1-profile demo/q40.txt --art-r2-profile demo/q40.txt \
  --write-read-truth
```

主要输出为 `demo/sample.a2g.R2.fastq.gz`、`demo/sample.a2g.truth.bam` 和 `demo/sample.a2g.truth.reads.tsv`。另有位点目录、分子计数、RNA 状态和 JSON 摘要。

用真值 BAM 作为待评结果，检查模拟与评测流程：

```bash
alignmark evaluate \
  --genome crates/alignmark/tests/fixtures/tiny.fa \
  --annotation crates/alignmark/tests/fixtures/tiny.gtf \
  --truth-reads demo/sample.a2g.truth.reads.tsv \
  --truth-alignments demo/sample.a2g.truth.bam \
  --alignments demo/sample.a2g.truth.bam \
  --out-dir demo/evaluation --prefix self \
  --write-read-diagnostics
```

结果是 `demo/evaluation/self.summary.tsv` 和 `self.reads.tsv`。评测实际比对程序时，输入上面的 FASTQ，将 `--alignments` 替换成该程序输出的 SAM/BAM，真值输入保持相同。

## 2. 参考与模拟质量分布

准备待模拟基因组 FASTA 和对应的 GTF/GFF3 注释。FASTA 索引需要在同一目录准备好，例如 `genome.fa` 对应 `genome.fa.fai`。参考与注释应使用一致的组装版本及染色体命名。

从 [ART 官方发布页](https://www.niehs.nih.gov/research/resources/software/biostatistics/art) 解压分发包后，将 `ALIGNMARK_ART_PROFILE_DIR` 或 `--art-profile-dir` 指向其中的 `Illumina_profiles`。用 `--art-preset` 选择文件：

| 预设 | R1 文件 | R2 文件 |
| --- | --- | --- |
| `pe100-hs20` | `HiSeq2kL100R1.txt` | `HiSeq2kL100R2.txt` |
| `pe150-hs25`（默认） | `HiSeq2500L150R1.txt` | `HiSeq2500L150R2.txt` |
| `pe150-hs-xn` | `HiSeqXPCRfreeL150R1.txt` | `HiSeqXPCRfreeL150R2.txt` |
| `pe150-hs-xt` | `HiSeqXtruSeqL150R1.txt` | `HiSeqXtruSeqL150R2.txt` |

也可传入 `--art-r1-profile FILE --art-r2-profile FILE`。

## 3. 模拟设置

模拟先按注释构建 RNA 状态，再抽样分子片段、分子修饰和化学转换，最后加入测序错误并将读段投影回基因组生成真值。

| 选项 | 默认值与含义 |
| --- | --- |
| `--num-molecules` | `1000`；分子数，PE 每个分子生成一对读段 |
| `--seed` | `1` |
| `--layout` | `r2-only`；`pe` 为双端，R1 来自片段尾部的反向互补，R2 来自头部 |
| `--read-len` / `--insert-len` | `150` / `250`；片段短于读长时输出较短读段 |
| `--insert-model` | `fixed` |
| `--expression-model` | `uniform`；各转录本的 RNA 丰度相同 |
| `--conversion` | 不设置时只生成普通 RNA 的 `none` 分支 |
| `--conversion-rate` | `0.98`；未修饰源碱基的主转换概率 |
| `--modified-leak-rate` | `0`；已修饰源碱基仍发生主转换的概率 |
| `--uniform-modified-fraction` | `0`；源碱基的均一分子修饰概率 |
| `--truth-format` / `--write-read-truth` | `bam` / 关闭 |

转换方向按 RNA 的 5′→3′方向定义。例如负链 RNA 的 C2T 转换所在位置基因组 FASTA 上是 G。

`--secondary-conversion` 和 `--secondary-conversion-rate` 添加第二种转换，其来源碱基必须不同于主转换。修饰的保护作用于主转换。

RNA 丰度可选 `uniform`、`lognormal`、`table`；对数正态参数是 `--expression-lognormal-mu` 和 `--expression-lognormal-sigma`。片段长度可选 `fixed`、`lognormal`、`shifted-gamma`、`table`。其中 shifted-gamma 为 `round(offset + Gamma(shape, scale))`，截断到指定范围；默认参数为 offset=24、shape=2、scale=12、最短 25，最长为读长，可用 `--insert-gamma-*`、`--insert-min-len`、`--insert-max-len` 修改。表格设置见第 4 节。

默认替换错误概率来自每周期采样的 ART 质量值；插入/删除概率默认 R1 为 `0.00009/0.00011`，R2 为 `0.00015/0.00023`。用 `--ins-rate`、`--del-rate` 设置两端，用 `--ins-rate2`、`--del-rate2` 单独覆盖 R2。

`--substitution-rates 0,0.01,0.05` 可同时生成多组固定替换率分支，名称如 `a2g.suberr_0p01`；固定替换率也决定该分支的质量值。设为 0 不会关闭 indel，需要另加 `--ins-rate 0 --del-rate 0`。

## 4. RNA 丰度、片段长度和剪接状态表

相关表格是一个 Tab 分列文件。

### RNA 丰度

用 `--expression-model table --expression-table expression.tsv`：

```tsv
transcript_id	weight
tx1	12.5
tx2	0.8
```

`transcript_id` 应当唯一；权重有限且非负，遗漏转录本的权重为 0，保留的转录本中应至少一个权重为正。该表与剪接状态表允许省略表头，并忽略空行和以 `#` 开头的行。

权重代表 RNA 丰度。给定片段长度后，实际抽样权重还乘以 RNA 状态比例和该状态的有效片段起点数，因此相同丰度不等于相同读段数。

### 片段长度

用 `--insert-model table --insert-length-table insert_lengths.tsv`：

```tsv
length	weight
40	1023
45	1188
```

首行必须为 `length` 和 `weight`；长度为正整数，权重应有限且非负，总权重为正。用于拟合的片段长度应对应实际进入比对的文库。

### 显式指定剪接状态

用 `--splice-state-table splice_states.tsv`：

```tsv
transcript_id	isoform_id	fraction	intron_spliced_bits	transcribed_end1
tx1	retained_intron_2	0.10	1,0,1	.
tx1	nascent	0.15	0,0,0	1298456
```

- bit 按转录方向排列；`1` 表示剪除，`0` 表示保留。N 个内含子须有 N 个逗号分隔的 bit，单外显子转录本填 `.`。
- 同一转录本各状态比例之和不超过 1。没有显式 `mature` 行时，余量自动分给完全剪接的成熟状态；有显式 `mature` 行时，总和应为 1。
- 未列出的转录本保持成熟状态。`transcribed_end1` 是最后转录的基因组碱基，1-based；`.` 表示全长，截断方向跟随转录链。
- 保留的内含子进入模拟序列和真值块；读段跨过该区域时形成连续参考比对，不产生表示剪接的 `N`。

只需要简单背景保留模型时，用 `--intron-retention-rate P` 对每个分子的各内含子独立抽样。它与显式剪接状态表互斥。

## 5. 位点修饰与保护

可用 `build-panel` 生成位点表，再以同一转换方向传给 `simulate --sites`。以下命令使用自己的参考和已配置的 ART 质量分布文件：

```bash
alignmark build-panel \
  --genome genome.fa --annotation genes.gtf \
  --conversion A2G --num-sites 200 --p-modified 0.5 \
  --read-len 100 --output panel.tsv

alignmark simulate \
  --genome genome.fa --annotation genes.gtf \
  --out-dir run --prefix sample --num-molecules 10000 \
  --conversion A2G --conversion-rate 0.98 --sites panel.tsv \
  --layout r2-only --read-len 100 --insert-len 100 \
  --art-preset pe100-hs20 --write-read-truth
```

位点表首行必须与下例一致：

```tsv
chrom	pos1	strand	p_modified	region
chr1	1042	+	0.3	exon
chr1	2098	-	0.1	intron
```

`pos1` 是 1-based 基因组位置；`strand` 是 RNA 转录链，`p_modified` 是该位点在分子群体中的修饰概率，取值 [0,1]，`region` 为区域标签。位置、链和源碱基须对应选择的转换；同一位点可投影到包含它的多个成熟、IR 或新生状态，共用一个群体修饰概率。分子上的修饰状态独立抽样，而双端中的两端则共享该分子状态。

`--modification-prior plant|mammal` 按照一定的分布先验生成一系列位点，与显式位点表 `--sites` 互斥。内置预设以基序概率、区域位置包络和条件 Beta 分布生成外显子位点，所选位点的修饰率大于 0.1。A 源碱基使用 A 中心基序分类，其他源碱基使用汇总概率。

`--uniform-modified-fraction P` 为模拟 RNA 范围内的源碱基提供均一修饰背景，也覆盖实际保留或转录的非外显子区域。它可与先验组合；与显式位点表组合时，表内位点覆盖对应位置的背景概率。

有位点模型时会输出统一位点目录和实际分子计数。`--site-coverage N` 要求固定片段长度，为每个可投影且可靶向的位点安排 N 个覆盖它的 R2 插入，实际分子数取代 `--num-molecules`。

## 6. 分子标记

用 `--labeling-table labeling.tsv --labeling-channel primary`，配合 `--conversion T2C --conversion-rate 0.05` 可构造 SLAM-like 读段。表头及列顺序为：

```tsv
transcript_id	isoform_id	labeled_fraction
tx1	mature	0.4
tx1	pre	0.7
```

为每个实际抽样的转录本/状态提供一行，比例在 [0,1]。每个分子抽样一次标签，两端读段和所有输出分支共享。未标记分子的所选通道化学转换率为 0，其他通道及测序错误仍然有效；已标记分子也可能没有可观察转换。标签不改变 RNA 状态丰度和片段长度权重。

逐读段真值中的 `label_state` 为 0/1，无标记表时为 NA。汇总写入 `PREFIX.labeling.summary.tsv`。

## 7. 输出文件与分块

记 `PREFIX` 为 `--prefix`，`BRANCH` 为 `none`、`a2g` 等分支名。默认输出目录为 `alignmark_out`，默认前缀为 `sim`。

| 文件 | 内容或生成条件 |
| --- | --- |
| `PREFIX.BRANCH.R2.fastq.gz` | R2；始终生成 |
| `PREFIX.BRANCH.R1.fastq.gz` | R1；仅 PE |
| `PREFIX.BRANCH.truth.bam` | 坐标、链、CIGAR、序列和质量真值；`--truth-format sam` 改为 `.sam` |
| `PREFIX.BRANCH.truth.reads.tsv` | 逐读段的分子、转录本、位置、转换及错误计数；启用详细真值时生成 |
| `PREFIX.BRANCH.truth.sites.tsv` | 逐读段覆盖位点的分子状态、转换事件、观察碱基、query 位置和质量；同上 |
| `PREFIX.sites.catalog.tsv` | 位点目录及群体修饰概率；有位点模型时生成 |
| `PREFIX.sites.origins.tsv` | 位点到转录本/状态的投影；同上 |
| `PREFIX.truth.site_summary.tsv` | 各位点的分子数、修饰分子数和实际修饰比例；同上 |
| `PREFIX.states.summary.tsv` | RNA 状态抽样汇总；独立保留模型改按保留内含子数汇总 |
| `PREFIX.labeling.summary.tsv` | 各状态的标记/未标记分子数；提供标记表时生成 |
| `PREFIX.summary.json` | 模拟版本 `alignmark_version`、随机种子 `seed`、配置、计数和全部输出路径 |

`--write-read-truth` 开启详细真值。`--write-read-truth-through N` 只在起始分子编号不超过该范围的块开启详细真值；整块写出，不在块内截断。

`--block-molecules 10000` 每一万分子轮换文件，读段及块级汇总的前缀变为 `PREFIX.block_000001`、`PREFIX.block_000002` 等。分子编号连续，位点目录、总汇总和 JSON 仍用全局前缀。评测时选择同一块、同一输出分支对应的 FASTQ 和真值。

位点目录包含 `site_id chrom pos1 strand p_modified expected_unconverted region conversion`；`site_id` 为 `chrom:pos1:strand`。其中：

```text
expected_unconverted = p_modified × (1 - modified_leak_rate)
                     + (1 - p_modified) × (1 - conversion_rate)
```

它是测序错误加入前的主转换保留概率。群体概率 `p_modified` 与实际有限分子抽样得到的修饰比例应分别解读。

## 8. 比对评测

### 准备输入

需要以任意方式生成的待评 SAM/BAM。评测使用基因组坐标、读段名称、FLAG、CIGAR 和 MAPQ。文件按顺序读取，无需排序或 BAM 索引。BAM 文件名须以 `.bam` 结尾。文本 SAM 则也可通过 `--alignments -` 从标准输入读取。

| 参数 | 要求 |
| --- | --- |
| `--genome`、`--annotation` | 使用与真值一致的参考基因组和注释。待评结果须使用相同的基因组坐标系。 |
| `--truth-reads` | 逐读段 TSV，决定评测范围。模拟时用 `--write-read-truth` 生成。按固定列序读取，请保留原列序。 |
| `--truth-alignments` | 坐标真值 SAM/BAM。每个受评读段都须有对应记录。 |
| `--alignments` | 同一批读段的待评结果。参考序列名如带有统一后缀，可用 `--strip-rname-suffix` 去掉该后缀。 |

### 读段如何匹配

- 按 `(QNAME, mate)` 配对。保留读段原名。待评结果中缺失的读段按未找回计，只有待评文件中出现的额外读段不参与评分。
- FLAG 含 `0x40` 时记为 R1，其余记为 R2。评测假设 R1 与 RNA 方向相反，R2 与 RNA 同向。单独评测无配对标志的 R1 时，使用 `--truth-mate R1 --alignment-mate R1`。
- 跳过次要比对（`0x100`）和补充比对（`0x800`）。同一读段同一端有多条主记录时，取文件中第一条，再应用 MAPQ 阈值。因此，记录顺序可能影响结果。

### 汇总表

| 类别 | 判定对象 |
| --- | --- |
| `tx` | 比对块接触到的同链注释转录本集合 |
| `fx` | 比对块接触到的转录本外显子或内含子特征集合 |
| `don` / `acc` | 注释内含子的供体/受体端点，按转录链区分，两端独立评分 |
| `spl` | 同一条观测剪接连接的两端与同一注释内含子匹配 |

默认 `--junction-fuzz 5`。don/acc 单端误差各自不超过该值；spl 要求两端绝对误差之和不超过该值。例如误差 3+3 在 fuzz=5 时两端可分别命中，`spl` 不命中。

每条读段、每个类别，以来源转录本上的真值集合 T 和待评集合 F 计数：交集为 TP，T 中遗漏项为 FN。为避免把共享注释特征当作假阳性，真值比对还能支持的其他重叠转录本特征加入扩展真值集合 E。F 中超出 E 的项目计为 FP。

同一读段、同一类别有 k 个假阳性特征时，每个贡献 `1/k` 个 `FP` 和 1 个 `FP_raw`，所以加权 FP 总贡献为 1，原始贡献为 k。TP/FN 逐特征计数。

```text
precision = TP / (TP + FP)
recall    = TP / (TP + FN)
F1        = 2TP / (2TP + FP + FN)
```

`PREFIX.summary.tsv` 按类别、mate、转换次数和测序错误数分层，转换和测序错误计数均分为 0、1、2p（≥2）。`mq_fil=0` 为未加 MAPQ 阈值的结果，`mq_fil=1` 应用 `--min-mapq`（默认 20）；它是过滤标志，不是 MAPQ 值。分母为 0 时输出 `NaN`。

汇总时固定类别和 `mq_fil`，累加目标分层的 TP/FP/FN 后重算指标；不要混加两套 MAPQ 结果或平均各层 F1。`--write-counts` 输出按特征的 `PREFIX.counts.tsv`，`--write-read-diagnostics` 输出 `PREFIX.reads.tsv`。评测结果衡量注释特征恢复；未注释剪接位点 的分析见第 10 节。

## 9. 位点评测

`evaluate-site` 接收整理后的位点检测结果表（TSV）。必需列如下，可加其他列，列名匹配：

```tsv
site_id	p	coverage	called	eligibility	filter_status
chr1:1042:+	0.28	37	true	true	called
chr1:2098:-	0.03	12	false	true	tested_not_called
```

`p` 是检测程序估计的修饰比例（不是 P 值）；无估计可填 `NA`。`called` 为 `true|false`，由检测程序自己的显著性和过滤规则决定，alignmark 不从 p 重新判断。`coverage` 为该位点覆盖数；`eligibility` 记录是否可检验；未调用原因可用 `eligibility_failed` 或 `tested_not_called`。每个 site_id 只出现一次。

```bash
alignmark evaluate-site \
  --catalog run/sample.sites.catalog.tsv \
  --truth-counts run/sample.truth.site_summary.tsv \
  --calls caller.normalized.tsv \
  --negative-sites-total 100000 \
  --out-dir site_evaluation --prefix caller
```

100000 须替换为实际评测范围的阴性位点总数。真阳性定义为目录中 `p_modified > --call-min-ratio`（默认 0.1）；等于阈值归为阴性。检测结果中未收录在目录的位点也视为阴性。

`--negative-sites-total` 是固定评测范围内的完整阴性数，包含目录内阴性和目录之外的受评位点，不能只统计检测程序输出的行数。用它计算 `TN = negative_sites_total - FP`；TP/FP/FN 则由真值标签和 `called` 决定。

结果为 `PREFIX.metrics.tsv` 与 `PREFIX.statuses.tsv`，包括 precision、recall、经验 FDR=FP/(TP+FP)、混淆计数、未输出/零覆盖/未通过条件等状态；位点评测没有上述读段特征 FP 加权。零分母输出 `NA`。

可通过 `--truth-counts FILE1 FILE2 ...` 汇总互不重叠块的分子计数；不要同时提供全局汇总和组成它的各块，否则会重复累计。状态表同时给出群体概率、实际分子数、实际修饰比例 `sampled_truth_p` 和 `sampled_bias = p - sampled_truth_p`。

## 10. 剪接审计

```bash
alignmark audit-splice \
  --genome genome.fa --annotation genes.gtf \
  --truth-sam run/sample.a2g.truth.bam \
  --sam result.bam \
  --out-dir splice_audit --prefix sample
```

`--truth-sam` 和 `--sam` 均接受 SAM 或 BAM。可用 `--index-annotation FILE` 额外检查剪接位点是否收录在建索引时使用的注释中。省略时，`index_known` 一律为 `no`。

输出 `PREFIX.events.tsv` 和 `PREFIX.summary.tsv`，按 `true_positive`（匹配真值）、`wrong_junction`（有剪接真值但未匹配）、`spurious_on_unspliced_truth`（无剪接真值却报告 junction）、`missed_truth_junction`（遗漏真值），以及基序、注释与索引支持、内含子跨度和锚长分类。默认 MAPQ 下限为 0，剪接位点匹配容差为两端总误差不超过 5；可用 `--min-mapq`、`--junction-fuzz` 修改。
