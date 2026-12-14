# alignmark

alignmark 用已知真值评测 RNA 读段的比对结果。待评测的 SAM/BAM 可以由任意流程生成。

## 评测方法

准备同一批读段的逐读段真值表、坐标真值，以及对应的参考基因组和注释：

```bash
alignmark evaluate \
  --genome genome.fa --annotation genes.gtf \
  --truth-reads sample.a2g.truth.reads.tsv \
  --truth-alignments sample.a2g.truth.bam \
  --alignments result.bam \
  --out-dir evaluation --prefix sample
```

查看 `evaluation/sample.summary.tsv` 中转录本、外显子和内含子、剪接端点及完整剪接位点对的精确率、召回率与 F1。读段名称、链方向和汇总方法见[使用方法第 8 节](USAGE.md#8-比对评测)。

## 命令

| 任务 | 命令 | 主要输入 |
| --- | --- | --- |
| 评测比对结果 | `evaluate` | 待评 SAM/BAM、逐读段真值表、坐标真值 |
| 检查剪接位点错误 | `audit-splice` | 待评 SAM/BAM 和坐标真值 |
| 评测修饰位点检测结果 | `evaluate-site` | 位点目录、检测结果表、阴性位点总数 |
| 生成 FASTQ 和真值 | `simulate` | 参考基因组、注释、质量分布文件 |
| 抽样生成修饰位点表 | `build-panel` | 参考基因组、注释、转换方向 |

没有现成真值时，可先运行[完整示例](USAGE.md#1-先跑一个完整小例子)。模拟支持成熟 RNA、内含子保留、新生 RNA 前缀和 12 种单碱基转换方向。用于 `evaluate` 时，模拟阶段须加 `--write-read-truth`。

## 编译与安装

准备好 Rust、C/C++ 编译工具链、CMake、pkg-config 和 libclang。相关依赖需要相应的压缩、TLS 和网络库开发环境。

运行：

```bash
cargo build --release --locked -p alignmark
export PATH="$PWD/target/release:$PATH"
alignmark --version
alignmark --help
```

也可安装到 Cargo 的二进制目录：

```bash
cargo install --path crates/alignmark --locked
```

模拟需要质量分布文件。可从 [ART 官方发布页](https://www.niehs.nih.gov/research/resources/software/biostatistics/art) 获取分发包，解压后使用其中的 `Illumina_profiles` 目录。因为相关许可证问题，有关文件不随包附带：

```bash
export ALIGNMARK_ART_PROFILE_DIR=/path/to/ART/Illumina_profiles
```

本程序只需要相关的质量分布文件，不会执行 ART 本身。

## 使用方法

[USAGE.md](USAGE.md) 包含相关的使用方法信息。

各命令的全部选项可通过 `alignmark COMMAND --help` 查看。


## 许可与引用

本仓库使用 [MIT 许可证](LICENSE)。软件引用信息见 [CITATION.cff](CITATION.cff)。

随仓库发布的 `annotate_lib` 子集用于读取参考序列与注释。权利人（也是本项目作者）已将该子集按本仓库 MIT 许可证授权。
