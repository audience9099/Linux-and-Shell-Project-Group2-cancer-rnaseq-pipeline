# 肺腺癌转录组差异表达分析流程 / LUAD RNA-seq Differential Expression Pipeline

[![Snakemake](https://img.shields.io/badge/Snakemake-≥7.32-419488?logo=python)](https://snakemake.github.io/)
[![Conda](https://img.shields.io/badge/Conda-environment-43B02A?logo=anaconda)](https://docs.conda.io/)
[![R](https://img.shields.io/badge/R-≥4.2-276DC3?logo=r)](https://www.r-project.org/)
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

---

## 项目简介 / Overview

本项目构建了一套基于 Snakemake 的自动化 RNA-seq 差异表达分析流程，用于分析肺腺癌（LUAD）肿瘤组织与癌旁正常组织的转录组差异。流程涵盖从 SRA 原始数据下载到 GO/KEGG 功能富集分析的全过程，所有依赖通过 Conda 管理，确保可复现性。

This is a Snakemake-based automated RNA-seq pipeline for differential expression analysis of lung adenocarcinoma (LUAD) tumor vs adjacent normal tissue. It goes from raw SRA download all the way to GO/KEGG enrichment, with all dependencies managed by Conda.

### 分析流程概览 / Pipeline Overview

```
SRA下载 → fastp质控 → STAR比对 → featureCounts定量 → DESeq2差异分析 → clusterProfiler富集
    │           │            │               │                │                 │
fasterq-dump  FastQC+     sorted BAMs    gene counts      DEGs + 图表      GO/KEGG
             MultiQC                      matrix        (PCA,火山图,      (气泡图,
                                                       热图,MA图)       网络图)
```

### 数据集 / Dataset

| 项目 | 信息 |
|------|------|
| BioProject | [PRJNA257515](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA257515) |
| 物种 / Species | *Homo sapiens* (GRCh38) |
| 样本 / Samples | 4对配对样本（肿瘤+癌旁）= 8个 / 4 pairs (Tumor + Adjacent Normal) |
| 测序平台 / Platform | Illumina HiSeq 2000/2500 (paired-end) |

---

## 快速开始 / Quick Start

### 1. 克隆仓库 / Clone

```bash
git clone https://github.com/qhzhao/cancer-rnaseq-pipeline.git
cd cancer-rnaseq-pipeline
```

### 2. 配置Conda环境 / Setup Environment

```bash
conda env create -f environment.yml
conda activate cancer_rnaseq
```

### 3. 修改配置（可选） / Configure

按需修改 `config.yaml` 中的参数：
- SRA accession 编号
- 参考基因组下载地址
- QC/比对阈值
- DEG 筛选标准（p值、log2FC）

Edit `config.yaml` to adjust SRA IDs, reference URLs, QC/alignment thresholds, or DEG cutoffs.

### 4. 运行流程 / Run

```bash
# 预演（不实际运行，只检查依赖）
snakemake -n

# 全流程运行
snakemake --cores 16

# 单独运行某个规则
snakemake --cores 8 deseq2_analysis

# 生成 DAG 流程图
snakemake --dag | dot -Tpdf > workflow_dag.pdf

# 强制重跑
snakemake --cores 16 --forceall

# 清理结果文件
snakemake clean
```

### 5. 输出文件结构 / Expected Outputs

```
results/
├── fastqc_raw/              # 原始reads质控报告
├── fastqc_trimmed/          # 修剪后reads质控报告
├── trimmed/                 # 修剪后的FASTQ + fastp报告
├── aligned/                 # STAR比对结果 (sorted BAM)
├── counts/                  # featureCounts 基因计数矩阵
├── multiqc/                 # MultiQC汇总报告
├── deseq2/                  # DESeq2结果与图表
│   ├── DESeq2_results.tsv           # 全部基因差异分析结果
│   ├── DESeq2_significant_genes.tsv # 显著差异基因
│   ├── normalized_counts.tsv        # 标准化counts
│   ├── PCA_plot.pdf                 # PCA图
│   ├── volcano_plot.pdf             # 火山图
│   ├── heatmap_top50.pdf            # Top50热图
│   ├── MA_plot.pdf                  # MA图
│   └── sample_distance_heatmap.pdf  # 样本距离热图
└── enrichment/              # 富集分析结果
    ├── GO_enrichment.tsv
    ├── KEGG_enrichment.tsv
    ├── GO_dotplot.pdf
    ├── KEGG_dotplot.pdf
    ├── GO_network.pdf
    └── enrichment_report.html
```

---

## 流程模块 / Workflow Modules

| 步骤 / Step | 工具 / Tool | 说明 / Description |
|:---|:---|:---|
| 1. 数据获取 | SRA Toolkit (`prefetch` + `fasterq-dump`) | 下载SRA并转为FASTQ |
| 2. 原始QC | FastQC | 原始reads质量评估 |
| 3. 修剪 | fastp | 去接头、去低质量碱基、去poly-G |
| 4. 修剪后QC | FastQC + MultiQC | 汇总所有质控指标 |
| 5. 比对 | STAR | 剪接感知比对到GRCh38 |
| 6. 定量 | featureCounts | 基因水平reads计数 |
| 7. 差异分析 | DESeq2 (with apeglm) | 负二项模型，差异基因筛选 |
| 8. 功能富集 | clusterProfiler | GO BP + KEGG pathway 富集 |

---

## 仓库文件结构 / Repository Structure

```
.
├── README.md                 # 本文件 / This file
├── SUBMISSION.md             # 提交清单与说明 / Submission checklist
├── .gitignore                # Git忽略规则
├── environment.yml           # Conda环境配置
├── config.yaml               # 流程参数配置
├── Snakefile                 # Snakemake主流程
├── scripts/
│   ├── download_data.sh      # SRA下载辅助脚本
│   ├── deseq2_analysis.R     # DESeq2差异表达分析
│   └── enrichment_analysis.R # GO/KEGG富集分析
├── data/                     # 原始FASTQ数据（git不跟踪）
├── reference/                # 参考基因组与索引
├── results/                  # 所有流程输出
└── report/
    └── report.md             # 项目报告全文
```

---

## 依赖环境 / Requirements

| 软件 | 版本 | 用途 |
|------|------|------|
| Snakemake | ≥7.32 | 工作流管理 |
| fastp | ≥0.23 | Reads修剪与QC |
| FastQC | ≥0.12 | Reads质量评估 |
| STAR | ≥2.7.11a | 剪接感知比对 |
| featureCounts | ≥2.0.6 | 基因定量 |
| DESeq2 | ≥1.38 | 差异表达分析 |
| clusterProfiler | ≥4.6 | GO/KEGG富集分析 |
| MultiQC | ≥1.14 | QC报告汇总 |

所有依赖在 `environment.yml` 中声明，通过 Conda 一键安装。

All dependencies are in `environment.yml`, installed automatically via Conda.

---

## 分工声明 / Division of Work

| 工作环节 | 赵奇昊 | 何有为 |
|:---|:---|:---|
| 数据收集 | SRA检索筛选，编写下载脚本 | 验证样本配对，测试下载流程 |
| 环境搭建 | Conda环境配置，解决版本冲突 | 多平台测试，补充R包依赖 |
| Snakemake流程 | 整体架构，QC/STAR/MultiQC规则 | featureCounts/DESeq2/富集规则 |
| R脚本编写 | DESeq2分析、PCA、火山图、热图 | GO/KEGG富集、气泡图、网络图 |
| 报告撰写 | 前言、方法、讨论、结论、流程图 | 摘要、结果、参考文献、附录 |
| GitHub管理 | 仓库创建、README、版本管理 | 代码审查、流程测试 |
| AI协同反思 | Snakemake调试中的AI使用经验 | R代码幻觉风险与验证策略 |

详见报告中的分工声明页。详见 `report/report.md` 及 `SUBMISSION.md`。

---

## 引用 / Citation

- **DESeq2**: Love, M.I., Huber, W., Anders, S. (2014). *Genome Biology*, 15:550.
- **STAR**: Dobin, A. et al. (2013). *Bioinformatics*, 29(1):15-21.
- **clusterProfiler**: Wu, T. et al. (2021). *The Innovation*, 2(3):100141.
- **fastp**: Chen, S. et al. (2018). *Bioinformatics*, 34(17):i884-i890.
- **featureCounts**: Liao, Y., Smyth, G.K., Shi, W. (2014). *Bioinformatics*, 30(7):923-930.

---

## 作者 / Authors

- **赵奇昊** — 上海交通大学生命科学技术学院
- **何有为** — 上海交通大学生命科学技术学院

---

*本项目为生物信息学课程作业，仅供学习交流使用。*

*This project is a bioinformatics course assignment for educational purposes.*
