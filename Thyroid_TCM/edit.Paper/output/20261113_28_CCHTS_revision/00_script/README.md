# 00_script — 文章分析代码汇总

本文件夹汇总了本研究（MPS-CCHTS-2026-18）涉及数据分析的全部代码，按分析流程分组。
每个文件均复制自对应日期的支持文件夹（原文件保留未动），文件名为便于识别加了前缀。
配套数据文件（表达矩阵、中间 CSV 等）仍存放在原始分析目录（见"原始位置"列）。

## 分析流程总览

GEO 数据下载 → 配对 limma 差异表达 + 候选集 Fisher 富集检验 → 独立复核/统计审计 →
跨队列验证（GSE33630）→ 图形生成 → 终稿数值审计。

## 1. GSE60542（比利时/法国队列，24 对）

| 文件 | 原始位置 | 作用 |
|---|---|---|
| GSE60542_16_download_chunks.py | 20261024_25_transcriptome_validation/ | 分块下载 GEO 原始数据 |
| GSE60542_17_resume_missing.py | 同上 | 断点续传缺失分块 |
| GSE60542_18_finalize_download.py | 同上 | 下载完整性校验与收尾 |
| GSE60542_01_run_analysis.R | 同上 | 核心分析：探针注释、配对 limma 模型、BH 校正、候选集 2×2 Fisher 检验、GO/KEGG 富集（R 4.3.1 + limma 3.58.1 + clusterProfiler） |
| GSE60542_25_make_figure5.py | 同上 | 生成正文 Figure 4（火山图 + 森林图） |
| GSE60542_28_reviewer_check.py | 同上 | 独立数值复核脚本 |

## 2. GSE33630（切尔诺贝利组织库队列，44 对）

| 文件 | 原始位置 | 作用 |
|---|---|---|
| GSE33630_01_download.py | 20261025_25_independent_cohort/ | GEO 数据下载 |
| GSE33630_04_metadata.py | 同上 | 临床注释与样本元数据整理 |
| GSE33630_07_download_verified.py | 同上 | 下载核对 |
| GSE33630_09_run_paired_analysis.R | 同上 | 配对 limma 差异表达 + 候选集富集 + 暴露分层分析 |
| GSE33630_12_review_results.py | 同上 | 结果独立复核 |
| GSE33630_15_make_replication_figure.py | 同上 | 生成补充图 S3 |

## 3. 统计审计与复核（只读，不改分析输入）

| 文件 | 原始位置 | 作用 |
|---|---|---|
| audit_20261023_recheck.py | 20261023_03_support/ | 早期结果审计与描述性图重绘 |
| audit_20261024_recheck.py | 20261024_03_support/ | 结果复核 |
| audit_20261024_statistical_audit.py | 20261024_06_support/ | 统计审计 |
| audit_20261027_final.py | 20261027_26_latest_submission/10_editable_sources/ | 终稿只读审计：重算 Fisher 检验/比值比/精确 CI、跨队列重复计数、经 Europe PMC 核验全部参考文献元数据 |

## 4. 本次修回新增

| 文件 | 原始位置 | 作用 |
|---|---|---|
| revision_20_rebuild_figures.py | 20261113_28_CCHTS_revision/03_figure_source_files/scripts/ | 按源数据重建 Figures 2/3/4 与 S1 矢量图并汇编可编辑 PPTX |

## 说明

- 图形摘要与 Figure 1 的矢量源文件为 Graphviz 格式，见
  `03_figure_source_files/scripts/Figure_1_workflow.gv` 与 `Graphical_Abstract.gv`（纯文本、可直接编辑）。
- 未收录的脚本（如 `00_build_latest_package.py`、`30_format_documents.py`、`24_make_chinese_review.py` 等）
  属于 Word 文档/投稿包组装工具，不涉及数据分析。
- 历史审计结果（JSON/CSV/Markdown 报告）保存在各自原始文件夹，本文件夹仅收代码。
