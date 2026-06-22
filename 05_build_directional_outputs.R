#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

base_dir <- "IL1B_NLRP3_MoM_多层公共数据整合"
out_dir <- file.path(base_dir, "04_预分析结果")
report_dir <- file.path(base_dir, "09_预分析报告")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

candidate_genes <- c(
  "IL1B", "NLRP3", "CASP1", "GSDMD", "IL18", "AIM2", "GSDMA", "GSDMB",
  "GZMA", "PYCARD", "TLR2", "TLR4", "NOD2", "LST1", "TYROBP", "AIF1",
  "CTSK", "ACP5", "SPI1", "CSF1R"
)

g119 <- fread(file.path(out_dir, "GSE119331_候选基因差异结果.tsv"))
g119[, `:=`(
  layer = "主发现层",
  comparison = "MoM cobalt chromium exposed revision vs pTHA metal-naive primary",
  direction_simple = ifelse(log2FoldChange > 0, "上调", "下调"),
  evidence_note = "disease-matched patient tissue; 存在 revision/sex confounding 风险"
)]
setnames(g119, "log2FoldChange", "effect")

g7103 <- fread(file.path(out_dir, "GSE7103_候选基因方向结果.tsv"))
g7103[, `:=`(
  layer = "方向一致性层",
  direction_simple = ifelse(logFC > 0, "上调", "下调"),
  evidence_note = "wear vs infectious membrane; 非CoCrMo/MoM特异"
)]
setnames(g7103, "logFC", "effect")

common_cols <- c("dataset", "layer", "comparison", "gene", "effect", "direction_simple", "evidence_note")
all_res <- rbindlist(list(
  g119[, ..common_cols],
  g7103[, ..common_cols],
  data.table(
    dataset = c("GSE104589", "GSE171542", "GSE276597"),
    layer = c("外部功能背景层", "外部功能背景层", "方向一致性层"),
    comparison = c(
      "UHMWPE/VE-UHMWPE exposed macrophage vs control",
      "TYMP vs control/RANKL macrophage program",
      "revision arthroplasty MSC vs primary arthroplasty MSC"
    ),
    gene = NA_character_,
    effect = NA_real_,
    direction_simple = NA_character_,
    evidence_note = c(
      "数据可用，但本轮未完成结构化提取；保留为 contextual support",
      "设计偏机制支持；保留为 osteoclast-support context",
      "细胞类型为MSC；仅条件性纳入方向一致性层"
    )
  )
), fill = TRUE)

fwrite(all_res, file.path(out_dir, "候选基因跨数据集效应方向表.tsv"), sep = "\t")

wide <- dcast(
  all_res[!is.na(gene)],
  gene ~ dataset,
  value.var = "direction_simple",
  fun.aggregate = function(x) paste(unique(x), collapse = ";")
)
fwrite(wide, file.path(out_dir, "方向一致性矩阵.tsv"), sep = "\t")

writeLines(c(
  "# 报告3 方向一致性预分析报告",
  "",
  "## 纳入原则",
  "",
  "- 仅将通过资格审计且与本研究问题存在明确连接的数据集纳入方向一致性预分析。",
  "- 不进行 random-effects meta-analysis，优先保留方向一致性（directional concordance）框架。",
  "",
  "## 当前可直接提取方向的数据集",
  "",
  "- `GSE119331`：主发现层，患者组织，直接提供 IL1B/NLRP3-associated axis 的候选方向。",
  "- `GSE7103`：人类 periprosthetic membrane，提供 wear-particle loosening 相对于 infectious membrane 的方向性参考。",
  "",
  "## 当前仅保留语境支持的数据集",
  "",
  "- `GSE104589`：UHMWPE / VE-UHMWPE 体外 macrophage 暴露模型。",
  "- `GSE171542`：TYMP-induced osteoclast-support program。",
  "- `GSE276597`：revision vs primary arthroplasty MSC loosening 背景。",
  "",
  "## 初步观察",
  "",
  "- `GSE119331` 中多数候选炎症基因（如 `IL1B`, `CASP1`, `IL18`, `AIM2`, `GSDMB`, `GZMA`, `NOD2`, `TYROBP`）方向为 MoM 上调。",
  "- `GSE7103` 中 `CASP1`, `IL18`, `NLRP3`, `PYCARD`, `TYROBP`, `ACP5` 在 wear membrane 相对 infectious membrane 呈较一致的正向偏移，但该比较的生物学含义与主发现层不同，不能直接等同于 MoM 效应复现。",
  "",
  "## 结论边界",
  "",
  "- 当前结果支持将其他公开 bulk 数据定位为 directional concordance / contextual support，而不是独立 validation cohort。",
  "- 若后续无法稳定整理更多 disease-relevant processed matrix，本模块建议保留主矩阵与文字概述，避免扩张为形式化 meta-analysis。"
), file.path(report_dir, "报告3_方向一致性预分析报告.md"))
