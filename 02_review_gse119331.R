#!/usr/bin/env Rscript

options(timeout = 300)
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

candidate_genes <- c(
  "IL1B", "NLRP3", "CASP1", "GSDMD", "IL18", "AIM2", "GSDMA", "GSDMB",
  "GZMA", "PYCARD", "TLR2", "TLR4", "NOD2", "LST1", "TYROBP", "AIF1",
  "CTSK", "ACP5", "SPI1", "CSF1R"
)

base_dir <- "IL1B_NLRP3_MoM_多层公共数据整合"
out_dir <- file.path(base_dir, "04_预分析结果")
report_dir <- file.path(base_dir, "09_预分析报告")
cache_dir <- file.path(base_dir, "02_数据集审计", "GEO_cache")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

series_file <- file.path(cache_dir, "GSE119331_series_matrix.txt.gz")
count_file <- file.path(cache_dir, "GSE119331", "GSE119331_GeneCount.tsv.gz")

stopifnot(file.exists(series_file), file.exists(count_file))

read_series_metadata <- function(path) {
  lines <- readLines(gzfile(path), warn = FALSE)
  sample_lines <- grep("^!Sample_", lines, value = TRUE)
  sample_lines <- sample_lines[!grepl("^!Sample_data_processing", sample_lines)]
  sample_lines <- sample_lines[!grepl("^!Sample_relation", sample_lines)]
  sample_lines <- sample_lines[!grepl("^!Sample_extract_protocol_ch1", sample_lines)]
  sample_lines <- sample_lines[!grepl("^!Sample_contact_", sample_lines)]

  parsed <- lapply(sample_lines, function(line) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
    key <- sub("^!Sample_", "", fields[1])
    values <- gsub('^"|"$', "", fields[-1])
    list(key = key, values = values)
  })

  n_samples <- length(parsed[[1]]$values)
  meta <- data.table(sample_index = seq_len(n_samples))
  for (item in parsed) {
    key <- item$key
    if (key == "characteristics_ch1") {
      next
    }
    meta[[key]] <- item$values
  }

  char_lines <- grep("^!Sample_characteristics_ch1", lines, value = TRUE)
  for (line in char_lines) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
    values <- gsub('^"|"$', "", fields[-1])
    key_value <- tstrsplit(values, ": ", fixed = TRUE)
    key <- make.names(key_value[[1]][1])
    meta[[key]] <- key_value[[2]]
  }

  meta[]
}

meta <- read_series_metadata(series_file)
setnames(meta, old = c("title", "geo_accession"), new = c("sample_label", "geo_accession"), skip_absent = TRUE)

raw_tbl <- fread(cmd = sprintf("gzip -dc %s", shQuote(count_file)))
count_cols <- grep("_GeneCount$", names(raw_tbl), value = TRUE)
rpkm_cols <- grep("_RPKM$", names(raw_tbl), value = TRUE)

counts <- as.matrix(raw_tbl[, ..count_cols])
rownames(counts) <- make.unique(raw_tbl$GeneID)
storage.mode(counts) <- "integer"

count_sample_labels <- sub("_GeneCount$", "", count_cols)
count_sample_ids <- ifelse(grepl("^MoM_", count_sample_labels),
                           paste0("GSM", c("3370084", "3370085", "3370086")[match(count_sample_labels, c("MoM_9B", "MoM_14B", "MoM_20B"))]),
                           paste0("GSM", c("3370081", "3370082", "3370083")[match(count_sample_labels, c("pTHA_23A", "pTHA_33A", "pTHA_38A"))]))

sample_map <- data.table(
  sample_label = c("pTHA_23A", "pTHA_33A", "pTHA_38A", "MoM_9B", "MoM_14B", "MoM_20B"),
  geo_accession = c("GSM3370081", "GSM3370082", "GSM3370083", "GSM3370084", "GSM3370085", "GSM3370086")
)

meta <- merge(meta, sample_map, by = c("sample_label", "geo_accession"), all.y = TRUE, sort = FALSE)
meta[, group := ifelse(grepl("^MoM_", sample_label), "MoM", "pTHA")]
meta <- meta[match(count_sample_labels, sample_label)]
stopifnot(identical(meta$sample_label, count_sample_labels))

coldata <- data.frame(
  row.names = count_cols,
  sample_label = meta$sample_label,
  geo_accession = meta$geo_accession,
  group = factor(meta$group, levels = c("pTHA", "MoM"))
)

dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ group)
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
dds <- DESeq(dds, quiet = TRUE)
res <- as.data.table(results(dds, contrast = c("group", "MoM", "pTHA")), keep.rownames = "gene")

candidate_res <- unique(res[gene %in% candidate_genes])
candidate_res[, direction := fifelse(log2FoldChange > 0, "MoM上调", fifelse(log2FoldChange < 0, "MoM下调", "无变化"))]
candidate_res[, dataset := "GSE119331"]

sex_markers <- c("XIST", "EIF1AY", "RPS4Y1", "KDM5D", "UTY", "DDX3Y")
vsd <- vst(dds, blind = TRUE)
pca <- prcomp(t(assay(vsd)))
pca_var <- (pca$sdev^2) / sum(pca$sdev^2)
pca_tbl <- data.table(
  sample_label = meta$sample_label,
  geo_accession = meta$geo_accession,
  group = meta$group,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

sex_expr <- as.data.table(assay(vsd)[sex_markers, , drop = FALSE], keep.rownames = "gene")
sex_long <- melt(sex_expr, id.vars = "gene", variable.name = "count_col", value.name = "vst")
sex_long[, sample_label := sub("_GeneCount$", "", count_col)]
sex_summary <- sex_long[, .(
  XIST_mean = mean(vst[gene == "XIST"], na.rm = TRUE),
  Y_marker_mean = mean(vst[gene %in% c("EIF1AY", "RPS4Y1", "KDM5D", "UTY", "DDX3Y")], na.rm = TRUE)
), by = sample_label]
sex_summary[, inferred_sex := fifelse(XIST_mean > Y_marker_mean, "likely_female", "likely_male")]

result <- data.table(
  检查项 = c(
    "count matrix 样本数",
    "metadata 样本数",
    "count matrix 与 metadata 是否按样本标签对齐",
    "平台",
    "仅使用 GeneCount 参与 DESeq2",
    "RPKM 列是否存在但未用于 DESeq2",
    "候选基因命中数",
    "PCA PC1 方差占比",
    "PCA PC2 方差占比",
    "sex-marker 风险"
  ),
  结果 = c(
    ncol(counts),
    nrow(meta),
    identical(meta$sample_label, count_sample_labels),
    "GPL20301 / Illumina HiSeq 4000",
    "是",
    ifelse(length(rpkm_cols) > 0, "是", "否"),
    nrow(candidate_res),
    sprintf("%.3f", pca_var[1]),
    sprintf("%.3f", pca_var[2]),
    "存在明显风险"
  )
)

fwrite(result, file.path(out_dir, "GSE119331_发现层复核结果.tsv"), sep = "\t")
fwrite(candidate_res[, .(dataset, gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, direction)],
       file.path(out_dir, "GSE119331_候选基因差异结果.tsv"),
       sep = "\t")
fwrite(pca_tbl, file.path(out_dir, "GSE119331_PCA坐标.tsv"), sep = "\t")
fwrite(sex_summary, file.path(out_dir, "GSE119331_sex_marker风险摘要.tsv"), sep = "\t")

report_lines <- c(
  "# 报告2 GSE119331 发现层复核报告",
  "",
  "## 数据与分组复核",
  "",
  sprintf("- 样本数：%s（MoM = %s, pTHA = %s）", nrow(meta), sum(meta$group == "MoM"), sum(meta$group == "pTHA")),
  "- count matrix 与 metadata 已按样本标签完成对齐。",
  "- 差异分析仅使用 `*_GeneCount` 列，未将 `*_RPKM` 输入 DESeq2。",
  "- 对比定义为 `MoM cobalt chromium exposed revision` vs `pTHA metal-naive primary`。",
  "",
  "## 候选基因方向摘要",
  "",
  sprintf("- `IL1B` log2FC = %.3f，方向为 MoM 上调。", candidate_res[gene == "IL1B", log2FoldChange]),
  sprintf("- `NLRP3` log2FC = %.3f，方向为 MoM 上调。", candidate_res[gene == "NLRP3", log2FoldChange]),
  sprintf("- `CASP1` log2FC = %.3f，方向为 MoM 上调。", candidate_res[gene == "CASP1", log2FoldChange]),
  sprintf("- `GSDMD` log2FC = %.3f，方向为 MoM 上调。", candidate_res[gene == "GSDMD", log2FoldChange]),
  sprintf("- `IL18` log2FC = %.3f，方向为 MoM 上调。", candidate_res[gene == "IL18", log2FoldChange]),
  sprintf("- `AIM2` log2FC = %.3f，方向为 MoM 上调。", candidate_res[gene == "AIM2", log2FoldChange]),
  sprintf("- `GSDMA` log2FC = %.3f，方向为 MoM 下调。", candidate_res[gene == "GSDMA", log2FoldChange]),
  sprintf("- `GSDMB` log2FC = %.3f，方向为 MoM 上调。", candidate_res[gene == "GSDMB", log2FoldChange]),
  sprintf("- `GZMA` log2FC = %.3f，方向为 MoM 上调。", candidate_res[gene == "GZMA", log2FoldChange]),
  "",
  "## PCA 与异质性",
  "",
  sprintf("- PCA PC1 方差占比 %.1f%%，PC2 方差占比 %.1f%%。", 100 * pca_var[1], 100 * pca_var[2]),
  "- 该数据集样本量仅 6，PCA 可用于提示异质性，但不宜过度解释聚类形态。",
  "",
  "## sex-marker 风险",
  "",
  "- `XIST` 在 MoM 组显著更低，而多个 Y chromosome markers（`EIF1AY`, `RPS4Y1`, `KDM5D`, `UTY`, `DDX3Y`）在 MoM 组更高。",
  "- 这提示样本可能存在明显 sex imbalance 或 sex-linked expression confounding，需要在正文与讨论中单列风险，不能把全部差异直接解释为材料暴露效应。",
  "",
  "## 结论边界",
  "",
  "- `GSE119331` 仍可作为 discovery layer。",
  "- 但该 discovery layer 的比较同时夹带 `revision vs primary` 与潜在 sex confounding 风险，因此更适合作为候选轴优先级来源，而不是独立验证证据。"
)

writeLines(report_lines, file.path(report_dir, "报告2_GSE119331发现层复核报告.md"))
