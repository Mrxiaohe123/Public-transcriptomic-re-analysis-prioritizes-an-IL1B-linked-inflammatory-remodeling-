#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

base_dir <- "IL1B_NLRP3_MoM_多层公共数据整合"
count_file <- file.path(base_dir, "02_数据集审计", "GEO_cache", "GSE119331", "GSE119331_GeneCount.tsv.gz")
out_dir <- file.path(base_dir, "04_预分析结果")
report_dir <- file.path(base_dir, "09_预分析报告")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

raw_tbl <- fread(cmd = sprintf("gzip -dc %s", shQuote(count_file)))
count_cols <- grep("_GeneCount$", names(raw_tbl), value = TRUE)
counts <- as.matrix(raw_tbl[, ..count_cols])
rownames(counts) <- make.unique(raw_tbl$GeneID)
storage.mode(counts) <- "integer"

group <- factor(ifelse(grepl("^MoM_", count_cols), "MoM", "pTHA"), levels = c("pTHA", "MoM"))
coldata <- data.frame(row.names = count_cols, group = group)
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ group)
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
dds <- DESeq(dds, quiet = TRUE)
res <- as.data.table(results(dds, contrast = c("group", "MoM", "pTHA")), keep.rownames = "gene")

sig_up <- unique(res[!is.na(padj) & padj < 0.1 & log2FoldChange > 0, gene])
tested_genes <- unique(res$gene)
all_genes <- unique(make.unique(raw_tbl$GeneID))

gene_sets <- list(
  核心炎症轴 = c("IL1B", "NLRP3", "CASP1", "PYCARD", "IL18"),
  扩展焦亡相关 = c("IL1B", "NLRP3", "CASP1", "PYCARD", "IL18", "AIM2", "GSDMD", "GSDMB", "GZMA"),
  髓系支持集 = c("LST1", "TYROBP", "AIF1", "CSF1R", "SPI1"),
  先天感知集 = c("TLR2", "TLR4", "NOD2")
)

calc_overlap <- function(set_name, genes, background) {
  genes <- unique(genes)
  in_bg <- intersect(genes, background)
  overlap <- intersect(in_bg, sig_up)
  m <- length(sig_up)
  n <- length(background) - m
  k <- length(in_bg)
  x <- length(overlap)
  data.table(
    基因集 = set_name,
    background定义 = if (identical(background, tested_genes)) "DESeq2过滤后tested genes" else "GeneCount全部基因",
    background_gene_n = length(background),
    基因集gene_n = length(in_bg),
    overlap_n = x,
    overlap_genes = paste(overlap, collapse = ";"),
    p_value = phyper(q = x - 1, m = m, n = n, k = k, lower.tail = FALSE)
  )
}

out <- rbindlist(c(
  lapply(names(gene_sets), function(nm) calc_overlap(nm, gene_sets[[nm]], tested_genes)),
  lapply(names(gene_sets), function(nm) calc_overlap(nm, gene_sets[[nm]], all_genes))
))
out[, FDR := p.adjust(p_value, method = "BH")]

fwrite(out, file.path(out_dir, "候选基因集重叠检验.tsv"), sep = "\t")

writeLines(c(
  "# 报告4 候选轴与基因集边界报告",
  "",
  "## 统计设定",
  "",
  sprintf("- 主分析 background gene number 设为 DESeq2 过滤后的 tested genes：%s。", length(tested_genes)),
  sprintf("- 敏感性分析 background gene number 设为 GeneCount 全部基因：%s。", length(all_genes)),
  "- 显著上调集合定义为 `padj < 0.1` 且 `log2FoldChange > 0`。",
  "- 使用 hypergeometric / Fisher 等价框架进行 overlap test。",
  "",
  "## 边界说明",
  "",
  "- 本分析只用于衡量候选集在 discovery layer 上调基因中的集中程度。",
  "- 不将 overlap 结果表述为机制证明，也不将未显著的候选集视为被否定。"
), file.path(report_dir, "报告4_候选轴与基因集边界报告.md"))
