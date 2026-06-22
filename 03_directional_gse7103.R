#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(hgu133a.db)
  library(AnnotationDbi)
})

candidate_genes <- c(
  "IL1B", "NLRP3", "CASP1", "GSDMD", "IL18", "AIM2", "GSDMA", "GSDMB",
  "GZMA", "PYCARD", "TLR2", "TLR4", "NOD2", "LST1", "TYROBP", "AIF1",
  "CTSK", "ACP5", "SPI1", "CSF1R"
)

base_dir <- "IL1B_NLRP3_MoM_多层公共数据整合"
path <- file.path(base_dir, "02_数据集审计", "GEO_cache", "GSE7103_series_matrix.txt.gz")
out_dir <- file.path(base_dir, "04_预分析结果")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

z <- readLines(gzfile(path), warn = FALSE)
title_line <- z[grep("^!Sample_title", z)]
titles <- strsplit(sub("^!Sample_title\t", "", title_line), "\t", fixed = TRUE)[[1]]
titles <- gsub('^"|"$', "", titles)
groups <- ifelse(grepl("wear", titles, ignore.case = TRUE), "wear", "infectious")

b <- match("!series_matrix_table_begin", z)
e <- match("!series_matrix_table_end", z)
tab <- fread(text = paste(z[(b + 1):(e - 1)], collapse = "\n"))
expr <- as.matrix(tab[, -1])
rownames(expr) <- tab[[1]]
colnames(expr) <- titles

design <- model.matrix(~0 + factor(groups))
colnames(design) <- c("infectious", "wear")
fit <- lmFit(expr, design)
fit2 <- eBayes(contrasts.fit(fit, makeContrasts(wear - infectious, levels = design)))

tt <- as.data.table(topTable(fit2, number = Inf, sort.by = "none"), keep.rownames = "probe")
tt[, gene := mapIds(hgu133a.db, keys = probe, column = "SYMBOL", keytype = "PROBEID", multiVals = "first")]
tt <- tt[!is.na(gene)]
tt <- tt[!duplicated(gene)]
res <- tt[gene %in% candidate_genes]
res[, dataset := "GSE7103"]
res[, comparison := "wear-particle membrane vs infectious membrane"]
res[, direction := fifelse(logFC > 0, "wear高于infectious", fifelse(logFC < 0, "wear低于infectious", "无变化"))]

fwrite(
  res[, .(dataset, comparison, gene, logFC, AveExpr, t, P.Value, adj.P.Val, direction)],
  file.path(out_dir, "GSE7103_候选基因方向结果.tsv"),
  sep = "\t"
)
