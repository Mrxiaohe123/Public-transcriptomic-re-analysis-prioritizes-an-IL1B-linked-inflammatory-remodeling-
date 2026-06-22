#!/usr/bin/env Rscript

options(timeout = 300)
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

base_dir <- "IL1B_NLRP3_MoM_多层公共数据整合"
cache_dir <- file.path(base_dir, "02_数据集审计", "GEO_cache")
out_dir <- file.path(base_dir, "12_P0修复")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

series_file <- file.path(cache_dir, "GSE119331_series_matrix.txt.gz")
count_file <- file.path(cache_dir, "GSE119331", "GSE119331_GeneCount.tsv.gz")
stopifnot(file.exists(series_file), file.exists(count_file))

candidate_genes <- c("IL1B", "NLRP3", "CASP1", "GSDMD", "IL18", "AIM2")
sex_markers <- c("XIST", "RPS4Y1", "UTY", "DDX3Y", "KDM5D", "EIF1AY")
highlight_axis <- c(candidate_genes, "PYCARD", "TLR2", "TLR4", "NOD2", "LST1", "TYROBP", "AIF1", "CTSK", "ACP5", "SPI1", "CSF1R")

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
    if (key == "characteristics_ch1") next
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
counts <- as.matrix(raw_tbl[, ..count_cols])
rownames(counts) <- make.unique(raw_tbl$GeneID)
storage.mode(counts) <- "integer"

sample_map <- data.table(
  sample_label = c("pTHA_23A", "pTHA_33A", "pTHA_38A", "MoM_9B", "MoM_14B", "MoM_20B"),
  geo_accession = c("GSM3370081", "GSM3370082", "GSM3370083", "GSM3370084", "GSM3370085", "GSM3370086")
)
meta <- merge(meta, sample_map, by = c("sample_label", "geo_accession"), all.y = TRUE, sort = FALSE)
meta[, group := ifelse(grepl("^MoM_", sample_label), "MoM", "pTHA")]
count_sample_labels <- sub("_GeneCount$", "", count_cols)
meta <- meta[match(count_sample_labels, sample_label)]
stopifnot(identical(meta$sample_label, count_sample_labels))

coldata <- data.frame(
  row.names = count_cols,
  sample = meta$sample_label,
  geo_accession = meta$geo_accession,
  group = factor(meta$group, levels = c("pTHA", "MoM"))
)

dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ group)
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
dds <- DESeq(dds, quiet = TRUE)

res <- as.data.table(results(dds, contrast = c("group", "MoM", "pTHA")), keep.rownames = "gene")
fwrite(
  res[, .(gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj)],
  file.path(out_dir, "GSE119331_all_DESeq2_results.tsv"),
  sep = "\t"
)

norm_counts <- counts(dds, normalized = TRUE)
norm_dt <- as.data.table(norm_counts, keep.rownames = "gene")
setnames(norm_dt, old = names(norm_dt)[-1], new = meta$sample_label)
fwrite(norm_dt, file.path(out_dir, "GSE119331_normalized_counts.tsv"), sep = "\t")

vsd <- vst(dds, blind = TRUE)
vst_dt <- as.data.table(assay(vsd), keep.rownames = "gene")
setnames(vst_dt, old = names(vst_dt)[-1], new = meta$sample_label)
fwrite(vst_dt, file.path(out_dir, "GSE119331_vst_expression.tsv"), sep = "\t")

selected_genes <- unique(c(candidate_genes, sex_markers))
selected_genes <- selected_genes[selected_genes %in% rownames(norm_counts)]

norm_sel <- as.data.table(norm_counts[selected_genes, , drop = FALSE], keep.rownames = "gene")
setnames(norm_sel, old = names(norm_sel)[-1], new = meta$sample_label)
norm_long <- melt(norm_sel, id.vars = "gene", variable.name = "sample", value.name = "normalized_expression")

vst_sel <- as.data.table(assay(vsd)[selected_genes, , drop = FALSE], keep.rownames = "gene")
setnames(vst_sel, old = names(vst_sel)[-1], new = meta$sample_label)
vst_long <- melt(vst_sel, id.vars = "gene", variable.name = "sample", value.name = "vst_expression")

meta_small <- unique(meta[, .(sample = sample_label, group, geo_accession)])
candidate_long <- merge(norm_long, vst_long, by = c("gene", "sample"))
candidate_long <- merge(candidate_long, meta_small, by = "sample", all.x = TRUE)
setcolorder(candidate_long, c("sample", "group", "geo_accession", "gene", "normalized_expression", "vst_expression"))
fwrite(candidate_long, file.path(out_dir, "GSE119331_candidate_gene_expression_long.tsv"), sep = "\t")

volcano_input <- copy(res[, .(gene, log2FoldChange, padj, pvalue)])
volcano_input[, highlight_category := fifelse(
  gene %in% sex_markers, "sex_marker",
  fifelse(gene %in% highlight_axis, "candidate_axis", "other")
)]
fwrite(volcano_input, file.path(out_dir, "GSE119331_volcano_plot_input.tsv"), sep = "\t")

sex_genes_present <- sex_markers[sex_markers %in% rownames(assay(vsd))]
sex_expr <- as.data.table(assay(vsd)[sex_genes_present, , drop = FALSE], keep.rownames = "gene")
setnames(sex_expr, old = names(sex_expr)[-1], new = meta$sample_label)
sex_long <- melt(sex_expr, id.vars = "gene", variable.name = "sample", value.name = "expression")
sex_long <- merge(sex_long, meta_small, by = "sample", all.x = TRUE)
sex_long[, marker_type := fifelse(gene == "XIST", "X_marker", "Y_marker")]
setcolorder(sex_long, c("sample", "group", "geo_accession", "gene", "expression", "marker_type"))
fwrite(sex_long, file.path(out_dir, "GSE119331_sex_marker_expression_long.tsv"), sep = "\t")
