#!/usr/bin/env Rscript

options(timeout = 300)
suppressPackageStartupMessages({
  library(GEOquery)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: 01b_fetch_geo_batch.R <out_dir> <gse1> [gse2 ...]")
}

out_dir <- args[[1]]
gse_ids <- args[-1]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

extract_meta <- function(gse_id) {
  gse <- tryCatch(
    getGEO(gse_id, GSEMatrix = TRUE, getGPL = FALSE, destdir = out_dir),
    error = function(e) e
  )
  if (inherits(gse, "error")) {
    return(data.table(
      accession = gse_id,
      status = "error",
      message = conditionMessage(gse)
    ))
  }
  if (!is.list(gse)) {
    gse <- list(gse)
  }
  rbindlist(lapply(names(gse), function(nm) {
    eset <- gse[[nm]]
    pd <- pData(eset)
    data.table(
      accession = gse_id,
      matrix_name = nm,
      status = "ok",
      platform = annotation(eset),
      n_samples = nrow(pd),
      n_features = nrow(exprs(eset)),
      organism = paste(unique(pd$organism_ch1), collapse = "; "),
      source_name = paste(unique(pd$source_name_ch1), collapse = "; "),
      sample_titles = paste(head(pd$title, 6), collapse = " | "),
      pdata_cols = paste(colnames(pd), collapse = "; ")
    )
  }), fill = TRUE)
}

res <- rbindlist(lapply(gse_ids, extract_meta), fill = TRUE)
fwrite(res, file.path(out_dir, "geo_batch_summary.tsv"), sep = "\t")
print(res)
