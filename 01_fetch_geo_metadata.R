#!/usr/bin/env Rscript

options(timeout = 300)
suppressPackageStartupMessages({
  library(GEOquery)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: 01_fetch_geo_metadata.R <gse_id> <out_dir>")
}

gse_id <- args[[1]]
out_dir <- args[[2]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gse <- getGEO(gse_id, GSEMatrix = TRUE, getGPL = FALSE, destdir = out_dir)
if (!is.list(gse)) {
  gse <- list(gse)
}

supp_dir <- file.path(out_dir, gse_id)
try({
  getGEOSuppFiles(gse_id, baseDir = out_dir, makeDirectory = TRUE)
}, silent = TRUE)

summary_list <- lapply(gse, function(eset) {
  list(
    accession = gse_id,
    platform = annotation(eset),
    n_genes = nrow(exprs(eset)),
    n_samples = ncol(exprs(eset)),
    sample_names = sampleNames(eset),
    pdata_cols = colnames(pData(eset)),
    supp_dir = supp_dir,
    supp_files = if (dir.exists(supp_dir)) list.files(supp_dir, recursive = TRUE) else character()
  )
})

write_json(
  summary_list,
  file.path(out_dir, paste0(gse_id, "_summary.json")),
  pretty = TRUE,
  auto_unbox = TRUE
)

cat(toJSON(summary_list, pretty = TRUE, auto_unbox = TRUE))
