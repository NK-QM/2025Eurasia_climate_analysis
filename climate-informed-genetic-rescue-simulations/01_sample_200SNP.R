# ============================================================
# 01_sample_200SNP.R
# Sample one 200-SNP panel per replicate; all four migration scenarios share this panel.
# ============================================================

suppressPackageStartupMessages(library(data.table))

parse_cli <- function(args) {
  out <- list()
  for (a in args) {
    a <- sub("^--", "", a)
    z <- strsplit(a, "=", fixed = TRUE)[[1]]
    if (length(z) >= 2) out[[z[1]]] <- paste(z[-1], collapse = "=")
  }
  out
}
opt <- parse_cli(commandArgs(trailingOnly = TRUE))
get_opt <- function(key, default = NULL) {
  if (!is.null(opt[[key]]) && nzchar(opt[[key]])) opt[[key]] else default
}

input_file <- get_opt("input")
output_file <- get_opt("output")
manifest_file <- get_opt("manifest", paste0(output_file, ".SNP_IDs.csv"))
seed <- as.integer(get_opt("seed", "100001"))
n_sample <- as.integer(get_opt("n", "200"))

if (is.null(input_file) || is.null(output_file)) {
  stop("Usage: Rscript 01_sample_200SNP.R --input=full_frequency_matrix.tsv --output=sampled_panel.tsv --seed=100001 --n=200")
}
if (!file.exists(input_file)) stop("Input file not found: ", input_file)
if (!is.finite(seed) || !is.finite(n_sample) || n_sample < 2) stop("Invalid seed or SNP sample size.")

dat <- fread(input_file, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
if (ncol(dat) < n_sample + 1) {
  stop("The full SNP matrix contains only ", ncol(dat) - 1, " SNPs, fewer than the requested ", n_sample, ".")
}
if (anyDuplicated(names(dat))) stop("Duplicate column names detected in the input matrix.")

pop_col <- names(dat)[1]
snp_cols <- names(dat)[-1]
if (anyNA(dat[[pop_col]]) || anyDuplicated(as.character(dat[[pop_col]]))) {
  stop("The population labels in the first column contain missing or duplicated values.")
}

set.seed(seed)
sampled_snps <- sample(snp_cols, size = n_sample, replace = FALSE)
out <- dat[, c(pop_col, sampled_snps), drop = FALSE]

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(manifest_file), recursive = TRUE, showWarnings = FALSE)

fwrite(out, output_file, sep = "\t", quote = FALSE, na = "NA")
manifest <- data.frame(
  SNP_order = seq_along(sampled_snps),
  SNP = sampled_snps,
  Seed = seed,
  stringsAsFactors = FALSE
)
fwrite(manifest, manifest_file)

cat("\n200-SNP panel created.\n")
cat("Seed:", seed, "\n")
cat("Population number:", nrow(out), "\n")
cat("SNP number:", length(sampled_snps), "\n")
cat("Output:", normalizePath(output_file, winslash = "/", mustWork = FALSE), "\n")
cat("SNP manifest:", normalizePath(manifest_file, winslash = "/", mustWork = FALSE), "\n")
