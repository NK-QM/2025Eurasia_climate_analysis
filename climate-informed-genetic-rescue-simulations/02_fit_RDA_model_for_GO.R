# ============================================================
# 02_fit_RDA_model_for_GO.R
#
# Purpose:
#   Fit the replicate-specific RDA model from the shared 200-SNP panel.
#   This script ONLY prepares the RDA model used by step 04 to calculate
#   generation-specific genomic offset. It does NOT identify donors.
#
# Inputs:
#   - population_snp_freq_random200.tsv
#   - climate_gen_0_2020.csv (SLiM population order)
#   - <species>_extracted_climate_factors.csv (current climate)
#
# Outputs in --outdir:
#   - RDA_shared_model_bundle.rds
#   - population_order.csv
#   - RDA_model_ready.done
#   - RDA_model_summary.txt and model diagnostics
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(vegan)
})

parse_cli <- function(args) {
  out <- list()
  for (a in args) {
    a <- sub("^--", "", a)
    z <- strsplit(a, "=", fixed = TRUE)[[1]]
    if (length(z) >= 2L) out[[z[1]]] <- paste(z[-1], collapse = "=")
  }
  out
}
opt <- parse_cli(commandArgs(trailingOnly = TRUE))
get_opt <- function(key, default = NULL) {
  if (!is.null(opt[[key]]) && nzchar(opt[[key]])) opt[[key]] else default
}

snp_file <- get_opt("snp_file")
outdir <- get_opt("outdir")
species <- get_opt("species", "Apa")
current_climate_file <- get_opt("current_climate_file")
climate_gen0_file <- get_opt("climate_gen0_file")
seed <- suppressWarnings(as.integer(get_opt("seed", "100001")))
n_sampled_snps <- suppressWarnings(as.integer(get_opt("n_sampled_snps", "200")))
K_axes <- suppressWarnings(as.integer(get_opt("k_axes", "2")))
climate_vars_arg <- get_opt("climate_vars", "bio1,bio8,bio10,bio12,bio13")
climate_vars <- trimws(strsplit(climate_vars_arg, ",", fixed = TRUE)[[1]])
climate_vars <- climate_vars[nzchar(climate_vars)]

if (is.null(snp_file) || is.null(outdir) ||
    is.null(current_climate_file) || is.null(climate_gen0_file)) {
  stop(paste0(
    "Usage: Rscript 02_fit_RDA_model_for_GO.R ",
    "--snp_file=... --outdir=... --current_climate_file=... ",
    "--climate_gen0_file=... --climate_vars=bio1,bio8,..."
  ))
}
if (!is.finite(seed) || !is.finite(n_sampled_snps) || n_sampled_snps < 2L) {
  stop("Invalid seed or n_sampled_snps.")
}
if (!is.finite(K_axes) || K_axes != 2L) {
  stop("The current step-04 GO script outputs RDA1 and RDA2; k_axes must be 2.")
}
if (!length(climate_vars) || anyDuplicated(tolower(gsub("[^A-Za-z0-9]", "", climate_vars)))) {
  stop("climate_vars is empty or contains duplicated variables: ", climate_vars_arg)
}
required_files <- c(snp_file, current_climate_file, climate_gen0_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) stop("Required input file(s) missing:\n", paste(missing_files, collapse = "\n"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

clean_name <- function(x) {
  z <- trimws(as.character(x))
  z[is.na(x) | z %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  z
}
normalize_name <- function(x) tolower(gsub("[^A-Za-z0-9]", "", x))

resolve_climate_columns <- function(df, requested_vars, label) {
  actual_names <- names(df)
  actual_norm <- normalize_name(actual_names)
  requested_norm <- normalize_name(requested_vars)
  if (anyDuplicated(actual_norm)) {
    dup <- unique(actual_names[duplicated(actual_norm) |
                                 duplicated(actual_norm, fromLast = TRUE)])
    stop(label, " contains climate column names that become duplicated after normalization: ", paste(dup, collapse = ", "))
  }
  idx <- match(requested_norm, actual_norm)
  if (anyNA(idx)) {
    stop(label, " is missing climate variables: ", paste(requested_vars[is.na(idx)], collapse = ", "),
         "\nAvailable columns: ", paste(actual_names, collapse = ", "))
  }
  out <- df[, idx, drop = FALSE]
  names(out) <- requested_vars
  out
}

cat("Species:", species, "\n")
cat("Analysis: replicate-specific RDA model for GO only\n")
cat("SNP panel:", snp_file, "\n")
cat("Climate variables:", paste(climate_vars, collapse = ", "), "\n")

# ------------------------------------------------------------
# 1. Read and validate the shared 200-SNP panel
# ------------------------------------------------------------
snp_dt <- fread(snp_file, sep = "\t", header = TRUE,
                data.table = FALSE, check.names = FALSE)
if (ncol(snp_dt) != n_sampled_snps + 1L) {
  stop("Incorrect SNP panel column count: expected one Population-label column plus ", n_sampled_snps,
       " SNP columns; observed ", ncol(snp_dt), ".")
}
slim_labels <- clean_name(snp_dt[[1]])
expected_labels <- paste0("p", seq_len(nrow(snp_dt)) - 1L)
if (anyNA(slim_labels) || anyDuplicated(slim_labels) ||
    !identical(slim_labels, expected_labels)) {
  stop("The first SNP-panel column must be ordered exactly as p0, p1, ..., pN-1.")
}
snp_names_all <- names(snp_dt)[-1]
snp_mat_all <- as.matrix(snp_dt[, -1, drop = FALSE])
storage.mode(snp_mat_all) <- "numeric"
if (any(!is.finite(snp_mat_all)) || any(snp_mat_all < 0 | snp_mat_all > 1)) {
  stop("The SNP panel contains NA/non-finite values or frequencies outside [0,1].")
}

# ------------------------------------------------------------
# 2. Establish population order from generation-0 climate file
# ------------------------------------------------------------
gen0 <- fread(climate_gen0_file, data.table = FALSE, check.names = FALSE)
if (!all(c("pop", "Population") %in% names(gen0))) {
  stop("climate_gen_0_2020.csv must contain pop and Population columns.")
}
gen0$Population <- suppressWarnings(as.integer(as.character(gen0$Population)))
if (anyNA(gen0$Population)) stop("The Population column in the generation-0 climate file cannot be converted to integers.")
gen0 <- gen0[order(gen0$Population), , drop = FALSE]
expected_ids <- seq.int(0L, nrow(gen0) - 1L)
if (!identical(gen0$Population, expected_ids)) {
  stop("Population IDs in the generation-0 climate file must be consecutive: 0,1,...,N-1.")
}
pop_order <- clean_name(gen0$pop)
if (length(pop_order) != nrow(snp_dt) || anyNA(pop_order) || anyDuplicated(pop_order)) {
  stop("The population count/names in the generation-0 climate file do not match the SNP panel, or pop contains missing/duplicated values.")
}
if (length(slim_labels) != length(pop_order)) stop("The number of SLiM labels does not match the number of populations.")

population_order <- data.frame(
  POP = expected_ids,
  SLiM_label = slim_labels,
  Population = pop_order,
  stringsAsFactors = FALSE
)
write.csv(population_order, file.path(outdir, "population_order.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 3. Aggregate current climate by population and match the order
# ------------------------------------------------------------
env_df <- fread(current_climate_file, data.table = FALSE, check.names = FALSE)
required_cols <- c("pop", "lon", "lat")
if (!all(required_cols %in% names(env_df))) {
  stop("The current-climate file is missing required columns: ", paste(setdiff(required_cols, names(env_df)), collapse = ", "))
}
env_selected <- resolve_climate_columns(env_df, climate_vars, "current-climate file")
env_df$pop <- clean_name(env_df$pop)
env_df$lon <- suppressWarnings(as.numeric(env_df$lon))
env_df$lat <- suppressWarnings(as.numeric(env_df$lat))
for (v in climate_vars) env_df[[v]] <- suppressWarnings(as.numeric(env_selected[[v]]))
if (anyNA(env_df$pop) || any(!is.finite(env_df$lon)) || any(!is.finite(env_df$lat))) {
  stop("The current-climate pop/lon/lat columns contain missing or non-finite values.")
}
for (v in climate_vars) {
  if (any(!is.finite(env_df[[v]]))) stop("Current-climate variable ", v, " contains non-finite values.")
}

env_pop <- env_df %>%
  group_by(pop) %>%
  summarise(
    across(all_of(c("lon", "lat", climate_vars)), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )
missing_pops <- setdiff(pop_order, env_pop$pop)
if (length(missing_pops)) stop("The current-climate data are missing populations: ", paste(missing_pops, collapse = ", "))
env_pop <- env_pop[match(pop_order, env_pop$pop), , drop = FALSE]
if (!identical(env_pop$pop, pop_order)) stop("The current-climate data could not be matched to the SLiM population order.")

env_current_raw <- env_pop[, climate_vars, drop = FALSE]
env_current_raw[] <- lapply(env_current_raw, as.numeric)
if (any(!is.finite(as.matrix(env_current_raw)))) stop("The current population-mean climate matrix contains non-finite values.")
scaled_env <- scale(env_current_raw, center = TRUE, scale = TRUE)
center_env <- attr(scaled_env, "scaled:center")
scale_env <- attr(scaled_env, "scaled:scale")
if (any(!is.finite(scale_env) | scale_env == 0)) {
  stop("A current-climate variable has zero or non-finite SD and cannot be used to fit RDA.")
}
env_current_scaled <- as.data.frame(scaled_env, check.names = FALSE)
rownames(env_current_scaled) <- pop_order

# ------------------------------------------------------------
# 4. Fit RDA using this replicate's shared 200-SNP panel
# ------------------------------------------------------------
rownames(snp_mat_all) <- pop_order
snp_sd <- apply(snp_mat_all, 2, sd)
keep_snp <- is.finite(snp_sd) & snp_sd > 0
snp_names_model <- snp_names_all[keep_snp]
snp_mat <- snp_mat_all[, keep_snp, drop = FALSE]
if (ncol(snp_mat) < 2L) stop("Fewer than two variable SNPs remain among the 200 sampled SNPs; RDA cannot be fitted.")
if (any(!is.finite(snp_mat))) stop("The RDA training SNP matrix contains non-finite values.")

adaptive_rda <- vegan::rda(snp_mat ~ ., data = env_current_scaled)
rda_eigen <- adaptive_rda$CCA$eig
if (is.null(rda_eigen) || length(rda_eigen) < K_axes ||
    any(!is.finite(rda_eigen)) || sum(rda_eigen) <= 0) {
  stop("The RDA model has fewer than two valid constrained axes or invalid eigenvalues.")
}
axis_weights_all <- as.numeric(rda_eigen / sum(rda_eigen))
weights_used <- axis_weights_all[seq_len(K_axes)]
env_loadings_all <- adaptive_rda$CCA$biplot
if (is.null(env_loadings_all) || ncol(env_loadings_all) < K_axes) {
  stop("Unable to extract environmental biplot loadings for the first two RDA axes.")
}
env_loadings <- env_loadings_all[, seq_len(K_axes), drop = FALSE]
colnames(env_loadings) <- paste0("RDA", seq_len(K_axes))

# Preserve the training response matrix for predict.cca() in a new R process.
assign("snp_mat", snp_mat, envir = .GlobalEnv)

write.csv(
  data.frame(variable = climate_vars,
             center = as.numeric(center_env[climate_vars]),
             scale = as.numeric(scale_env[climate_vars])),
  file.path(outdir, "climate_scaling_parameters.csv"), row.names = FALSE
)
write.csv(
  data.frame(variable = rownames(env_loadings), env_loadings,
             row.names = NULL, check.names = FALSE),
  file.path(outdir, "RDA_environment_biplot_loadings.csv"), row.names = FALSE
)
write.csv(
  data.frame(Axis = paste0("RDA", seq_along(rda_eigen)),
             Eigenvalue = as.numeric(rda_eigen),
             Weight = axis_weights_all,
             Used_for_GO = seq_along(rda_eigen) <= K_axes),
  file.path(outdir, "RDA_axis_eigenvalue_weights.csv"), row.names = FALSE
)
capture.output(summary(adaptive_rda),
               file = file.path(outdir, "RDA_model_summary.txt"))

bundle <- list(
  adaptive_rda = adaptive_rda,
  snp_mat_model = snp_mat,
  pop_names = pop_order,
  slim_labels = slim_labels,
  snp_names_all = snp_names_all,
  snp_names_model = snp_names_model,
  climate_vars = climate_vars,
  center_env = center_env,
  scale_env = scale_env,
  K_axes = K_axes,
  rda_eigen = as.numeric(rda_eigen),
  weights_used = weights_used,
  seed = seed,
  n_sampled_snps = length(snp_names_all),
  n_variable_snps = length(snp_names_model),
  model_purpose = "Generation-specific genomic offset calculation only; donor identification is performed independently by climate-only PCA in step 02.2."
)
saveRDS(bundle, file.path(outdir, "RDA_shared_model_bundle.rds"))

summary_lines <- c(
  paste0("Species: ", species),
  paste0("SNP seed: ", seed),
  paste0("Populations: ", length(pop_order)),
  paste0("Sampled SNPs: ", length(snp_names_all)),
  paste0("Variable SNPs used in RDA: ", length(snp_names_model)),
  paste0("Climate variables: ", paste(climate_vars, collapse = ", ")),
  paste0("RDA axes used for GO: ", K_axes),
  "Donor identification: not performed in step 02; see step 02.2 climate-only PCA."
)
writeLines(summary_lines, file.path(outdir, "RDA_preparation_summary.txt"), useBytes = TRUE)
writeLines("done", file.path(outdir, "RDA_model_ready.done"), useBytes = TRUE)

cat(paste(summary_lines, collapse = "\n"), "\n")
cat("RDA bundle:", file.path(outdir, "RDA_shared_model_bundle.rds"), "\n")
cat("Population order:", file.path(outdir, "population_order.csv"), "\n")
