# ============================================================
# 04_GO_listener_shared_RDA.R
#
# Run each scenario after its SLiM simulation has finished.
# Load the replicate-specific shared/RDA/RDA_shared_model_bundle.rds file.
# All four scenarios reuse the same RDA model for a given Random replicate; no scenario-specific refitting is performed.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(vegan)
})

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

run_dir <- get_opt("run_dir")
shared_dir <- get_opt("shared_dir")
template_dir <- get_opt("template_dir")
if (is.null(run_dir) || is.null(shared_dir) || is.null(template_dir)) {
  stop("Usage: Rscript 04_GO_listener_shared_RDA.R --run_dir=... --shared_dir=... --template_dir=...")
}

species <- get_opt("species", "Apa")
climate_yearly_dir <- get_opt(
  "climate_yearly_dir",
  file.path(template_dir, "R_part", paste0(species, "_climate_yearly"))
)
max_generation <- suppressWarnings(as.integer(get_opt("max_generation", "80")))
n_sampled_snps <- suppressWarnings(as.integer(get_opt("n_sampled_snps", "200")))
if (!is.finite(max_generation) || max_generation < 1L) stop("max_generation must be a positive integer.")
if (!is.finite(n_sampled_snps) || n_sampled_snps < 2L) stop("n_sampled_snps must be at least 2.")

initial_snp_file <- file.path(shared_dir, "population_snp_freq_random200.tsv")
bundle_file <- file.path(shared_dir, "RDA", "RDA_shared_model_bundle.rds")
snp_output_dir <- file.path(run_dir, "SLiM_part", "snp_output")
snp_gen80_file <- file.path(snp_output_dir, paste0("SNP_gen_", max_generation, ".tsv"))
snp_gen80_done <- file.path(snp_output_dir, paste0("SNP_gen_", max_generation, ".done"))
slim_done <- file.path(
  run_dir, "SLiM_part", "log_output",
  paste0("SLiM_completed_gen_", max_generation, ".done")
)
climate_gen80_file <- get_opt(
  "climate_gen_file",
  file.path(
    climate_yearly_dir,
    paste0("climate_gen_", max_generation, "_", 2020L + max_generation, ".csv")
  )
)
go_output_dir <- file.path(run_dir, "SLiM_part", "GO_output")
go_output_file <- file.path(go_output_dir, paste0("population_GO_gen_", max_generation, ".txt"))
go_done_file <- file.path(go_output_dir, paste0("population_GO_gen_", max_generation, ".done"))

required_files <- c(initial_snp_file, bundle_file, snp_gen80_file,
                    snp_gen80_done, slim_done, climate_gen80_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Required files for GO calculation are missing; the SLiM simulation may not have finished:\n",
       paste(missing_files, collapse = "\n"))
}
dir.create(go_output_dir, recursive = TRUE, showWarnings = FALSE)
if (file.exists(go_done_file)) file.remove(go_done_file)
if (file.exists(go_output_file)) file.remove(go_output_file)

cat("\n========== Load shared SNP panel and RDA bundle ==========\n")
initial_dt <- fread(initial_snp_file, sep = "\t", header = TRUE,
                    data.table = FALSE, check.names = FALSE)
if (ncol(initial_dt) < 3) stop("The initial SNP file has an invalid number of columns.")
slim_labels <- trimws(as.character(initial_dt[[1]]))
snp_names_all <- names(initial_dt)[-1]
if (length(snp_names_all) != n_sampled_snps) {
  stop("Incorrect number of SNPs in the shared panel: expected ", n_sampled_snps, ", observed ", length(snp_names_all), ".")
}

bundle <- readRDS(bundle_file)
required_bundle_fields <- c(
  "adaptive_rda", "pop_names", "slim_labels", "snp_names_all",
  "snp_names_model", "climate_vars", "center_env", "scale_env",
  "K_axes", "weights_used"
)
missing_bundle_fields <- setdiff(required_bundle_fields, names(bundle))
if (length(missing_bundle_fields)) {
  stop("The shared RDA bundle is missing required fields: ", paste(missing_bundle_fields, collapse = ", "))
}
if (!identical(slim_labels, bundle$slim_labels)) stop("The SLiM labels in the current shared panel do not match the RDA bundle.")
if (!identical(snp_names_all, bundle$snp_names_all)) stop("The SNP columns in the current shared panel do not match the RDA bundle.")

pop_names <- bundle$pop_names
n_pop <- length(pop_names)
K_axes <- as.integer(bundle$K_axes)
climate_vars <- bundle$climate_vars
adaptive_rda <- bundle$adaptive_rda
weights_used <- as.numeric(bundle$weights_used)

if (length(weights_used) != K_axes) stop("The number of RDA axis weights does not match K_axes.")

initial_mat_all <- as.matrix(initial_dt[, -1, drop = FALSE])
storage.mode(initial_mat_all) <- "numeric"
if (nrow(initial_mat_all) != n_pop) stop("The number of populations in the SNP panel does not match the RDA bundle.")

# IMPORTANT:
# This RDA was fitted in another Rscript process using formula snp_mat ~ .
# After readRDS(), vegan::predict.cca() may evaluate the original response
# symbol from the formula environment. Restore that training matrix in the
# current .GlobalEnv before predict(), otherwise it fails with:
#   object 'snp_mat' not found
colnames(initial_mat_all) <- snp_names_all
rownames(initial_mat_all) <- pop_names
if (!is.null(bundle$snp_mat_model)) {
  snp_mat <- as.matrix(bundle$snp_mat_model)
} else {
  # Backward-compatible reconstruction for bundles created before v3.
  snp_mat <- initial_mat_all[, bundle$snp_names_model, drop = FALSE]
}
storage.mode(snp_mat) <- "numeric"
if (!identical(colnames(snp_mat), bundle$snp_names_model)) {
  stop("The reconstructed RDA training SNP matrix column order does not match bundle$snp_names_model.")
}
if (nrow(snp_mat) != n_pop ||
    ncol(snp_mat) != length(bundle$snp_names_model) ||
    any(!is.finite(snp_mat))) {
  stop("The reconstructed RDA training SNP matrix has invalid dimensions or values.")
}
rownames(snp_mat) <- pop_names
assign("snp_mat", snp_mat, envir = .GlobalEnv)
# Also bind it into the formula environment stored in the serialized RDA object.
model_formula <- tryCatch(formula(adaptive_rda), error = function(e) NULL)
if (!is.null(model_formula)) {
  model_formula_env <- environment(model_formula)
  if (!is.null(model_formula_env)) {
    assign("snp_mat", snp_mat, envir = model_formula_env)
  }
}
cat("Restored RDA training object 'snp_mat': ",
    nrow(snp_mat), " populations x ", ncol(snp_mat), " SNPs\n", sep = "")


cat("Populations:", n_pop, "\n")
cat("Sampled SNPs:", length(snp_names_all), "\n")
cat("Species:", species, "\n")
cat("Generation:", max_generation, "\n")
cat("RDA model source:", bundle_file, "\n")
cat("Variable SNPs in RDA:", length(bundle$snp_names_model), "\n")
cat("RDA axes used:", K_axes, "\n")

cat("\n========== Validate generation-80 SLiM output ==========\n")
gen80_dt <- fread(snp_gen80_file, header = TRUE, data.table = FALSE, check.names = FALSE)
if (nrow(gen80_dt) != n_pop || ncol(gen80_dt) != length(snp_names_all) + 1L) {
  stop("Unexpected dimensions in SNP_gen_80.tsv: expected ", n_pop, " rows and ",
       length(snp_names_all) + 1L, " columns; observed ", nrow(gen80_dt), " rows and ", ncol(gen80_dt), " columns.")
}
gen80_ids <- suppressWarnings(as.integer(as.character(gen80_dt[[1]])))
expected_ids <- seq.int(0L, n_pop - 1L)
if (!identical(gen80_ids, expected_ids)) {
  stop("POP IDs in SNP_gen_80.tsv must be ordered 0,1,...,N-1.")
}
gen80_snp_mat_all <- as.matrix(gen80_dt[, -1, drop = FALSE])
storage.mode(gen80_snp_mat_all) <- "numeric"
if (any(!is.finite(gen80_snp_mat_all)) ||
    any(gen80_snp_mat_all < 0 | gen80_snp_mat_all > 1)) {
  stop("Generation-80 SNP frequencies contain NA/non-finite values or values outside [0,1].")
}
colnames(gen80_snp_mat_all) <- snp_names_all
rownames(gen80_snp_mat_all) <- pop_names
gen80_snp_mat <- gen80_snp_mat_all[, bundle$snp_names_model, drop = FALSE]

cat("\n========== Read generation-80 climate ==========\n")
clim <- fread(climate_gen80_file, data.table = FALSE, check.names = FALSE)
if (!all(c("Population", "pop") %in% names(clim))) {
  stop("climate_gen_80_2100.csv must contain Population and pop columns.")
}
clim$Population <- suppressWarnings(as.integer(as.character(clim$Population)))
if (anyNA(clim$Population)) stop("The Population column in the generation-80 climate file cannot be converted to integers.")
clim <- clim[order(clim$Population), , drop = FALSE]
if (!identical(clim$Population, expected_ids)) {
  stop("Population IDs in the generation-80 climate file must be ordered 0,1,...,N-1.")
}
if (nrow(clim) != n_pop || !identical(trimws(as.character(clim$pop)), pop_names)) {
  stop("The pop order in the generation-80 climate file does not match the shared RDA/SLiM population order.")
}
normalize_name <- function(x) tolower(gsub("[^A-Za-z0-9]", "", x))
climate_idx <- match(normalize_name(climate_vars), normalize_name(names(clim)))
if (anyNA(climate_idx)) {
  stop("The generation-80 climate file is missing variables: ", paste(climate_vars[is.na(climate_idx)], collapse = ", "))
}
climate_cols <- names(clim)[climate_idx]
env_gen80 <- as.matrix(clim[, climate_cols, drop = FALSE])
storage.mode(env_gen80) <- "numeric"
colnames(env_gen80) <- climate_vars
rownames(env_gen80) <- pop_names
if (any(!is.finite(env_gen80))) stop("The generation-80 climate matrix contains non-finite values.")

env_gen80_scaled <- scale(
  env_gen80,
  center = bundle$center_env[climate_vars],
  scale = bundle$scale_env[climate_vars]
)
env_gen80_scaled <- as.data.frame(env_gen80_scaled, check.names = FALSE)
rownames(env_gen80_scaled) <- pop_names

cat("\n========== Project into the shared RDA coordinate system ==========\n")
if (!exists("snp_mat", envir = .GlobalEnv, inherits = FALSE)) {
  stop("The training object snp_mat required for RDA prediction could not be restored.")
}
genetic_position80 <- predict(
  adaptive_rda,
  newdata = gen80_snp_mat,
  type = "wa",
  rank = K_axes,
  scaling = "none"
)
best_position80 <- predict(
  adaptive_rda,
  newdata = env_gen80_scaled,
  type = "lc",
  rank = K_axes,
  scaling = "none"
)
genetic_position80 <- as.matrix(genetic_position80)
best_position80 <- as.matrix(best_position80)
if (!all(dim(genetic_position80) == c(n_pop, K_axes))) {
  stop("Unexpected dimensions in the generation-80 genetic RDA projection.")
}
if (!all(dim(best_position80) == c(n_pop, K_axes))) {
  stop("Unexpected dimensions in the generation-80 climate-target RDA projection.")
}
if (any(!is.finite(genetic_position80)) || any(!is.finite(best_position80))) {
  stop("The RDA projection contains non-finite values.")
}
colnames(genetic_position80) <- paste0("Genetic_RDA", seq_len(K_axes))
colnames(best_position80) <- paste0("Best_RDA", seq_len(K_axes))
rownames(genetic_position80) <- pop_names
rownames(best_position80) <- pop_names

genetic_position_weighted <- sweep(genetic_position80, 2, weights_used, "*")
best_position_weighted <- sweep(best_position80, 2, weights_used, "*")
GO_population <- sqrt(rowSums((genetic_position_weighted - best_position_weighted)^2))
if (any(!is.finite(GO_population))) stop("Population GO contains non-finite values.")

go_output <- data.frame(
  POP = expected_ids,
  PopulationGO = as.numeric(GO_population)
)
write.table(go_output, go_output_file, sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)

detail_output <- data.frame(
  POP = expected_ids,
  Population = pop_names,
  PopulationGO = as.numeric(GO_population),
  genetic_position80,
  best_position80,
  delta_RDA1 = genetic_position80[, 1] - best_position80[, 1],
  delta_RDA2 = genetic_position80[, 2] - best_position80[, 2],
  row.names = NULL,
  check.names = FALSE
)
write.csv(
  detail_output,
  file.path(go_output_dir, paste0("population_GO_detail_gen_", max_generation, ".csv")),
  row.names = FALSE
)

write.csv(
  data.frame(POP = expected_ids, Population = pop_names,
             genetic_position80, row.names = NULL, check.names = FALSE),
  file.path(go_output_dir, paste0("genetic_RDA_positions_gen_", max_generation, ".csv")),
  row.names = FALSE
)
write.csv(
  data.frame(POP = expected_ids, Population = pop_names,
             best_position80, row.names = NULL, check.names = FALSE),
  file.path(go_output_dir, paste0("climate_best_RDA_positions_gen_", max_generation, ".csv")),
  row.names = FALSE
)

metadata <- data.frame(
  Run_directory = normalizePath(run_dir, winslash = "/", mustWork = FALSE),
  Shared_panel_directory = normalizePath(shared_dir, winslash = "/", mustWork = FALSE),
  N_populations = n_pop,
  N_sampled_SNPs = length(snp_names_all),
  N_variable_SNPs = length(bundle$snp_names_model),
  K_axes = K_axes,
  GO_min = min(GO_population),
  GO_mean = mean(GO_population),
  GO_max = max(GO_population)
)
write.csv(
  metadata,
  file.path(go_output_dir, paste0("GO_gen", max_generation, "_run_metadata.csv")),
  row.names = FALSE
)

# The .done marker is written last so the controller can verify that the calculation is complete.
writeLines("done", con = go_done_file, useBytes = TRUE)

cat("\n========== GENERATION-", max_generation, " GO COMPLETE ==========\n", sep = "")
cat("Output:", go_output_file, "\n")
cat("GO min / mean / max:", min(GO_population), mean(GO_population), max(GO_population), "\n")
cat("Shared RDA bundle:", bundle_file, "\n")
