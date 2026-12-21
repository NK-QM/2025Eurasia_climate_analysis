# ============================================================
# Batch calculation of RGO_sim for SLiM WF simulations
#
# RGO_sim (Simulation-derived Remaining Genomic Offset):
#   Distance between the simulated generation-80 genetic position
#   and the generation-80 climate-derived optimal position in the
#   same RDA-AI space.
#
# RDA-AI method followed:
#   1. Use generation-1 SNP frequencies and generation-1 climate
#      to fit ONE RDA model per species x Random.
#   2. Remove SNPs without among-population variation at generation 1.
#   3. Standardize generation-1 climate using its own mean and SD.
#   4. Standardize generation-80 climate using the SAME mean and SD.
#   5. Project generation-80 SNP frequencies with predict.rda(type="wa").
#   6. Project generation-80 climate with predict.rda(type="lc").
#   7. Use the first K_axes constrained axes. Axis weights are
#      eigenvalue / sum(all constrained eigenvalues), exactly as in
#      R_population_GO_gen80_RDA_AI_final.R.
#   8. Calculate weighted Euclidean distance between the two positions.
#
# Important design:
#   One RDA model is fitted per species x Random, using the reference
#   scenario's generation-1 SNP frequencies. The SAME model is reused
#   for no_migration, range_wide and targeted_rescue within that Random.
#   This preserves direct comparability among migration scenarios.
#
# Inputs per scenario:
#   Random_xxx/<scenario>/SLiM_part/snp_output/SNP_gen_1.tsv
#   Random_xxx/<scenario>/SLiM_part/snp_output/SNP_gen_80.tsv
#
# Species-level climate:
#   <BASE_ROOT>/<species>/SLiM_longmig/R_part/
#       <species>_climate_yearly/climate_gen_1_2021.csv
#       <species>_climate_yearly/climate_gen_80_2100.csv
#
# Output per scenario:
#   Random_xxx/<scenario>/SLiM_part/GO_output/
#       population_RGO_sim_gen_80.txt
#       population_RGO_sim_detail_gen_80.csv
#       genetic_RDA_positions_RGO_sim_gen_80.csv
#       climate_optimal_RDA_positions_RGO_sim_gen_80.csv
#       RGO_sim_metadata_gen_80.csv
#       RGO_sim_done_gen_80.done
# ============================================================


# ============================================================
# 0. USER CONFIGURATION
# ============================================================

# Main root directory containing Apa, GL, MR and NC.
BASE_ROOT <- "your/path/to/SLiM_WF_ALT"

# Species to process.
SPECIES <- c("Apa", "GL", "MR", "NC")

# Migration scenarios to process.
SCENARIOS <- c(
  "no_migration",
  "range_wide",
  "targeted_rescue"
)

# Random replicate range.
RANDOM_START <- 1L
RANDOM_END <- 50L

# Use this scenario's generation-1 SNP file to fit the shared RDA
# model for each species x Random.
# If this file is missing, the script falls back to the first available
# scenario in SCENARIOS and records the actual reference scenario.
RDA_REFERENCE_SCENARIO <- "no_migration"

# Initial and simulated future generations.
GEN_INITIAL <- 1L
GEN_FUTURE <- 80L

# Exact climate file names in the fixed SLiM_longmig directory.
CLIMATE_INITIAL_FILE <- "climate_gen_1_2021.csv"
CLIMATE_FUTURE_FILE <- "climate_gen_80_2100.csv"

# Species-specific climate predictors used by the final RDA-AI workflow.
# Column matching ignores underscores, so bio1 and bio_1 are both accepted.
CLIMATE_VARS_BY_SPECIES <- list(
  Apa = c("bio_3", "bio_5", "bio_8", "bio_15", "bio_16"),
  GL  = c("bio1", "bio8", "bio10", "bio12", "bio13"),
  MR  = c("bio5", "bio8", "bio9", "bio15", "bio18"),
  NC  = c("bio1", "bio2", "bio8", "bio10", "bio17")
)

# Number of RDA axes used to calculate RGO_sim.
K_AXES <- 2L

# Expected number of SNPs in each SLiM frequency output.
EXPECTED_SNP_COUNT <- 200L

# If TRUE, skip a scenario only when its .done flag, main result and metadata
# exist AND the metadata records the current species-specific climate variables.
SKIP_COMPLETED <- TRUE

# Batch log and summary are written under each species simulation root.
BATCH_LOG_NAME <- "RGO_sim_batch_log.txt"
BATCH_SUMMARY_NAME <- "RGO_sim_batch_summary.csv"


# ============================================================
# 1. PACKAGES AND BASIC FUNCTIONS
# ============================================================

required_packages <- c("data.table", "vegan")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Required R package(s) missing: ",
    paste(missing_packages, collapse = ", "),
    ". Install them before running this script."
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(vegan)
})

normalize_name <- function(x) {
  tolower(gsub("[^A-Za-z0-9]", "", as.character(x)))
}

timestamp_now <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S")
}

log_message <- function(log_file, ..., level = "INFO") {
  msg <- paste0(
    "[", timestamp_now(), "] [", level, "] ",
    paste(..., collapse = "")
  )
  cat(msg, "\n")
  cat(msg, "\n", file = log_file, append = TRUE)
}

safe_write_csv <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(file, ".tmp")
  write.csv(x, tmp, row.names = FALSE, na = "")
  if (file.exists(file)) file.remove(file)
  if (!file.rename(tmp, file)) {
    stop("Unable to move the temporary file to the target location: ", file)
  }
}

safe_write_table <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(file, ".tmp")
  write.table(
    x,
    file = tmp,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )
  if (file.exists(file)) file.remove(file)
  if (!file.rename(tmp, file)) {
    stop("Unable to move the temporary file to the target location: ", file)
  }
}

# Return TRUE only when an existing result was calculated with the
# same climate predictors as the current species configuration.
# This prevents old RGO_sim outputs from being skipped after predictors change.
rgo_output_matches_climate_vars <- function(metadata_file, climate_vars) {
  if (!file.exists(metadata_file)) return(FALSE)

  metadata <- tryCatch(
    data.table::fread(
      metadata_file,
      data.table = FALSE,
      check.names = FALSE
    ),
    error = function(e) NULL
  )

  if (is.null(metadata) ||
      nrow(metadata) < 1L ||
      !("Climate_variables" %in% names(metadata))) {
    return(FALSE)
  }

  old_vars <- strsplit(
    as.character(metadata$Climate_variables[1]),
    ";",
    fixed = TRUE
  )[[1]]

  identical(
    normalize_name(old_vars),
    normalize_name(climate_vars)
  )
}


# ============================================================
# 2. READ AND VALIDATE SLiM SNP FREQUENCY FILE
# ============================================================

read_snp_generation <- function(
    file,
    pop_names = NULL,
    expected_snp_names = NULL,
    expected_snp_count = EXPECTED_SNP_COUNT
) {

  if (!file.exists(file)) {
    stop("SNP-frequency file does not exist: ", file)
  }

  dt <- data.table::fread(
    file,
    sep = "\t",
    header = TRUE,
    data.table = FALSE,
    check.names = FALSE
  )

  if (ncol(dt) < 3L) {
    stop("Invalid SNP file: expected at least a POP column and two SNP columns: ", file)
  }

  pop_id <- suppressWarnings(as.integer(as.character(dt[[1]])))

  if (anyNA(pop_id) || anyDuplicated(pop_id)) {
    stop("The first SNP-file column must contain unique valid integer population IDs: ", file)
  }

  expected_ids <- seq.int(0L, nrow(dt) - 1L)

  if (!identical(sort(pop_id), expected_ids)) {
    stop(
      "SNP-file POP IDs must cover the complete range from 0 to ",
      nrow(dt) - 1L,
      "：", file
    )
  }

  dt <- dt[match(expected_ids, pop_id), , drop = FALSE]
  snp_names <- as.character(names(dt)[-1])

  if (anyDuplicated(snp_names)) {
    stop("Duplicate SNP column names detected: ", file)
  }

  if (!is.null(expected_snp_count) &&
      ncol(dt) - 1L != expected_snp_count) {
    stop(
      "Unexpected number of SNPs in file: ", file,
      "; expected: ", expected_snp_count,
      "; observed: ", ncol(dt) - 1L
    )
  }

  if (!is.null(expected_snp_names) &&
      !identical(snp_names, expected_snp_names)) {
    stop(
      "SNP column names or order differ between generations or scenarios: ", file
    )
  }

  snp_mat <- as.matrix(dt[, -1, drop = FALSE])
  storage.mode(snp_mat) <- "numeric"

  if (any(!is.finite(snp_mat))) {
    stop("The SNP-frequency matrix contains NA, NaN, Inf, or non-numeric values: ", file)
  }

  if (any(snp_mat < 0 | snp_mat > 1)) {
    stop("SNP frequencies must be within [0,1]: ", file)
  }

  if (!is.null(pop_names)) {
    if (length(pop_names) != nrow(snp_mat)) {
      stop("The number of populations in the SNP file does not match the climate file: ", file)
    }
    rownames(snp_mat) <- pop_names
  }

  colnames(snp_mat) <- snp_names

  list(
    pop_id = expected_ids,
    snp_names = snp_names,
    snp_mat = snp_mat,
    n_pop = nrow(snp_mat),
    n_snp = ncol(snp_mat)
  )
}


# ============================================================
# 3. READ AND VALIDATE CLIMATE FILE
# ============================================================

read_climate_generation <- function(
    file,
    climate_vars,
    expected_ids = NULL,
    expected_pop_names = NULL,
    expected_generation = NULL,
    expected_year = NULL
) {

  if (!file.exists(file)) {
    stop("Climate file does not exist: ", file)
  }

  dt <- data.table::fread(
    file,
    header = TRUE,
    data.table = FALSE,
    check.names = FALSE
  )

  if (nrow(dt) == 0L) {
    stop("Climate file is empty: ", file)
  }

  normalized_columns <- normalize_name(names(dt))

  id_idx <- match("population", normalized_columns)
  pop_idx <- match("pop", normalized_columns)

  if (is.na(id_idx) || is.na(pop_idx)) {
    stop(
      "The climate file must contain Population (0-based ID) and pop (population name) columns: ",
      file
    )
  }

  population_id <- suppressWarnings(
    as.integer(as.character(dt[[id_idx]]))
  )
  population_name <- trimws(as.character(dt[[pop_idx]]))

  if (anyNA(population_id) ||
      anyDuplicated(population_id) ||
      anyNA(population_name) ||
      any(!nzchar(population_name)) ||
      anyDuplicated(population_name)) {
    stop("The climate file contains missing or duplicated Population/pop values: ", file)
  }

  ord <- order(population_id)
  dt <- dt[ord, , drop = FALSE]
  population_id <- population_id[ord]
  population_name <- population_name[ord]

  if (!is.null(expected_ids) &&
      !identical(population_id, expected_ids)) {
    stop("Population IDs in the climate file do not match the expected 0-based order: ", file)
  }

  if (!is.null(expected_pop_names) &&
      !identical(population_name, expected_pop_names)) {
    stop("Population names or order differ between climate generations: ", file)
  }

  if (!is.null(expected_generation) &&
      "generation" %in% normalized_columns) {
    generation_idx <- match("generation", normalized_columns)
    generation_values <- suppressWarnings(
      as.integer(as.character(dt[[generation_idx]]))
    )
    if (anyNA(generation_values) ||
        any(generation_values != expected_generation)) {
      stop(
        "The generation column in the climate file does not match its filename/configuration: ",
        file,
        "; expected generation = ", expected_generation
      )
    }
  }

  if (!is.null(expected_year) &&
      "year" %in% normalized_columns) {
    year_idx <- match("year", normalized_columns)
    year_values <- suppressWarnings(
      as.integer(as.character(dt[[year_idx]]))
    )
    if (anyNA(year_values) || any(year_values != expected_year)) {
      stop(
        "The year column in the climate file does not match its filename/configuration: ",
        file,
        "; expected year = ", expected_year
      )
    }
  }

  climate_idx <- match(
    normalize_name(climate_vars),
    normalized_columns
  )

  if (anyNA(climate_idx)) {
    stop(
      "Climate file is missing required variables: ",
      paste(climate_vars[is.na(climate_idx)], collapse = ", "),
      "\nFile: ", file,
      "\nAvailable columns: ", paste(names(dt), collapse = ", ")
    )
  }

  env <- as.matrix(
    dt[, climate_idx, drop = FALSE]
  )
  storage.mode(env) <- "numeric"

  if (any(!is.finite(env))) {
    stop("The climate matrix contains non-finite values: ", file)
  }

  colnames(env) <- climate_vars
  rownames(env) <- population_name

  list(
    population_id = population_id,
    pop_names = population_name,
    env = env,
    n_pop = nrow(env),
    file = file
  )
}


# ============================================================
# 4. FIT ONE SHARED RDA-AI MODEL PER SPECIES x RANDOM
# ============================================================

fit_shared_rda_ai <- function(
    initial_snp_file,
    climate_gen1,
    climate_vars,
    k_axes,
    expected_snp_count,
    reference_scenario
) {

  initial <- read_snp_generation(
    initial_snp_file,
    pop_names = climate_gen1$pop_names,
    expected_snp_count = expected_snp_count
  )

  if (initial$n_pop != climate_gen1$n_pop) {
    stop("The initial SNP file and generation-1 climate file have different population counts.")
  }

  # Remove SNPs without among-population variation at generation 1.
  snp_sd <- apply(initial$snp_mat, 2, stats::sd)
  keep_snp <- is.finite(snp_sd) & snp_sd > 0
  snp_names_model <- initial$snp_names[keep_snp]

  if (length(snp_names_model) < 2L) {
    stop("Fewer than two variable SNPs remain after filtering; RDA cannot be fitted reliably.")
  }

  initial_snp_mat <- initial$snp_mat[
    ,
    keep_snp,
    drop = FALSE
  ]

  # Standardize gen1 climate. These parameters are also used for gen80.
  center_env <- colMeans(climate_gen1$env)
  scale_env <- apply(climate_gen1$env, 2, stats::sd)

  if (any(!is.finite(scale_env) | scale_env <= 0)) {
    bad <- names(scale_env)[!is.finite(scale_env) | scale_env <= 0]
    stop(
      "Generation-1 climate variables cannot be standardized (zero or non-finite SD): ",
      paste(bad, collapse = ", ")
    )
  }

  env_gen1_scaled <- as.data.frame(
    scale(
      climate_gen1$env,
      center = center_env,
      scale = scale_env
    ),
    check.names = FALSE
  )

  rownames(env_gen1_scaled) <- climate_gen1$pop_names
  colnames(env_gen1_scaled) <- climate_vars

  # Fit one RDA model from generation-1 SNP frequencies and climate.
  rda_formula <- stats::as.formula(
    paste(
      "initial_snp_mat ~",
      paste(climate_vars, collapse = " + ")
    )
  )

  adaptive_rda <- vegan::rda(
    rda_formula,
    data = env_gen1_scaled
  )

  rda_eigen <- adaptive_rda$CCA$eig

  if (is.null(rda_eigen) ||
      length(rda_eigen) < k_axes ||
      any(!is.finite(rda_eigen)) ||
      sum(rda_eigen) <= 0) {
    stop(
      "Insufficient or invalid constrained RDA eigenvalues; cannot use ",
      k_axes,
      " RDA axes."
    )
  }

  # Exact weighting method in R_population_GO_gen80_RDA_AI_final.R:
  # each axis weight = its constrained eigenvalue / sum of all
  # constrained eigenvalues; use the first K_axes weights.
  axis_weights_all <- rda_eigen / sum(rda_eigen)
  weights_used <- as.numeric(axis_weights_all[seq_len(k_axes)])
  names(weights_used) <- paste0("RDA", seq_len(k_axes))

  # Keep the training matrix available to the formula environment,
  # which is required by vegan::predict.cca() for formula-based RDA.
  model_formula <- stats::formula(adaptive_rda)
  model_formula_env <- environment(model_formula)
  if (!is.null(model_formula_env)) {
    assign(
      "initial_snp_mat",
      initial_snp_mat,
      envir = model_formula_env
    )
  }

  list(
    adaptive_rda = adaptive_rda,
    initial_snp_mat = initial_snp_mat,
    pop_names = climate_gen1$pop_names,
    pop_id = climate_gen1$population_id,
    snp_names_all = initial$snp_names,
    snp_names_model = snp_names_model,
    climate_vars = climate_vars,
    center_env = center_env,
    scale_env = scale_env,
    rda_eigen = rda_eigen,
    axis_weights_all = axis_weights_all,
    weights_used = weights_used,
    K_axes = k_axes,
    n_snp_input = initial$n_snp,
    n_snp_model = length(snp_names_model),
    reference_scenario = reference_scenario
  )
}


# ============================================================
# 5. CALCULATE RGO_sim FOR ONE SCENARIO
# ============================================================

calculate_rgo_sim <- function(
    model,
    snp_gen80_file,
    climate_gen80
) {

  gen80 <- read_snp_generation(
    snp_gen80_file,
    pop_names = model$pop_names,
    expected_snp_names = model$snp_names_all,
    expected_snp_count = model$n_snp_input
  )

  if (!identical(gen80$pop_id, model$pop_id)) {
    stop("The generation-80 SNP POP order does not match the shared RDA model.")
  }

  if (!identical(climate_gen80$population_id, model$pop_id) ||
      !identical(climate_gen80$pop_names, model$pop_names)) {
    stop("The generation-80 climate population order does not match the shared RDA model.")
  }

  # Use exactly the SNPs retained when fitting the gen1 RDA.
  gen80_snp_mat <- gen80$snp_mat[
    ,
    model$snp_names_model,
    drop = FALSE
  ]

  # Standardize future climate with generation-1 center and SD.
  env_gen80_scaled <- as.data.frame(
    scale(
      climate_gen80$env,
      center = model$center_env[model$climate_vars],
      scale = model$scale_env[model$climate_vars]
    ),
    check.names = FALSE
  )

  rownames(env_gen80_scaled) <- model$pop_names
  colnames(env_gen80_scaled) <- model$climate_vars

  if (any(!is.finite(as.matrix(env_gen80_scaled)))) {
    stop("The standardized generation-80 climate matrix contains non-finite values.")
  }

  # Simulated generation-80 genetic position: WA scores.
  genetic_position80 <- stats::predict(
    model$adaptive_rda,
    newdata = gen80_snp_mat,
    type = "wa",
    rank = model$K_axes,
    scaling = "none"
  )

  # Generation-80 climate-derived optimal position: LC scores.
  optimal_position80 <- stats::predict(
    model$adaptive_rda,
    newdata = env_gen80_scaled,
    type = "lc",
    rank = model$K_axes,
    scaling = "none"
  )

  genetic_position80 <- as.matrix(genetic_position80)
  optimal_position80 <- as.matrix(optimal_position80)

  expected_dim <- c(length(model$pop_names), model$K_axes)

  if (!identical(dim(genetic_position80), expected_dim)) {
    stop("Unexpected dimensions for the generation-80 genetic RDA projection.")
  }

  if (!identical(dim(optimal_position80), expected_dim)) {
    stop("Unexpected dimensions for the generation-80 climate-optimum RDA projection.")
  }

  if (any(!is.finite(genetic_position80)) ||
      any(!is.finite(optimal_position80))) {
    stop("The RDA projection contains non-finite values.")
  }

  axis_names_genetic <- paste0(
    "Genetic_RDA",
    seq_len(model$K_axes)
  )
  axis_names_optimal <- paste0(
    "Optimal_RDA",
    seq_len(model$K_axes)
  )

  colnames(genetic_position80) <- axis_names_genetic
  colnames(optimal_position80) <- axis_names_optimal
  rownames(genetic_position80) <- model$pop_names
  rownames(optimal_position80) <- model$pop_names

  # Apply the same eigenvalue-derived axis weights to both positions.
  genetic_weighted <- sweep(
    genetic_position80,
    2,
    model$weights_used,
    "*"
  )

  optimal_weighted <- sweep(
    optimal_position80,
    2,
    model$weights_used,
    "*"
  )

  # RGO_sim = distance between simulated future genetics and
  # the future climate-derived optimal position.
  RGO_sim <- sqrt(
    rowSums(
      (genetic_weighted - optimal_weighted)^2
    )
  )

  if (any(!is.finite(RGO_sim))) {
    stop("RGO_sim contains non-finite values.")
  }

  detail <- data.frame(
    POP = model$pop_id,
    Population = model$pop_names,
    RGO_sim = as.numeric(RGO_sim),
    genetic_position80,
    optimal_position80,
    row.names = NULL,
    check.names = FALSE
  )

  for (k in seq_len(model$K_axes)) {
    detail[[paste0("Delta_RDA", k)]] <-
      genetic_position80[, k] - optimal_position80[, k]
  }

  list(
    RGO_sim = RGO_sim,
    detail = detail,
    genetic_position80 = genetic_position80,
    optimal_position80 = optimal_position80
  )
}


# ============================================================
# 6. SAVE RGO_sim OUTPUTS FOR ONE SCENARIO
# ============================================================

save_rgo_outputs <- function(
    result,
    output_dir,
    species,
    random_id,
    scenario,
    model,
    climate_gen1_file,
    climate_gen80_file,
    snp_gen1_file,
    snp_gen80_file
) {

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  main_file <- file.path(
    output_dir,
    paste0("population_RGO_sim_gen_", GEN_FUTURE, ".txt")
  )

  detail_file <- file.path(
    output_dir,
    paste0("population_RGO_sim_detail_gen_", GEN_FUTURE, ".csv")
  )

  genetic_file <- file.path(
    output_dir,
    paste0("genetic_RDA_positions_RGO_sim_gen_", GEN_FUTURE, ".csv")
  )

  optimal_file <- file.path(
    output_dir,
    paste0("climate_optimal_RDA_positions_RGO_sim_gen_", GEN_FUTURE, ".csv")
  )

  metadata_file <- file.path(
    output_dir,
    paste0("RGO_sim_metadata_gen_", GEN_FUTURE, ".csv")
  )

  done_file <- file.path(
    output_dir,
    paste0("RGO_sim_done_gen_", GEN_FUTURE, ".done")
  )

  # Remove old done flag first; it is recreated only after all outputs
  # have been written successfully.
  if (file.exists(done_file)) {
    file.remove(done_file)
  }

  main_output <- data.frame(
    POP = model$pop_id,
    RGO_sim = as.numeric(result$RGO_sim)
  )

  safe_write_table(main_output, main_file)
  safe_write_csv(result$detail, detail_file)

  genetic_output <- data.frame(
    POP = model$pop_id,
    Population = model$pop_names,
    result$genetic_position80,
    row.names = NULL,
    check.names = FALSE
  )
  safe_write_csv(genetic_output, genetic_file)

  optimal_output <- data.frame(
    POP = model$pop_id,
    Population = model$pop_names,
    result$optimal_position80,
    row.names = NULL,
    check.names = FALSE
  )
  safe_write_csv(optimal_output, optimal_file)

  metadata <- data.frame(
    Species = species,
    Random = random_id,
    Scenario = scenario,
    RDA_reference_scenario = model$reference_scenario,
    Initial_generation = GEN_INITIAL,
    Future_generation = GEN_FUTURE,
    Initial_climate_file = climate_gen1_file,
    Future_climate_file = climate_gen80_file,
    Initial_SNP_file = snp_gen1_file,
    Future_SNP_file = snp_gen80_file,
    N_populations = length(model$pop_names),
    N_SNP_input = model$n_snp_input,
    N_variable_SNPs_in_RDA = model$n_snp_model,
    K_axes = model$K_axes,
    Climate_variables = paste(model$climate_vars, collapse = ";"),
    RDA_axis_weights = paste(
      format(model$weights_used, digits = 10),
      collapse = ";"
    ),
    RGO_sim_min = min(result$RGO_sim),
    RGO_sim_mean = mean(result$RGO_sim),
    RGO_sim_median = stats::median(result$RGO_sim),
    RGO_sim_max = max(result$RGO_sim),
    stringsAsFactors = FALSE
  )

  safe_write_csv(metadata, metadata_file)

  # The done marker is the final write.
  writeLines("done", con = done_file, useBytes = TRUE)

  invisible(list(
    main_file = main_file,
    detail_file = detail_file,
    done_file = done_file,
    metadata = metadata
  ))
}


# ============================================================
# 7. MAIN BATCH WORKFLOW
# ============================================================

if (RANDOM_START < 1L ||
    RANDOM_END < RANDOM_START) {
  stop("RANDOM_START / RANDOM_END settings are invalid.")
}

if (K_AXES < 1L) {
  stop("K_AXES must be at least 1.")
}

if (!RDA_REFERENCE_SCENARIO %in% SCENARIOS) {
  stop("RDA_REFERENCE_SCENARIO must be included in SCENARIOS.")
}

species_without_climate_config <- setdiff(
  SPECIES,
  names(CLIMATE_VARS_BY_SPECIES)
)
if (length(species_without_climate_config) > 0L) {
  stop(
    "The following species do not have species-specific climate-variable settings: ",
    paste(species_without_climate_config, collapse = ", ")
  )
}

all_batch_records <- list()

for (species in SPECIES) {

  climate_vars <- CLIMATE_VARS_BY_SPECIES[[species]]

  cat("\n\n")
  cat("============================================================\n")
  cat("SPECIES:", species, "\n")
  cat("Climate variables:", paste(climate_vars, collapse = ", "), "\n")
  cat("============================================================\n")

  species_sim_root <- file.path(
    BASE_ROOT,
    species,
    "SLiM_4scenarios_fitness_GO_shared200_climatePCA"
  )

  climate_dir <- file.path(
    BASE_ROOT,
    species,
    "SLiM_longmig",
    "R_part",
    paste0(species, "_climate_yearly")
  )

  climate_gen1_file <- file.path(
    climate_dir,
    CLIMATE_INITIAL_FILE
  )

  climate_gen80_file <- file.path(
    climate_dir,
    CLIMATE_FUTURE_FILE
  )

  batch_log <- file.path(
    species_sim_root,
    BATCH_LOG_NAME
  )

  if (!dir.exists(species_sim_root)) {
    cat("Simulation root missing; skip species: ", species_sim_root, "\n")
    next
  }

  log_message(
    batch_log,
    "Start species ", species,
    "; simulation root = ", species_sim_root
  )

  # Read climate once per species; it is shared across all Randoms/scenarios.
  climate_gen1 <- tryCatch(
    read_climate_generation(
      climate_gen1_file,
      climate_vars,
      expected_generation = GEN_INITIAL,
      expected_year = 2021L
    ),
    error = function(e) {
      log_message(
        batch_log,
        "Cannot read generation-1 climate: ",
        conditionMessage(e),
        level = "ERROR"
      )
      NULL
    }
  )

  climate_gen80 <- tryCatch(
    {
      if (is.null(climate_gen1)) {
        stop("The generation-1 climate file is unavailable.")
      }

      read_climate_generation(
        climate_gen80_file,
        climate_vars,
        expected_ids = climate_gen1$population_id,
        expected_pop_names = climate_gen1$pop_names,
        expected_generation = GEN_FUTURE,
        expected_year = 2100L
      )
    },
    error = function(e) {
      log_message(
        batch_log,
        "Cannot read generation-80 climate: ",
        conditionMessage(e),
        level = "ERROR"
      )
      NULL
    }
  )

  if (is.null(climate_gen1) || is.null(climate_gen80)) {
    log_message(
      batch_log,
      "Skip species ", species,
      " because climate input validation failed.",
      level = "ERROR"
    )
    next
  }

  species_records <- list()

  for (random_number in seq.int(RANDOM_START, RANDOM_END)) {

    random_id <- sprintf("Random_%03d", random_number)
    random_dir <- file.path(species_sim_root, random_id)

    log_message(
      batch_log,
      "------------------------------------------------------------"
    )
    log_message(
      batch_log,
      "Start ", species, " / ", random_id
    )

    if (!dir.exists(random_dir)) {
      log_message(
        batch_log,
        "Random directory missing: ", random_dir,
        level = "WARNING"
      )
      next
    }

    # Scenario paths and output paths for this Random.
    scenario_info <- lapply(
      SCENARIOS,
      function(scenario) {
        run_dir <- file.path(random_dir, scenario)
        slim_part_dir <- file.path(run_dir, "SLiM_part")
        snp_dir <- file.path(slim_part_dir, "snp_output")
        output_dir <- file.path(slim_part_dir, "GO_output")

        list(
          scenario = scenario,
          run_dir = run_dir,
          snp_gen1_file = file.path(
            snp_dir,
            paste0("SNP_gen_", GEN_INITIAL, ".tsv")
          ),
          snp_gen80_file = file.path(
            snp_dir,
            paste0("SNP_gen_", GEN_FUTURE, ".tsv")
          ),
          output_dir = output_dir,
          done_file = file.path(
            output_dir,
            paste0("RGO_sim_done_gen_", GEN_FUTURE, ".done")
          ),
          main_file = file.path(
            output_dir,
            paste0("population_RGO_sim_gen_", GEN_FUTURE, ".txt")
          ),
          metadata_file = file.path(
            output_dir,
            paste0("RGO_sim_metadata_gen_", GEN_FUTURE, ".csv")
          )
        )
      }
    )
    names(scenario_info) <- SCENARIOS

    # Check whether all requested scenario outputs already exist.
    scenario_complete <- vapply(
      scenario_info,
      function(x) {
        file.exists(x$done_file) &&
          file.exists(x$main_file) &&
          rgo_output_matches_climate_vars(
            x$metadata_file,
            climate_vars
          )
      },
      logical(1)
    )

    if (SKIP_COMPLETED && all(scenario_complete)) {
      log_message(
        batch_log,
        random_id,
        " already has complete RGO_sim outputs for all scenarios ",
        "with matching climate predictors; skip."
      )
      next
    }

    if (any(vapply(
      scenario_info,
      function(x) file.exists(x$done_file) &&
        !rgo_output_matches_climate_vars(x$metadata_file, climate_vars),
      logical(1)
    ))) {
      log_message(
        batch_log,
        random_id,
        ": existing RGO_sim outputs were generated with different or ",
        "unverified climate predictors; affected scenarios will be recalculated.",
        level = "WARNING"
      )
    }

    # Select the reference scenario used to fit one shared RDA model.
    reference_scenario <- RDA_REFERENCE_SCENARIO
    reference_snp_file <- scenario_info[[reference_scenario]]$snp_gen1_file

    if (!file.exists(reference_snp_file)) {
      fallback_scenarios <- SCENARIOS[
        vapply(
          scenario_info,
          function(x) file.exists(x$snp_gen1_file),
          logical(1)
        )
      ]

      if (!length(fallback_scenarios)) {
        log_message(
          batch_log,
          random_id,
          ": no generation-1 SNP file found in any scenario.",
          level = "ERROR"
        )
        next
      }

      reference_scenario <- fallback_scenarios[1]
      reference_snp_file <- scenario_info[[reference_scenario]]$snp_gen1_file

      log_message(
        batch_log,
        random_id,
        ": reference scenario ", RDA_REFERENCE_SCENARIO,
        " lacks SNP_gen_", GEN_INITIAL,
        "; fallback to ", reference_scenario,
        level = "WARNING"
      )
    }

    # Fit ONE RDA model for this species x Random.
    model <- tryCatch(
      fit_shared_rda_ai(
        initial_snp_file = reference_snp_file,
        climate_gen1 = climate_gen1,
        climate_vars = climate_vars,
        k_axes = K_AXES,
        expected_snp_count = EXPECTED_SNP_COUNT,
        reference_scenario = reference_scenario
      ),
      error = function(e) {
        log_message(
          batch_log,
          random_id,
          ": RDA model fitting failed: ",
          conditionMessage(e),
          level = "ERROR"
        )
        NULL
      }
    )

    if (is.null(model)) {
      next
    }

    log_message(
      batch_log,
      random_id,
      ": shared RDA fitted using ", reference_scenario,
      "; populations=", length(model$pop_names),
      "; SNPs=", model$n_snp_input,
      "; variable SNPs=", model$n_snp_model,
      "; axes=", model$K_axes,
      "; weights=", paste(
        format(model$weights_used, digits = 6),
        collapse = ","
      )
    )

    # Save the shared RDA-AI model and its settings once per Random.
    shared_model_dir <- file.path(
      random_dir,
      "shared",
      "RGO_sim_RDA_AI"
    )
    dir.create(
      shared_model_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    model_bundle <- list(
      adaptive_rda = model$adaptive_rda,
      initial_snp_mat = model$initial_snp_mat,
      pop_names = model$pop_names,
      pop_id = model$pop_id,
      snp_names_all = model$snp_names_all,
      snp_names_model = model$snp_names_model,
      climate_vars = model$climate_vars,
      center_env = model$center_env,
      scale_env = model$scale_env,
      rda_eigen = model$rda_eigen,
      axis_weights_all = model$axis_weights_all,
      weights_used = model$weights_used,
      K_axes = model$K_axes,
      reference_scenario = model$reference_scenario
    )

    saveRDS(
      model_bundle,
      file.path(
        shared_model_dir,
        "RGO_sim_RDA_AI_model_gen_1.rds"
      )
    )

    safe_write_csv(
      data.frame(
        Axis = paste0("RDA", seq_along(model$rda_eigen)),
        Eigenvalue = as.numeric(model$rda_eigen),
        Weight = as.numeric(model$axis_weights_all),
        Used_for_RGO_sim = seq_along(model$rda_eigen) <= K_AXES
      ),
      file.path(
        shared_model_dir,
        "RGO_sim_RDA_axis_weights.csv"
      )
    )

    safe_write_csv(
      data.frame(
        Variable = climate_vars,
        Gen1_center = as.numeric(model$center_env[climate_vars]),
        Gen1_SD = as.numeric(model$scale_env[climate_vars])
      ),
      file.path(
        shared_model_dir,
        "RGO_sim_climate_scaling_parameters.csv"
      )
    )

    capture.output(
      summary(model$adaptive_rda),
      file = file.path(
        shared_model_dir,
        "RGO_sim_RDA_model_summary.txt"
      )
    )

    # Check whether the generation-1 SNP matrices are identical among
    # scenarios. Regardless of this diagnostic, the same reference RDA
    # model is used for all scenarios in this Random.
    for (scenario in SCENARIOS) {
      if (scenario == reference_scenario) next

      other_initial_file <- scenario_info[[scenario]]$snp_gen1_file
      if (!file.exists(other_initial_file)) next

      same_initial <- tryCatch(
        {
          other_initial <- read_snp_generation(
            other_initial_file,
            pop_names = model$pop_names,
            expected_snp_names = model$snp_names_all,
            expected_snp_count = EXPECTED_SNP_COUNT
          )
          isTRUE(all.equal(
            unname(other_initial$snp_mat),
            unname(read_snp_generation(
              reference_snp_file,
              pop_names = model$pop_names,
              expected_snp_names = model$snp_names_all,
              expected_snp_count = EXPECTED_SNP_COUNT
            )$snp_mat),
            tolerance = 0
          ))
        },
        error = function(e) FALSE
      )

      if (!same_initial) {
        log_message(
          batch_log,
          random_id,
          ": generation-1 SNP matrix in scenario ", scenario,
          " differs from reference scenario ", reference_scenario,
          ". The shared RDA model from the reference scenario is still used.",
          level = "WARNING"
        )
      }
    }

    # Calculate RGO_sim in each scenario using the same model.
    for (scenario in SCENARIOS) {

      info <- scenario_info[[scenario]]

      if (SKIP_COMPLETED &&
          file.exists(info$done_file) &&
          file.exists(info$main_file) &&
          rgo_output_matches_climate_vars(
            info$metadata_file,
            climate_vars
          )) {
        log_message(
          batch_log,
          random_id, " / ", scenario,
          ": RGO_sim already complete; skip."
        )
        next
      }

      if (!file.exists(info$snp_gen80_file)) {
        log_message(
          batch_log,
          random_id, " / ", scenario,
          ": missing SNP_gen_", GEN_FUTURE, ".tsv: ",
          info$snp_gen80_file,
          level = "WARNING"
        )
        next
      }

      log_message(
        batch_log,
        random_id, " / ", scenario,
        ": calculating RGO_sim..."
      )

      scenario_result <- tryCatch(
        {
          result <- calculate_rgo_sim(
            model = model,
            snp_gen80_file = info$snp_gen80_file,
            climate_gen80 = climate_gen80
          )

          saved <- save_rgo_outputs(
            result = result,
            output_dir = info$output_dir,
            species = species,
            random_id = random_id,
            scenario = scenario,
            model = model,
            climate_gen1_file = climate_gen1_file,
            climate_gen80_file = climate_gen80_file,
            snp_gen1_file = info$snp_gen1_file,
            snp_gen80_file = info$snp_gen80_file
          )

          list(
            success = TRUE,
            mean = mean(result$RGO_sim),
            min = min(result$RGO_sim),
            max = max(result$RGO_sim),
            n_pop = length(result$RGO_sim),
            output = saved$main_file
          )
        },
        error = function(e) {
          list(
            success = FALSE,
            error = conditionMessage(e)
          )
        }
      )

      if (isTRUE(scenario_result$success)) {

        log_message(
          batch_log,
          random_id, " / ", scenario,
          ": completed; mean RGO_sim=",
          format(scenario_result$mean, digits = 7),
          "; min=", format(scenario_result$min, digits = 7),
          "; max=", format(scenario_result$max, digits = 7),
          "; output=", scenario_result$output
        )

        species_records[[length(species_records) + 1L]] <- data.frame(
          Species = species,
          Random = random_id,
          Scenario = scenario,
          Status = "SUCCESS",
          N_populations = scenario_result$n_pop,
          RGO_sim_mean = scenario_result$mean,
          RGO_sim_min = scenario_result$min,
          RGO_sim_max = scenario_result$max,
          Message = "",
          stringsAsFactors = FALSE
        )

      } else {

        log_message(
          batch_log,
          random_id, " / ", scenario,
          ": FAILED: ", scenario_result$error,
          level = "ERROR"
        )

        species_records[[length(species_records) + 1L]] <- data.frame(
          Species = species,
          Random = random_id,
          Scenario = scenario,
          Status = "FAILED",
          N_populations = NA_integer_,
          RGO_sim_mean = NA_real_,
          RGO_sim_min = NA_real_,
          RGO_sim_max = NA_real_,
          Message = scenario_result$error,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(species_records)) {
    species_summary <- data.table::rbindlist(
      species_records,
      fill = TRUE
    )
    safe_write_csv(
      as.data.frame(species_summary),
      file.path(species_sim_root, BATCH_SUMMARY_NAME)
    )
    all_batch_records[[species]] <- as.data.frame(species_summary)
  }

  log_message(
    batch_log,
    "Finished species ", species
  )
}


# ============================================================
# 8. FINAL BATCH SUMMARY
# ============================================================

if (length(all_batch_records)) {

  final_summary <- data.table::rbindlist(
    all_batch_records,
    fill = TRUE
  )

  final_summary_file <- file.path(
    BASE_ROOT,
    "RGO_sim_batch_summary_all_species.csv"
  )

  safe_write_csv(
    as.data.frame(final_summary),
    final_summary_file
  )

  cat("\n============================================================\n")
  cat("RGO_sim batch calculation finished.\n")
  cat("Summary:", final_summary_file, "\n")
  cat("============================================================\n")

} else {

  cat("\nNo RGO_sim result was generated. Check the species-level batch logs.\n")
}
