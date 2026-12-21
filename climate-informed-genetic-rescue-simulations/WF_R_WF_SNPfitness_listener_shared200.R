# ============================================================
# Apa_R_WF_SNPfitness_listener.R
#
# R listener for the Apa WF direct-SNP-fitness simulation.
# The fitness calculation is retained from the original
# SNP-frequency-based script:
#
#   g_effect = genotype dosage - 2 * 2020 ALT frequency
#   contrib  = beta * sign(delta climate) * g_effect * abs(delta climate)
#   genetic fitness = 1 + 0.5 * tanh(alpha * ind_score)
#   climate baseline = exp(-lambda * relative_suitability_loss * generation / MAX_GENERATION)
#   final fitness = genetic fitness * climate baseline + N(0, 0.01)
#
# Generation-0 founder individuals are assigned fitnessScaling = 1.0
# directly in SLiM; this R listener starts at generation 1.
# R returns generation-specific individual fitness to SLiM.
# SLiM assigns it in late() for reproduction in the next generation
# and outputs per-population mean raw fitness.
# ============================================================

library(data.table)

# ============================================================
# 1. COMMAND LINE, PATHS AND PARAMETERS
# ============================================================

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
    stop("Arguments --run_dir, --shared_dir, and --template_dir are required.")
}

run_dir <- normalizePath(run_dir, winslash = "/", mustWork = FALSE)
shared_dir <- normalizePath(shared_dir, winslash = "/", mustWork = FALSE)
template_dir <- normalizePath(template_dir, winslash = "/", mustWork = FALSE)
species_code <- get_opt("species", "Apa")
workflow_root <- get_opt(
    "workflow_root",
    "your/path/to/species_workflow"
)

climate_vars_arg <- get_opt("climate_vars", "bio3,bio5,bio8,bio15,bio16")
env_vars <- trimws(strsplit(climate_vars_arg, ",", fixed = TRUE)[[1]])
env_vars <- env_vars[nzchar(env_vars)]
if (!length(env_vars)) stop("climate_vars cannot be empty.")

alpha <- as.numeric(get_opt("alpha", "1"))
Esd <- as.numeric(get_opt("Esd", "0.01"))
lambda <- as.numeric(get_opt("lambda", "1"))
N_FIXED <- as.integer(get_opt("n_fixed", "200"))
MAX_GENERATION <- as.integer(get_opt("max_generation", "80"))
INPUT_TIMEOUT_SEC <- as.numeric(get_opt("input_timeout_sec", "3600"))
READY_TIMEOUT_SEC <- as.numeric(get_opt("ready_timeout_sec", "3600"))
FITNESS_SEED <- as.integer(get_opt("fitness_seed", "100001"))

if (!is.finite(alpha) || !is.finite(Esd) || Esd < 0 || !is.finite(lambda) || lambda < 0) {
    stop("Invalid alpha, Esd, or lambda parameter.")
}
if (!is.finite(N_FIXED) || N_FIXED < 1L || !is.finite(MAX_GENERATION) || MAX_GENERATION < 1L) {
    stop("Invalid n_fixed or max_generation parameter.")
}
if (!is.finite(INPUT_TIMEOUT_SEC) || INPUT_TIMEOUT_SEC <= 0 ||
    !is.finite(READY_TIMEOUT_SEC) || READY_TIMEOUT_SEC <= 0) {
    stop("Timeout values must be positive.")
}

base_dir <- run_dir
r_part_dir <- file.path(run_dir, "R_part")
input_dir <- file.path(run_dir, "SLiM_part", "ALT_output")
output_dir <- file.path(r_part_dir, "pop_fitness")
env_dir <- get_opt(
    "climate_yearly_dir",
    file.path(template_dir, "R_part", paste0(species_code, "_climate_yearly"))
)
fitness_component_dir <- file.path(run_dir, "SLiM_part", "fitness_component_diagnostics")
ref_freq_file <- file.path(shared_dir, "population_snp_freq_random200.tsv")
beta_file <- get_opt("beta_file", file.path(template_dir, "R_part", "SNP_climate_beta_matrix.csv"))
population_order_file <- file.path(shared_dir, "RDA", "population_order.csv")

maxent_result_dir <- file.path(
    workflow_root, "maxent", "future_ssp585_2080", "Maxent_result"
)
location_file <- get_opt(
    "location_file",
    file.path(workflow_root, "population_locations", paste0(species_code, "_location.csv"))
)
suitability_now_file <- get_opt(
    "suitability_now_file",
    file.path(maxent_result_dir, paste0(species_code, "_avg.asc"))
)
suitability_future_file <- get_opt(
    "suitability_future_file",
    file.path(maxent_result_dir, paste0(species_code, "_average_ssp585_2081-2100_avg.asc"))
)

run_ready_flag <- file.path(run_dir, "SLiM_part", "WF_SNPfitness_run_ready.flag")
run_request_flag <- file.path(run_dir, "SLiM_part", "WF_SNPfitness_run_request.flag")
listener_log_file <- file.path(r_part_dir, "WF_SNPfitness_R_listener.log")

for (d in c(r_part_dir, input_dir, output_dir, fitness_component_dir)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(d)) stop("Unable to create directory: ", d)
}
setwd(r_part_dir)

# Unique token: the ready marker must belong to this exact R/SLiM run.
run_id <- paste0(format(Sys.time(), "%Y%m%d%H%M%OS6"), "_", Sys.getpid())
log_listener <- function(message) {
    cat(
        format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", as.character(message), "\n",
        file = listener_log_file, append = TRUE, sep = ""
    )
}

if (file.exists(run_ready_flag)) file.remove(run_ready_flag)
if (file.exists(run_request_flag)) file.remove(run_request_flag)
writeLines(paste0("R listener started; run_id=", run_id), listener_log_file, useBytes = TRUE)
log_listener("Old handshake markers cleared at R startup.")

required_static_files <- c(
    ref_freq_file, beta_file, population_order_file, env_dir,
    location_file, suitability_now_file, suitability_future_file
)
missing_static <- required_static_files[!file.exists(required_static_files)]
if (length(missing_static)) {
    stop("Required input file(s) are missing from the fitness listener:\n", paste(missing_static, collapse = "\n"))
}
if (!requireNamespace("terra", quietly = TRUE)) {
    stop("The terra package is required. Install it with install.packages('terra').")
}

# ============================================================
# 2. MODEL PARAMETERS
# ============================================================

# ============================================================
# 3. CLIMATE VARIABLE NAME MATCHING
# ============================================================

# Convert climate variable names to a common key.
# Examples:
#   bio3, bio_3, BIO_3, bio.3, bio-3 -> bio3
normalize_env_name <- function(x) {
    tolower(gsub("[^[:alnum:]]", "", trimws(x)))
}


# Match requested env_vars to the actual column names in a file.
# Returns a named vector: names are requested env_vars and values
# are the corresponding original column names in the source file.
match_env_columns <- function(available_names,
                              requested_vars,
                              source_label = "input file") {

    available_key <- normalize_env_name(available_names)
    requested_key <- normalize_env_name(requested_vars)

    if (anyDuplicated(requested_key)) {
        duplicated_vars <- unique(
            requested_vars[
                duplicated(requested_key) |
                duplicated(requested_key, fromLast = TRUE)
            ]
        )

        stop(
            "env_vars contains duplicated variable names after normalization: ",
            paste(duplicated_vars, collapse = ", ")
        )
    }

    # Find matches only for the requested climate variables.
    # Unrelated columns in climate CSVs (e.g. longitude/latitude)
    # are not required to have globally unique normalized names.
    match_positions <- lapply(
        requested_key,
        function(key) which(available_key == key)
    )

    names(match_positions) <- requested_vars

    ambiguous_idx <- which(lengths(match_positions) > 1)

    if (length(ambiguous_idx) > 0) {

        ambiguous_original <- unique(
            unlist(
                lapply(
                    match_positions[ambiguous_idx],
                    function(idx) available_names[idx]
                ),
                use.names = FALSE
            )
        )

        stop(
            "Ambiguous climate variable columns in ",
            source_label,
            ": ",
            paste(ambiguous_original, collapse = ", "),
            ". More than one source column matches the same requested ",
            "variable after ignoring punctuation and letter case. ",
            "Please keep only one version."
        )
    }

    missing_idx <- which(lengths(match_positions) == 0)

    if (length(missing_idx) > 0) {

        available_env <- available_names[
            grepl(
                "^bio",
                normalize_env_name(available_names)
            )
        ]

        stop(
            "Cannot match climate variables in ",
            source_label,
            ". Missing requested variables: ",
            paste(requested_vars[missing_idx], collapse = ", "),
            ". Available climate columns: ",
            paste(available_env, collapse = ", "),
            ". Matching ignores underscores, dots, hyphens, spaces, ",
            "and letter case."
        )
    }

    matched_idx <- vapply(
        match_positions,
        function(idx) idx[1],
        integer(1)
    )

    stats::setNames(
        available_names[matched_idx],
        requested_vars
    )
}


# Standardize climate columns in a climate CSV to the names in env_vars.
# The Population column is also recognized case-insensitively.
standardize_climate_columns <- function(climate_dt,
                                        required_vars,
                                        source_label = "climate file") {

    pop_idx <- which(
        normalize_env_name(names(climate_dt)) == "population"
    )

    if (length(pop_idx) != 1) {
        stop(
            "Expected exactly one Population column in ",
            source_label,
            "; found ",
            length(pop_idx),
            ". Available columns: ",
            paste(names(climate_dt), collapse = ", ")
        )
    }

    if (names(climate_dt)[pop_idx] != "Population") {
        data.table::setnames(
            climate_dt,
            old = names(climate_dt)[pop_idx],
            new = "Population"
        )
    }

    env_map <- match_env_columns(
        available_names = names(climate_dt),
        requested_vars = required_vars,
        source_label = source_label
    )

    old_names <- unname(env_map[required_vars])

    # Rename source columns to the exact env_vars names.
    # This lets all downstream calculations use env_vars unchanged.
    rename_needed <- old_names != required_vars

    if (any(rename_needed)) {
        data.table::setnames(
            climate_dt,
            old = old_names[rename_needed],
            new = required_vars[rename_needed]
        )
    }

    climate_dt
}


# ============================================================
# 4. LOAD SNP-CLIMATE BETA MATRIX
# ============================================================

log_listener("Loading SNP-climate beta matrix.")
beta_dt <- fread(beta_file)

if (ncol(beta_dt) < 2) {
    stop("Beta matrix must contain a SNP identifier column and climate columns.")
}

snps <- as.character(beta_dt[[1]])
beta_columns <- names(beta_dt)[-1]

# Match columns independent of underscore/dot/hyphen/case differences.
beta_col_map <- match_env_columns(
    available_names = beta_columns,
    requested_vars = env_vars,
    source_label = beta_file
)

# Select the matched source columns in exactly the env_vars order.
beta_actual_cols <- unname(beta_col_map[env_vars])

beta_mat <- as.matrix(
    beta_dt[, ..beta_actual_cols]
)

# Standardize the matrix column names to the user's env_vars.
colnames(beta_mat) <- env_vars

cat("\nBeta climate-variable matching:\n")
print(
    data.frame(
        requested_env_var = env_vars,
        matched_beta_column = beta_actual_cols,
        stringsAsFactors = FALSE
    ),
    row.names = FALSE
)

storage.mode(beta_mat) <- "numeric"
rownames(beta_mat) <- snps

n_snp <- nrow(beta_mat)

if (any(!is.finite(beta_mat))) {
    stop("The beta matrix contains NA, NaN, or infinite values.")
}

cat(
    "Beta matrix loaded:",
    nrow(beta_mat), "SNPs x",
    ncol(beta_mat), "climate variables\n"
)


# ============================================================
# 5. LOAD 2020 POPULATION-SPECIFIC SNP FREQUENCIES
# ============================================================

log_listener("Loading 2020 reference SNP frequencies.")
ref_freq_dt <- fread(ref_freq_file)

if (ncol(ref_freq_dt) < 2) {
    stop("Reference frequency file must contain population and SNP columns.")
}

ref_pop <- as.character(ref_freq_dt[[1]])

ref_freq_mat <- as.matrix(
    ref_freq_dt[, -1, with = FALSE]
)

storage.mode(ref_freq_mat) <- "numeric"

# The 200-SNP panel is sampled independently for each replicate.
# Reorder/subset the full beta matrix to exactly the same SNP IDs and order.
ref_snp_names <- names(ref_freq_dt)[-1]
if (length(ref_snp_names) != ncol(ref_freq_mat) || anyDuplicated(ref_snp_names)) {
    stop("The randomly sampled SNP panel contains missing or duplicated SNP column names.")
}
if (anyDuplicated(rownames(beta_mat))) {
    stop("The SNP-climate beta matrix contains duplicated SNP IDs.")
}
beta_idx <- match(ref_snp_names, rownames(beta_mat))
if (anyNA(beta_idx)) {
    stop(
        "The following randomly sampled SNPs are absent from the beta matrix: ",
        paste(ref_snp_names[is.na(beta_idx)], collapse = ", ")
    )
}
beta_mat <- beta_mat[beta_idx, , drop = FALSE]
rownames(beta_mat) <- ref_snp_names
colnames(ref_freq_mat) <- ref_snp_names
n_snp <- length(ref_snp_names)

if (ncol(ref_freq_mat) != n_snp || nrow(beta_mat) != n_snp) {
    stop("The 200-SNP frequency matrix and beta matrix have inconsistent SNP dimensions or order.")
}

if (any(!is.finite(ref_freq_mat))) {
    stop("The reference SNP-frequency matrix contains NA or non-finite values.")
}

if (any(ref_freq_mat < 0 | ref_freq_mat > 1)) {
    stop("Reference SNP frequencies must be between 0 and 1.")
}

cat(
    "2020 reference SNP frequencies loaded:",
    nrow(ref_freq_mat), "populations x",
    ncol(ref_freq_mat), "SNPs\n"
)


# ============================================================
# 6. MAXENT HABITAT-SUITABILITY LOSS
# ============================================================

# Load population locations.
log_listener("Loading population locations and MaxEnt suitability rasters.")
loc <- fread(
    location_file,
    data.table = FALSE
)

# Accept pop / POP / Population / population.
pop_col_idx <- which(
    tolower(names(loc)) %in% c("pop", "population")
)

if (length(pop_col_idx) != 1) {
    stop(
        "Population location file must contain exactly one population ",
        "column (pop/POP/Population). Found: ",
        length(pop_col_idx),
        ". Available columns: ",
        paste(names(loc), collapse = ", ")
    )
}

names(loc)[pop_col_idx] <- "pop"

if (!all(c("lon", "lat") %in% names(loc))) {
    stop(
        "Population location file must contain lon and lat columns. ",
        "Available columns: ",
        paste(names(loc), collapse = ", ")
    )
}

loc$pop <- as.character(loc$pop)
loc$lon <- as.numeric(loc$lon)
loc$lat <- as.numeric(loc$lat)

if (nrow(loc) != nrow(ref_freq_mat)) {
    stop(
        "Population number mismatch: reference frequency file has ",
        nrow(ref_freq_mat),
        " populations, but location file has ",
        nrow(loc),
        " populations."
    )
}

if (anyNA(loc$lon) || anyNA(loc$lat) ||
    any(!is.finite(loc$lon)) || any(!is.finite(loc$lat))) {
    stop("Population location file contains missing or invalid lon/lat values.")
}

# Map p0/p1/... in the shared SNP panel to real population names using
# the exact population order saved by the replicate-specific RDA preparation (step 02).
if (anyDuplicated(loc$pop)) stop("The pop column in the population-location file contains duplicates.")
order_dt <- fread(population_order_file, data.table = FALSE)
if (!all(c("POP", "SLiM_label", "Population") %in% names(order_dt))) {
    stop("population_order.csv must contain POP, SLiM_label, and Population columns.")
}
order_dt$POP <- as.integer(order_dt$POP)
order_dt <- order_dt[order(order_dt$POP), , drop = FALSE]
if (nrow(order_dt) != length(ref_pop) ||
    !identical(as.character(order_dt$SLiM_label), ref_pop)) {
    stop("The population_order.csv does not match the p0...pN labels in the shared 200-SNP panel.")
}
expected_population_names <- as.character(order_dt$Population)
loc_idx <- match(expected_population_names, loc$pop)
if (anyNA(loc_idx)) {
    stop(
        "The MaxEnt location file is missing the following populations: ",
        paste(expected_population_names[is.na(loc_idx)], collapse = ", ")
    )
}
loc_ref <- loc[loc_idx, , drop = FALSE]
location_match_method <- "shared population_order.csv exact-name matching"

cat(
    "Population locations matched using: ",
    location_match_method,
    "\n",
    sep = ""
)

# SLiM POP 0 corresponds to row 1 in ref_freq_mat and loc_ref.
pop_points <- terra::vect(
    loc_ref,
    geom = c("lon", "lat"),
    crs = "EPSG:4326"
)

suit_now_raster <- terra::rast(suitability_now_file)
suit_future_raster <- terra::rast(suitability_future_file)

if (terra::nlyr(suit_now_raster) != 1L ||
    terra::nlyr(suit_future_raster) != 1L) {
    stop("Current and future MaxEnt suitability files must each contain exactly one raster layer.")
}

# Extract population suitability values.
# If a raster has no CRS metadata, assume longitude/latitude,
# consistent with the original MaxEnt listener.
extract_population_suitability <- function(raster, points, raster_label) {

    raster_crs <- terra::crs(raster)

    if (is.na(raster_crs) || !nzchar(raster_crs)) {
        terra::crs(raster) <- "EPSG:4326"
        raster_crs <- terra::crs(raster)

        warning(
            raster_label,
            " has no CRS metadata. Assuming EPSG:4326 (longitude/latitude)."
        )
    }

    points_for_extract <- terra::project(
        points,
        raster_crs
    )

    extracted <- terra::extract(
        raster,
        points_for_extract,
        ID = FALSE
    )

    values <- as.numeric(extracted[[1]])

    if (length(values) != nrow(loc_ref)) {
        stop(
            raster_label,
            " extraction returned ",
            length(values),
            " values for ",
            nrow(loc_ref),
            " populations."
        )
    }

    if (anyNA(values) || any(!is.finite(values))) {
        bad_idx <- which(is.na(values) | !is.finite(values))

        stop(
            raster_label,
            " returned NA/non-finite suitability for populations: ",
            paste(loc_ref$pop[bad_idx], collapse = ", "),
            ". Check population coordinates and raster extent."
        )
    }

    values
}

suitability_now <- extract_population_suitability(
    suit_now_raster,
    pop_points,
    "Current MaxEnt raster"
)

suitability_future <- extract_population_suitability(
    suit_future_raster,
    pop_points,
    "Future MaxEnt raster"
)

# Relative suitability loss, following the original MaxEnt script:
#   loss = (suitability_now - suitability_future) / suitability_now
# Future suitability improvement is not penalized.
# Loss is constrained to [0, 1]; if current suitability <= 0, loss = 0.
relative_suitability_loss <- numeric(length(suitability_now))

for (p in seq_along(suitability_now)) {

    if (suitability_now[p] > 0) {

        relative_suitability_loss[p] <-
            (
                suitability_now[p] -
                suitability_future[p]
            ) / suitability_now[p]

        relative_suitability_loss[p] <- max(
            0,
            relative_suitability_loss[p]
        )

        relative_suitability_loss[p] <- min(
            1,
            relative_suitability_loss[p]
        )

    } else {

        relative_suitability_loss[p] <- 0
    }
}

# Final climate baseline at generation 80 (time_fraction = 1).
final_climate_baseline <- exp(
    -lambda * relative_suitability_loss
)

# Save a diagnostic table to verify population-to-raster matching.
climate_load_check <- data.frame(
    SLiM_POP = 0:(length(ref_pop) - 1L),
    Reference_population = ref_pop,
    Location_population = loc_ref$pop,
    Longitude = loc_ref$lon,
    Latitude = loc_ref$lat,
    Suitability_now = suitability_now,
    Suitability_future = suitability_future,
    Relative_suitability_loss = relative_suitability_loss,
    Final_climate_baseline = final_climate_baseline,
    stringsAsFactors = FALSE
)

climate_load_check_file <- file.path(
    r_part_dir,
    paste0(species_code, "_MaxEnt_climate_load_check.csv")
)

write.csv(
    climate_load_check,
    climate_load_check_file,
    row.names = FALSE,
    quote = FALSE
)

cat("\n============================================\n")
cat("MaxEnt habitat-suitability loss initialized.\n")
cat("lambda = ", lambda, "\n", sep = "")
cat("Current raster: ", suitability_now_file, "\n", sep = "")
cat("Future raster: ", suitability_future_file, "\n", sep = "")
cat("Diagnostic file: ", climate_load_check_file, "\n\n", sep = "")
print(climate_load_check)
log_listener("MaxEnt suitability extraction and population matching completed.")
cat("============================================\n\n")


# ============================================================
# 7. CHECK CLIMATE FILE STRUCTURE
# ============================================================

check_climate_file <- function(file_path, required_vars) {

    if (!file.exists(file_path)) {
        stop("Climate file missing: ", file_path)
    }

    climate_dt <- fread(file_path)

    # Automatically standardize names such as bio_3 -> bio3.
    climate_dt <- standardize_climate_columns(
        climate_dt = climate_dt,
        required_vars = required_vars,
        source_label = basename(file_path)
    )

    climate_dt
}


# Validate the first climate transition before starting the handshake.
# This catches missing / malformed generation-1 climate inputs before
# SLiM begins waiting for the first fitness file.
# ============================================================

clim_gen0_file <- file.path(
    env_dir,
    "climate_gen_0_2020.csv"
)

clim_gen1_file <- file.path(
    env_dir,
    "climate_gen_1_2021.csv"
)

if (!file.exists(clim_gen0_file)) {
    stop("Generation-1 current climate file is missing: ", clim_gen0_file)
}
if (!file.exists(clim_gen1_file)) {
    stop("Generation-1 future climate file is missing: ", clim_gen1_file)
}

clim_gen0_check <- check_climate_file(clim_gen0_file, env_vars)
clim_gen1_check <- check_climate_file(clim_gen1_file, env_vars)

check_first_generation_climate <- function(x, file_label) {
    if (!("Population" %in% names(x))) {
        stop("Population column is missing in ", file_label)
    }

    pop_ids <- suppressWarnings(as.integer(as.character(x$Population)))

    if (anyNA(pop_ids)) {
        stop("Population column contains non-integer IDs in ", file_label)
    }

    expected_ids <- 0:(nrow(ref_freq_mat) - 1L)

    if (nrow(x) != length(expected_ids) ||
        !setequal(pop_ids, expected_ids)) {
        stop(
            "Population IDs in ", file_label,
            " do not match SLiM POP IDs 0-", max(expected_ids),
            ". Found: ", paste(pop_ids, collapse = ", ")
        )
    }

    climate_values <- as.matrix(x[, ..env_vars])
    storage.mode(climate_values) <- "numeric"

    if (any(!is.finite(climate_values))) {
        stop("Missing / non-finite climate values in ", file_label)
    }

    invisible(TRUE)
}

check_first_generation_climate(clim_gen0_check, clim_gen0_file)
check_first_generation_climate(clim_gen1_check, clim_gen1_file)

log_listener("Generation-1 climate inputs passed preflight checks.")

# Start a clean diagnostics set only after static inputs and the first
# climate transition have passed validation.
old_component_files <- list.files(
    fitness_component_dir,
    pattern = "\\.(csv|tsv)$",
    full.names = TRUE
)

if (length(old_component_files) > 0) {
    unlink(old_component_files)
}

log_listener("Old fitness-component diagnostic files cleared.")

# Publish the request only after static inputs and the first climate
# transition have been validated. SLiM waits for this request and echoes
# the same token in run_ready_flag, preventing stale-marker confusion.
writeLines(
    run_id,
    run_request_flag,
    useBytes = TRUE
)

log_listener(paste0("Published run request token: ", run_id))

cat("R input validation completed. Waiting for matching SLiM handshake...\n")

ready_wait_start <- Sys.time()
ready_token <- ""

while (!identical(ready_token, run_id)) {

    if (file.exists(run_ready_flag)) {
        ready_lines <- readLines(run_ready_flag, warn = FALSE)
        if (length(ready_lines) > 0) {
            ready_token <- trimws(ready_lines[1])
        }
    }

    if (identical(ready_token, run_id)) {
        break
    }

    elapsed <- as.numeric(
        difftime(Sys.time(), ready_wait_start, units = "secs")
    )

    if (elapsed > READY_TIMEOUT_SEC) {
        stop(
            "Timed out waiting for SLiM handshake for run_id=", run_id,
            ". Ready marker: ", run_ready_flag,
            ". Check that the matching SLiM script was started."
        )
    }

    Sys.sleep(1)
}

log_listener("Matching SLiM handshake received. Starting fitness listener.")
cat("Matching SLiM initialization detected. Starting fitness listener.\n")


# ============================================================

# ============================================================
# 8. INITIALIZE FITNESS-COMPONENT DIAGNOSTICS
# ============================================================

population_component_file <- file.path(
    fitness_component_dir,
    "fitness_components_by_population.tsv"
)

overall_component_file <- file.path(
    fitness_component_dir,
    "fitness_components_overall_by_generation.tsv"
)

# Generation 0 is the founder baseline:
# base fitness = 1, time_fraction = 0, loss coefficient = 1,
# final fitness = 1. MaxEnt loss begins affecting fitness from generation 1.
gen0_components <- data.table(
    Generation = 0L,
    Year = 2020L,
    POP = seq_len(nrow(ref_freq_mat)) - 1L,
    Population = loc_ref$pop,
    N = N_FIXED,
    Mean_base_fitness_before_loss = 1.0,
    Relative_suitability_loss = relative_suitability_loss,
    Time_fraction = 0.0,
    Suitability_loss_coefficient = 1.0,
    Mean_fitness_after_loss_before_noise = 1.0,
    Mean_random_noise = 0.0,
    Mean_final_fitness = 1.0
)

gen0_file <- file.path(
    fitness_component_dir,
    "fitness_components_gen_0.csv"
)

fwrite(gen0_components, gen0_file)

fwrite(
    gen0_components,
    population_component_file,
    sep = "\t"
)

gen0_overall <- data.table(
    Generation = 0L,
    Year = 2020L,
    N = nrow(ref_freq_mat) * N_FIXED,
    Mean_base_fitness_before_loss = 1.0,
    Mean_relative_suitability_loss = mean(relative_suitability_loss),
    Time_fraction = 0.0,
    Mean_suitability_loss_coefficient = 1.0,
    Mean_fitness_after_loss_before_noise = 1.0,
    Mean_random_noise = 0.0,
    Mean_final_fitness = 1.0
)

fwrite(
    gen0_overall,
    overall_component_file,
    sep = "\t"
)

cat(
    "Generation-0 fitness-component baseline saved to: ",
    gen0_file,
    "\n",
    sep = ""
)

log_listener("Generation-0 fitness-component baseline saved.")


# ============================================================
# 9. PROCESS GENERATIONS SEQUENTIALLY
# ============================================================

# Use matched fitness-noise seeds across the four scenarios of one replicate.
set.seed(FITNESS_SEED)
log_listener(paste0("Fitness-noise RNG seed: ", FITNESS_SEED))

for (gen_id in seq_len(MAX_GENERATION)) {

    error_file <- file.path(
        output_dir,
        paste0("genotype_gen_", gen_id, ".error")
    )
    if (file.exists(error_file)) file.remove(error_file)

    tryCatch({

    cat(
        "\n--------------------------------------------\n",
        "Waiting for SLiM generation ", gen_id, "\n",
        "--------------------------------------------\n",
        sep = ""
    )

    geno_file <- file.path(
        input_dir,
        paste0("genotype_gen_", gen_id, ".tsv")
    )

    geno_flag <- file.path(
        input_dir,
        paste0("genotype_gen_", gen_id, ".done")
    )

    fitness_file <- file.path(
        output_dir,
        paste0("genotype_gen_", gen_id, "_fitness.csv")
    )

    fitness_flag <- file.path(
        output_dir,
        paste0("genotype_gen_", gen_id, ".done")
    )

    log_listener(paste0("Generation ", gen_id, ": waiting for genotype input."))

    # --------------------------------------------------------
    # Wait until SLiM has completed the genotype export.
    # The .done flag is written only after the TSV is complete.
    # --------------------------------------------------------

    wait_start <- Sys.time()

    while (!file.exists(geno_flag) || !file.exists(geno_file)) {

        elapsed <- as.numeric(
            difftime(Sys.time(), wait_start, units = "secs")
        )

        if (elapsed > INPUT_TIMEOUT_SEC) {
            stop(
                "Timed out waiting for genotype input at generation ",
                gen_id,
                ". Expected: ",
                geno_file
            )
        }

        Sys.sleep(1)
    }

    log_listener(paste0("Generation ", gen_id, ": genotype file and .done flag detected."))
    cat("Reading genotype file: ", geno_file, "\n", sep = "")

    geno <- fread(geno_file)

    if (!all(c("POP", "IND") %in% names(geno))) {
        stop(
            "Genotype file must contain POP and IND columns: ",
            geno_file
        )
    }

    pop <- as.integer(geno$POP)
    ind <- as.integer(geno$IND)

    if (anyNA(pop) || anyNA(ind)) {
        stop("POP or IND contains non-integer/missing values in ", geno_file)
    }

    geno_mat <- as.matrix(
        geno[, -(1:2), with = FALSE]
    )

    storage.mode(geno_mat) <- "numeric"

    n_ind <- nrow(geno_mat)

    if (ncol(geno_mat) != n_snp) {
        stop(
            "Generation ", gen_id,
            " genotype file contains ", ncol(geno_mat),
            " SNPs, but beta matrix contains ", n_snp, " SNPs."
        )
    }

    if (any(!is.finite(geno_mat))) {
        stop("Genotype matrix contains NA or non-finite values at generation ", gen_id)
    }

    if (any(!geno_mat %in% c(0, 1, 2))) {
        stop("Genotype dosage must be 0, 1, or 2 at generation ", gen_id)
    }

    # --------------------------------------------------------
    # Map SLiM population IDs to rows in the 2020 reference matrix.
    # SLiM POP 0 corresponds to reference row 1, etc.
    # --------------------------------------------------------

    ref_row_idx <- pop + 1L

    if (any(ref_row_idx < 1 | ref_row_idx > nrow(ref_freq_mat))) {
        stop(
            "SLiM POP ID exceeds reference population number at generation ",
            gen_id,
            ". POP range: ",
            min(pop), "-", max(pop),
            "; reference populations: ", nrow(ref_freq_mat)
        )
    }

    pop_order <- sort(unique(pop))

    pop_counts <- tabulate(
        pop + 1L,
        nbins = nrow(ref_freq_mat)
    )

    if (length(pop_counts) != nrow(ref_freq_mat) ||
        any(pop_counts != N_FIXED)) {
        stop(
            "WF population census check failed at generation ",
            gen_id,
            ". Every population should contain ",
            N_FIXED,
            " individuals. Counts: ",
            paste(pop_counts, collapse = ", ")
        )
    }


    # --------------------------------------------------------
    # 7. CLIMATE MATCHING: generation t -> t+1
    #
    # gen 1: 2020 -> 2021
    # gen 2: 2021 -> 2022
    # ...
    # gen 80: 2099 -> 2100
    # --------------------------------------------------------

    year_current <- 2019 + gen_id
    year_future <- 2020 + gen_id

    clim_file_current <- file.path(
        env_dir,
        paste0(
            "climate_gen_",
            gen_id - 1,
            "_",
            year_current,
            ".csv"
        )
    )

    clim_file_future <- file.path(
        env_dir,
        paste0(
            "climate_gen_",
            gen_id,
            "_",
            year_future,
            ".csv"
        )
    )

    clim_cur <- check_climate_file(
        clim_file_current,
        env_vars
    )

    clim_fut <- check_climate_file(
        clim_file_future,
        env_vars
    )

    # Climate Population values correspond to SLiM POP IDs.
    clim_cur_pop <- suppressWarnings(
        as.integer(as.character(clim_cur$Population))
    )

    clim_fut_pop <- suppressWarnings(
        as.integer(as.character(clim_fut$Population))
    )

    if (anyNA(clim_cur_pop) || anyNA(clim_fut_pop)) {
        stop(
            "Climate Population column must contain numeric SLiM POP IDs. ",
            "Generation: ", gen_id
        )
    }

    cur_idx <- match(pop_order, clim_cur_pop)
    fut_idx <- match(pop_order, clim_fut_pop)

    if (anyNA(cur_idx) || anyNA(fut_idx)) {
        stop(
            "Climate population matching failed at generation ",
            gen_id,
            ". Check the Population column in the climate files."
        )
    }

    clim_cur_mat <- as.matrix(
        clim_cur[cur_idx, ..env_vars]
    )

    clim_fut_mat <- as.matrix(
        clim_fut[fut_idx, ..env_vars]
    )

    storage.mode(clim_cur_mat) <- "numeric"
    storage.mode(clim_fut_mat) <- "numeric"

    if (any(!is.finite(clim_cur_mat)) ||
        any(!is.finite(clim_fut_mat))) {
        stop("Climate data contain NA or non-finite values at generation ", gen_id)
    }

    # Population-level climate change from t to t+1.
    delta_env_mat <- clim_fut_mat - clim_cur_mat

    # Expand population-level climate change to individual rows.
    individual_pop_row <- match(pop, pop_order)

    delta_mat <- delta_env_mat[
        individual_pop_row,
        ,
        drop = FALSE
    ]


    # --------------------------------------------------------
    # 8. INDIVIDUAL GENETIC SCORE
    #
    # Preserve the original formula:
    #
    # g_effect = g - 2 * p_ref
    # contrib  = beta * sign(delta) * g_effect
    # contrib  = contrib * abs(delta)
    #
    # p_ref is the individual's population-specific 2020 ALT
    # allele frequency at that SNP.
    # --------------------------------------------------------

    ind_score_mat <- numeric(n_ind)

    for (j in seq_len(n_ind)) {

        ind_score <- 0

        for (i in seq_len(n_snp)) {

            # Current individual ALT dosage: 0 / 1 / 2.
            g <- geno_mat[j, i]

            # 2020 ALT frequency in the individual's original population.
            p_ref <- ref_freq_mat[
                ref_row_idx[j],
                i
            ]

            # Fixed genetic reference point.
            g_effect <- g - 2 * p_ref

            for (k in seq_along(env_vars)) {

                beta <- beta_mat[i, k]
                delta <- delta_mat[j, k]

                if (is.na(delta) || delta == 0) {
                    next
                }

                dir <- sign(delta)

                contrib <- beta * dir * g_effect

                # Keep the original climate-change magnitude weighting.
                contrib <- contrib * abs(delta)

                ind_score <- ind_score + contrib
            }
        }

        ind_score_mat[j] <- ind_score
    }


    # --------------------------------------------------------
    # 9. GENETIC FITNESS
    #
    # Preserve the uploaded WF script's direct-SNP fitness formula:
    #   genetic_fitness = 1 + 0.5 * tanh(alpha * ind_score)
    # --------------------------------------------------------

    genetic_fitness <- 1 +
        0.5 *
        tanh(alpha * ind_score_mat)


    # --------------------------------------------------------
    # 10. TIME-DEPENDENT MAXENT CLIMATE PENALTY
    #
    #   time_fraction = generation / MAX_GENERATION
    #   climate_baseline = exp(-lambda * relative_loss * time_fraction)
    #
    # SLiM POP 0 maps to row 1 of the MaxEnt population-loss vector.
    # --------------------------------------------------------

    time_fraction <- gen_id / MAX_GENERATION

    time_fraction <- max(
        0,
        min(1, time_fraction)
    )

    loss_ind <- relative_suitability_loss[ref_row_idx]

    # This is the multiplicative fitness coefficient contributed by
    # MaxEnt relative suitability loss. It is population-specific and
    # shared by all individuals belonging to the same SLiM POP.
    suitability_loss_coefficient <- exp(
        -lambda *
        loss_ind *
        time_fraction
    )

    # --------------------------------------------------------
    # 11. FINAL INDIVIDUAL FITNESS
    #
    #   base_fitness = genetic_fitness
    #   fitness_after_loss = base_fitness * loss_coefficient
    #   final_fitness = fitness_after_loss + random_noise
    #
    # The MaxEnt coefficient is applied to EVERY individual before
    # random noise is added, matching the uploaded old script.
    # --------------------------------------------------------

    base_fitness <- genetic_fitness

    fitness_after_loss_before_noise <-
        base_fitness * suitability_loss_coefficient

    fitness_noise <- rnorm(
        n = length(base_fitness),
        mean = 0,
        sd = Esd
    )

    fitness <- fitness_after_loss_before_noise + fitness_noise

    if (any(!is.finite(fitness))) {
        stop("Non-finite individual fitness at generation ", gen_id)
    }

    if (any(fitness < 0)) {
        stop(
            "Negative WF fitness detected at generation ",
            gen_id,
            ". Check the genetic fitness and MaxEnt penalty."
        )
    }


    # --------------------------------------------------------
    # 12. SAVE FITNESS-COMPONENT DIAGNOSTICS
    #
    # One row per population:
    #   - mean base genetic fitness before MaxEnt loss
    #   - relative suitability loss
    #   - MaxEnt loss coefficient
    #   - mean fitness after the multiplier, before noise
    #   - mean final fitness after noise (the value sent to SLiM)
    # --------------------------------------------------------

    individual_components <- data.table(
        POP = pop,
        IND = ind,
        Base_fitness_before_loss = base_fitness,
        Relative_suitability_loss = loss_ind,
        Time_fraction = time_fraction,
        Suitability_loss_coefficient = suitability_loss_coefficient,
        Fitness_after_loss_before_noise = fitness_after_loss_before_noise,
        Random_noise = fitness_noise,
        Final_fitness = fitness
    )

    population_components <- individual_components[
        ,
        .(
            N = .N,
            Mean_base_fitness_before_loss =
                mean(Base_fitness_before_loss),
            Relative_suitability_loss =
                mean(Relative_suitability_loss),
            Time_fraction =
                mean(Time_fraction),
            Suitability_loss_coefficient =
                mean(Suitability_loss_coefficient),
            Mean_fitness_after_loss_before_noise =
                mean(Fitness_after_loss_before_noise),
            Mean_random_noise =
                mean(Random_noise),
            Mean_final_fitness =
                mean(Final_fitness)
        ),
        by = POP
    ]

    population_components[
        ,
        `:=`(
            Generation = gen_id,
            Year = year_future,
            Population = loc_ref$pop[POP + 1L]
        )
    ]

    setcolorder(
        population_components,
        c(
            "Generation",
            "Year",
            "POP",
            "Population",
            "N",
            "Mean_base_fitness_before_loss",
            "Relative_suitability_loss",
            "Time_fraction",
            "Suitability_loss_coefficient",
            "Mean_fitness_after_loss_before_noise",
            "Mean_random_noise",
            "Mean_final_fitness"
        )
    )

    generation_component_file <- file.path(
        fitness_component_dir,
        paste0("fitness_components_gen_", gen_id, ".csv")
    )

    fwrite(
        population_components,
        generation_component_file
    )

    fwrite(
        population_components,
        population_component_file,
        sep = "\t",
        append = TRUE,
        col.names = FALSE
    )

    overall_components <- data.table(
        Generation = gen_id,
        Year = year_future,
        N = length(fitness),
        Mean_base_fitness_before_loss = mean(base_fitness),
        Mean_relative_suitability_loss = mean(loss_ind),
        Time_fraction = time_fraction,
        Mean_suitability_loss_coefficient =
            mean(suitability_loss_coefficient),
        Mean_fitness_after_loss_before_noise =
            mean(fitness_after_loss_before_noise),
        Mean_random_noise = mean(fitness_noise),
        Mean_final_fitness = mean(fitness)
    )

    fwrite(
        overall_components,
        overall_component_file,
        sep = "\t",
        append = TRUE,
        col.names = FALSE
    )

    log_listener(
        paste0(
            "Generation ", gen_id,
            ": mean base fitness=",
            signif(mean(base_fitness), 6),
            "; mean MaxEnt coefficient=",
            signif(mean(suitability_loss_coefficient), 6),
            "; mean final fitness=",
            signif(mean(fitness), 6)
        )
    )

    # --------------------------------------------------------
    # 13. RETURN FITNESS TO SLiM
    #
    # Write the CSV first and the .done flag second.
    # SLiM waits for the .done flag before reading the CSV.
    # --------------------------------------------------------

    fitness_out <- data.table(
        POP = pop,
        IND = ind,
        fitness = fitness
    )

    # Remove stale output before publishing this generation's result.
    if (file.exists(fitness_flag)) file.remove(fitness_flag)
    if (file.exists(fitness_file)) file.remove(fitness_file)

    fwrite(
        fitness_out,
        fitness_file,
        sep = ",",
        quote = FALSE
    )

    writeLines(
        "done",
        fitness_flag,
        useBytes = TRUE
    )

    cat(
        "Generation ", gen_id,
        " completed. Time fraction: ",
        signif(time_fraction, 4),
        "; mean suitability-loss coefficient: ",
        signif(mean(suitability_loss_coefficient), 6),
        "; mean genetic fitness: ",
        signif(mean(genetic_fitness), 6),
        "; final fitness range: ",
        signif(min(fitness), 6), " to ",
        signif(max(fitness), 6),
        "; mean final fitness: ",
        signif(mean(fitness), 6),
        "\n",
        sep = ""
    )

    log_listener(
        paste0(
            "Generation ", gen_id,
            " completed; fitness CSV and .done flag were written."
        )
    )

    }, error = function(e) {

        error_message <- paste0(
            "R listener error at generation ",
            gen_id,
            ": ",
            conditionMessage(e)
        )

        try(
            writeLines(
                error_message,
                error_file,
                useBytes = TRUE
            ),
            silent = TRUE
        )

        log_listener(error_message)

        stop(error_message, call. = FALSE)
    })
}


# ============================================================
# 11. FINISH
# ============================================================

cat(
    "\nAll ",
    MAX_GENERATION,
    " generations have been processed.\n",
    "R fitness listener finished successfully.\n",
    "Fitness-component diagnostics: ",
    fitness_component_dir,
    "\n",
    sep = ""
)
