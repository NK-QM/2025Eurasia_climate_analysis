# ============================================================
# 02.2_identify_donors_from_climate_PCA.R
#
# Climate-only donor identification. No SNP data are read or used.
# Run once per species (after step 02 has produced population_order.csv).
# All Random replicates and all migration scenarios reuse this donor set.
#
# PCA space:
#   - Fit one PCA to pooled current + future climate values.
#   - Current and future climates are projected onto the same PC axes.
#   - Donor distances are unweighted Euclidean distances in PC1-PC2.
#
# Candidate score:
#   Self_distance = recipient current PC -> recipient future PC
#   Donor_distance = donor current PC -> recipient future PC
#   Improvement = Self_distance - Donor_distance
#   Eligible if Improvement > 0 and donor->recipient resistance cost > 0
#   Score = Improvement / Resistance_cost
#   Select the highest-scoring donor for each high-risk recipient.
#
# Inputs:
#   population_order.csv from step 02; current/future climate; high-risk list;
#   existing NSC pairwise resistance matrix (row=donor, column=recipient).
#
# Outputs:
#   <species>_rescue_donor_summary_all_high_risk_recipients.csv
#   candidate/eligible/best-donor tables, PCA positions, PCA model bundle,
#   population_order.csv, PCA_DONORS.done
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(terra)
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

species <- get_opt("species", "Apa")
pop_order_file <- get_opt("pop_order_file")
outdir <- get_opt("outdir")
current_climate_file <- get_opt("current_climate_file")
future_climate_file <- get_opt("future_climate_file")
high_pressure_file <- get_opt("high_pressure_file")
resistance_file <- get_opt("resistance_file")
climate_vars_arg <- get_opt("climate_vars", "bio1,bio8,bio10,bio12,bio13")
climate_vars <- trimws(strsplit(climate_vars_arg, ",", fixed = TRUE)[[1]])
climate_vars <- climate_vars[nzchar(climate_vars)]
K_axes <- suppressWarnings(as.integer(get_opt("k_axes", "2")))

if (any(vapply(list(pop_order_file, outdir, current_climate_file,
                    future_climate_file, high_pressure_file, resistance_file),
               is.null, logical(1)))) {
  stop(paste0(
    "Usage: Rscript 02.2_identify_donors_from_climate_PCA.R ",
    "--pop_order_file=... --outdir=... --current_climate_file=... ",
    "--future_climate_file=... --high_pressure_file=... ",
    "--resistance_file=... --climate_vars=bio1,bio8,..."
  ))
}
if (!is.finite(K_axes) || K_axes != 2L) {
  stop("This method uses Euclidean distances in PC1-PC2 space; k_axes must be 2.")
}
if (!length(climate_vars) || anyDuplicated(tolower(gsub("[^A-Za-z0-9]", "", climate_vars)))) {
  stop("climate_vars is empty or contains duplicated variables: ", climate_vars_arg)
}
required_files <- c(pop_order_file, current_climate_file, future_climate_file,
                    high_pressure_file, resistance_file)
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
cat("Analysis: climate-only PCA donor identification; SNP data are not used.\n")
cat("Climate variables:", paste(climate_vars, collapse = ", "), "\n")
cat("PCA distance: unweighted Euclidean distance in PC1-PC2.\n")
cat("Future climate:", future_climate_file, "\n")
cat("Donor resistance matrix:", resistance_file, "\n")

# ------------------------------------------------------------
# 1. Read population order from step 02 and validate it
# ------------------------------------------------------------
order_df <- fread(pop_order_file, data.table = FALSE, check.names = FALSE)
required_order_cols <- c("POP", "SLiM_label", "Population")
if (!all(required_order_cols %in% names(order_df))) {
  stop("population_order.csv must contain POP, SLiM_label, and Population columns.")
}
order_df$POP <- suppressWarnings(as.integer(as.character(order_df$POP)))
order_df <- order_df[order(order_df$POP), , drop = FALSE]
pop_order <- clean_name(order_df$Population)
slim_labels <- clean_name(order_df$SLiM_label)
expected_ids <- seq.int(0L, nrow(order_df) - 1L)
expected_labels <- paste0("p", expected_ids)
if (!identical(order_df$POP, expected_ids) || anyNA(pop_order) ||
    anyDuplicated(pop_order) || !identical(slim_labels, expected_labels)) {
  stop("The step-02 population_order.csv has invalid format, POP order, or SLiM labels.")
}
if (length(pop_order) < 2L) stop("At least two populations are required for donor identification.")
write.csv(order_df, file.path(outdir, "population_order.csv"), row.names = FALSE)

# ------------------------------------------------------------
# 2. Read and aggregate current climate by population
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
missing_current <- setdiff(pop_order, env_pop$pop)
if (length(missing_current)) stop("The current-climate file is missing populations: ", paste(missing_current, collapse = ", "))
env_pop <- env_pop[match(pop_order, env_pop$pop), , drop = FALSE]
if (!identical(env_pop$pop, pop_order)) stop("The current-climate data do not match the population order from step 02.")
current_raw <- env_pop[, climate_vars, drop = FALSE]
current_raw[] <- lapply(current_raw, as.numeric)
if (any(!is.finite(as.matrix(current_raw)))) stop("The current-climate population-mean matrix contains non-finite values.")

# ------------------------------------------------------------
# 3. Extract future climate at the same population coordinates
# ------------------------------------------------------------
future_raster <- terra::rast(future_climate_file)
if (terra::nlyr(future_raster) != 19L) {
  stop("The future-climate raster must contain 19 BIO layers; observed: ", terra::nlyr(future_raster), ".")
}
names(future_raster) <- paste0("bio_", 1:19)
bio_index <- suppressWarnings(as.integer(sub("^bio", "", normalize_name(climate_vars))))
if (anyNA(bio_index) || any(bio_index < 1L | bio_index > 19L)) {
  stop("climate_vars must use bio1-bio19 notation; received: ", paste(climate_vars, collapse = ", "))
}
future_selected <- future_raster[[bio_index]]
names(future_selected) <- climate_vars
future_crs <- terra::crs(future_selected)
if (is.na(future_crs) || !nzchar(future_crs)) stop("The future-climate raster has no valid CRS.")
pop_points <- terra::vect(env_pop, geom = c("lon", "lat"), crs = "EPSG:4326")
pop_points_future <- terra::project(pop_points, future_crs)
future_raw <- as.data.frame(
  terra::extract(future_selected, pop_points_future, ID = FALSE),
  check.names = FALSE
)
if (ncol(future_raw) != length(climate_vars)) {
  stop("The number of extracted future-climate variables does not match climate_vars.")
}
names(future_raw) <- climate_vars
future_raw[] <- lapply(future_raw, as.numeric)
if (any(!is.finite(as.matrix(future_raw)))) {
  bad <- pop_order[!complete.cases(future_raw)]
  stop("Future-climate extraction returned NA/non-finite values for: ", paste(bad, collapse = ", "))
}

# ------------------------------------------------------------
# 4. Fit a single joint current-future climate PCA
# ------------------------------------------------------------
joint_climate <- rbind(current_raw, future_raw)
rownames(joint_climate) <- c(paste0("current__", pop_order),
                             paste0("future__", pop_order))
joint_sd <- apply(joint_climate, 2, sd)
if (any(!is.finite(joint_sd) | joint_sd == 0)) {
  stop("The pooled current/future climate data contain variables with zero or invalid SD: ",
       paste(names(joint_sd)[!is.finite(joint_sd) | joint_sd == 0], collapse = ", "))
}
climate_pca <- stats::prcomp(joint_climate, center = TRUE, scale. = TRUE)
if (ncol(climate_pca$rotation) < 2L || length(climate_pca$sdev) < 2L) {
  stop("The joint climate PCA could not provide PC1 and PC2.")
}
current_scores <- predict(climate_pca, newdata = current_raw)[, 1:2, drop = FALSE]
future_scores <- predict(climate_pca, newdata = future_raw)[, 1:2, drop = FALSE]
colnames(current_scores) <- c("PC1", "PC2")
colnames(future_scores) <- c("PC1", "PC2")
rownames(current_scores) <- pop_order
rownames(future_scores) <- pop_order

eigenvalues <- climate_pca$sdev^2
variance_explained <- eigenvalues / sum(eigenvalues)
cumulative_variance <- cumsum(variance_explained)
PCA_position <- data.frame(
  Population = pop_order,
  lon = env_pop$lon,
  lat = env_pop$lat,
  Current_PC1 = current_scores[, 1],
  Current_PC2 = current_scores[, 2],
  Future_PC1 = future_scores[, 1],
  Future_PC2 = future_scores[, 2],
  stringsAsFactors = FALSE
)

cat(sprintf("PC1 variance explained: %.4f%%\n", 100 * variance_explained[1]))
cat(sprintf("PC2 variance explained: %.4f%%\n", 100 * variance_explained[2]))
cat(sprintf("PC1-PC2 cumulative variance explained: %.4f%%\n",
            100 * sum(variance_explained[1:2])))

# ------------------------------------------------------------
# 5. Read high-risk recipients and the existing NSC resistance matrix
# ------------------------------------------------------------
high_dat <- fread(high_pressure_file, fill = TRUE, data.table = FALSE)
if (!"pop" %in% names(high_dat)) stop("The high-risk population file must contain a pop column.")
high_pops <- unique(clean_name(high_dat$pop))
high_pops <- high_pops[!is.na(high_pops)]
if (!length(high_pops)) stop("The high-risk population file contains no valid population names.")
missing_high <- setdiff(high_pops, pop_order)
if (length(missing_high)) stop("The following high-risk populations are absent from population_order: " ,
                               paste(missing_high, collapse = ", "))

resistance_df <- fread(resistance_file, data.table = FALSE, check.names = FALSE)
names(resistance_df) <- trimws(names(resistance_df))
if (!"from" %in% names(resistance_df)) stop("The NSC resistance matrix must contain a from column.")
resistance_df$from <- clean_name(resistance_df$from)
if (anyNA(resistance_df$from) || anyDuplicated(resistance_df$from)) {
  stop("The from column in the NSC resistance matrix contains missing or duplicated values.")
}
resistance_cols <- setdiff(names(resistance_df), "from")
if (!all(pop_order %in% resistance_df$from) || !all(pop_order %in% resistance_cols)) {
  stop("The NSC resistance matrix has incomplete rows/columns. Missing rows: " ,
       paste(setdiff(pop_order, resistance_df$from), collapse = ", "),
       "; missing columns: ", paste(setdiff(pop_order, resistance_cols), collapse = ", "))
}
resistance_df[resistance_cols] <- lapply(
  resistance_df[resistance_cols],
  function(x) suppressWarnings(as.numeric(as.character(x)))
)
resistance_mat <- as.matrix(
  resistance_df[match(pop_order, resistance_df$from), pop_order, drop = FALSE]
)
storage.mode(resistance_mat) <- "numeric"
rownames(resistance_mat) <- pop_order
colnames(resistance_mat) <- pop_order

# ------------------------------------------------------------
# 6. Score all donor-recipient candidates
# ------------------------------------------------------------
candidate_list <- vector("list", length(high_pops))
names(candidate_list) <- high_pops
for (recipient in high_pops) {
  rec_current <- as.numeric(current_scores[recipient, 1:2])
  rec_future <- as.numeric(future_scores[recipient, 1:2])
  self_distance <- sqrt(sum((rec_current - rec_future)^2))
  donor_pops <- setdiff(pop_order, recipient)
  tmp <- lapply(donor_pops, function(donor) {
    donor_current <- as.numeric(current_scores[donor, 1:2])
    donor_distance <- sqrt(sum((donor_current - rec_future)^2))
    improvement <- self_distance - donor_distance
    relative_improvement <- if (self_distance > 0) improvement / self_distance else NA_real_
    resistance_cost <- as.numeric(resistance_mat[donor, recipient])
    valid_cost <- length(resistance_cost) == 1L && is.finite(resistance_cost) && resistance_cost > 0
    resistance_coefficient <- if (valid_cost) 1 / resistance_cost else NA_real_
    weighted_score <- if (valid_cost) improvement / resistance_cost else NA_real_
    data.frame(
      Recipient = recipient,
      Donor = donor,
      Recipient_current_PC1 = rec_current[1],
      Recipient_current_PC2 = rec_current[2],
      Recipient_future_PC1 = rec_future[1],
      Recipient_future_PC2 = rec_future[2],
      Donor_current_PC1 = donor_current[1],
      Donor_current_PC2 = donor_current[2],
      Self_distance = self_distance,
      Donor_distance = donor_distance,
      Improvement_vs_self = improvement,
      Relative_improvement = relative_improvement,
      Resistance_cost = resistance_cost,
      Resistance_coefficient = resistance_coefficient,
      Resistance_weighted_improvement = weighted_score,
      Is_rescue_donor = donor_distance < self_distance,
      Has_valid_resistance = valid_cost,
      Donor_is_high_pressure = donor %in% high_pops,
      stringsAsFactors = FALSE
    )
  })
  candidate_list[[recipient]] <- do.call(rbind, tmp)
}
candidate_result <- do.call(rbind, candidate_list)
rownames(candidate_result) <- NULL

eligible_candidates <- candidate_result[
  candidate_result$Is_rescue_donor & candidate_result$Has_valid_resistance &
    is.finite(candidate_result$Resistance_weighted_improvement),
  , drop = FALSE
]
if (nrow(eligible_candidates)) {
  eligible_candidates <- eligible_candidates[
    order(eligible_candidates$Recipient,
          -eligible_candidates$Resistance_weighted_improvement,
          eligible_candidates$Donor_distance,
          eligible_candidates$Resistance_cost,
          eligible_candidates$Donor), , drop = FALSE
  ]
  best_donors <- eligible_candidates[!duplicated(eligible_candidates$Recipient), , drop = FALSE]
} else {
  best_donors <- eligible_candidates
}

self_distance_by_recipient <- vapply(high_pops, function(recipient) {
  x <- as.numeric(current_scores[recipient, 1:2])
  y <- as.numeric(future_scores[recipient, 1:2])
  sqrt(sum((x - y)^2))
}, numeric(1))
eligible_count <- vapply(high_pops, function(recipient) {
  as.integer(sum(eligible_candidates$Recipient == recipient))
}, integer(1))
summary_result <- data.frame(
  Recipient = high_pops,
  Self_distance = as.numeric(self_distance_by_recipient),
  N_eligible_donors = as.integer(eligible_count),
  Best_donor = NA_character_,
  Best_donor_distance = NA_real_,
  Improvement_vs_self = NA_real_,
  Relative_improvement = NA_real_,
  Resistance_cost = NA_real_,
  Resistance_coefficient = NA_real_,
  Best_resistance_weighted_score = NA_real_,
  Donor_is_high_pressure = NA,
  stringsAsFactors = FALSE
)
if (nrow(best_donors)) {
  idx <- match(best_donors$Recipient, summary_result$Recipient)
  summary_result$Best_donor[idx] <- best_donors$Donor
  summary_result$Best_donor_distance[idx] <- best_donors$Donor_distance
  summary_result$Improvement_vs_self[idx] <- best_donors$Improvement_vs_self
  summary_result$Relative_improvement[idx] <- best_donors$Relative_improvement
  summary_result$Resistance_cost[idx] <- best_donors$Resistance_cost
  summary_result$Resistance_coefficient[idx] <- best_donors$Resistance_coefficient
  summary_result$Best_resistance_weighted_score[idx] <- best_donors$Resistance_weighted_improvement
  summary_result$Donor_is_high_pressure[idx] <- best_donors$Donor_is_high_pressure
}
summary_result$Has_eligible_donor <- summary_result$N_eligible_donors > 0L
summary_result$Has_selected_donor <- !is.na(summary_result$Best_donor)
summary_result$N_selected_donors <- as.integer(summary_result$Has_selected_donor)

# ------------------------------------------------------------
# 7. Save all hand-off files. Completion marker is written last.
# ------------------------------------------------------------
write.csv(candidate_result,
          file.path(outdir, paste0(species, "_rescue_donor_all_candidates_resistance_weighted.csv")),
          row.names = FALSE, na = "")
write.csv(eligible_candidates,
          file.path(outdir, paste0(species, "_rescue_donor_all_eligible_resistance_weighted.csv")),
          row.names = FALSE, na = "")
write.csv(best_donors,
          file.path(outdir, paste0(species, "_rescue_donors_best_per_high_risk_recipient.csv")),
          row.names = FALSE, na = "")
donor_summary_file <- file.path(
  outdir, paste0(species, "_rescue_donor_summary_all_high_risk_recipients.csv")
)
write.csv(summary_result, donor_summary_file, row.names = FALSE, na = "")
write.csv(PCA_position,
          file.path(outdir, paste0(species, "_current_future_PCA_positions.csv")),
          row.names = FALSE)

write.csv(
  data.frame(variable = climate_vars,
             center = as.numeric(climate_pca$center[climate_vars]),
             scale = as.numeric(climate_pca$scale[climate_vars])),
  file.path(outdir, "climate_PCA_scaling_parameters.csv"), row.names = FALSE
)
write.csv(
  data.frame(variable = rownames(climate_pca$rotation), climate_pca$rotation,
             row.names = NULL, check.names = FALSE),
  file.path(outdir, "PCA_climate_loadings.csv"), row.names = FALSE
)
write.csv(
  data.frame(Axis = paste0("PC", seq_along(eigenvalues)),
             Eigenvalue = as.numeric(eigenvalues),
             Variance_explained = as.numeric(variance_explained),
             Cumulative_variance = as.numeric(cumulative_variance),
             Used_for_donor_distance = seq_along(eigenvalues) <= 2L),
  file.path(outdir, "PCA_axis_eigenvalues_variance.csv"), row.names = FALSE
)
capture.output(summary(climate_pca),
               file = file.path(outdir, "PCA_climate_model_summary.txt"))
saveRDS(climate_pca, file.path(outdir, "PCA_climate_model.rds"))

bundle <- list(
  climate_pca = climate_pca,
  pop_names = pop_order,
  slim_labels = slim_labels,
  climate_vars = climate_vars,
  PCA_current = current_scores,
  PCA_future = future_scores,
  K_axes = 2L,
  pca_eigenvalues = as.numeric(eigenvalues),
  pca_variance_explained = as.numeric(variance_explained),
  pca_cumulative_variance = as.numeric(cumulative_variance),
  donor_summary = summary_result,
  donor_method = paste(
    "Climate-only joint PCA fitted to pooled current and future climate;",
    "PC1-PC2 Euclidean distance;",
    "score = (Self_distance - Donor_distance) / Resistance_cost"
  ),
  resistance_method = "Existing NSC pairwise resistance matrix; row=donor, column=recipient",
  resistance_file = resistance_file,
  future_climate_file = future_climate_file,
  source_population_order_file = pop_order_file
)
saveRDS(bundle, file.path(outdir, "PCA_climate_donor_model_bundle.rds"))

summary_lines <- c(
  paste0("Species: ", species),
  "Analysis: climate-only PCA donor identification; SNP data not used",
  paste0("Populations: ", length(pop_order)),
  paste0("Climate variables: ", paste(climate_vars, collapse = ", ")),
  "PCA fitting data: pooled current and future climate values",
  "PCA axes used for donor distance: PC1-PC2",
  "Distance metric: unweighted Euclidean distance",
  paste0("PC1 variance explained (%): ", round(100 * variance_explained[1], 4)),
  paste0("PC2 variance explained (%): ", round(100 * variance_explained[2], 4)),
  paste0("PC1-PC2 cumulative variance explained (%): ", round(100 * sum(variance_explained[1:2]), 4)),
  paste0("High-risk recipients: ", length(high_pops)),
  paste0("Recipients with selected donor: ", sum(summary_result$Has_selected_donor)),
  paste0("Distinct selected donors: ", length(unique(best_donors$Donor))),
  paste0("Future climate raster: ", future_climate_file),
  paste0("Resistance matrix: ", resistance_file),
  "Donor set is fixed across all SNP random panels and migration scenarios."
)
writeLines(summary_lines, file.path(outdir, "PCA_donor_preparation_summary.txt"), useBytes = TRUE)
writeLines("done", file.path(outdir, "PCA_DONORS.done"), useBytes = TRUE)

cat(paste(summary_lines, collapse = "\n"), "\n")
cat("Donor summary:", donor_summary_file, "\n")
cat("PCA bundle:", file.path(outdir, "PCA_climate_donor_model_bundle.rds"), "\n")
cat("Completion marker:", file.path(outdir, "PCA_DONORS.done"), "\n")
