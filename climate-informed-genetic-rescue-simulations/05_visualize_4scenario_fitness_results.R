# ============================================================
# 05_visualize_4scenario_fitness_results.R
#
# Summarize and visualize mean final fitness for each population at generation 80 under four migration scenarios.
#
# Primary response variable:
#   Mean_final_fitness
#   = mean final fitness across all individuals in each population
#   = SNP-based genetic fitness x MaxEnt habitat-suitability loss coefficient + random noise
#
# Primary comparison:
#   Delta_Fitness = Fitness_migration - Fitness_no_migration
#   Delta_Fitness > 0: mean fitness is higher under the migration scenario than under no migration
#   Delta_Fitness < 0: mean fitness is lower under the migration scenario than under no migration
#
# The four scenarios share the same 200-SNP panel and RDA model within each replicate; all replicates and scenarios
# reuse the same donor set identified by climate-only PCA in step 02.2, so fitness comparisons use within-replicate paired differences.
#
# Input:
#   Random_xxx/<scenario>/SLiM_part/fitness_component_diagnostics/
#       fitness_components_gen_80.csv
#
# Output:
#   <simulation_root>/summary_visualization_fitness/
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ============================================================
# 0. COMMAND-LINE ARGUMENTS AND USER CONFIGURATION
# ============================================================

parse_cli <- function(args) {
  out <- list()
  for (a in args) {
    a <- sub("^--", "", a)
    z <- strsplit(a, "=", fixed = TRUE)[[1]]
    if (length(z) >= 2) {
      out[[z[1]]] <- paste(z[-1], collapse = "=")
    }
  }
  out
}

opt <- parse_cli(commandArgs(trailingOnly = TRUE))

get_opt <- function(key, default = NULL) {
  if (!is.null(opt[[key]]) && nzchar(opt[[key]])) {
    opt[[key]]
  } else {
    default
  }
}

# Species code; normally supplied by the PowerShell controller.
species <- get_opt("species", "GL")

# Four-scenario simulation output root.
simulation_root <- get_opt(
  "root_dir",
  file.path(
    "your/path/to/SLiM_WF_ALT",
    species,
    "SLiM_4scenarios_fitness_GO_shared200_climatePCA"
  )
)

# Species final workflow directory.
workflow_root <- get_opt(
  "workflow_root",
  file.path(
    "your/path/to",
    species,
    "species_workflow"
  )
)

# High-risk population list.
high_pressure_file <- get_opt(
  "high_pressure_file",
  file.path(
    workflow_root,
    "climate_risk",
    paste0(species, "_high_pressure_populations.csv")
  )
)

# One fixed climate-PCA donor set shared by all replicates.
donor_summary_file <- get_opt(
  "donor_summary_file",
  file.path(
    simulation_root,
    "climate_PCA_donors",
    paste0(species, "_rescue_donor_summary_all_high_risk_recipients.csv")
  )
)

# Generation to visualize. The current model uses 80 generations.
generation <- as.integer(get_opt("generation", "80"))

# Bootstrap iterations.
B <- as.integer(get_opt("bootstrap_B", "5000"))

# Output directory is deliberately separated from the old GO plots.
output_dir <- file.path(
  simulation_root,
  "summary_visualization_fitness"
)

# Reproducible bootstrap.
bootstrap_seed <- as.integer(get_opt("seed", "20261120"))
set.seed(bootstrap_seed)

# ============================================================
# 1. VALIDATION
# ============================================================

if (!dir.exists(simulation_root)) {
  stop("Simulation root directory does not exist: ", simulation_root)
}

if (!file.exists(high_pressure_file)) {
  stop("High-risk population file does not exist: ", high_pressure_file)
}

if (!file.exists(donor_summary_file)) {
  stop("The climate-PCA donor summary from step 02.2 does not exist: ", donor_summary_file)
}

if (!is.finite(generation) || generation < 1) {
  stop("generation must be a positive integer.")
}

if (!is.finite(B) || B < 100) {
  stop("bootstrap_B must be at least 100.")
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cat("Species:", species, "\n")
cat("Simulation root:", simulation_root, "\n")
cat("Workflow root:", workflow_root, "\n")
cat("High-risk population file:", high_pressure_file, "\n")
cat("Fixed climate-PCA donor summary:", donor_summary_file, "\n")
cat("Generation:", generation, "\n")
cat("Bootstrap iterations:", B, "\n")
cat("Output directory:", output_dir, "\n")

# ============================================================
# 2. SCENARIO SETTINGS
# ============================================================

scenario_labels <- c(
  no_migration = "No migration",
  within_cluster = "Within-cluster migration",
  range_wide = "Range-wide migration",
  targeted_rescue = "Targeted genetic rescue"
)

scenario_colors <- c(
  "No migration" = "grey65",
  "Within-cluster migration" = "#9ecae1",
  "Range-wide migration" = "#efd197",
  "Targeted genetic rescue" = "#b4c37b"
)

treatment_keys <- c(
  "within_cluster",
  "range_wide",
  "targeted_rescue"
)

required_scenarios <- c(
  "no_migration",
  treatment_keys
)

# ============================================================
# 3. READ HIGH-RISK POPULATIONS
# ============================================================

high_dat <- fread(
  high_pressure_file,
  data.table = FALSE
)

if (!"pop" %in% names(high_dat)) {
  stop("The high-risk population file must contain a pop column.")
}

high_dat$pop <- trimws(as.character(high_dat$pop))

high_dat <- high_dat[
  !is.na(high_dat$pop) & nzchar(high_dat$pop),
  ,
  drop = FALSE
]

if ("Mean_pressure_rank" %in% names(high_dat)) {
  high_dat <- high_dat[
    order(-as.numeric(high_dat$Mean_pressure_rank)),
    ,
    drop = FALSE
  ]
}

high_pops <- unique(high_dat$pop)

if (!length(high_pops)) {
  stop("The high-risk population file contains no valid population names.")
}

cat("High-risk populations:", length(high_pops), "\n")

# ============================================================
# 4. FIND REPLICATE DIRECTORIES
# ============================================================

rep_dirs <- list.dirs(
  simulation_root,
  recursive = FALSE,
  full.names = TRUE
)

rep_dirs <- rep_dirs[
  grepl("^Random_[0-9]+$", basename(rep_dirs))
]

if (!length(rep_dirs)) {
  stop("No Random_001-style replicate directories were found.")
}

rep_ids <- as.integer(
  sub("^Random_", "", basename(rep_dirs))
)

ord <- order(rep_ids)
rep_dirs <- rep_dirs[ord]
rep_ids <- rep_ids[ord]

cat("Replicate directories:", length(rep_dirs), "\n")

# ============================================================
# 5. READ GENERATION-SPECIFIC POPULATION FITNESS
# ============================================================

result_list <- list()
status_list <- list()

fitness_file_name <- paste0(
  "fitness_components_gen_",
  generation,
  ".csv"
)

for (i in seq_along(rep_dirs)) {

  rep_dir <- rep_dirs[i]

  rep_id <- as.integer(
    sub("^Random_", "", basename(rep_dir))
  )

  shared_dir <- file.path(
    rep_dir,
    "shared"
  )

  # ----------------------------------------------------------
  # 5.1 Read the active rescue recipients from the matrix generated
  #     from the fixed climate-PCA donor set.
  # ----------------------------------------------------------

  active_pair_file <- file.path(
    shared_dir,
    "migration_matrices",
    paste0(
      species,
      "_rescue_pairs_used_in_matrix.csv"
    )
  )

  # Active rescue recipients are retained as a descriptive flag.
  active_recipients <- character()

  if (file.exists(active_pair_file)) {

    active_pairs <- fread(
      active_pair_file,
      data.table = FALSE
    )

    if ("Recipient" %in% names(active_pairs)) {
      active_recipients <- unique(
        trimws(as.character(active_pairs$Recipient))
      )
      active_recipients <- active_recipients[
        !is.na(active_recipients) & nzchar(active_recipients)
      ]
    }
  }

  # ----------------------------------------------------------
  # 5.2 Read the final population-level fitness in each scenario
  # ----------------------------------------------------------

  for (scenario_key in names(scenario_labels)) {

    scenario_dir <- file.path(
      rep_dir,
      scenario_key
    )

    component_file <- file.path(
      scenario_dir,
      "SLiM_part",
      "fitness_component_diagnostics",
      fitness_file_name
    )

    if (!file.exists(component_file)) {

      status_list[[length(status_list) + 1L]] <- data.frame(
        Replicate = rep_id,
        Scenario = unname(scenario_labels[[scenario_key]]),
        Status = "MISSING_FITNESS_COMPONENT_FILE",
        File = component_file,
        stringsAsFactors = FALSE
      )

      next
    }

    tmp <- fread(
      component_file,
      data.table = FALSE
    )

    required_columns <- c(
      "POP",
      "Population",
      "Mean_final_fitness"
    )

    missing_columns <- setdiff(
      required_columns,
      names(tmp)
    )

    if (length(missing_columns) > 0) {

      status_list[[length(status_list) + 1L]] <- data.frame(
        Replicate = rep_id,
        Scenario = unname(scenario_labels[[scenario_key]]),
        Status = paste0(
          "INVALID_COLUMNS:",
          paste(missing_columns, collapse = ";")
        ),
        File = component_file,
        stringsAsFactors = FALSE
      )

      warning(
        "Skipping a fitness file with missing required columns: ",
        component_file,
        "\nMissing columns: ",
        paste(missing_columns, collapse = ", ")
      )

      next
    }

    tmp$POP <- suppressWarnings(
      as.integer(tmp$POP)
    )

    tmp$Population <- trimws(
      as.character(tmp$Population)
    )

    # The primary response variable:
    # mean final fitness after MaxEnt loss and random noise.
    tmp$PopulationMeanFitness <- suppressWarnings(
      as.numeric(tmp$Mean_final_fitness)
    )

    # Retain the fitness components for downstream checking.
    optional_numeric_columns <- c(
      "N",
      "Mean_base_fitness_before_loss",
      "Relative_suitability_loss",
      "Time_fraction",
      "Suitability_loss_coefficient",
      "Mean_fitness_after_loss_before_noise",
      "Mean_random_noise"
    )

    for (v in optional_numeric_columns) {
      if (v %in% names(tmp)) {
        tmp[[v]] <- suppressWarnings(
          as.numeric(tmp[[v]])
        )
      }
    }

    if ("Generation" %in% names(tmp)) {
      tmp$Generation <- suppressWarnings(
        as.integer(tmp$Generation)
      )

      if (any(
        !is.na(tmp$Generation) &
          tmp$Generation != generation
      )) {
        warning(
          "The Generation value in this file does not match the requested generation: ",
          component_file
        )
      }
    }

    tmp$Replicate <- rep_id
    tmp$Scenario_key <- scenario_key
    tmp$Scenario <- unname(
      scenario_labels[[scenario_key]]
    )

    tmp$Is_high_risk <- tmp$Population %in% high_pops

    tmp$Active_rescue_recipient <-
      tmp$Population %in% active_recipients

    tmp$Fitness_component_file <- component_file

    result_list[[length(result_list) + 1L]] <- tmp

    status_list[[length(status_list) + 1L]] <- data.frame(
      Replicate = rep_id,
      Scenario = unname(scenario_labels[[scenario_key]]),
      Status = "FITNESS_COMPONENTS_FOUND",
      File = component_file,
      stringsAsFactors = FALSE
    )

    cat(
      "Read fitness: Random_",
      sprintf("%03d", rep_id),
      " / ",
      scenario_key,
      " / populations = ",
      nrow(tmp),
      "\n",
      sep = ""
    )
  }
}

# ============================================================
# 6. COMBINE AND VALIDATE RESULTS
# ============================================================

if (!length(result_list)) {
  stop(
    "No generation-",
    generation,
    " fitness results were read.\nCheck the following file under each scenario: ",
    "\nSLiM_part/fitness_component_diagnostics/",
    fitness_file_name
  )
}

all_results <- bind_rows(result_list)

all_results <- all_results[
  is.finite(all_results$PopulationMeanFitness) &
    !is.na(all_results$Population) &
    nzchar(all_results$Population),
  ,
  drop = FALSE
]

if (!nrow(all_results)) {
  stop("No valid Mean_final_fitness values were found in the fitness results.")
}

# A replicate × scenario × population must have exactly one row.
duplicate_records <- all_results %>%
  count(
    Replicate,
    Scenario_key,
    Population,
    name = "n"
  ) %>%
  filter(n > 1)

if (nrow(duplicate_records) > 0) {
  write.csv(
    duplicate_records,
    file.path(
      output_dir,
      "fitness_visualization_duplicate_records.csv"
    ),
    row.names = FALSE
  )

  stop(
    "Duplicate fitness records were found for the same replicate, scenario, and population.",
    "\nDuplicate records were written to fitness_visualization_duplicate_records.csv."
  )
}

high_results <- all_results %>%
  filter(Is_high_risk) %>%
  mutate(
    Scenario = factor(
      Scenario,
      levels = unname(scenario_labels)
    ),
    Population = factor(
      Population,
      levels = high_pops
    )
  )

if (!nrow(high_results)) {
  warning("Fitness data were read, but no populations matched the high-risk population list.")
}

# ============================================================
# 7. EXPORT RAW FITNESS TABLES AND INPUT STATUS
# ============================================================

write.csv(
  all_results,
  file.path(
    output_dir,
    paste0(
      "Fitness_gen",
      generation,
      "_all_populations_all_replicates.csv"
    )
  ),
  row.names = FALSE
)

write.csv(
  high_results,
  file.path(
    output_dir,
    paste0(
      "Fitness_gen",
      generation,
      "_high_risk_populations_all_replicates.csv"
    )
  ),
  row.names = FALSE
)

if (length(status_list)) {
  write.csv(
    bind_rows(status_list),
    file.path(
      output_dir,
      "Fitness_visualization_input_status.csv"
    ),
    row.names = FALSE
  )
}

replicate_counts <- all_results %>%
  group_by(Scenario) %>%
  summarise(
    n_replicates = n_distinct(Replicate),
    n_records = n(),
    n_populations = n_distinct(Population),
    .groups = "drop"
  )

write.csv(
  replicate_counts,
  file.path(
    output_dir,
    paste0("Fitness_gen", generation, "_replicate_counts.csv")
  ),
  row.names = FALSE
)

# ============================================================
# 8. FIGURE 1: ABSOLUTE MEAN FITNESS IN HIGH-RISK POPULATIONS
# ============================================================

if (nrow(high_results) > 0) {

  p_abs <- ggplot(
    high_results,
    aes(
      x = Scenario,
      y = PopulationMeanFitness,
      fill = Scenario
    )
  ) +
    geom_boxplot(
      width = 0.68,
      outlier.shape = NA,
      alpha = 0.8
    ) +
    geom_point(
      position = position_jitter(
        width = 0.12,
        height = 0
      ),
      size = 0.65,
      alpha = 0.22,
      color = "grey25"
    ) +
    facet_wrap(
      ~Population,
      scales = "free_y",
      ncol = 4
    ) +
    scale_fill_manual(
      values = scenario_colors,
      drop = FALSE
    ) +
    labs(
      x = NULL,
      y = paste0("Mean population fitness at generation ", generation),
      title = paste0(
        "Generation-",
        generation,
        " mean fitness across migration scenarios"
      ),
      subtitle = paste(
        "Each point represents one paired 200-SNP replicate;",
        "fitness includes MaxEnt suitability loss and random noise"
      )
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(
        angle = 35,
        hjust = 1
      ),
      strip.background = element_rect(
        fill = "grey95"
      ),
      strip.text = element_text(
        face = "bold"
      ),
      panel.grid.minor = element_blank()
    )

  ggsave(
    file.path(
      output_dir,
      paste0(
        "Fig1_Fitness_gen",
        generation,
        "_high_risk_by_scenario.png"
      )
    ),
    p_abs,
    width = 14,
    height = max(
      7,
      1.8 * ceiling(length(high_pops) / 4)
    ),
    dpi = 400,
    limitsize = FALSE
  )
}

# ============================================================
# 9. PAIRED FITNESS DIFFERENCES RELATIVE TO NO MIGRATION
# ============================================================

wide <- all_results %>%
  select(
    Replicate,
    Population,
    Scenario_key,
    PopulationMeanFitness
  ) %>%
  pivot_wider(
    names_from = Scenario_key,
    values_from = PopulationMeanFitness
  )

missing_scenarios <- setdiff(
  required_scenarios,
  names(wide)
)

if (length(missing_scenarios) > 0) {
  stop(
    "The results are missing the following migration scenario(s): ",
    paste(missing_scenarios, collapse = ", ")
  )
}

# Only retain replicate × population combinations with all four scenarios.
complete_wide <- wide %>%
  filter(
    if_all(
      all_of(required_scenarios),
      ~ is.finite(.x)
    )
  )

if (!nrow(complete_wide)) {
  stop(
    "No replicate x population combinations with complete data for all four scenarios were found."
  )
}

n_incomplete_pairs <- nrow(wide) - nrow(complete_wide)

cat(
  "Complete paired replicate-population combinations:",
  nrow(complete_wide),
  "\n"
)

cat(
  "Incomplete paired combinations excluded:",
  n_incomplete_pairs,
  "\n"
)

delta_list <- lapply(
  treatment_keys,
  function(key) {

    data.frame(
      Replicate = complete_wide$Replicate,
      Population = complete_wide$Population,
      Scenario_key = key,
      Scenario = unname(
        scenario_labels[[key]]
      ),
      Fitness_no_migration = complete_wide$no_migration,
      Fitness_migration = complete_wide[[key]],
      Delta_Fitness =
        complete_wide[[key]] - complete_wide$no_migration,
      stringsAsFactors = FALSE
    )
  }
)

delta_all <- bind_rows(delta_list) %>%
  filter(is.finite(Delta_Fitness))

delta_high <- delta_all %>%
  filter(Population %in% high_pops) %>%
  mutate(
    Scenario = factor(
      Scenario,
      levels = unname(scenario_labels[treatment_keys])
    ),
    Population = factor(
      Population,
      levels = high_pops
    )
  )

write.csv(
  delta_all,
  file.path(
    output_dir,
    paste0(
      "Fitness_gen",
      generation,
      "_delta_vs_no_migration_all_populations.csv"
    )
  ),
  row.names = FALSE
)

write.csv(
  delta_high,
  file.path(
    output_dir,
    paste0(
      "Fitness_gen",
      generation,
      "_delta_vs_no_migration_high_risk_by_replicate.csv"
    )
  ),
  row.names = FALSE
)

# ============================================================
# 10. BOOTSTRAP FUNCTION
# ============================================================

bootstrap_mean_ci <- function(x, B = 5000L) {

  x <- x[is.finite(x)]

  if (!length(x)) {
    return(
      c(
        mean = NA_real_,
        low = NA_real_,
        high = NA_real_
      )
    )
  }

  m <- mean(x)

  if (length(x) < 2L) {
    return(
      c(
        mean = m,
        low = NA_real_,
        high = NA_real_
      )
    )
  }

  boot <- replicate(
    B,
    mean(
      sample(
        x,
        size = length(x),
        replace = TRUE
      )
    )
  )

  q <- quantile(
    boot,
    c(0.025, 0.975),
    na.rm = TRUE,
    names = FALSE
  )

  c(
    mean = m,
    low = q[1],
    high = q[2]
  )
}

# ============================================================
# 11. POPULATION-LEVEL PAIRED EFFECT SUMMARY
# ============================================================

if (nrow(delta_high) > 0) {

  split_groups <- split(
    delta_high,
    interaction(
      delta_high$Scenario,
      delta_high$Population,
      drop = TRUE
    )
  )

  effect_summary <- bind_rows(
    lapply(
      split_groups,
      function(g) {

        ci <- bootstrap_mean_ci(
          g$Delta_Fitness,
          B = B
        )

        data.frame(
          Scenario = as.character(g$Scenario[1]),
          Population = as.character(g$Population[1]),
          Mean_delta_fitness = unname(ci["mean"]),
          CI_low = unname(ci["low"]),
          CI_high = unname(ci["high"]),
          n_replicates = length(unique(g$Replicate)),
          n_fitness_increased = sum(
            g$Delta_Fitness > 0,
            na.rm = TRUE
          ),
          proportion_fitness_increased = mean(
            g$Delta_Fitness > 0,
            na.rm = TRUE
          ),
          stringsAsFactors = FALSE
        )
      }
    )
  )

  effect_summary$Scenario <- factor(
    effect_summary$Scenario,
    levels = unname(
      scenario_labels[treatment_keys]
    )
  )

  effect_summary$Population <- factor(
    effect_summary$Population,
    levels = rev(high_pops)
  )

  write.csv(
    effect_summary,
    file.path(
      output_dir,
      paste0(
        "Fitness_gen",
        generation,
        "_population_paired_effect_summary.csv"
      )
    ),
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # Figure 2. Forest plot of paired fitness differences.
  #
  # Positive values = higher fitness than no migration.
  # Negative values = lower fitness than no migration.
  # ----------------------------------------------------------

  p_forest <- ggplot(
    effect_summary,
    aes(
      y = Population,
      color = Scenario
    )
  ) +
    geom_vline(
      xintercept = 0,
      linetype = 2,
      color = "grey45",
      linewidth = 0.45
    ) +
    geom_segment(
      aes(
        x = CI_low,
        xend = CI_high,
        yend = Population
      ),
      linewidth = 0.65,
      na.rm = TRUE
    ) +
    geom_point(
      aes(x = Mean_delta_fitness),
      size = 2.0,
      na.rm = TRUE
    ) +
    facet_wrap(
      ~Scenario,
      ncol = 3,
      scales = "free_y"
    ) +
    scale_color_manual(
      values = scenario_colors[unname(scenario_labels[treatment_keys])]
    ) +
    labs(
      x = expression(
        Delta * " mean fitness (migration - no migration)"
      ),
      y = NULL,
      title = paste0(
        "Paired change in generation-",
        generation,
        " mean fitness"
      ),
      subtitle = paste(
        "Positive values indicate higher fitness;",
        "points are mean paired differences and bars are 95% bootstrap CIs"
      )
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "none",
      strip.background = element_rect(
        fill = "grey95"
      ),
      strip.text = element_text(
        face = "bold"
      ),
      panel.grid.minor = element_blank()
    )

  ggsave(
    file.path(
      output_dir,
      paste0(
        "Fig2_Fitness_delta_forest_high_risk_gen",
        generation,
        ".png"
      )
    ),
    p_forest,
    width = 13,
    height = max(
      6,
      0.34 * length(high_pops) + 2
    ),
    dpi = 400,
    limitsize = FALSE
  )

  # ----------------------------------------------------------
  # Figure 3. Heatmap of mean paired fitness differences.
  #
  # Blue: lower fitness than no migration.
  # Green: higher fitness than no migration.
  # ----------------------------------------------------------

  p_heat <- ggplot(
    effect_summary,
    aes(
      x = Scenario,
      y = Population,
      fill = Mean_delta_fitness
    )
  ) +
    geom_tile(
      color = "white",
      linewidth = 0.25
    ) +
    scale_fill_gradient2(
      low = "#9ecae1",
      mid = "white",
      high = "#b4c37b",
      midpoint = 0,
      name = expression(
        Mean~Delta*" fitness"
      )
    ) +
    labs(
      x = NULL,
      y = NULL,
      title = paste0(
        "Mean paired change in fitness by high-risk population"
      ),
      subtitle = paste(
        "Blue: fitness lower than no migration;",
        "green: fitness higher than no migration"
      )
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(
        angle = 30,
        hjust = 1
      ),
      panel.grid = element_blank()
    )

  ggsave(
    file.path(
      output_dir,
      paste0(
        "Fig3_Fitness_delta_heatmap_high_risk_gen",
        generation,
        ".png"
      )
    ),
    p_heat,
    width = 10,
    height = max(
      6,
      0.34 * length(high_pops) + 2
    ),
    dpi = 400,
    limitsize = FALSE
  )

  # ==========================================================
  # 12. OVERALL RESPONSE ACROSS HIGH-RISK POPULATIONS
  # ==========================================================

  # First average high-risk populations within each replicate.
  # Then bootstrap across replicate-level means.
  overall_rep <- delta_high %>%
    group_by(
      Replicate,
      Scenario
    ) %>%
    summarise(
      Mean_delta_fitness_across_high_risk =
        mean(Delta_Fitness, na.rm = TRUE),
      n_high_risk_populations =
        n_distinct(Population),
      .groups = "drop"
    )

  overall_split <- split(
    overall_rep,
    overall_rep$Scenario
  )

  overall_summary <- bind_rows(
    lapply(
      overall_split,
      function(g) {

        ci <- bootstrap_mean_ci(
          g$Mean_delta_fitness_across_high_risk,
          B = B
        )

        data.frame(
          Scenario = as.character(g$Scenario[1]),
          Mean_delta_fitness = unname(ci["mean"]),
          CI_low = unname(ci["low"]),
          CI_high = unname(ci["high"]),
          n_replicates = n_distinct(g$Replicate),
          stringsAsFactors = FALSE
        )
      }
    )
  )

  overall_summary$Scenario <- factor(
    overall_summary$Scenario,
    levels = unname(
      scenario_labels[treatment_keys]
    )
  )

  write.csv(
    overall_rep,
    file.path(
      output_dir,
      paste0(
        "Fitness_gen",
        generation,
        "_overall_highrisk_delta_by_replicate.csv"
      )
    ),
    row.names = FALSE
  )

  write.csv(
    overall_summary,
    file.path(
      output_dir,
      paste0(
        "Fitness_gen",
        generation,
        "_overall_highrisk_delta_summary.csv"
      )
    ),
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # Figure 4. Overall high-risk population response.
  # ----------------------------------------------------------

  p_overall <- ggplot(
    overall_summary,
    aes(
      y = Scenario,
      color = Scenario
    )
  ) +
    geom_vline(
      xintercept = 0,
      linetype = 2,
      color = "grey45",
      linewidth = 0.45
    ) +
    geom_segment(
      aes(
        x = CI_low,
        xend = CI_high,
        yend = Scenario
      ),
      linewidth = 0.8,
      na.rm = TRUE
    ) +
    geom_point(
      aes(x = Mean_delta_fitness),
      size = 2.8,
      na.rm = TRUE
    ) +
    scale_color_manual(
      values = scenario_colors[unname(scenario_labels[treatment_keys])]
    ) +
    labs(
      x = expression(
        Mean~Delta*" fitness (migration - no migration)"
      ),
      y = NULL,
      title = "Overall fitness response across high-risk populations",
      subtitle = paste(
        "High-risk population means are calculated within each replicate;",
        "error bars show 95% bootstrap CIs across replicates"
      )
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank()
    )

  ggsave(
    file.path(
      output_dir,
      paste0(
        "Fig4_Fitness_delta_overall_high_risk_gen",
        generation,
        ".png"
      )
    ),
    p_overall,
    width = 8.5,
    height = 4.5,
    dpi = 400
  )
}

# ============================================================
# 13. DONOR ALLOCATION FROM THE FIXED CLIMATE-ONLY PCA
# ============================================================

# Donor identification is performed once by step 02.2 and is independent
# of the random SNP panels. Therefore this section reports the fixed donor
# assignments and the number of high-risk recipients assigned to each donor;
# it does NOT calculate a donor-selection frequency across SNP replicates.

donor_summary <- fread(donor_summary_file, data.table = FALSE)
required_donor_columns <- c("Recipient", "Best_donor", "Has_selected_donor")
missing_donor_columns <- setdiff(required_donor_columns, names(donor_summary))
if (length(missing_donor_columns)) {
  stop("The step-02.2 donor summary is missing required columns: ", paste(missing_donor_columns, collapse = ", "))
}
donor_summary$Recipient <- trimws(as.character(donor_summary$Recipient))
donor_summary$Best_donor <- trimws(as.character(donor_summary$Best_donor))
donor_summary$Has_selected_donor <-
  toupper(as.character(donor_summary$Has_selected_donor)) %in%
  c("TRUE", "T", "1", "YES", "Y")

donor_assignments <- donor_summary[
  donor_summary$Has_selected_donor &
    !is.na(donor_summary$Best_donor) &
    nzchar(donor_summary$Best_donor),
  c("Recipient", "Best_donor"),
  drop = FALSE
]

write.csv(
  donor_assignments,
  file.path(output_dir, "donor_assignments_climate_PCA.csv"),
  row.names = FALSE
)

donor_load <- if (nrow(donor_assignments) > 0L) {
  donor_assignments %>%
    group_by(Best_donor) %>%
    summarise(
      n_recipient_assignments = n(),
      .groups = "drop"
    ) %>%
    arrange(desc(n_recipient_assignments), Best_donor)
} else {
  data.frame(
    Best_donor = character(),
    n_recipient_assignments = integer(),
    stringsAsFactors = FALSE
  )
}

write.csv(
  donor_load,
  file.path(output_dir, "donor_load_climate_PCA.csv"),
  row.names = FALSE
)

if (nrow(donor_load) > 0L) {
  donor_load$Best_donor <- factor(
    donor_load$Best_donor,
    levels = rev(donor_load$Best_donor)
  )

  p_donor <- ggplot(
    donor_load,
    aes(x = n_recipient_assignments, y = Best_donor)
  ) +
    geom_col(fill = "#31a354", width = 0.72) +
    labs(
      x = "Number of high-risk recipients assigned",
      y = NULL,
      title = "Donor allocation from climate-only PCA"
    ) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())

  ggsave(
    file.path(output_dir, "Fig5_donor_allocation_climate_PCA.png"),
    p_donor,
    width = 8,
    height = max(5, 0.28 * nrow(donor_load) + 1),
    dpi = 400,
    limitsize = FALSE
  )
}

# ============================================================
# 14. FINAL SUMMARY
# ============================================================

cat("\n============================================================\n")
cat("Fitness visualization completed.\n")
cat("Species:", species, "\n")
cat("Input root:", simulation_root, "\n")
cat("Output directory:", output_dir, "\n")
cat("Generation:", generation, "\n")
cat(
  "Available replicates:",
  length(unique(all_results$Replicate)),
  "\n"
)
cat(
  "High-risk populations:",
  length(high_pops),
  "\n"
)
cat(
  "Response variable: Mean_final_fitness\n"
)
cat(
  "Delta_Fitness = Fitness_migration - Fitness_no_migration\n"
)
cat(
  "Positive Delta_Fitness = higher mean fitness than no migration.\n"
)
cat("============================================================\n")
