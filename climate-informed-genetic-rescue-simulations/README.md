# SLiM WF Population-Genetic Simulation Workflow

This repository contains the R, SLiM, and PowerShell scripts used for a
forward population-genetic simulation workflow with fixed-size Wright-Fisher
populations, SNP-based fitness, alternative migration scenarios, climate-only
donor identification, and RDA-based genomic-offset calculations.

## Important: configure paths before running

All machine-specific and project-specific paths have been removed from these
scripts. Replace every `your/path/to/...` placeholder with a path on your
computer before running the workflow.

The PowerShell controller contains the main path configuration near the top
of the file:

- `SpeciesProjectRoot`
- `SimulationProjectRoot`
- `Rscript`
- `Slim`
- `FutureClimateRaster`
- The climate, high-risk population, resistance, MaxEnt, and location-file paths

The R scripts also contain path settings or accept paths through command-line
arguments. See the configuration sections at the beginning of each script.

The English directory names used in the path examples are generic placeholders.
If your local project uses a different directory structure, update the
corresponding path variables or pass explicit file paths through the supported
command-line arguments.

## Expected project layout

The scripts assume a structure conceptually similar to the following:

```text
your_project/
├── species_project_root/
│   └── <species>/
│       └── species_workflow/
│           ├── climate_analysis/
│           ├── climate_risk/
│           ├── resistance_analysis/
│           │   ├── habitat_suitability/
│           │   └── future_climate_resistance_ssp585_2040-2060/
│           ├── maxent/
│           │   └── future_ssp585_2080/
│           │       └── Maxent_result/
│           └── population_locations/
└── simulation_project_root/
    └── <species>/
        ├── SLiM_longmig/
        │   └── R_part/
        │       ├── population_snp_freq_transposed.tsv
        │       ├── SNP_climate_beta_matrix.csv
        │       └── <species>_climate_yearly/
        └── SLiM_4scenarios_fitness_GO_shared200_climatePCA/
            └── Random_001/
                ├── shared/
                ├── no_migration/
                ├── within_cluster/
                ├── range_wide/
                └── targeted_rescue/
```

This is an illustrative layout only. The actual directory names and file
locations must match the paths configured by the user.

## Script inventory

| Script | Purpose |
|---|---|
| `Parallel4_run_4scenarios_shared200_parallel_all_resume.ps1` | PowerShell controller for replicate-level preparation and parallel execution of four migration scenarios, with resume checks. |
| `01_sample_200SNP.R` | Samples one shared 200-SNP panel per replicate. |
| `02_fit_RDA_model_for_GO.R` | Fits the replicate-specific RDA model used for genomic-offset calculations. |
| `02.2_identify_donors_from_climate_PCA.R` | Identifies donor populations using climate-only PCA and resistance-weighted improvement. |
| `03_generate_4_migration_matrices.R` | Generates no-migration, within-cluster, range-wide, and targeted-rescue WF migration matrices. |
| `WF_SLiM_WF_SNPfitness_shared200.cpp` | SLiM WF model with fixed population size, migration-matrix switching, genotype export, and fitness feedback from R. |
| `WF_R_WF_SNPfitness_listener_shared200.R` | R listener that calculates individual SNP-based fitness and habitat-suitability-loss effects. |
| `04_GO_listener_shared_RDA.R` | Calculates generation-specific genomic offset using the shared RDA model. |
| `05_visualize_4scenario_fitness_results.R` | Summarizes and visualizes generation-specific mean fitness across migration scenarios. |
| `Batch_calculate_RGO_sim_RDA_AI_species_specific_climate.R` | Batch-calculates RGO_sim using species-specific climate predictors and a shared RDA-AI coordinate system within each replicate. |

## Species-specific climate predictors

The RGO_sim batch script includes the following species-specific climate
predictors. These settings are editable in
`CLIMATE_VARS_BY_SPECIES`:

- `Apa`: bio3, bio5, bio8, bio15, bio16
- `GL`: bio1, bio8, bio10, bio12, bio13
- `MR`: bio5, bio8, bio9, bio15, bio18
- `NC`: bio1, bio2, bio8, bio10, bio17

Climate-column matching in the relevant R scripts ignores underscores,
periods, hyphens, and letter case (for example, `bio3` and `bio_3` are
treated as equivalent names).

## Software requirements

Install the R packages required by each script before running it. Depending
on the analysis step, these include:

- `data.table`
- `dplyr`
- `tidyr`
- `ggplot2`
- `vegan`
- `terra`

The simulation controller also requires:

- R and `Rscript`
- SLiM
- PowerShell

Use compatible versions of these programs and record the versions used for
your analyses.

## Recommended execution order

The complete workflow is orchestrated by the PowerShell controller. The
individual R scripts are also provided as separate steps for inspection and
manual execution.

A typical preparation sequence is:

1. Sample the shared 200-SNP panel (`01_sample_200SNP.R`).
2. Fit the replicate-specific RDA model (`02_fit_RDA_model_for_GO.R`).
3. Identify climate-only donors (`02.2_identify_donors_from_climate_PCA.R`).
4. Generate the four migration matrices (`03_generate_4_migration_matrices.R`).
5. Run the WF SLiM simulation with the R fitness listener.
6. Calculate genomic offset (`04_GO_listener_shared_RDA.R`) where applicable.
7. Calculate RGO_sim in batch (`Batch_calculate_RGO_sim_RDA_AI_species_specific_climate.R`).
8. Summarize and visualize the results (`05_visualize_4scenario_fitness_results.R`).

Check the command-line arguments and configuration sections in each script
before running an individual step.

## Data and privacy

This code-only release does not include raw sequencing reads, reference
genomes, population-level genomic data, climate rasters, migration matrices,
simulation outputs, or other research data. Those files must be stored and
shared separately according to the data-availability plan for the study.

Do not commit private input data, credentials, access tokens, unpublished
sequence data, or local configuration files to a public repository.

## Reproducibility

The scripts retain the model logic and parameter defaults from the supplied
working versions. The path strings have been generalized for public release.
Before using the scripts to reproduce a result, configure the paths and verify
that the expected input files, population order, SNP identifiers, climate
variables, and migration matrices match the intended analysis.
