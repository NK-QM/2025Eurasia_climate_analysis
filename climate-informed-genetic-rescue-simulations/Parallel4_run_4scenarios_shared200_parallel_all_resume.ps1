# ============================================================
# run_4scenarios_fitness_GO_shared200.ps1
#
# WF + SNP-based fitness selection model x four migration scenarios x replicate-specific RDA + species-level climate-PCA donor identification
#
# For each replicate:
#   1) Sample one shared 200-SNP panel;
#   2) Fit an RDA model using this panel for subsequent GO calculation;
#   3) Run step 02.2 once, after the first replicate is prepared, to identify donors using climate-only PCA;
#   4) Reuse the same step-02.2 donor results for all replicates and generate migration matrices;
#   5) Run the four scenarios in parallel, then calculate generation-80 GO using the replicate-specific RDA model.
#
# Different Random replicates remain sequential; within each scenario worker, the R listener and SLiM are launched in parallel.
#
# Automatic resume procedure:
#   Starting from the highest-numbered existing Random directory, search backwards:
#   - Check range_wide/SLiM_part/log_output/log_gen_79.txt;
#   - When the first Random containing this file is found, delete that entire Random directory;
#   - Restart that Random and continue with all subsequent Random replicates;
#   - If no Random directory contains this file, start from Random_001;
#     preserve existing directories and let the PREPARED/SCENARIO_COMPLETE checks decide whether to reuse or rerun them.
# ============================================================

param(
    [switch]$ScenarioWorker,
    [int]$WorkerReplicate = 0,
    [string]$WorkerScenario = ""
)

$ErrorActionPreference = "Stop"

# =====================================================================
# 1. USER CONFIGURATION: change species and simulation parameters here.
# =====================================================================

# ---------- Species and project paths ----------
$SpeciesCode = "spp"

$SpeciesProjectRoot = "C:\your\path\to\species_project_root"
$SimulationProjectRoot = "C:\your\path\to\simulation_project_root"

# Base single-scenario project containing the full SNP-frequency matrix, beta matrix, and yearly climate files under R_part.
$TemplateDir = Join-Path $SimulationProjectRoot "$SpeciesCode\SLiM_longmig"

# Output directory for this four-scenario workflow. The species subdirectory changes automatically.
$OutputRoot = Join-Path $SimulationProjectRoot "$SpeciesCode\SLiM_4scenarios_fitness_GO_shared200_climatePCA"

# Step 02.2 produces one fixed donor set per species; it is stored under OutputRoot rather than inside a Random directory.
$PcaDonorDir = Join-Path $OutputRoot "climate_PCA_donors"
$PcaDonorSummaryFile = Join-Path $PcaDonorDir "$($SpeciesCode)_rescue_donor_summary_all_high_risk_recipients.csv"
$PcaPopulationOrderFile = Join-Path $PcaDonorDir "population_order.csv"

# Species-level workflow directory.
$WorkflowRoot = Join-Path (Join-Path $SpeciesProjectRoot $SpeciesCode) "species_workflow"

# ---------- Executables ----------
$Rscript = "C:\your\path\to\Rscript.exe"
$Slim = "C:\your\path\to\slim.exe"

# ---------- Replicates and SNP sampling ----------
$NumReplicates = 50
$BaseSeed = 100000
$NSNP = 200
$NFixed = 200
$MaxGeneration = 80

# The four scenarios within one Random use the same SLiM seed and fitness-noise seed;
# different Random replicates use different seeds to create paired stochastic conditions.
$SLiMSeedOffset = 1000000
$FitnessSeedOffset = 2000000

# ---------- Climate predictors ----------
# The same climate variables are used for SNP fitness, RDA-GO, and climate-only PCA in step 02.2; step 02.2 does not read SNP data.
# Variable names are matched flexibly (e.g. bio3, bio_3, and BIO-3).
$ClimateVars = @("bio3", "bio5", "bio8", "bio15", "bio16")
$KAxes = 2

# ---------- Fitness model parameters (current baseline model) ----------
$Alpha = 1.0
$Esd = 0.01
$Lambda = 1.0

# ---------- Migration timing ----------
# 11 means matrix 1 is used in generations 1-10 and matrix 2 starts in generation 11.
# To use matrix 1 through generation 30, set this to 31; set to 81 to avoid switching within an 80-generation run.
$MigrationSwitchGeneration = 81

# ---------- Migration rates used when generating the four matrices ----------
# Within-cluster / range-wide migration: total external incoming rate per destination, allocated in proportion to 1/cost.
$WithinClusterIncomingRate = 0.01
$RangeWideIncomingRate = 0.01

# Targeted rescue: incoming migration rate received by each eligible recipient from its selected donor.
# The default is 0.05; change this value here if needed.
$TargetedRescueIncomingRate = 0.01

# If true, stop when a selected donor-to-recipient pair has no path in the background migration cost edge list;
# if false, retain the donor assignment and issue a warning.
$StrictRescuePathCheck = $false

# ---------- Which matrix is used before/after the switch? ----------
# Specify the migration matrix used before and after the switch for each scenario.
# Valid names: no_migration / within_cluster / range_wide / targeted_rescue
$ScenarioMatrixPlan = [ordered]@{
    no_migration = @{
        Before = "no_migration"
        After  = "no_migration"
    }
    within_cluster = @{
        Before = "within_cluster"
        After  = "no_migration"
    }
    range_wide = @{
        Before = "range_wide"
        After  = "no_migration"
    }
    targeted_rescue = @{
        Before = "targeted_rescue"
        After  = "no_migration"
    }
}

# ---------- Donor/RDA/GO inputs ----------
$FullSnpFile = Join-Path $TemplateDir "R_part\population_snp_freq_transposed.tsv"
$BetaFile = Join-Path $TemplateDir "R_part\SNP_climate_beta_matrix.csv"
$ClimateYearlyDir = Join-Path $TemplateDir "R_part\$($SpeciesCode)_climate_yearly"
$ClimateGen0File = Join-Path $ClimateYearlyDir "climate_gen_0_2020.csv"

$CurrentClimateFile = Join-Path $WorkflowRoot "climate_analysis\$($SpeciesCode)_current_climate_factors.csv"
$FutureClimateRaster = "C:\your\path\to\future_climate_raster.tif"
$HighPressureFile = Join-Path $WorkflowRoot "climate_risk\$($SpeciesCode)_high_pressure_populations.csv"
$DonorResistanceFile = Join-Path $WorkflowRoot "resistance_analysis\habitat_suitability\$($SpeciesCode)_NSC_pairwise_cost_matrix.csv"

$BackgroundResistanceDir = Join-Path $WorkflowRoot "resistance_analysis\future_climate_resistance_ssp585_2040-2060"
$BackgroundCostFile = Join-Path $BackgroundResistanceDir "pairwise_cost_edge_list.csv"
$MatrixLocationFile = Join-Path $BackgroundResistanceDir "$($SpeciesCode)_location.csv"

# Fitness model MaxEnt loss inputs
$MaxentResultDir = Join-Path $WorkflowRoot "maxent\future_ssp585_2080\Maxent_result"
$FitnessLocationFile = Join-Path $WorkflowRoot "population_locations\$($SpeciesCode)_location.csv"
$SuitabilityNowFile = Join-Path $MaxentResultDir "$($SpeciesCode)_avg.asc"
$SuitabilityFutureFile = Join-Path $MaxentResultDir "$($SpeciesCode)_average_ssp585_2081-2100_avg.asc"

# ---------- Batch behavior ----------
$ProcessTimeoutHours = 24
$RunVisualizationAfterAll = $true
$BootstrapB = 5000

# ---------- Scenario execution mode ----------
# All  = run all four scenarios for the same Random simultaneously (up to four scenario workers).
# Pairs = run two scenarios at a time: no_migration + within_cluster, then range_wide + targeted_rescue.
# This setting controls scheduling only; it does not change model parameters or random seeds.
$ScenarioParallelMode = "All"

# =====================================================================
# 2. INTERNAL PATHS AND VALIDATION
# =====================================================================

$ScriptDir = $PSScriptRoot
if ($PSVersionTable.PSEdition -eq "Core") {
    $PowerShellExe = Join-Path $PSHOME "pwsh.exe"
}
else {
    $PowerShellExe = Join-Path $PSHOME "powershell.exe"
}
$SampleScript = Join-Path $ScriptDir "01_sample_200SNP.R"
$RdaScript = Join-Path $ScriptDir "02_fit_RDA_model_for_GO.R"
$PcaDonorScript = Join-Path $ScriptDir "02.2_identify_donors_from_climate_PCA.R"
$MatrixScript = Join-Path $ScriptDir "03_generate_4_migration_matrices.R"
$GOScript = Join-Path $ScriptDir "04_GO_listener_shared_RDA.R"
$VisualScript = Join-Path $ScriptDir "05_visualize_4scenario_fitness_results.R"
$FitnessListenerScript = Join-Path $ScriptDir "WF_R_WF_SNPfitness_listener_shared200.R"
$SlimTemplate = Join-Path $ScriptDir "WF_SLiM_WF_SNPfitness_shared200.cpp"

$ScenarioKeys = @("no_migration", "within_cluster", "range_wide", "targeted_rescue")
$MatrixKeys = @("no_migration", "within_cluster", "range_wide", "targeted_rescue")

if ($ScenarioParallelMode -notin @("All", "Pairs")) {
    throw "ScenarioParallelMode must be All or Pairs; current value: $ScenarioParallelMode"
}

if ($MaxGeneration -ne 80) {
    throw "The current SLiM template is configured for 80 generations; MaxGeneration must remain 80."
}
if ($MigrationSwitchGeneration -lt 2 -or $MigrationSwitchGeneration -gt ($MaxGeneration + 1)) {
    throw "MigrationSwitchGeneration must be between 2 and 81."
}
if ($NSNP -lt 2) { throw "NSNP must be at least 2." }
if ($NFixed -lt 1) { throw "NFixed must be a positive integer." }
if ($ClimateVars.Count -lt 1) { throw "ClimateVars cannot be empty." }

foreach ($scenario in $ScenarioKeys) {
    if (-not $ScenarioMatrixPlan.Contains($scenario)) {
        throw "ScenarioMatrixPlan is missing scenario: $scenario"
    }
    foreach ($phase in @("Before", "After")) {
        $matrixName = [string]$ScenarioMatrixPlan[$scenario][$phase]
        if ($matrixName -notin $MatrixKeys) {
            throw "ScenarioMatrixPlan[$scenario].$phase uses an unknown matrix name: $matrixName"
        }
    }
}

$RequiredPaths = @(
    $Rscript, $Slim, $TemplateDir, $FullSnpFile, $BetaFile, $ClimateYearlyDir,
    $ClimateGen0File, $CurrentClimateFile, $FutureClimateRaster, $HighPressureFile,
    $DonorResistanceFile, $BackgroundCostFile, $MatrixLocationFile,
    $FitnessLocationFile, $SuitabilityNowFile, $SuitabilityFutureFile,
    $SampleScript, $RdaScript, $PcaDonorScript, $MatrixScript, $GOScript, $VisualScript,
    $FitnessListenerScript, $SlimTemplate, $PowerShellExe, $PSCommandPath
)
foreach ($path in $RequiredPaths) {
    if (-not (Test-Path -LiteralPath $path)) {
        throw "Required path not found: $path"
    }
}

foreach ($rate in @($WithinClusterIncomingRate, $RangeWideIncomingRate, $TargetedRescueIncomingRate)) {
    if ($rate -lt 0 -or $rate -gt 1) { throw "Migration rates must be within [0,1]." }
}

New-Item -ItemType Directory -Path $OutputRoot -Force | Out-Null
$RunLog = Join-Path $OutputRoot "controller_log.txt"
$StatusRows = New-Object System.Collections.Generic.List[object]

# A full configuration signature is retained for completion markers.
# A separate scientific-settings comparison below allows code-only changes
# while still blocking changed species, predictors, seeds, migration rates or timings.
$WorkflowScriptHashes = @(
    (Get-FileHash -LiteralPath $SampleScript -Algorithm SHA256).Hash,
    (Get-FileHash -LiteralPath $RdaScript -Algorithm SHA256).Hash,
    (Get-FileHash -LiteralPath $PcaDonorScript -Algorithm SHA256).Hash,
    (Get-FileHash -LiteralPath $MatrixScript -Algorithm SHA256).Hash,
    (Get-FileHash -LiteralPath $GOScript -Algorithm SHA256).Hash,
    (Get-FileHash -LiteralPath $VisualScript -Algorithm SHA256).Hash,
    (Get-FileHash -LiteralPath $FitnessListenerScript -Algorithm SHA256).Hash,
    (Get-FileHash -LiteralPath $SlimTemplate -Algorithm SHA256).Hash,
    (Get-FileHash -LiteralPath $PSCommandPath -Algorithm SHA256).Hash
)

$ConfigForHash = [ordered]@{
    WorkflowRevision = "2026-12-11-climate-PCA-donor-split-v1"
    WorkflowScriptHashes = $WorkflowScriptHashes
    SpeciesCode = $SpeciesCode
    TemplateDir = $TemplateDir
    FullSnpFile = $FullSnpFile
    BetaFile = $BetaFile
    WorkflowRoot = $WorkflowRoot
    ClimateVars = ($ClimateVars -join ",")
    KAxes = $KAxes
    NSNP = $NSNP
    BaseSeed = $BaseSeed
    SLiMSeedOffset = $SLiMSeedOffset
    FitnessSeedOffset = $FitnessSeedOffset
    NFixed = $NFixed
    MaxGeneration = $MaxGeneration
    MigrationSwitchGeneration = $MigrationSwitchGeneration
    Alpha = $Alpha
    Esd = $Esd
    Lambda = $Lambda
    WithinClusterIncomingRate = $WithinClusterIncomingRate
    RangeWideIncomingRate = $RangeWideIncomingRate
    TargetedRescueIncomingRate = $TargetedRescueIncomingRate
    StrictRescuePathCheck = $StrictRescuePathCheck
    FutureClimateRaster = $FutureClimateRaster
    ClimateYearlyDir = $ClimateYearlyDir
    CurrentClimateFile = $CurrentClimateFile
    HighPressureFile = $HighPressureFile
    DonorResistanceFile = $DonorResistanceFile
    PcaDonorDir = $PcaDonorDir
    RdaScript = $RdaScript
    PcaDonorScript = $PcaDonorScript
    BackgroundCostFile = $BackgroundCostFile
    MatrixLocationFile = $MatrixLocationFile
    FitnessLocationFile = $FitnessLocationFile
    SuitabilityNowFile = $SuitabilityNowFile
    SuitabilityFutureFile = $SuitabilityFutureFile
    ScenarioMatrixPlan = $ScenarioMatrixPlan
}
$ConfigJson = ConvertTo-Json -InputObject $ConfigForHash -Depth 8
$Sha = [System.Security.Cryptography.SHA256]::Create()
$ConfigBytes = [System.Text.Encoding]::UTF8.GetBytes($ConfigJson)
$ConfigSignature = [BitConverter]::ToString($Sha.ComputeHash($ConfigBytes)).Replace("-", "").ToLowerInvariant()
$ConfigFile = Join-Path $OutputRoot "RUN_CONFIG.json"
$SignatureFile = Join-Path $OutputRoot "RUN_CONFIG.sha256"

# ---------------------------------------------------------------------
# Configuration compatibility check
#
# The full ConfigSignature includes SHA256 hashes of R/PowerShell scripts.
# Therefore, harmless controller edits (e.g. adding resume logic or changing
# file encoding) also change the full signature.
#
# Here we distinguish:
#   1) scientific/runtime settings: must match exactly;
#   2) script-content hashes: may change, provided WorkflowRevision and all
#      scientific/runtime settings remain identical.
#
# If only script hashes differ, update RUN_CONFIG.json / RUN_CONFIG.sha256
# to the current code signature and continue. If actual simulation settings
# differ, stop to prevent mixing incompatible results.
# ---------------------------------------------------------------------

function Get-ConfigPropertyValue {
    param(
        [object]$Object,
        [string]$Name
    )

    if ($null -eq $Object) {
        return $null
    }

    if ($Object -is [System.Collections.IDictionary]) {
        if ($Object.Contains($Name)) {
            return $Object[$Name]
        }
        return $null
    }

    $property = $Object.PSObject.Properties[$Name]
    if ($null -ne $property) {
        return $property.Value
    }

    return $null
}

function Get-ScientificConfigMap {
    param([object]$ConfigObject)

    $map = [ordered]@{}

    # WorkflowRevision is deliberately retained as a manual scientific
    # workflow-version guard. Script hashes are deliberately excluded.
    $keys = @(
        "WorkflowRevision",
        "SpeciesCode",
        "TemplateDir",
        "FullSnpFile",
        "BetaFile",
        "WorkflowRoot",
        "ClimateVars",
        "KAxes",
        "NSNP",
        "BaseSeed",
        "SLiMSeedOffset",
        "FitnessSeedOffset",
        "NFixed",
        "MaxGeneration",
        "MigrationSwitchGeneration",
        "Alpha",
        "Esd",
        "Lambda",
        "WithinClusterIncomingRate",
        "RangeWideIncomingRate",
        "TargetedRescueIncomingRate",
        "StrictRescuePathCheck",
        "FutureClimateRaster",
        "ClimateYearlyDir",
        "CurrentClimateFile",
        "HighPressureFile",
        "DonorResistanceFile",
        "PcaDonorDir",
        "BackgroundCostFile",
        "MatrixLocationFile",
        "FitnessLocationFile",
        "SuitabilityNowFile",
        "SuitabilityFutureFile"
    )

    foreach ($key in $keys) {
        $value = Get-ConfigPropertyValue -Object $ConfigObject -Name $key
        if ($null -eq $value) {
            $map[$key] = "__MISSING__"
        }
        else {
            $map[$key] = $value
        }
    }

    # Flatten the nested matrix plan so that hashtable / PSCustomObject
    # serialization order cannot create a false mismatch.
    $plan = Get-ConfigPropertyValue -Object $ConfigObject -Name "ScenarioMatrixPlan"
    foreach ($scenarioName in @("no_migration", "within_cluster", "range_wide", "targeted_rescue")) {
        $scenarioPlan = Get-ConfigPropertyValue -Object $plan -Name $scenarioName
        foreach ($phase in @("Before", "After")) {
            $value = Get-ConfigPropertyValue -Object $scenarioPlan -Name $phase
            $map["ScenarioMatrixPlan_${scenarioName}_${phase}"] = if ($null -eq $value) { "__MISSING__" } else { [string]$value }
        }
    }

    return $map
}

function Get-ScientificConfigDifference {
    param(
        [System.Collections.IDictionary]$OldMap,
        [System.Collections.IDictionary]$NewMap
    )

    $differences = New-Object System.Collections.Generic.List[string]
    foreach ($key in $NewMap.Keys) {
        $oldValue = [string]$OldMap[$key]
        $newValue = [string]$NewMap[$key]
        if ($oldValue -cne $newValue) {
            $differences.Add("$key (old='$oldValue'; new='$newValue')")
        }
    }
    return $differences
}

if (Test-Path -LiteralPath $SignatureFile) {
    $oldSignature = (Get-Content -LiteralPath $SignatureFile -Raw).Trim()

    if ($oldSignature -ne $ConfigSignature) {
        if (-not (Test-Path -LiteralPath $ConfigFile)) {
            throw "RUN_CONFIG.sha256 differs from the current script and RUN_CONFIG.json is missing; the previous scientific configuration cannot be verified. Back up the old results before changing OutputRoot."
        }

        try {
            $oldConfigObject = Get-Content -LiteralPath $ConfigFile -Raw | ConvertFrom-Json -ErrorAction Stop
        }
        catch {
            throw "Unable to read the previous RUN_CONFIG.json; safe resume validation is not possible. Original error: $($_.Exception.Message)"
        }

        $oldScientificMap = Get-ScientificConfigMap -ConfigObject $oldConfigObject
        $newScientificMap = Get-ScientificConfigMap -ConfigObject $ConfigForHash
        $configDifferences = @(Get-ScientificConfigDifference -OldMap $oldScientificMap -NewMap $newScientificMap)

        if ($configDifferences.Count -gt 0) {
            $differenceText = $configDifferences -join "`n  - "
            throw "The scientific simulation parameters in the current OutputRoot differ from the previous results. Execution stopped to prevent mixing results. Differences:`n  - $differenceText`nCheck the parameters or use a new OutputRoot."
        }

        # Only script hashes / non-scientific code metadata changed.
        # Keep the existing Random folders; the configured checkpoint logic
        # below will decide which Random to delete and restart.
        Set-Content -LiteralPath $ConfigFile -Value $ConfigJson -Encoding UTF8
        Set-Content -LiteralPath $SignatureFile -Value $ConfigSignature -Encoding ASCII

        Write-Host "CONFIG SIGNATURE UPDATED: scientific simulation settings match the previous run; only script/code hashes changed."
        Write-Host "The existing Random folders are retained. The automatic gen79 checkpoint rule will select the restart point."
    }
}
else {
    if (Test-Path -LiteralPath $ConfigFile) {
        # A config JSON without its signature is not sufficient to prove that
        # the current run matches the existing output.
        try {
            $oldConfigObject = Get-Content -LiteralPath $ConfigFile -Raw | ConvertFrom-Json -ErrorAction Stop
            $oldScientificMap = Get-ScientificConfigMap -ConfigObject $oldConfigObject
            $newScientificMap = Get-ScientificConfigMap -ConfigObject $ConfigForHash
            $configDifferences = @(Get-ScientificConfigDifference -OldMap $oldScientificMap -NewMap $newScientificMap)
            if ($configDifferences.Count -gt 0) {
                throw "The scientific parameters in RUN_CONFIG.json do not match the current settings: $($configDifferences -join '; ')"
            }
        }
        catch {
            throw "RUN_CONFIG.json exists in OutputRoot, but its configuration cannot be verified. Execution stopped to prevent mixing results. $($_.Exception.Message)"
        }
    }

    Set-Content -LiteralPath $ConfigFile -Value $ConfigJson -Encoding UTF8
    Set-Content -LiteralPath $SignatureFile -Value $ConfigSignature -Encoding ASCII
}

function Write-RunLog {
    param([string]$Message)
    $line = "[{0}] {1}" -f (Get-Date -Format "yyyy-MM-dd HH:mm:ss"), $Message
    Write-Host $line
    Add-Content -LiteralPath $RunLog -Value $line -Encoding UTF8
}

function ConvertTo-ArgumentString {
    param([string[]]$Arguments)
    $quoted = foreach ($arg in $Arguments) {
        $a = [string]$arg
        if ($a -match '[\s"]') { '"' + ($a -replace '"', '\"') + '"' }
        else { $a }
    }
    return ($quoted -join " ")
}

function Start-LoggedProcess {
    param(
        [string]$Executable,
        [string[]]$Arguments,
        [string]$LogFile,
        [string]$Description
    )
    Write-RunLog "START: $Description"
    Write-RunLog ("COMMAND: " + $Executable + " " + ($Arguments -join " "))
    $stdoutFile = "$LogFile.stdout.tmp"
    $stderrFile = "$LogFile.stderr.tmp"
    foreach ($tmp in @($stdoutFile, $stderrFile, $LogFile)) {
        if (Test-Path -LiteralPath $tmp) { Remove-Item -LiteralPath $tmp -Force }
    }
    $argumentString = ConvertTo-ArgumentString -Arguments $Arguments
    try {
        $proc = Start-Process -FilePath $Executable -ArgumentList $argumentString `
            -WorkingDirectory $ScriptDir -NoNewWindow -PassThru `
            -RedirectStandardOutput $stdoutFile -RedirectStandardError $stderrFile
    }
    catch {
        throw "Could not start '$Description': $($_.Exception.Message)"
    }
    return [pscustomobject]@{
        Process = $proc
        LogFile = $LogFile
        StdoutFile = $stdoutFile
        StderrFile = $stderrFile
        Description = $Description
    }
}

function Complete-LoggedProcess {
    param($Info)
    $Info.Process.Refresh()
    $exitCode = $Info.Process.ExitCode
    "===== STDOUT =====" | Set-Content -LiteralPath $Info.LogFile -Encoding UTF8
    if (Test-Path -LiteralPath $Info.StdoutFile) {
        $txt = Get-Content -LiteralPath $Info.StdoutFile -Raw -ErrorAction SilentlyContinue
        if ($null -ne $txt -and $txt.Length -gt 0) {
            Add-Content -LiteralPath $Info.LogFile -Value $txt -Encoding UTF8
            Write-Host $txt
        }
    }
    "`r`n===== STDERR (warnings/messages) =====" | Add-Content -LiteralPath $Info.LogFile -Encoding UTF8
    if (Test-Path -LiteralPath $Info.StderrFile) {
        $txt = Get-Content -LiteralPath $Info.StderrFile -Raw -ErrorAction SilentlyContinue
        if ($null -ne $txt -and $txt.Length -gt 0) {
            Add-Content -LiteralPath $Info.LogFile -Value $txt -Encoding UTF8
            Write-Host $txt
        }
    }
    Remove-Item -LiteralPath $Info.StdoutFile, $Info.StderrFile -Force -ErrorAction SilentlyContinue
    Write-RunLog "PROCESS EXIT CODE: $exitCode ($($Info.Description))"
    return [int]$exitCode
}

function Invoke-LoggedProcess {
    param(
        [string]$Executable,
        [string[]]$Arguments,
        [string]$LogFile,
        [string]$Description
    )
    $info = Start-LoggedProcess -Executable $Executable -Arguments $Arguments -LogFile $LogFile -Description $Description
    $info.Process.WaitForExit()
    $code = Complete-LoggedProcess -Info $info
    if ($code -ne 0) {
        $tail = ""
        if (Test-Path -LiteralPath $LogFile) {
            $tail = (Get-Content -LiteralPath $LogFile -Tail 35 -ErrorAction SilentlyContinue) -join "`n"
        }
        throw "$Description failed; exit code=$code. See $LogFile.`n$tail"
    }
    Write-RunLog "FINISHED: $Description"
}

function Invoke-PairedFitnessSimulation {
    param(
        [string[]]$RArguments,
        [string]$RLog,
        [string[]]$SlimArguments,
        [string]$SlimLog,
        [string]$Description
    )

    # R listener starts first and waits for SLiM's matching handshake token.
    $rInfo = Start-LoggedProcess -Executable $Rscript -Arguments $RArguments `
        -LogFile $RLog -Description "$Description / R fitness listener"

    Start-Sleep -Seconds 2
    $rInfo.Process.Refresh()
    if ($rInfo.Process.HasExited -and $rInfo.Process.ExitCode -ne 0) {
        $rCode = Complete-LoggedProcess -Info $rInfo
        throw "${Description}: R listener exited before SLiM startup (code $rCode)."
    }

    $slimInfo = Start-LoggedProcess -Executable $Slim -Arguments $SlimArguments `
        -LogFile $SlimLog -Description "$Description / SLiM"

    $startTime = Get-Date
    $timeout = [TimeSpan]::FromHours($ProcessTimeoutHours)
    $failure = $null

    while ($true) {
        $rInfo.Process.Refresh()
        $slimInfo.Process.Refresh()

        if ($rInfo.Process.HasExited -and $rInfo.Process.ExitCode -ne 0) {
            $failure = "R fitness listener failed with exit code $($rInfo.Process.ExitCode)."
            if (-not $slimInfo.Process.HasExited) { try { $slimInfo.Process.Kill() } catch {} }
            break
        }
        if ($slimInfo.Process.HasExited -and $slimInfo.Process.ExitCode -ne 0) {
            $failure = "SLiM failed with exit code $($slimInfo.Process.ExitCode)."
            if (-not $rInfo.Process.HasExited) { try { $rInfo.Process.Kill() } catch {} }
            break
        }
        if ($rInfo.Process.HasExited -and $slimInfo.Process.HasExited) { break }
        if (((Get-Date) - $startTime) -gt $timeout) {
            $failure = "Paired R/SLiM run exceeded $ProcessTimeoutHours hours."
            if (-not $rInfo.Process.HasExited) { try { $rInfo.Process.Kill() } catch {} }
            if (-not $slimInfo.Process.HasExited) { try { $slimInfo.Process.Kill() } catch {} }
            break
        }
        Start-Sleep -Seconds 2
    }

    if (-not $rInfo.Process.HasExited) { $rInfo.Process.WaitForExit() }
    if (-not $slimInfo.Process.HasExited) { $slimInfo.Process.WaitForExit() }
    $rCode = Complete-LoggedProcess -Info $rInfo
    $slimCode = Complete-LoggedProcess -Info $slimInfo

    if ($failure) { throw "$Description failed: $failure See $RLog and $SlimLog." }
    if ($rCode -ne 0 -or $slimCode -ne 0) {
        throw "$Description failed. R exit=$rCode; SLiM exit=$slimCode."
    }
}

function Add-Status {
    param([int]$Replicate, [string]$Scenario, [string]$Status, [string]$Message)
    $StatusRows.Add([pscustomobject]@{
        Replicate = $Replicate
        Scenario = $Scenario
        Status = $Status
        Message = $Message
        Time = (Get-Date -Format "yyyy-MM-dd HH:mm:ss")
    })
}

function Get-ReplicateDir {
    param([int]$Index)
    Join-Path $OutputRoot ("Random_{0:D3}" -f $Index)
}

function Find-ResumeStartIndex {
    # Find the highest existing Random directory, then scan backward for
    # the newest Random that contains the requested generation-79 checkpoint.
    $existingDirs = @(
        Get-ChildItem -LiteralPath $OutputRoot -Directory -ErrorAction SilentlyContinue
    )

    $existingIndices = New-Object System.Collections.Generic.List[int]

    foreach ($dir in $existingDirs) {
        if ($dir.Name -match '^Random_(\d+)$') {
            $idx = [int]$Matches[1]
            if ($idx -ge 1 -and $idx -le $NumReplicates) {
                $existingIndices.Add($idx)
            }
        }
    }

    if ($existingIndices.Count -eq 0) {
        Write-RunLog "RESUME SCAN: no existing Random_XXX directories; starting from Random 001."
        return [pscustomobject]@{
            StartIndex = 1
            RestartRandom = $false
            CheckpointFile = $null
            LatestExistingIndex = 0
        }
    }

    $latestExistingIndex = ($existingIndices | Measure-Object -Maximum).Maximum
    Write-RunLog "RESUME SCAN: latest existing Random directory is Random $latestExistingIndex."

    for ($candidate = [int]$latestExistingIndex; $candidate -ge 1; $candidate--) {
        $candidateDir = Get-ReplicateDir -Index $candidate
        $checkpointFile = Join-Path $candidateDir "range_wide\SLiM_part\log_output\log_gen_79.txt"

        if (Test-Path -LiteralPath $checkpointFile -PathType Leaf) {
            Write-RunLog "RESUME CHECKPOINT FOUND: Random $candidate : $checkpointFile"
            return [pscustomobject]@{
                StartIndex = $candidate
                RestartRandom = $true
                CheckpointFile = $checkpointFile
                LatestExistingIndex = [int]$latestExistingIndex
            }
        }

        Write-RunLog "RESUME CHECKPOINT NOT FOUND: Random $candidate; checking the previous Random."
    }

    Write-RunLog "RESUME SCAN: no range_wide generation-79 checkpoint found in existing Random directories; starting from Random 001 without deleting existing directories."
    return [pscustomobject]@{
        StartIndex = 1
        RestartRandom = $false
        CheckpointFile = $null
        LatestExistingIndex = [int]$latestExistingIndex
    }
}

function Test-ScenarioComplete {
    param([string]$RunDir)

    $slimPart = Join-Path $RunDir "SLiM_part"
    $goOut = Join-Path $slimPart "GO_output"
    $logOut = Join-Path $slimPart "log_output"
    $meanOut = Join-Path $slimPart "mean_fitness_output"

    $completeFlag = Join-Path $RunDir "SCENARIO_COMPLETE.done"
    $goDone = Join-Path $goOut "population_GO_gen_$MaxGeneration.done"
    $goDetail = Join-Path $goOut "population_GO_detail_gen_$MaxGeneration.csv"
    $slimDone = Join-Path $logOut "SLiM_completed_gen_$MaxGeneration.done"
    $fitnessMean = Join-Path $meanOut "mean_fitness_all_generations.tsv"

    $required = @(
        $completeFlag,
        $goDone,
        $goDetail,
        $slimDone,
        $fitnessMean
    )

    if (($required | Where-Object {
        -not (Test-Path -LiteralPath $_)
    }).Count -gt 0) {
        return $false
    }

    $marker = Get-Content -LiteralPath $completeFlag -Raw
    return $marker.Contains($ConfigSignature)
}

function Test-PcaDonors {
    $required = @(
        $PcaDonorSummaryFile,
        $PcaPopulationOrderFile,
        (Join-Path $PcaDonorDir "PCA_climate_donor_model_bundle.rds"),
        (Join-Path $PcaDonorDir "PCA_DONORS.done"),
        (Join-Path $PcaDonorDir "PCA_DONORS.prepared")
    )
    if (($required | Where-Object { -not (Test-Path -LiteralPath $_) }).Count -gt 0) {
        return $false
    }
    $marker = Get-Content -LiteralPath (Join-Path $PcaDonorDir "PCA_DONORS.prepared") -Raw
    return $marker.Contains($ConfigSignature)
}

function Test-Prepared {
    param([string]$SharedDir)
    $required = @(
        (Join-Path $SharedDir "population_snp_freq_random200.tsv"),
        (Join-Path $SharedDir "sampled_snp_ids.csv"),
        (Join-Path $SharedDir "RDA\RDA_shared_model_bundle.rds"),
        (Join-Path $SharedDir "RDA\RDA_model_ready.done"),
        (Join-Path $SharedDir "RDA\population_order.csv"),
        $PcaDonorSummaryFile,
        $PcaPopulationOrderFile,
        (Join-Path $PcaDonorDir "PCA_DONORS.prepared"),
        (Join-Path $SharedDir "migration_matrices\matrix_no_migration.csv"),
        (Join-Path $SharedDir "migration_matrices\matrix_within_cluster.csv"),
        (Join-Path $SharedDir "migration_matrices\matrix_range_wide.csv"),
        (Join-Path $SharedDir "migration_matrices\matrix_targeted_rescue.csv"),
        (Join-Path $SharedDir "PREPARED.done")
    )
    if (($required | Where-Object { -not (Test-Path -LiteralPath $_) }).Count -gt 0) {
        return $false
    }
    if (-not (Test-PcaDonors)) { return $false }
    $marker = Get-Content -LiteralPath (Join-Path $SharedDir "PREPARED.done") -Raw
    return $marker.Contains($ConfigSignature)
}

function Prepare-One-Replicate {
    param([int]$Index, [string]$RepDir, [string]$SharedDir)

    $seed = $BaseSeed + $Index
    $RdaDir = Join-Path $SharedDir "RDA"
    $MatrixDir = Join-Path $SharedDir "migration_matrices"
    New-Item -ItemType Directory -Path $SharedDir, $RdaDir, $MatrixDir -Force | Out-Null

    if (Test-Prepared -SharedDir $SharedDir) {
        Write-RunLog "Random $Index shared preparation already complete; reusing its SNP/RDA and the fixed climate-PCA donor set/matrices."
        return
    }

    # Rebuild only this replicate's SNP/RDA/matrix outputs. The species-level
    # PCA donor directory is preserved if its configuration marker is valid.
    foreach ($d in @($RdaDir, $MatrixDir)) {
        if (Test-Path -LiteralPath $d) { Remove-Item -LiteralPath $d -Recurse -Force }
    }
    New-Item -ItemType Directory -Path $RdaDir, $MatrixDir -Force | Out-Null
    foreach ($f in @(
        (Join-Path $SharedDir "population_snp_freq_random200.tsv"),
        (Join-Path $SharedDir "sampled_snp_ids.csv"),
        (Join-Path $SharedDir "PREPARED.done")
    )) {
        if (Test-Path -LiteralPath $f) { Remove-Item -LiteralPath $f -Force }
    }

    $sampleLog = Join-Path $RepDir "01_sample_200SNP.log"
    $rdaLog = Join-Path $RepDir "02_fit_RDA_model_for_GO.log"
    $pcaDonorLog = Join-Path $RepDir "02.2_climate_PCA_donor_identification.log"
    $matrixLog = Join-Path $RepDir "03_generate_matrices.log"
    $panelFile = Join-Path $SharedDir "population_snp_freq_random200.tsv"
    $manifestFile = Join-Path $SharedDir "sampled_snp_ids.csv"
    $popOrderFile = Join-Path $RdaDir "population_order.csv"

    Invoke-LoggedProcess -Executable $Rscript -Arguments @(
        "--vanilla", $SampleScript,
        "--input=$FullSnpFile",
        "--output=$panelFile",
        "--manifest=$manifestFile",
        "--seed=$seed",
        "--n=$NSNP"
    ) -LogFile $sampleLog -Description "Random ${Index}: sample shared $NSNP-SNP panel"

    $climateVarArg = $ClimateVars -join ","

    # Step 02: replicate-specific RDA model for generation-80 GO only.
    Invoke-LoggedProcess -Executable $Rscript -Arguments @(
        "--vanilla", $RdaScript,
        "--snp_file=$panelFile",
        "--outdir=$RdaDir",
        "--seed=$seed",
        "--species=$SpeciesCode",
        "--current_climate_file=$CurrentClimateFile",
        "--climate_gen0_file=$ClimateGen0File",
        "--climate_vars=$climateVarArg",
        "--k_axes=$KAxes",
        "--n_sampled_snps=$NSNP"
    ) -LogFile $rdaLog -Description "Random ${Index}: fit RDA model for GO (no donor selection)"

    $requiredRdaOutputs = @(
        (Join-Path $RdaDir "RDA_shared_model_bundle.rds"),
        (Join-Path $RdaDir "RDA_model_ready.done"),
        $popOrderFile
    )
    $missingRdaOutputs = @($requiredRdaOutputs | Where-Object { -not (Test-Path -LiteralPath $_) })
    if ($missingRdaOutputs.Count -gt 0) {
        throw "Step 02 did not produce required RDA outputs: $($missingRdaOutputs -join '; '). See $rdaLog."
    }

    # Step 02.2: run once per species, immediately after the first successful
    # step 02. All later Random replicates reuse this exact donor summary.
    if (-not (Test-PcaDonors)) {
        if (Test-Path -LiteralPath $PcaDonorDir) {
            Remove-Item -LiteralPath $PcaDonorDir -Recurse -Force
        }
        New-Item -ItemType Directory -Path $PcaDonorDir -Force | Out-Null

        Invoke-LoggedProcess -Executable $Rscript -Arguments @(
            "--vanilla", $PcaDonorScript,
            "--pop_order_file=$popOrderFile",
            "--outdir=$PcaDonorDir",
            "--species=$SpeciesCode",
            "--current_climate_file=$CurrentClimateFile",
            "--future_climate_file=$FutureClimateRaster",
            "--high_pressure_file=$HighPressureFile",
            "--resistance_file=$DonorResistanceFile",
            "--climate_vars=$climateVarArg",
            "--k_axes=$KAxes"
        ) -LogFile $pcaDonorLog -Description "Species-level step 02.2: climate-only PCA donor identification"

        $requiredPcaOutputs = @(
            $PcaDonorSummaryFile,
            $PcaPopulationOrderFile,
            (Join-Path $PcaDonorDir "PCA_climate_donor_model_bundle.rds"),
            (Join-Path $PcaDonorDir "PCA_DONORS.done")
        )
        $missingPcaOutputs = @($requiredPcaOutputs | Where-Object { -not (Test-Path -LiteralPath $_) })
        if ($missingPcaOutputs.Count -gt 0) {
            throw "Step 02.2 did not produce required donor outputs: $($missingPcaOutputs -join '; '). See $pcaDonorLog."
        }

        $pcaPreparedText = @(
            "Species=$SpeciesCode",
            "Donor_method=climate-only joint PCA PC1-PC2 distance weighted by NSC resistance",
            "Configuration=$ConfigSignature",
            "Prepared_at=$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')"
        )
        Set-Content -LiteralPath (Join-Path $PcaDonorDir "PCA_DONORS.prepared") -Value $pcaPreparedText -Encoding UTF8
    }
    else {
        Write-RunLog "Reusing the species-level climate-PCA donor set: $PcaDonorSummaryFile"
    }

    if (-not (Test-PcaDonors)) {
        throw "Step 02.2 donor preparation is incomplete or its configuration signature is invalid: $PcaDonorDir"
    }

    $strictArg = if ($StrictRescuePathCheck) { "true" } else { "false" }
    Invoke-LoggedProcess -Executable $Rscript -Arguments @(
        "--vanilla", $MatrixScript,
        "--template_dir=$TemplateDir",
        "--donor_summary=$PcaDonorSummaryFile",
        "--pop_order_file=$popOrderFile",
        "--pca_pop_order_file=$PcaPopulationOrderFile",
        "--outdir=$MatrixDir",
        "--species=$SpeciesCode",
        "--workflow_root=$WorkflowRoot",
        "--cost_file=$BackgroundCostFile",
        "--location_file=$MatrixLocationFile",
        "--within_cluster_rate=$WithinClusterIncomingRate",
        "--range_wide_rate=$RangeWideIncomingRate",
        "--rescue_incoming_rate=$TargetedRescueIncomingRate",
        "--strict_rescue_path_check=$strictArg"
    ) -LogFile $matrixLog -Description "Random ${Index}: generate four migration matrices from fixed climate-PCA donors"

    $requiredMatrices = @(
        "matrix_no_migration.csv",
        "matrix_within_cluster.csv",
        "matrix_range_wide.csv",
        "matrix_targeted_rescue.csv",
        "migration_matrix_manifest.csv",
        "donor_input_validation.txt"
    ) | ForEach-Object { Join-Path $MatrixDir $_ }
    $missingMatrices = @($requiredMatrices | Where-Object { -not (Test-Path -LiteralPath $_) })
    if ($missingMatrices.Count -gt 0) {
        throw "Matrix generation did not produce all required outputs: $($missingMatrices -join '; '). See $matrixLog."
    }

    $preparedText = @(
        "Replicate=$Index",
        "SNP_seed=$seed",
        "SNP_count=$NSNP",
        "Donor_source=$PcaDonorSummaryFile",
        "Configuration=$ConfigSignature",
        "Prepared_at=$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')"
    )
    Set-Content -LiteralPath (Join-Path $SharedDir "PREPARED.done") -Value $preparedText -Encoding UTF8
    Write-RunLog "Random $Index shared preparation completed."
}

function Run-One-Scenario {
    param([int]$Index, [string]$Scenario, [string]$RepDir, [string]$SharedDir)

    $runDir = Join-Path $RepDir $Scenario
    $slimPart = Join-Path $runDir "SLiM_part"
    $rPart = Join-Path $runDir "R_part"
    $snpOut = Join-Path $slimPart "snp_output"
    $altOut = Join-Path $slimPart "ALT_output"
    $logOut = Join-Path $slimPart "log_output"
    $meanOut = Join-Path $slimPart "mean_fitness_output"
    $componentOut = Join-Path $slimPart "fitness_component_diagnostics"
    $fitnessOut = Join-Path $rPart "pop_fitness"
    $goOut = Join-Path $slimPart "GO_output"
    $completeFlag = Join-Path $runDir "SCENARIO_COMPLETE.done"

    $goDone = Join-Path $goOut "population_GO_gen_$MaxGeneration.done"
    $goDetail = Join-Path $goOut "population_GO_detail_gen_$MaxGeneration.csv"
    $slimDone = Join-Path $logOut "SLiM_completed_gen_$MaxGeneration.done"
    $fitnessMean = Join-Path $meanOut "mean_fitness_all_generations.tsv"

    if ((Test-Path -LiteralPath $completeFlag) -and
        (Test-Path -LiteralPath $goDone) -and
        (Test-Path -LiteralPath $goDetail) -and
        (Test-Path -LiteralPath $slimDone) -and
        (Test-Path -LiteralPath $fitnessMean)) {
        $marker = Get-Content -LiteralPath $completeFlag -Raw
        if ($marker.Contains($ConfigSignature)) {
            Write-RunLog "SKIP: Random $Index / $Scenario already complete for this configuration."
            Add-Status -Replicate $Index -Scenario $Scenario -Status "SKIPPED_COMPLETE" -Message "Completion markers and configuration signature verified."
            return
        }
    }

    # Clean only the current scenario; do not touch the shared SNP panel, RDA, donor set, or other scenarios.
    foreach ($d in @($snpOut, $altOut, $logOut, $meanOut, $componentOut, $fitnessOut, $goOut)) {
        if (Test-Path -LiteralPath $d) { Remove-Item -LiteralPath $d -Recurse -Force }
    }
    if (Test-Path -LiteralPath $completeFlag) { Remove-Item -LiteralPath $completeFlag -Force }
    New-Item -ItemType Directory -Path $snpOut, $altOut, $logOut, $meanOut, $componentOut, $fitnessOut, $goOut, $rPart -Force | Out-Null

    $matrixDir = Join-Path $SharedDir "migration_matrices"
    $beforeName = [string]$ScenarioMatrixPlan[$Scenario].Before
    $afterName = [string]$ScenarioMatrixPlan[$Scenario].After
    $matrix1 = Join-Path $matrixDir "matrix_$beforeName.csv"
    $matrix2 = Join-Path $matrixDir "matrix_$afterName.csv"
    if (-not (Test-Path -LiteralPath $matrix1)) { throw "Matrix 1 not found: $matrix1" }
    if (-not (Test-Path -LiteralPath $matrix2)) { throw "Matrix 2 not found: $matrix2" }

    Copy-Item -LiteralPath $matrix1 -Destination (Join-Path $slimPart "migMatrix.csv") -Force
    Copy-Item -LiteralPath $matrix2 -Destination (Join-Path $slimPart "migMatrix2.csv") -Force

    $cppTemplateText = Get-Content -LiteralPath $SlimTemplate -Raw
    $runSlash = $runDir.Replace("\", "/") + "/"
    $sharedSlash = $SharedDir.Replace("\", "/") + "/"
    $cppText = $cppTemplateText.Replace("@@RUN_DIR@@", $runSlash)
    $cppText = $cppText.Replace("@@SHARED_DIR@@", $sharedSlash)
    $cppText = $cppText.Replace("@@MIGRATION_SWITCH_GENERATION@@", [string]$MigrationSwitchGeneration)
    $cppText = $cppText.Replace("@@N_FIXED@@", [string]$NFixed)

    $cppFile = Join-Path $slimPart "WF_SLiM_run.cpp"
    $utf8NoBom = New-Object System.Text.UTF8Encoding($false)
    [System.IO.File]::WriteAllText($cppFile, $cppText, $utf8NoBom)

    $slimLog = Join-Path $runDir "SLiM_console.log"
    $rLog = Join-Path $runDir "R_fitness_listener.log"
    $climateVarArg = $ClimateVars -join ","
    $fitnessSeed = $BaseSeed + $FitnessSeedOffset + $Index
    $slimSeed = $BaseSeed + $SLiMSeedOffset + $Index

    $rArgs = @(
        "--vanilla", $FitnessListenerScript,
        "--run_dir=$runDir",
        "--shared_dir=$SharedDir",
        "--template_dir=$TemplateDir",
        "--species=$SpeciesCode",
        "--workflow_root=$WorkflowRoot",
        "--climate_vars=$climateVarArg",
        "--alpha=$Alpha",
        "--Esd=$Esd",
        "--lambda=$Lambda",
        "--n_fixed=$NFixed",
        "--max_generation=$MaxGeneration",
        "--input_timeout_sec=3600",
        "--ready_timeout_sec=3600",
        "--fitness_seed=$fitnessSeed",
        "--beta_file=$BetaFile",
        "--climate_yearly_dir=$ClimateYearlyDir",
        "--location_file=$FitnessLocationFile",
        "--suitability_now_file=$SuitabilityNowFile",
        "--suitability_future_file=$SuitabilityFutureFile"
    )
    $slimArgs = @("-s", [string]$slimSeed, $cppFile)

    Invoke-PairedFitnessSimulation -RArguments $rArgs -RLog $rLog `
        -SlimArguments $slimArgs -SlimLog $slimLog `
        -Description "Random $Index / ${Scenario}: WF+SNP fitness simulation"

    # The original SLiM template does not create this controller-level marker.
    # Publish it only after both paired processes returned exit code 0.
    $genSnpDone = Join-Path $snpOut "SNP_gen_$MaxGeneration.done"
    $genSnpFile = Join-Path $snpOut "SNP_gen_$MaxGeneration.tsv"
    if (-not (Test-Path -LiteralPath $genSnpDone) -or -not (Test-Path -LiteralPath $genSnpFile)) {
        throw "Final-generation SNP output is incomplete."
    }
    if (-not (Test-Path -LiteralPath $fitnessMean)) {
        throw "Mean-fitness output is missing: $fitnessMean"
    }

    $slimCompletionText = @(
        "Generation=$MaxGeneration",
        "SLiM_and_R_listener_exit_code=0",
        "Final_SNP_output=$genSnpFile",
        "Mean_fitness_output=$fitnessMean",
        "Verified_at=$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')"
    )
    Set-Content -LiteralPath $slimDone -Value $slimCompletionText -Encoding UTF8

    $goLog = Join-Path $runDir "GO_calculation.log"
    Invoke-LoggedProcess -Executable $Rscript -Arguments @(
        "--vanilla", $GOScript,
        "--run_dir=$runDir",
        "--shared_dir=$SharedDir",
        "--template_dir=$TemplateDir",
        "--species=$SpeciesCode",
        "--climate_yearly_dir=$ClimateYearlyDir",
        "--max_generation=$MaxGeneration",
        "--n_sampled_snps=$NSNP"
    ) -LogFile $goLog -Description "Random $Index / ${Scenario}: calculate generation-$MaxGeneration GO"

    if (-not (Test-Path -LiteralPath $goDone) -or -not (Test-Path -LiteralPath $goDetail)) {
        throw "GO calculation did not produce the expected completion marker/detail table."
    }

    $completeText = @(
        "Replicate=$Index",
        "Scenario=$Scenario",
        "SNP_seed=$($BaseSeed + $Index)",
        "SLiM_seed=$slimSeed",
        "Fitness_seed=$fitnessSeed",
        "Matrix_before=$beforeName",
        "Matrix_after=$afterName",
        "Migration_switch_generation=$MigrationSwitchGeneration",
        "Configuration=$ConfigSignature",
        "Completed_at=$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')"
    )
    Set-Content -LiteralPath $completeFlag -Value $completeText -Encoding UTF8
    Add-Status -Replicate $Index -Scenario $Scenario -Status "COMPLETED" -Message "WF+fitness, GO and diagnostics completed."
    Write-RunLog "COMPLETE: Random $Index / $Scenario"
}

# =====================================================================
# 3. PARALLEL SCENARIO WORKER MANAGEMENT
# =====================================================================

function Start-ScenarioWorker {
    param(
        [int]$Index,
        [string]$Scenario,
        [string]$RepDir
    )

    $runDir = Join-Path $RepDir $Scenario
    New-Item -ItemType Directory -Path $runDir -Force | Out-Null

    $workerProcessLog = Join-Path $runDir "Scenario_worker_process.log"

    # Each scenario runs in a separate PowerShell process. This isolates
    # its R listener, SLiM process, GO calculation, and controller log.
    $workerArguments = @(
        "-NoProfile",
        "-NonInteractive",
        "-ExecutionPolicy", "Bypass",
        "-File", $PSCommandPath,
        "-ScenarioWorker",
        "-WorkerReplicate", [string]$Index,
        "-WorkerScenario", $Scenario
    )

    $info = Start-LoggedProcess `
        -Executable $PowerShellExe `
        -Arguments $workerArguments `
        -LogFile $workerProcessLog `
        -Description "Random $Index / $Scenario scenario worker"

    return [pscustomobject]@{
        Replicate = $Index
        Scenario = $Scenario
        RunDir = $runDir
        WorkerProcessLog = $workerProcessLog
        Info = $info
    }
}

function Wait-ScenarioWorkerBatch {
    param(
        [System.Collections.Generic.List[object]]$Workers,
        [int]$Index
    )

    if ($Workers.Count -eq 0) {
        return
    }

    $pending = New-Object System.Collections.Generic.List[object]
    foreach ($worker in $Workers) {
        $pending.Add($worker)
    }

    Write-RunLog "Waiting for $($pending.Count) scenario worker(s) in Random $Index."

    while ($pending.Count -gt 0) {

        for ($j = $pending.Count - 1; $j -ge 0; $j--) {

            $worker = $pending[$j]
            $worker.Info.Process.Refresh()

            if (-not $worker.Info.Process.HasExited) {
                continue
            }

            $exitCode = Complete-LoggedProcess -Info $worker.Info
            $isComplete = Test-ScenarioComplete -RunDir $worker.RunDir

            if ($exitCode -eq 0 -and $isComplete) {
                Add-Status `
                    -Replicate $Index `
                    -Scenario $worker.Scenario `
                    -Status "COMPLETED" `
                    -Message "Parallel scenario worker completed WF+fitness, GO and diagnostics."

                Write-RunLog "WORKER COMPLETE: Random $Index / $($worker.Scenario)"
            }
            else {
                if ($exitCode -eq 0) {
                    $message = "Worker exited with code 0, but scenario completion markers or required outputs are missing."
                }
                else {
                    $message = "Scenario worker exited with code $exitCode."
                }

                $tail = ""
                if (Test-Path -LiteralPath $worker.WorkerProcessLog) {
                    $tail = (
                        Get-Content -LiteralPath $worker.WorkerProcessLog -Tail 25 `
                            -ErrorAction SilentlyContinue
                    ) -join "`n"
                }

                if ($tail) {
                    $message = "$message $tail"
                }

                Add-Status `
                    -Replicate $Index `
                    -Scenario $worker.Scenario `
                    -Status "FAILED" `
                    -Message $message

                Write-RunLog "WORKER FAILED: Random $Index / $($worker.Scenario) : $message"
            }

            $pending.RemoveAt($j)
        }

        if ($pending.Count -gt 0) {
            Start-Sleep -Seconds 2
        }
    }
}

# =====================================================================
# 4. SCENARIO WORKER ENTRY POINT
# =====================================================================

# A child process executes only one requested scenario, then exits.
# It must never enter the parent replicate loop.
if ($ScenarioWorker) {

    if ($WorkerReplicate -lt 1 -or $WorkerReplicate -gt $NumReplicates) {
        throw "Invalid WorkerReplicate: $WorkerReplicate"
    }

    if ($WorkerScenario -notin $ScenarioKeys) {
        throw "Invalid WorkerScenario: $WorkerScenario"
    }

    $workerRepDir = Get-ReplicateDir -Index $WorkerReplicate
    $workerSharedDir = Join-Path $workerRepDir "shared"
    $workerRunDir = Join-Path $workerRepDir $WorkerScenario

    New-Item -ItemType Directory -Path $workerRunDir -Force | Out-Null

    # Do not let concurrent child workers write to the same controller log.
    $RunLog = Join-Path $workerRunDir "Scenario_worker_controller.log"

    try {
        Write-RunLog "WORKER START: Random $WorkerReplicate / $WorkerScenario"

        if (-not (Test-Prepared -SharedDir $workerSharedDir)) {
            throw "Shared preparation is missing or its configuration signature is invalid: $workerSharedDir"
        }

        Run-One-Scenario `
            -Index $WorkerReplicate `
            -Scenario $WorkerScenario `
            -RepDir $workerRepDir `
            -SharedDir $workerSharedDir

        if (-not (Test-ScenarioComplete -RunDir $workerRunDir)) {
            throw "Scenario function returned, but required completion markers are missing."
        }

        Write-RunLog "WORKER FINISHED: Random $WorkerReplicate / $WorkerScenario"
        exit 0
    }
    catch {
        $workerError = ($_ | Out-String)
        try {
            Write-RunLog "WORKER ERROR: Random $WorkerReplicate / $WorkerScenario : $workerError"
        }
        catch {}
        [Console]::Error.WriteLine($workerError)
        exit 1
    }
}

# =====================================================================
# 5. MAIN LOOP
# =====================================================================

Write-RunLog "============================================================"
Write-RunLog "START: WF fitness model + four migration scenarios + shared 200-SNP GO"
Write-RunLog "Scenario execution mode=$ScenarioParallelMode"
Write-RunLog "Species=$SpeciesCode; Replicates=$NumReplicates; max SLiM runs=$($NumReplicates * 4)"
Write-RunLog "Climate variables=$($ClimateVars -join ',')"
Write-RunLog "Climate-PCA donor directory=$PcaDonorDir"
Write-RunLog "Migration switch generation=$MigrationSwitchGeneration"
Write-RunLog "Rates: within=$WithinClusterIncomingRate; range=$RangeWideIncomingRate; rescue=$TargetedRescueIncomingRate"
Write-RunLog "Output=$OutputRoot"
Write-RunLog "Configuration signature=$ConfigSignature"
Write-RunLog "============================================================"

# Automatic restart point:
# The newest Random containing range_wide/SLiM_part/log_output/log_gen_79.txt
# is deliberately removed and rerun from the beginning. Later Random folders
# (if any) are then resumed/reused by the existing per-scenario completion checks.
$resumePoint = Find-ResumeStartIndex
$startIndex = [int]$resumePoint.StartIndex

if ($resumePoint.RestartRandom) {
    $restartDir = Get-ReplicateDir -Index $startIndex

    Write-RunLog "RESUME ACTION: deleting entire Random $startIndex before rerunning it."
    Write-RunLog "RESUME ACTION: checkpoint used for restart decision: $($resumePoint.CheckpointFile)"

    if (Test-Path -LiteralPath $restartDir) {
        Remove-Item -LiteralPath $restartDir -Recurse -Force
    }

    if (Test-Path -LiteralPath $restartDir) {
        throw "Could not remove restart directory: $restartDir"
    }

    Write-RunLog "RESUME ACTION: Random $startIndex was deleted successfully."
}
else {
    Write-RunLog "RESUME ACTION: no completed range_wide gen79 checkpoint was found; existing Random folders will be handled by normal per-scenario resume checks."
}

Write-RunLog "RESUME ACTION: starting main loop at Random $startIndex and continuing through Random $NumReplicates."

for ($i = $startIndex; $i -le $NumReplicates; $i++) {
    $repDir = Get-ReplicateDir -Index $i
    $sharedDir = Join-Path $repDir "shared"
    New-Item -ItemType Directory -Path $repDir, $sharedDir -Force | Out-Null

    Write-RunLog "-------------------- REPLICATE $i / $NumReplicates --------------------"

    try {
        Prepare-One-Replicate -Index $i -RepDir $repDir -SharedDir $sharedDir
    }
    catch {
        $msg = $_.Exception.Message
        Write-RunLog "PREPARATION FAILED: Random $i : $msg"
        foreach ($scenario in $ScenarioKeys) {
            Add-Status -Replicate $i -Scenario $scenario -Status "PREPARATION_FAILED" -Message $msg
        }
        continue
    }

    # Construct execution batches for this Random.
    # All mode: one batch containing all four scenarios.
    # Pairs mode: two batches, each containing two concurrent scenarios.
    $scenarioBatches = New-Object System.Collections.Generic.List[object]

    if ($ScenarioParallelMode -eq "All") {
        $scenarioBatches.Add([pscustomobject]@{ Scenarios = @($ScenarioKeys) })
    }
    elseif ($ScenarioParallelMode -eq "Pairs") {
        # Pair 1: baseline + within-cluster migration.
        # Pair 2: range-wide migration + targeted rescue.
        $scenarioBatches.Add([pscustomobject]@{ Scenarios = @("no_migration", "within_cluster") })
        $scenarioBatches.Add([pscustomobject]@{ Scenarios = @("range_wide", "targeted_rescue") })
    }
    else {
        throw "Unknown ScenarioParallelMode: $ScenarioParallelMode. Use All or Pairs."
    }

    for ($batchIndex = 0; $batchIndex -lt $scenarioBatches.Count; $batchIndex++) {

        $batch = @($scenarioBatches[$batchIndex].Scenarios)

        Write-RunLog (
            "Random ${i}: starting parallel batch " +
            ($batchIndex + 1) + "/" + $scenarioBatches.Count +
            " with scenarios: " + ($batch -join ", ")
        )

        $workers = New-Object System.Collections.Generic.List[object]

        foreach ($scenario in $batch) {

            $scenarioRunDir = Join-Path $repDir $scenario

            if (Test-ScenarioComplete -RunDir $scenarioRunDir) {
                Write-RunLog "SKIP: Random $i / $scenario already complete for this configuration."
                Add-Status `
                    -Replicate $i `
                    -Scenario $scenario `
                    -Status "SKIPPED_COMPLETE" `
                    -Message "Completion markers and configuration signature verified."
                continue
            }

            try {
                $worker = Start-ScenarioWorker `
                    -Index $i `
                    -Scenario $scenario `
                    -RepDir $repDir

                $workers.Add($worker)
            }
            catch {
                $msg = $_.Exception.Message
                Write-RunLog "WORKER START FAILED: Random $i / $scenario : $msg"
                Add-Status `
                    -Replicate $i `
                    -Scenario $scenario `
                    -Status "FAILED_TO_START" `
                    -Message $msg
            }
        }

        # Wait for every worker in this batch before starting the next batch
        # or advancing to the next Random. A failed worker does not cancel peers.
        Wait-ScenarioWorkerBatch -Workers $workers -Index $i

        # Persist progress after each batch so status survives interruption.
        $statusFile = Join-Path $OutputRoot "run_status_latest.csv"
        $StatusRows | Export-Csv -LiteralPath $statusFile -NoTypeInformation -Encoding UTF8
    }
}

$statusFile = Join-Path $OutputRoot "run_status_latest.csv"
$StatusRows | Export-Csv -LiteralPath $statusFile -NoTypeInformation -Encoding UTF8

$allComplete = $true
for ($i = 1; $i -le $NumReplicates; $i++) {
    $repDir = Get-ReplicateDir -Index $i
    foreach ($scenario in $ScenarioKeys) {
        $scenarioRunDir = Join-Path $repDir $scenario
        if (-not (Test-ScenarioComplete -RunDir $scenarioRunDir)) {
            $allComplete = $false
        }
    }
}

if ($RunVisualizationAfterAll -and $allComplete) {
    $visualLog = Join-Path $OutputRoot "05_visualization.log"
    Invoke-LoggedProcess -Executable $Rscript -Arguments @(
        "--vanilla", $VisualScript,
        "--root_dir=$OutputRoot",
        "--species=$SpeciesCode",
        "--workflow_root=$WorkflowRoot",
        "--high_pressure_file=$HighPressureFile",
        "--donor_summary_file=$PcaDonorSummaryFile",
        "--bootstrap_B=$BootstrapB",
        "--n_sampled_snps=$NSNP",
        "--seed=$($BaseSeed + 9000000)"
    ) -LogFile $visualLog -Description "Summarize and visualize all four-scenario fitness results"
}
elseif ($RunVisualizationAfterAll) {
    Write-RunLog "Visualization skipped: at least one replicate/scenario is incomplete."
}

Write-RunLog "============================================================"
Write-RunLog "CONTROLLER FINISHED. Resume start index was Random $startIndex. Status file: $statusFile"
Write-RunLog "============================================================"
