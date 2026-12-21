// ============================================================
// Apa_SLiM_WF_SNPfitness.cpp
//
// WF fixed-census-size model for direct SNP-frequency-based fitness.
// Adapted from the user's V8 nonWF script and the established V9.6 WF
// migration/fitness timing framework.
//
// Model:
//   1. WF; fixed N=200 individuals per population.
//   2. No age structure, Beverton-Holt density regulation, or manual
//      reproduction() callback.
//   3. Migration matrix 1 applies through generation (switch-1).
//      Matrix 2 is loaded by the configurable early() callback in the
//      switch generation, before that generation's WF reproduction.
//   4. Input matrix rows = source populations; columns = destinations.
//      Off-diagonal entries are passed unchanged as WF incoming rates.
//      The local-parent fraction is 1 - sum(external incoming rates).
//      No column normalization is performed.
//   5. R and SLiM synchronize through a unique request/ready token.
//      SLiM waits for validated R input before starting the run.
//   6. Generation-0 founders receive fitnessScaling=1.0 directly in SLiM;
//      no generation-0 R fitness file is read.
//   7. From generation 1 onward, genotypes are exported in late(); R
//      calculates individual fitness; returned fitness is assigned in
//      late() and affects the NEXT generation's WF reproduction.
//   8. Output: per-generation, per-population arithmetic mean raw fitness.
//      Generation-0 mean fitness is recorded as 1.0. No Ne output.
// ============================================================

initialize()
{
    initializeSLiMModelType("WF");
    initializeMutationRate(0.0);

    // --------------------------------------------------------
    // Per-scenario output directory + replicate-shared SNP panel.
    // The controller fills these placeholders for each scenario.
    // --------------------------------------------------------
    defineConstant("RUN_DIR", "@@RUN_DIR@@");
    defineConstant("SHARED_DIR", "@@SHARED_DIR@@");

    defineConstant("freqFile",
        SHARED_DIR + "population_snp_freq_random200.tsv");

    defineConstant("outDir",
        RUN_DIR + "SLiM_part/snp_output/");

    defineConstant("ALT_Dir",
        RUN_DIR + "SLiM_part/ALT_output/");

    defineConstant("fitnessDir",
        RUN_DIR + "R_part/pop_fitness/");

    defineConstant("meanFitnessDir",
        RUN_DIR + "SLiM_part/mean_fitness_output/");

    defineConstant("logDir",
        RUN_DIR + "SLiM_part/log_output/");

    defineConstant("runReadyFlag",
        RUN_DIR + "SLiM_part/WF_SNPfitness_run_ready.flag");

    defineConstant("runRequestFlag",
        RUN_DIR + "SLiM_part/WF_SNPfitness_run_request.flag");

    defineConstant("migMatrix",
        RUN_DIR + "SLiM_part/migMatrix.csv");

    defineConstant("migMatrix2",
        RUN_DIR + "SLiM_part/migMatrix2.csv");

    // Matrix 1 applies through generation (switch - 1); matrix 2 applies
    // from the switch generation onward. The switch occurs in early(),
    // before reproduction in that generation.
    defineConstant("MIGRATION_SWITCH_GENERATION", @@MIGRATION_SWITCH_GENERATION@@);

    // --------------------------------------------------------
    // WF parameters.
    // N_FIXED is census size per population, not carrying capacity.
    // --------------------------------------------------------
    defineConstant("N_FIXED", @@N_FIXED@@);

    // Allow up to 1 hour for R startup / fitness calculation.
    // R writes a generation-specific .error file if calculation fails,
    // so SLiM can stop immediately instead of waiting for the full timeout.
    defineConstant("MAX_READY_TRIES", 180);
    defineConstant("MAX_FIT_TRIES", 180);
    defineConstant("WAIT_SECONDS", 20);

    // --------------------------------------------------------
    // Read SNP/population dimensions from the reference frequency file.
    // The first column is the population label; remaining columns are SNPs.
    // --------------------------------------------------------
    if (!fileExists(freqFile))
        stop("SNP frequency file does not exist: " + freqFile);

    freqmatrix = readFile(freqFile);

    if (size(freqmatrix) < 2)
        stop("Invalid SNP-frequency file: at least one population is required.");

    freqheader = strsplit(freqmatrix[0], "\t");

    defineConstant("nSNP", size(freqheader) - 1);
    defineConstant("NPOPS", size(freqmatrix) - 1);

    if (nSNP < 1)
        stop("No tab-delimited SNP columns were detected.");

    catn("Input detected: NPOPS=" + NPOPS + " nSNP=" + nSNP);

    for (i in 1:(size(freqmatrix) - 1))
        if (size(strsplit(freqmatrix[i], "\t")) != nSNP + 1)
            stop("Bad frequency row " + (i + 1) +
                 ": number of fields is not " + (nSNP + 1));

    // --------------------------------------------------------
    // SNP mutation type.
    // Keep fixed mutations as mutations so genotype export continues
    // to represent ALT dosage correctly at every SNP position.
    // --------------------------------------------------------
    initializeMutationType("m1", 0.5, "f", 0.0);
    m1.convertToSubstitution = F;

    initializeGenomicElementType("g1", m1, 1.0);
    initializeGenomicElement(g1, 0, nSNP - 1);
    initializeRecombinationRate(0.5);
}


// ============================================================
// WF migration matrix loader
//
// CSV M[source,destination], without row/column labels.
// The source row is stored on each source population. For each
// destination, its column is passed to setMigrationRates().
//
// WF interpretation:
//   M[source,destination] = fraction of destination offspring
//                           whose parent comes from source.
//   The diagonal is ignored.
//   Local parentage = 1 - sum(off-diagonal incoming rates).
//
// No matrix normalization is performed.
// ============================================================

function (void)loadWFmigration(string$ filePath, string$ logFile)
{
    n = NPOPS;
    subpops = sim.subpopulations;

    if (size(subpops) != n)
        stop("WF migration setup: initialized " + size(subpops) +
             " populations but the SNP input requires " + n + ".");

    if (!fileExists(filePath))
        stop("Cannot find migration matrix: " + filePath);

    rawLines = readFile(filePath);
    lines = rawLines[rawLines != ""];

    if (size(lines) != n)
        stop("Migration CSV has " + size(lines) +
             " data rows; expected " + n +
             ". It must be a plain " + n + "x" + n +
             " numeric CSV without labels: " + filePath);

    // Store each source row.
    for (s in seqLen(n))
    {
        fields = strsplit(lines[s], ",");

        if (size(fields) != n)
            stop("Migration CSV line " + (s + 1) + " has " +
                 size(fields) + " columns, expected " + n + ".");

        vals = asFloat(fields);

        if (any(vals < 0.0) | any(vals > 1.0))
            stop("Migration CSV line " + (s + 1) +
                 " contains a probability outside [0,1].");

        // WF rates are not normalized by source-row sums.
        subpops[s].setValue("mig_source_row", vals);
    }

    catn("Migration matrix read: " + n + " source rows x " +
         n + " destination columns: " + filePath);

    writeFile(logFile, "Migration matrix loaded: " + filePath +
              " (" + n + "x" + n + ")", append=T);

    // Configure each destination using the corresponding matrix column.
    for (d in seqLen(n))
    {
        incoming = rep(0.0, n);

        for (s in seqLen(n))
        {
            sourceRow = subpops[s].getValue("mig_source_row");
            incoming[s] = sourceRow[d];
        }

        other = seqLen(n);
        other = other[other != d];

        externalRates = incoming[other];
        externalFraction = sum(externalRates);

        if (externalFraction > 1.0)
            stop("Invalid WF migration: destination " + subpops[d].id +
                 " has total external incoming rate " + externalFraction +
                 " > 1.0. Fix the input matrix; no normalization is performed.");

        // Diagonal entries are ignored; local reproduction is implicit.
        subpops[d].setMigrationRates(subpops[other], externalRates);

        writeFile(logFile, "Target=" + subpops[d].id +
                  " localFraction=" + (1.0 - externalFraction) +
                  " externalFraction=" + externalFraction, append=T);
    }

    writeFile(logFile, "All WF migration rates configured.", append=T);
}


// ============================================================
// Generation 1: create the fixed-size founder populations.
// SNP alleles are initialized in 1 late(), after the founder
// populations have been created.
// ============================================================

1 early()
{
    // Create output directories if needed.
    for (directory in c(outDir, ALT_Dir, fitnessDir, meanFitnessDir, logDir))
    {
        if (!fileExists(directory))
            if (!createDirectory(directory))
                stop("Cannot create directory: " + directory);
    }

    // Clear a stale ready marker. R clears stale markers at its own startup
    // and publishes a unique request token only after validating its inputs.
    if (fileExists(runReadyFlag))
        deleteFile(runReadyFlag);

    requestTries = 0;

    while (!fileExists(runRequestFlag))
    {
        requestTries = requestTries + 1;

        if (requestTries > MAX_READY_TRIES)
            stop("Timed out waiting for R listener request: " + runRequestFlag +
                 ". Start / check the R listener before running SLiM.");

        msg = "Waiting for R listener request; try " +
              requestTries + "/" + MAX_READY_TRIES;
        catn(msg);
        system("sleep " + WAIT_SECONDS);
    }

    requestLines = readFile(runRequestFlag);

    if (size(requestLines) < 1)
        stop("R listener request file is empty: " + runRequestFlag);

    if (requestLines[0] == "")
        stop("R listener request token is empty: " + runRequestFlag);

    runToken = requestLines[0];

    // Consume this request; the ready marker will echo the same token.
    deleteFile(runRequestFlag);

    // Generation 0 is initialized internally by SLiM with fitnessScaling=1.0.
    // Remove obsolete generation-0 files so no stale R result can be reused.
    oldGen0Files = c(
        ALT_Dir + "genotype_gen_0.tsv",
        ALT_Dir + "genotype_gen_0.done",
        fitnessDir + "genotype_gen_0_fitness.csv",
        fitnessDir + "genotype_gen_0.done",
        meanFitnessDir + "mean_fitness_gen_0.txt",
        logDir + "log_gen_0.txt"
    );

    for (oldFile in oldGen0Files)
        if (fileExists(oldFile))
            deleteFile(oldFile);

    for (g in 1:80)
    {
        oldFiles = c(
            outDir + "SNP_gen_" + g + ".tsv",
            outDir + "SNP_gen_" + g + ".done",
            ALT_Dir + "genotype_gen_" + g + ".tsv",
            ALT_Dir + "genotype_gen_" + g + ".done",
            fitnessDir + "genotype_gen_" + g + "_fitness.csv",
            fitnessDir + "genotype_gen_" + g + ".done",
            fitnessDir + "genotype_gen_" + g + ".error",
            meanFitnessDir + "mean_fitness_gen_" + g + ".txt",
            logDir + "log_gen_" + g + ".txt"
        );

        for (oldFile in oldFiles)
            if (fileExists(oldFile))
                deleteFile(oldFile);
    }

    oldMeanFile = meanFitnessDir + "mean_fitness_all_generations.tsv";
    if (fileExists(oldMeanFile))
        deleteFile(oldMeanFile);

    logFile = logDir + "log_gen_1.txt";
    writeFile(logFile,
              "Generation 1: WF founder population initialization.",
              append=F);

    freqLines = readFile(freqFile);

    if (size(freqLines) - 1 != NPOPS)
        stop("Frequency-file population number changed after initialize().");

    for (s in seqLen(NPOPS))
    {
        fields = strsplit(freqLines[s + 1], "\t");
        label = fields[0];

        if (size(fields) != nSNP + 1)
            stop("Incorrect number of SNPs in frequency row " + (s + 1));

        pop = sim.addSubpop(label, N_FIXED);

        // Generation-0 founder baseline: every initial individual starts at 1.0.
        // No R-generated generation-0 fitness file is needed.
        for (ind in pop.individuals)
            ind.fitnessScaling = 1.0;

        if (pop.id != s)
            stop("Frequency-population order must be p0, p1, ..., p" +
                 (NPOPS - 1) + "; received " + label);

        fr = asFloat(fields[1:nSNP]);

        if (any(fr < 0.0) | any(fr > 1.0))
            stop("SNP frequency out of bounds for population " + label);

        writeFile(logFile, "Founder pop=" + pop.id +
                  " name=" + label + " N=" + pop.individualCount, append=T);
    }

    if (size(sim.subpopulations) != NPOPS)
        stop("Founder creation failed: got " + size(sim.subpopulations) +
             " populations instead of " + NPOPS);

    catn("WF founders initialized: " + size(sim.subpopulations) +
         " populations x " + N_FIXED + " individuals, " + nSNP + " SNPs.");

    // Load migration matrix 1 from generation 1 until the configured switch.
    loadWFmigration(migMatrix, logFile);

    // Initialize the combined mean-fitness output.
    allGenMeanFile = meanFitnessDir + "mean_fitness_all_generations.tsv";
    writeFile(allGenMeanFile,
              "GEN\tPOP\tMeanFitness", append=F);

    // Record the generation-0 baseline directly in SLiM.
    // This is the initial founder cohort before R-derived selection.
    perGenMeanFile0 = meanFitnessDir + "mean_fitness_gen_0.txt";
    writeFile(perGenMeanFile0, "POP\tMeanFitness", append=F);

    for (p in sim.subpopulations)
    {
        if (p.individualCount != N_FIXED)
            stop("Generation-0 founder population size is not N_FIXED: pop=" +
                 p.id + " N=" + p.individualCount);

        writeFile(perGenMeanFile0,
                  p.id + "\t1.0",
                  append=T);

        writeFile(allGenMeanFile,
                  "0\t" + p.id + "\t1.0",
                  append=T);
    }

    writeFile(logFile,
              "Generation 0 baseline fitness initialized to 1.0 for all founders; no R fitness input required.",
              append=T);

    // Signal that this exact R listener run is paired with this SLiM run.
    writeFile(runReadyFlag, runToken, append=F);
    writeFile(logFile,
              "R listener handshake completed. run_id=" + runToken,
              append=T);

    writeFile(logFile, "Generation 1 founder initialization completed.", append=T);
}


// ============================================================
// Configurable migration-matrix switch. This callback is evaluated each
// generation; only the configured cycle loads matrix 2 before reproduction.
// ============================================================

early()
{
    if (sim.cycle == MIGRATION_SWITCH_GENERATION)
    {
        logFile = logDir + "log_gen_" + sim.cycle + ".txt";

        writeFile(logFile,
                  "Generation " + sim.cycle + ": switching WF migration matrix.",
                  append=F);

        loadWFmigration(migMatrix2, logFile);
    }
}


// ============================================================
// Generation-0 founders start with baseline fitness 1.0 (set in 1 early()).
// From generation 1 onward:
//   1. Export SNP frequencies and individual genotypes.
//   2. Wait for R to calculate fitness.
//   3. Assign raw fitness to individuals for the NEXT WF generation.
//   4. Output mean raw fitness for every population.
// ============================================================

late()
{
    gen = sim.cycle;

    // Generation 0 is initialization only.
    // Do not export generation-0 genotypes, wait for R, or read a
    // genotype_gen_0_fitness.csv / genotype_gen_0.done file.
    // Founder individuals receive fitnessScaling=1.0 in 1 early().
    if (gen == 0)
    {
        for (p in sim.subpopulations)
            for (ind in p.individuals)
                ind.fitnessScaling = 1.0;

        catn("Generation 0: baseline fitness = 1.0; skipping R fitness input.");
        return;
    }

    logFile = logDir + "log_gen_" + gen + ".txt";

    // 1 early() and the configurable matrix-switch callback may have created these log files.
    if ((gen == 1) | (gen == MIGRATION_SWITCH_GENERATION))
        writeFile(logFile, "Generation " + gen + ": late() output begins.",
                  append=T);
    else
        writeFile(logFile, "Generation " + gen + ": late() output begins.",
                  append=F);

    // --------------------------------------------------------
    // Generation 1 ONLY: initialize SNP alleles from the 2020
    // population-specific allele frequencies.
    // --------------------------------------------------------
    if (gen == 1)
    {
        freqLines1 = readFile(freqFile);

        for (s in seqLen(NPOPS))
        {
            fields1 = strsplit(freqLines1[s + 1], "\t");
            fr1 = asFloat(fields1[1:nSNP]);

            founderHaplos = sim.subpopulations[s].haplosomes;

            for (j in seqLen(nSNP))
            {
                nCopies1 = asInteger(round(fr1[j] * size(founderHaplos)));

                if (nCopies1 > 0)
                {
                    selected1 = sample(founderHaplos, nCopies1);
                    selected1.addNewDrawnMutation(m1, j);
                }
            }
        }

        writeFile(logFile,
                  "Founder SNP alleles initialized during generation-1 late().",
                  append=T);
    }

    // WF census size must remain exactly N_FIXED in every population.
    for (p in sim.subpopulations)
    {
        if (p.individualCount != N_FIXED)
            stop("Unexpected WF population size: pop=" + p.id +
                 " N=" + p.individualCount +
                 " expected=" + N_FIXED);
    }

    // --------------------------------------------------------
    // 1. Export current SNP frequencies (retain original output).
    // --------------------------------------------------------
    snpFile = outDir + "SNP_gen_" + gen + ".tsv";
    snpFlag = outDir + "SNP_gen_" + gen + ".done";

    if (fileExists(snpFlag))
        deleteFile(snpFlag);

    writeFile(snpFile,
              "POP\t" + paste(seq(0, nSNP - 1), sep="\t"),
              append=F);

    for (p in sim.subpopulations)
    {
        counts = rep(0.0, nSNP);

        for (ind in p.individuals)
        {
            for (mut in ind.haplosomes.mutations)
            {
                pos = mut.position;

                if (pos >= 0 & pos < nSNP)
                    counts[pos] = counts[pos] + 1.0;
            }
        }

        freqs = counts / (2.0 * p.individualCount);

        writeFile(snpFile,
                  p.id + "\t" + paste(freqs, sep="\t"),
                  append=T);
    }

    writeFile(snpFlag, "done", append=F);

    // --------------------------------------------------------
    // 2. Export individual genotypes: POP, IND, SNP0 ... SNPn.
    // --------------------------------------------------------
    genoFile = ALT_Dir + "genotype_gen_" + gen + ".tsv";
    genoFlag = ALT_Dir + "genotype_gen_" + gen + ".done";

    fitFile = fitnessDir + "genotype_gen_" + gen + "_fitness.csv";
    fitFlag = fitnessDir + "genotype_gen_" + gen + ".done";
    errorFlag = fitnessDir + "genotype_gen_" + gen + ".error";

    // Remove stale files for this generation before publishing new input.
    if (fileExists(genoFlag))
        deleteFile(genoFlag);
    if (fileExists(fitFlag))
        deleteFile(fitFlag);
    if (fileExists(fitFile))
        deleteFile(fitFile);
    if (fileExists(errorFlag))
        deleteFile(errorFlag);

    header = "POP\tIND";

    for (j in 0:(nSNP - 1))
        header = header + "\tSNP" + j;

    writeFile(genoFile, header, append=F);

    for (p in sim.subpopulations)
    {
        for (ind in p.individuals)
        {
            line = p.id + "\t" + ind.index;

            h1 = ind.haploidGenome1.mutations.position;
            h2 = ind.haploidGenome2.mutations.position;

            for (j in 0:(nSNP - 1))
            {
                dose = asInteger(any(h1 == j)) + asInteger(any(h2 == j));
                line = line + "\t" + dose;
            }

            writeFile(genoFile, line, append=T);
        }
    }

    // Publish the genotype flag only after the genotype file is complete.
    writeFile(genoFlag, "done", append=F);

    writeFile(logFile,
              "SNP frequency and individual genotype files exported.",
              append=T);

    // --------------------------------------------------------
    // 3. Wait for R to return this generation's individual fitness.
    // --------------------------------------------------------
    tries = 0;

    while (!fileExists(fitFlag))
    {
        // If R failed while processing this generation, stop immediately
        // and point to the error file instead of silently timing out.
        if (fileExists(errorFlag))
        {
            errorLines = readFile(errorFlag);
            if (size(errorLines) > 0)
                stop("R listener reported an error at generation " + gen +
                     ": " + errorLines[0] +
                     ". Full details: " + errorFlag);
            else
                stop("R listener reported an error at generation " + gen +
                     ". See: " + errorFlag);
        }

        tries = tries + 1;

        if (tries > MAX_FIT_TRIES)
            stop("Timed out waiting for R fitness flag at generation " + gen +
                 ". Expected: " + fitFlag +
                 ". Check WF_SNPfitness_R_listener.log and the R console.");

        msg = "Generation " + gen + ": waiting for R fitness; try " +
              tries + "/" + MAX_FIT_TRIES;

        catn(msg);
        writeFile(logFile, msg, append=T);

        system("sleep " + WAIT_SECONDS);
    }

    if (!fileExists(fitFile))
        stop("Fitness .done exists, but fitness CSV is missing: " + fitFile);

    lines = readFile(fitFile);

    if (size(lines) < 2)
        stop("R fitness CSV is empty: " + fitFile);

    fitPop = integer(0);
    fitInd = integer(0);
    fitVal = float(0);

    for (i in 1:(size(lines) - 1))
    {
        fields = strsplit(lines[i], ",");

        if (size(fields) != 3)
            stop("Fitness CSV line " + (i + 1) +
                 " must contain exactly POP,IND,fitness.");

        fitPop = c(fitPop, asInteger(fields[0]));
        fitInd = c(fitInd, asInteger(fields[1]));
        fitVal = c(fitVal, asFloat(fields[2]));
    }

    if (size(fitVal) != NPOPS * N_FIXED)
        stop("Unexpected number of fitness records at generation " + gen +
             ": got " + size(fitVal) +
             ", expected " + (NPOPS * N_FIXED));

    writeFile(logFile,
              "R fitness records read = " + size(fitVal),
              append=T);

    // --------------------------------------------------------
    // 4. Assign individual fitness and calculate population means.
    //
    // The mean is calculated from the raw R fitness values, not from
    // a population-normalized value. The assigned fitnessScaling
    // affects WF reproduction in generation gen+1.
    // --------------------------------------------------------
    perGenMeanFile = meanFitnessDir + "mean_fitness_gen_" + gen + ".txt";
    allGenMeanFile = meanFitnessDir + "mean_fitness_all_generations.tsv";

    writeFile(perGenMeanFile, "POP\tMeanFitness", append=F);

    nMatched = 0;

    for (p in sim.subpopulations)
    {
        popFitness = fitVal[which(fitPop == p.id)];

        if (size(popFitness) != N_FIXED)
            stop("Population " + p.id + " has " + size(popFitness) +
                 " fitness records; expected " + N_FIXED + ".");

        for (ind in p.individuals)
        {
            idx = which((fitPop == p.id) & (fitInd == ind.index));

            if (size(idx) != 1)
                stop("Unmatched/duplicate fitness: gen=" + gen +
                     " pop=" + p.id + " ind=" + ind.index +
                     " matches=" + size(idx));

            value = fitVal[idx[0]];

            if (value < 0.0)
                stop("WF relative fitness cannot be negative: pop=" +
                     p.id + " ind=" + ind.index + " fitness=" + value);

            ind.fitnessScaling = value;
            nMatched = nMatched + 1;
        }

        if (sum(popFitness) <= 0.0)
            stop("All fitness values are zero in population " + p.id);

        meanFit = mean(popFitness);

        writeFile(perGenMeanFile,
                  p.id + "\t" + meanFit,
                  append=T);

        writeFile(allGenMeanFile,
                  gen + "\t" + p.id + "\t" + meanFit,
                  append=T);

        writeFile(logFile,
                  "POP=" + p.id + " MeanFitness=" + meanFit,
                  append=T);
    }

    if (nMatched != NPOPS * N_FIXED)
        stop("Unexpected number of matched individuals: " + nMatched);

    writeFile(logFile,
              "Fitness assigned to " + nMatched + " individuals.",
              append=T);

    writeFile(logFile,
              "Generation " + gen + " completed.",
              append=T);

    if (gen == 80)
    {
        catn("WF simulation finished at generation 80.");
        writeFile(logFile, "SIMULATION FINISHED AT GENERATION 80.", append=T);
        sim.simulationFinished();
    }
}


// ------------------------------------------------------------
// Explicit generation-80 marker. The generic late() callback also performs
// final termination after the last generation-specific fitness feedback.
// ------------------------------------------------------------
80 late()
{
    // Intentionally empty; the generic late() callback handles output
    // and terminates the simulation at generation 80.
}
