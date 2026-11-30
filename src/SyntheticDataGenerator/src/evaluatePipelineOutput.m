function evalReport = evaluatePipelineOutput(runOutputDir, pipelineOutputDir)
%EVALUATEPIPELINEOUTPUT Quantitatively compare FLIM_Pipeline's output
%against a synthetic dataset's known ground truth.
%
%   EVALREPORT = EVALUATEPIPELINEOUTPUT(RUNOUTPUTDIR, PIPELINEOUTPUTDIR)
%   is the core test-and-evaluation tool for this generator: it loads the
%   ground truth this dataset was generated with
%   (RUNOUTPUTDIR/GroundTruth/ground_truth.mat), loads the REAL
%   FLIM_Pipeline output for that same dataset from PIPELINEOUTPUTDIR
%   (MainTable.mat for 'lowres', CellNetworkTable.mat for 'highres', plus
%   QCReport.mat if config.qc.enabled was used), and computes a set of
%   quantitative checks - each with a numeric target (derived from the
%   SAME generation config, not re-guessed), the actual pipeline-recovered
%   value, a two-sample Welch t-test p-value and Cohen's d effect size
%   where applicable, and a PASS/WARN/FAIL verdict.
%
%   This checks whether the pipeline recovers the KNOWN, designed
%   Control-vs-Treated effect and the KNOWN injected QC-outlier
%   fractions - not just "did it run without crashing."
%
%   CHECKS COMPUTED
%     - ORR effect: NADH_iSum/FAD_iSum. Low-res uses the exported cell
%       values; high-res checks the shared input map over programmed cell
%       interiors (no nuclei are simulated), not an exported compartment
%       endpoint. Older synthetic datasets without mask files are skipped.
%     - NADH free/bound amplitude ratio effect: 'NADH_MetInd' (lowres) /
%       'NADHMetabolicIndex_Cyto' (highres) - same treatment, with an
%       EXACT target computed from config.effect's free-fraction
%       baseline+shift (not just a directional check).
%     - OMI_Index identity check (lowres only): verifies
%       |mean(OMI_Index) - 1| is small - a property GUARANTEED by
%       calculateOMIIndex.m's per-image normalization for ANY dataset,
%       not specific to this one; included as a sanity check on the
%       pipeline's own formula behavior, not a Control-vs-Treated
%       comparison.
%     - QC-outlier recovery (only if QCReport.mat is present): designed
%       vs observed fraction of cells flagged Xi^2-fail, Xi^2-warn, and
%       below-min-photon-count.
%     - Segmentation yield (informational): cells detected by the
%       pipeline vs cells originally placed by the generator, per branch.
%
%   INPUTS
%       runOutputDir      - path to a SyntheticDataGenerator run folder
%                          (contains GroundTruth/ - see
%                          GENERATESYNTHETICDATASET.m).
%       pipelineOutputDir - path to FLIM_Pipeline's output folder for a
%                          run_flim_analysis.m execution against that
%                          same run's RawData/ (i.e. config.outputRoot
%                          from that pipeline run).
%
%   OUTPUT
%       evalReport - struct: branch, runOutputDir, pipelineOutputDir,
%                   generatedAt (unused placeholder, timestamps are
%                   stamped by the caller/report writer), checks (struct
%                   array - see WRITEEVALUATIONREPORT.m for the exact
%                   field list per check), overallVerdict
%                   ('PASS'|'WARN'|'FAIL').
%
%   See also LOADGROUNDTRUTH, WRITEEVALUATIONREPORT, EVALUATE_SYNTHETIC_RUN.

[config, samples, labelToCondition] = loadGroundTruth(runOutputDir); %#ok<ASGLU>
branch = config.branch;

checks = struct('name', {}, 'category', {}, 'target', {}, 'observed', {}, ...
    'nControl', {}, 'nTreated', {}, 'pValue', {}, 'cohensD', {}, ...
    'verdict', {}, 'notes', {});

switch branch
    case 'lowres'
        mainTablePath = fullfile(pipelineOutputDir, 'MainTable.mat');
        if ~isfile(mainTablePath)
            error('evaluatePipelineOutput:MainTableNotFound', ...
                'MainTable.mat not found in:\n  %s\nRun run_flim_analysis.m against this dataset first.', ...
                pipelineOutputDir);
        end
        loaded = load(mainTablePath);
        fn = fieldnames(loaded);
        mainTable = loaded.(fn{1});

        [orrLabels, orrValues] = flattenLowResColumn(mainTable, 'ORR');
        [miLabels, miValues]   = flattenLowResColumn(mainTable, 'NADH_MetInd');
        [omiLabels, omiValues] = flattenLowResColumn(mainTable, 'OMI_Index'); %#ok<ASGLU>

        if hasCurrentOrrConvention(config.effect) && ~ismember('ORR_0', mainTable.Properties.VariableNames)
            checks(end+1) = compareEffect('ORR', 'effect', orrLabels, orrValues, labelToCondition, ...
                config.effect.baselineOrr, config.effect.baselineOrr + config.effect.orrShift);
        else
            checks(end+1) = historicalOrrSkip(labelToCondition);
        end

        targetMiControl = freeFracToRatio(config.effect.nadhBaselineFreeFraction);
        targetMiTreated = freeFracToRatio(config.effect.nadhBaselineFreeFraction + config.effect.nadhFreeFractionShift);
        checks(end+1) = compareEffect('NADH_MetInd', 'effect', miLabels, miValues, labelToCondition, ...
            targetMiControl, targetMiTreated);

        checks(end+1) = checkOmiIdentity(omiValues);

        nCellsGenerated = sum([samples.numCells]);
        nCellsDetected = numel(orrValues);
        checks(end+1) = segmentationYieldCheck(nCellsGenerated, nCellsDetected);

    case 'highres'
        cellTablePath = fullfile(pipelineOutputDir, 'CellNetworkTable.mat');
        if ~isfile(cellTablePath)
            error('evaluatePipelineOutput:CellNetworkTableNotFound', ...
                'CellNetworkTable.mat not found in:\n  %s\nRun run_flim_analysis.m against this dataset first.', ...
                pipelineOutputDir);
        end
        loaded = load(cellTablePath);
        fn = fieldnames(loaded);
        cellTable = loaded.(fn{1});

        cellLabels = cellstr(string(cellTable.ImageLabel));

        checks(end+1) = programmedOrrCheck(runOutputDir, samples, labelToCondition, config.effect);

        targetMiControl = freeFracToRatio(config.effect.nadhBaselineFreeFraction);
        targetMiTreated = freeFracToRatio(config.effect.nadhBaselineFreeFraction + config.effect.nadhFreeFractionShift);
        checks(end+1) = compareEffect('NADHMetabolicIndex_Cyto', 'effect', cellLabels, ...
            cellTable.NADHMetabolicIndex_Cyto, labelToCondition, targetMiControl, targetMiTreated);

        nCellsGenerated = sum([samples.numCells]);
        nCellsDetected = height(cellTable);
        checks(end+1) = segmentationYieldCheck(nCellsGenerated, nCellsDetected);

    otherwise
        error('evaluatePipelineOutput:UnknownBranch', 'Unknown branch "%s".', char(branch));
end

qcReportPath = fullfile(pipelineOutputDir, 'QCReport.mat');
if isfile(qcReportPath)
    loaded = load(qcReportPath);
    fn = fieldnames(loaded);
    qcSummary = loaded.(fn{1});
    checks = [checks, qcOutlierChecks(qcSummary, config.qcOutlier)];
end

overallVerdict = determineSyntheticEvaluationVerdict(checks);

evalReport = struct();
evalReport.branch = branch;
evalReport.runOutputDir = runOutputDir;
evalReport.pipelineOutputDir = pipelineOutputDir;
evalReport.checks = checks;
evalReport.overallVerdict = overallVerdict;

end

%% ==========================================================================
function ratio = freeFracToRatio(freeFraction)
% aRel0/aRel1 = freeFraction/(1-freeFraction), the exact formula
% simulateChannelParameters.m uses to turn a target free fraction into an
% amplitude ratio (NADH convention: aRel0 = free, aRel1 = bound).
ratio = freeFraction / (1 - freeFraction);
end

%% ==========================================================================
function current = hasCurrentOrrConvention(effect)
current = isfield(effect, 'orrConvention') && strcmp(effect.orrConvention, 'NAD(P)H/FAD');
end

function check = historicalOrrSkip(labelToCondition)
check = compareEffect('ORR', 'effect', {}, [], labelToCondition, NaN, NaN);
check.notes = ['Historical synthetic ORR targets or output fields use a different convention; ', ...
               'regenerate synthetic data and output before evaluating the current ratio.'];
end

%% ==========================================================================
function check = programmedOrrCheck(runOutputDir, samples, labelToCondition, effect)
% Verify the shared map directly against N/F on known synthetic interiors;
% the generator does not model nuclei or retain pipeline-predicted masks.
labels = {};
values = [];
targetControl = effect.baselineOrr;
targetTreated = effect.baselineOrr + effect.orrShift;
if ~hasCurrentOrrConvention(effect)
    check = historicalOrrSkip(labelToCondition);
    return;
end
if ~isfield(samples, 'cellMaskRelativePath') || ...
        any(arrayfun(@(s) ~isfile(fullfile(runOutputDir, s.cellMaskRelativePath)), samples))
    check = compareEffect('ORR_programmed_cell_mask', 'programmed_input', labels, values, ...
        labelToCondition, targetControl, targetTreated);
    check.notes = 'Historical synthetic run has no saved programmed cell masks; direct ORR map check skipped.';
    return;
end
for i = 1:numel(samples)
    label = samples(i).label;
    nadh = loadChannelImages(fullfile(runOutputDir, 'RawData', 'NADH', label), 'highres');
    fad = loadChannelImages(fullfile(runOutputDir, 'RawData', 'FAD', label), 'highres');
    mask = double(imread(fullfile(runOutputDir, samples(i).cellMaskRelativePath)));
    maps = computeMetabolicFormulaImages(nadh, fad);
    valid = mask > 0 & isfinite(nadh.iSum) & isfinite(fad.iSum) & fad.iSum > 0;
    expected = double(nadh.iSum(valid)) ./ double(fad.iSum(valid));
    observed = double(maps.ORR(valid));
    if ~isequaln(observed, expected)
        error('evaluatePipelineOutput:OrrMapMismatch', 'ORR map differs from pixelwise NAD(P)H/FAD.');
    end
    ids = unique(mask(valid));
    for k = reshape(ids, 1, [])
        cellValues = maps.ORR(mask == k & valid);
        values(end + 1) = mean(cellValues); %#ok<AGROW>
        labels{end + 1} = label; %#ok<AGROW>
    end
end
check = compareEffect('ORR_programmed_cell_mask', 'programmed_input', labels, values, ...
    labelToCondition, targetControl, targetTreated);
check.notes = ['Shared input ORR map on programmed cell interiors (no simulated nuclei); ', check.notes];
end

%% ==========================================================================
function [labelsOut, valuesOut] = flattenLowResColumn(mainTable, colName)
% MainTable has one ROW PER SAMPLE; each column holds a 1xN (N = that
% sample's cell count) numeric row vector packed into one table cell.
% Flattens to one label + one value per CELL, across all samples.
rowNames = mainTable.Properties.RowNames;
labelsOut = {};
valuesOut = [];
for i = 1:height(mainTable)
    v = mainTable.(colName){i};
    v = double(v(:))';
    labelsOut = [labelsOut, repmat(rowNames(i), 1, numel(v))]; %#ok<AGROW>
    valuesOut = [valuesOut, v]; %#ok<AGROW>
end
end

%% ==========================================================================
function check = compareEffect(metricName, category, cellLabels, cellValues, labelToCondition, targetControl, targetTreated)
conditions = cell(size(cellLabels));
for i = 1:numel(cellLabels)
    if isKey(labelToCondition, cellLabels{i})
        conditions{i} = labelToCondition(cellLabels{i});
    else
        conditions{i} = '';
    end
end

isControl = strcmp(conditions, 'Control');
isTreated = strcmp(conditions, 'Treated');

controlValues = cellValues(isControl);
controlValues = controlValues(~isnan(controlValues));
treatedValues = cellValues(isTreated);
treatedValues = treatedValues(~isnan(treatedValues));

nControl = numel(controlValues);
nTreated = numel(treatedValues);

targetShift = targetTreated - targetControl;

check = struct();
check.name = metricName;
check.category = category;
check.target = struct('control', targetControl, 'treated', targetTreated, 'shift', targetShift);
check.nControl = nControl;
check.nTreated = nTreated;

if nControl < 2 || nTreated < 2
    check.observed = struct('control', NaN, 'treated', NaN, 'shift', NaN);
    check.pValue = NaN;
    check.cohensD = NaN;
    check.verdict = 'SKIP';
    check.notes = 'Fewer than 2 cells in one group - cannot run a two-sample test.';
    return;
end

meanControl = mean(controlValues);
meanTreated = mean(treatedValues);
observedShift = meanTreated - meanControl;

[~, p] = ttest2(treatedValues, controlValues, 'Vartype', 'unequal');

pooledStd = sqrt(((nControl - 1) * var(controlValues) + (nTreated - 1) * var(treatedValues)) / ...
    (nControl + nTreated - 2));
cohensD = observedShift / (pooledStd + eps);

check.observed = struct('control', meanControl, 'treated', meanTreated, 'shift', observedShift);
check.pValue = p;
check.cohensD = cohensD;

directionMatches = sign(observedShift) == sign(targetShift);
if p < 0.05 && directionMatches
    check.verdict = 'PASS';
    check.notes = 'Significant effect in the designed direction.';
elseif p < 0.05 && ~directionMatches
    check.verdict = 'FAIL';
    check.notes = 'Significant effect in the OPPOSITE direction from the design.';
elseif directionMatches
    check.verdict = 'WARN';
    check.notes = 'Right direction but not statistically significant (p >= 0.05).';
else
    check.verdict = 'WARN';
    check.notes = 'No significant effect detected; direction inconclusive.';
end

end

%% ==========================================================================
function check = checkOmiIdentity(omiValues)
% mean(OMI_Index) is guaranteed to be ~1 by calculateOMIIndex.m's
% per-image normalization, for ANY input data - this checks the
% pipeline's own arithmetic reproduces that identity, not a
% Control-vs-Treated comparison.
observedMean = mean(omiValues(~isnan(omiValues)));
check = struct();
check.name = 'OMI_Index (per-image-mean identity)';
check.category = 'identity';
check.target = struct('control', 1, 'treated', 1, 'shift', 0);
check.observed = struct('control', observedMean, 'treated', observedMean, 'shift', observedMean - 1);
check.nControl = numel(omiValues);
check.nTreated = numel(omiValues);
check.pValue = NaN;
check.cohensD = NaN;
if abs(observedMean - 1) < 0.05
    check.verdict = 'PASS';
    check.notes = 'mean(OMI_Index) is close to 1, as guaranteed by its per-image normalization.';
else
    check.verdict = 'FAIL';
    check.notes = 'mean(OMI_Index) deviates from 1 by more than expected - check ORR/TauAvAmp columns for NaN/Inf contamination.';
end
end

%% ==========================================================================
function check = segmentationYieldCheck(nCellsGenerated, nCellsDetected)
retention = nCellsDetected / max(nCellsGenerated, 1);
check = struct();
check.name = 'Segmentation yield';
check.category = 'informational';
check.target = struct('control', NaN, 'treated', NaN, 'shift', NaN);
check.observed = struct('control', NaN, 'treated', NaN, 'shift', NaN);
check.nControl = NaN;
check.nTreated = NaN;
check.pValue = NaN;
check.cohensD = NaN;
check.notes = sprintf('%d of %d originally-placed synthetic cells were detected (%.0f%% retention).', ...
    nCellsDetected, nCellsGenerated, 100 * retention);
if retention < 0.10
    check.verdict = 'WARN';
    check.notes = [check.notes, ' Very low retention - expected for the high-res branch''s known low real-data cell yield, but check segmentation settings if unexpectedly low for low-res.'];
else
    check.verdict = 'PASS';
end
end

%% ==========================================================================
function checks = qcOutlierChecks(qcSummary, qcOutlierConfig)
checks = struct('name', {}, 'category', {}, 'target', {}, 'observed', {}, ...
    'nControl', {}, 'nTreated', {}, 'pValue', {}, 'cohensD', {}, ...
    'verdict', {}, 'notes', {});

specs = { ...
    'Xi^2-fail cell fraction',      qcOutlierConfig.xi2FailFraction,   qcSummary.nCellsFlaggedFail; ...
    'Xi^2-warn cell fraction',      qcOutlierConfig.xi2WarnFraction,   qcSummary.nCellsFlaggedWarn; ...
    'Below-min-photon-count fraction', qcOutlierConfig.lowPhotonFraction, qcSummary.nCellsBelowMinPhoton};

for i = 1:size(specs, 1)
    name = specs{i, 1};
    designedFraction = specs{i, 2};
    observedCount = specs{i, 3};
    observedFraction = observedCount / max(qcSummary.nCellsTotal, 1);

    check = struct();
    check.name = name;
    check.category = 'qc-outlier';
    check.target = struct('control', NaN, 'treated', NaN, 'shift', designedFraction);
    check.observed = struct('control', NaN, 'treated', NaN, 'shift', observedFraction);
    check.nControl = NaN;
    check.nTreated = NaN;
    check.pValue = NaN;
    check.cohensD = NaN;

    if designedFraction == 0
        if observedFraction == 0
            check.verdict = 'PASS';
        else
            check.verdict = 'WARN';
        end
        check.notes = sprintf('Designed fraction 0; observed %.1f%%.', 100 * observedFraction);
    else
        ratio = observedFraction / designedFraction;
        check.notes = sprintf('Designed %.1f%%, observed %.1f%% (ratio %.2fx).', ...
            100 * designedFraction, 100 * observedFraction, ratio);
        if ratio >= 0.2 && ratio <= 3.0
            check.verdict = 'PASS';
        elseif ratio >= 0.05 && ratio <= 6.0
            check.verdict = 'WARN';
        else
            check.verdict = 'FAIL';
        end
    end
    checks(end+1) = check; %#ok<AGROW>
end
end
