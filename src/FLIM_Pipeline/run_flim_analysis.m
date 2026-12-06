%RUN_FLIM_ANALYSIS Main script for the unified FLIM analysis pipeline.
%
%   Running this script (not calling it as a function) performs the
%   complete fluorescence-lifetime-imaging (FLIM) analysis pipeline on the
%   dataset at DATASETROOT (set below):
%       1. Discovers and validates the NADH/FAD sample folders.
%       2. Auto-detects whether the dataset matches the low-resolution
%          (Cellpose whole-cell) or high-resolution (U-Net cell/nucleus/
%          mitochondria) acquisition contract - see DETECTRESOLUTIONMODE.
%       3. Auto-detects the physical pixel size from TIFF metadata - see
%          DETECTSPATIALSCALE. No spatial scale is ever hardcoded or
%          guessed; the pipeline errors clearly if it cannot be determined.
%       4. Segments and computes every per-cell metric for every sample.
%       5. Groups samples into experimental conditions and computes
%          group-level statistics (Welch/Student t-test, Mann-Whitney,
%          effect size, bootstrap CI - see RUNSTATISTICALANALYSIS).
%       6. Saves all tables, figures, and a run summary under
%          CONFIG.OUTPUTROOT.
%
%   USAGE
%       Set DATASETROOT below to your dataset folder, then run this
%       script (e.g. press Run in the Editor, or type its name at the
%       Command Window). Alternatively, define DATASETROOT (and,
%       optionally, a CONFIG struct - see GETDEFAULTCONFIG) in the base
%       workspace BEFORE running this script; it will use whatever is
%       already defined instead of overwriting it, so you do not have to
%       edit this file for routine use:
%
%           datasetRoot = '/path/to/ExampleCells-P6-50P-18h/RawData High Res';
%           config = getDefaultConfig();
%           config.stats.removeOutliers = true;
%           run_flim_analysis
%
%   This is the ONLY script a researcher needs to run to start an
%   analysis. All processing logic lives in FUNCTIONS/ - this script
%   only wires them together, validates inputs, and reports progress; see
%   README.md for the full directory layout and usage guide.
%
%   Results are left in the base workspace as RESULTS when the script
%   finishes.
%
%   See also GETDEFAULTCONFIG, DISCOVERDATASET, DETECTRESOLUTIONMODE,
%   DETECTSPATIALSCALE, VALIDATEINPUTDATA, RUNSTATISTICALANALYSIS.

%% --- User configuration ---------------------------------------------------
% Edit DATASETROOT below, or define datasetRoot (and optionally config) in
% the base workspace before running this script - either approach works.
if ~exist('datasetRoot', 'var') || isempty(datasetRoot)
    datasetRoot = '';   % <-- SET THIS, e.g.
                        %     '/path/to/ExampleCells-P6-50P-18h/RawData High Res'
end
if ~exist('config', 'var') || isempty(config)
    config = [];   % [] -> getDefaultConfig() is used below
end

if isempty(datasetRoot)
    error('run_flim_analysis:NoDatasetRoot', ...
        ['Set datasetRoot at the top of this script (or define it in the base ' ...
         'workspace before running the script) to the folder containing your ' ...
         'NADH/FAD data.']);
end

%% --- Setup: paths -----------------------------------------------------
pipelineDir = fileparts(mfilename('fullpath'));
addpath(pipelineDir);
addpath(genpath(fullfile(pipelineDir, 'functions')));

%% --- Build config -------------------------------------------------------
if isempty(config)
    config = getDefaultConfig();
end
config.datasetRoot = char(datasetRoot);

if isempty(config.outputRoot)
    % BUG FIX (found via real execution): datestr() does not accept
    % config.output.timestampFormat's literal-character pattern
    % ('dd-mmm-yyyy_HHhMMmSSs') as a format string - it errored with
    % "Unrecognized month format." Build the timestamp manually via
    % datetime component accessors instead (this is also what the
    % original script did, for the same reason - see
    % Low_resolution_FLIM_Analysis_Code.m's formatted_date_str
    % construction - so this restores the original's actual approach
    % rather than my own, invalid shortcut).
    now_dt = datetime('now');
    timestamp = sprintf('%02d-%s-%04d_%02dh%02dm%02ds', day(now_dt), ...
        char(month(now_dt, 'shortname')), year(now_dt), hour(now_dt), ...
        minute(now_dt), floor(second(now_dt)));
    config.outputRoot = fullfile(config.datasetRoot, ['Results_', timestamp]);
end

validateConfiguration(config);

% BUG FIX (2026-08-30, external review - "the script can retain a
% previous base-workspace outputRoot, risking output reuse or
% overwrite"): the outputRoot-generation block above only creates a FRESH
% timestamped folder when outputRoot is EMPTY - a stale non-empty value
% left over from a previous run in the same MATLAB session (a common
% interactive-usage pattern: edit a config field, re-run this script)
% would otherwise be silently reused, mixing or overwriting that prior
% run's output with no warning. A nonempty root now always fails closed.
% The legacy allowReuseOutputRoot field remains accepted only so older
% configuration structs receive an actionable migration error.
validateOutputRootForRun(config.outputRoot, config.output.allowReuseOutputRoot);
if ~isfolder(config.outputRoot)
    mkdir(config.outputRoot);
end

logMessage(config, 'info', 'FLIM analysis pipeline starting.');
logMessage(config, 'info', 'Dataset:  %s', config.datasetRoot);
logMessage(config, 'info', 'Output:   %s', config.outputRoot);

%% --- Run manifest / lifecycle --------------------------------------------
% The first atomic write records the new run only after nonempty-root reuse
% has been rejected, so a historical manifest is never replaced.
% Normal MATLAB errors after that point are caught only long enough to
% atomically record status='failed', the original identifier/message, and
% end time, then rethrown unchanged. Interrupts that MATLAB does not route
% through CATCH (or interpreter/process termination) retain the explicit
% incomplete started/running state rather than masquerading as completed.
runStartTime = datetime('now');
gitCommit = getGitCommitHash(pipelineDir);
sourceFingerprint = getSourceFingerprint(pipelineDir);
backendCapabilities = getFlimPipelineCapabilities();
scientificConfig = stripFlimRuntimeConfig(config);
completedLabels = {};
cancellationCheckpoint = '';
runManifest = struct( ...
    'schemaVersion', backendCapabilities.manifestSchemaVersion, ...
    'backendApiVersion', backendCapabilities.apiVersion, ...
    'status', 'started', ...
    'completionState', 'incomplete', ...
    'startTime', string(runStartTime), ...
    'lastUpdatedTime', string(runStartTime), ...
    'config', scientificConfig, ...
    'effectiveConfig', scientificConfig, ...
    'datasetRoot', config.datasetRoot, ...
    'gitCommit', gitCommit, ...
    'matlabVersion', version, ...
    'environment', struct('captureState', 'pending'), ...
    'inputInventory', struct([]), ...
    'segmentationModel', struct('resolved', false, 'reason', 'not_yet_resolved'), ...
    'qcReport', struct('attemptedThisRun', false, 'generated', false), ...
    'artifacts', struct([]), ...
    'sourceProvenance', struct('gitCommit', gitCommit, ...
        'pipelineRoot', pipelineDir, 'apiVersion', backendCapabilities.apiVersion, ...
        'sourceTreeAlgorithm', sourceFingerprint.algorithm, ...
        'sourceTreeSHA256', sourceFingerprint.sha256, ...
        'sourceFileCount', sourceFingerprint.fileCount, ...
        'sourceFingerprintAvailable', sourceFingerprint.available, ...
        'sourceFingerprintError', sourceFingerprint.error));
saveRunManifest(config.outputRoot, runManifest);
emitFlimProgress(config, 'started', 0, 0, 'Run initialized.', struct());

try
cancellationCheckpoint = 'beforePreflight';
if shouldCancelFlimRun(config, cancellationCheckpoint, completedLabels)
    error('runFlimAnalysis:Cancelled', ...
        'Run cancelled cooperatively at checkpoint "%s".', cancellationCheckpoint);
end
cancellationCheckpoint = '';
preflight = preflightFlimAnalysis(config.datasetRoot, config);
config = preflight.effectiveConfig;
dataset = preflight.dataset;
scaleInfo = preflight.scaleInfo;
scaleValidation = preflight.spatialScaleValidation;
modeInfo = preflight.modeInfo;
mode = preflight.mode;
inputReport = preflight.inputReport;
lifetimeUnitValidation = preflight.lifetimeUnitValidation;
segmentationDependencyDir = preflight.segmentationDependencyDir;
inputInventory = preflight.inputInventory;
segmentationModel = preflight.segmentationModel;
runEnvironment = preflight.environment;

%% --- Report the authoritative preflight ---------------------------------
logMessage(config, 'info', 'Found %d sample label(s).', numel(dataset.labels));
fprintf('Detected pixel size: %.4g um/pixel\n', scaleInfo.pixelSize_um);
fprintf('Source: %s\n', scaleInfo.sourceDetail);
logMessage(config, 'info', 'Field of view: %.1f x %.1f um (%d x %d px)', ...
    scaleInfo.fov_um(2), scaleInfo.fov_um(1), scaleInfo.imageSize_px(2), scaleInfo.imageSize_px(1));
logMessage(config, 'info', 'Spatial scale validated for %d sample(s) using the Events TIFF headers.', ...
    scaleValidation.nSamples);

logMessage(config, 'info', 'Resolution branch: %s (source: %s)', mode, modeInfo.source);
logMessage(config, 'info', 'Input data validated: %d sample(s) OK.', inputReport.nSamples);
logMessage(config, 'info', ...
    'Lifetime input unit validated as %s across %d TIFF(s); outputs use nanoseconds.', ...
    lifetimeUnitValidation.resolvedInputUnit, lifetimeUnitValidation.nFilesChecked);

%% --- Add the (out-of-scope, unmodified) DL segmentation dependency ------
if strcmp(mode, 'highres')
    if ~isempty(segmentationDependencyDir)
        addpath(segmentationDependencyDir);
        logMessage(config, 'info', 'Added segmentation dependency to path: %s', segmentationDependencyDir);
    else
        logMessage(config, 'info', ...
            ['No U-Net dependency path is required/resolved for this run; high-resolution ' ...
             'segmentation will use the configured custom/classical method or the ' ...
             'documented auto fallback.']);
    end
end
runManifest.status = 'running';
runManifest.lastUpdatedTime = string(datetime('now'));
runManifest.resolutionMode = mode;
runManifest.pixelSize_um = scaleInfo.pixelSize_um;
runManifest.spatialScaleValidation = scaleValidation;
runManifest.lifetimeUnitValidation = lifetimeUnitValidation;
runManifest.nSamples = numel(dataset.labelDirs);
runManifest.sampleLabels = dataset.labels;
runManifest.inputInventory = inputInventory;
runManifest.segmentationModel = segmentationModel;
runManifest.segmentationDependencyDir = segmentationDependencyDir;
runManifest.environment = runEnvironment;
scientificConfig = stripFlimRuntimeConfig(config);
runManifest.config = scientificConfig;
runManifest.effectiveConfig = scientificConfig;
% Display and reporting choices of this run (December 2026). A viewer such
% as the Workbench reads this record instead of re-deriving the policy:
% channelIntensityColumns lists the per-cell columns that report one
% channel's intensity or photon count, kept in the canonical tables but
% left out of comparisons unless includeChannelIntensityEndpoints is true.
reportingPolicy = resolveReportingPolicy(config);
runManifest.reporting = struct( ...
    'channelIntensityViews', reportingPolicy.channelIntensityViews, ...
    'includeChannelIntensityEndpoints', reportingPolicy.includeChannelIntensityEndpoints, ...
    'channelIntensityColumns', {channelIntensityEndpointNames(mode)}, ...
    'lifetimeRange_ns', reportingPolicy.lifetimeRange_ns, ...
    'lifetimeColormap', reportingPolicy.lifetimeColormap, ...
    'segmentationInput', 'NAD(P)H Events (photon counts)');
saveRunManifest(config.outputRoot, runManifest);
emitFlimProgress(config, 'preflight', 1, 1, ...
    sprintf('Validated %d sample(s) for %s processing.', numel(dataset.labelDirs), mode), ...
    struct('mode', mode, 'pixelSize_um', scaleInfo.pixelSize_um));

%% --- Per-sample processing ----------------------------------------------
nSamples = numel(dataset.labelDirs);
logMessage(config, 'info', 'Processing %d sample(s) (%s branch)...', nSamples, mode);
qcReportAttempted = false;
registrationRows = cell(1, nSamples); % per-acquisition channel-shift QC (2026-12)
maskLinkParts = cell(nSamples, 1);
saveLabelMasks = ~isfield(config.output, 'saveLabelMasks') || config.output.saveLabelMasks;

if strcmp(mode, 'lowres')
    mainTable = table();
    for i = 1:nSamples
        label = dataset.labelDirs(i).label;
        cancellationCheckpoint = sprintf('beforeSample:%s', label);
        if shouldCancelFlimRun(config, cancellationCheckpoint, completedLabels)
            error('runFlimAnalysis:Cancelled', ...
                'Run cancelled cooperatively at checkpoint "%s".', cancellationCheckpoint);
        end
        logMessage(config, 'info', '  [%d/%d] %s', i, nSamples, label);
        [metricsRow, segResult, nadh, fad] = processLowResSample(dataset.labelDirs(i), label, ...
            scaleInfo.pixelSize_um, config);
        mainTable = appendLowResRow(mainTable, label, metricsRow);
        registrationRows{i} = buildChannelRegistrationRow(label, nadh, fad, scaleInfo.pixelSize_um, config);
        if saveLabelMasks
            saveSegmentationLabelMasks(config.outputRoot, label, segResult, 'lowres', scaleInfo.pixelSize_um);
        end
        maskLinkParts{i} = sampleMaskLinks(label, metricsRow.CellIDs, ...
            (1:numel(metricsRow.CellIDs))', saveLabelMasks);
        if config.output.saveOverlays
            saveLowResOverlay(config.outputRoot, label, segResult, metricsRow, nadh, fad, ...
                scaleInfo.pixelSize_um, config);
        end
        completedLabels{end + 1} = label; %#ok<SAGROW>
        emitFlimProgress(config, 'processing', i, nSamples, ...
            sprintf('Completed sample %s.', label), struct('sampleLabel', label));
        cancellationCheckpoint = sprintf('afterSample:%s', label);
        if shouldCancelFlimRun(config, cancellationCheckpoint, completedLabels)
            error('runFlimAnalysis:Cancelled', ...
                'Run cancelled cooperatively at checkpoint "%s".', cancellationCheckpoint);
        end
    end
    cancellationCheckpoint = 'beforeAggregate';
    if shouldCancelFlimRun(config, cancellationCheckpoint, completedLabels)
        error('runFlimAnalysis:Cancelled', ...
            'Run cancelled cooperatively at checkpoint "%s".', cancellationCheckpoint);
    end
    cancellationCheckpoint = '';
    saveResults(config.outputRoot, 'MainTable.mat', struct('MainTable', mainTable));

    % Compute QC before any grouped point estimates or inference.  The
    % complete MainTable remains the authoritative unfiltered result; when
    % explicitly requested, a synchronized copy is filtered for analysis.
    analysisMainTable = mainTable;
    if config.qc.enabled && height(mainTable) > 0
        qcSummary = computeFitQualitySummary(mainTable, mode, config);
        if ~config.qc.flagOnly
            [analysisMainTable, exclusionDetails] = applyQcExclusions(mainTable, mode, qcSummary);
            qcSummary.exclusionApplied = true;
            qcSummary.nCellsExcluded = exclusionDetails.nCellsExcluded;
        end
        qcReportAttempted = true;
        qcSummary = runQualityControlReport(mainTable, mode, config, config.outputRoot, qcSummary);
        writeMethodsComplianceReport(config, mode, qcSummary, config.outputRoot);
    end

    [groupIDs, groupWarnings] = groupSamplesByCondition(dataset.labels, config);
    reportGroupingWarnings(config, groupWarnings);
    groupAssignments = saveGroupAssignments(config.outputRoot, dataset.labels, groupIDs);
    validMask = ~cellfun(@isempty, groupIDs);
    % Full table is retained for optional exploratory modules; grouped
    % point estimates and inference use the explicitly QC-filtered copy.
    optionalDataTableForGrouping = mainTable(validMask, :);
    dataTableForGrouping = analysisMainTable(validMask, :);
    groupIDsValid = groupIDs(validMask);

    % BUG FIX (2026-08-30, found via a real full pipeline run while
    % verifying an unrelated fix): SegmentationMethodUsed/
    % SegmentationFallbackReason (external review item 8's new provenance
    % fields, string-valued) are identifier/metadata columns, not
    % numeric data - without excluding them here, they were treated as
    % ordinary statistics variables and crashed ISNAN inside
    % RUNGROUPCOMPARISON.m the first time this ran through the full
    % pipeline (not caught by item 8's own narrower verification, which
    % checked CellNetworkTable export but never ran the statistics stage).
    lowResIdCols = {'CellIDs', 'LegacyCellIDs', 'CentroidX_px', 'CentroidY_px', ...
        'CentroidX_um', 'CentroidY_um', ...
        'SegmentationMethodUsed', 'SegmentationFallbackReason', ...
        'SegmentationAdapterName', 'SegmentationAdapterVersion', ...
        'SegmentationModelId', 'SegmentationModelSHA256', ...
        'LifetimeInputUnitResolved', 'LifetimeScaleToNanoseconds'};

    [groupedTable, meanGroupedTable] = calculateGroupMeans(dataTableForGrouping, ...
        groupIDsValid, lowResIdCols);
    saveResults(config.outputRoot, 'GroupedTable.mat', ...
        struct('groupedTable', groupedTable, 'meanGroupedTable', meanGroupedTable));
    writetable(groupSummaryForExport(meanGroupedTable, 'lowres', config), fullfile(config.outputRoot, 'Mean_GroupedTable.xlsx'), ...
        'WriteRowNames', true, 'FileType', 'spreadsheet', 'UseExcel', false);

    variableNames = setdiff(groupedTable.Properties.VariableNames, lowResIdCols);

    % STATISTICAL UNIT (see getDefaultConfig.m): the supplied-project
    % default is 'cell', matching the intended original analysis. When
    % 'sample', build a SEPARATE grouped table for the statistics stage
    % where each condition group's vector is "one value per IMAGE" (that
    % image's own mean, reusing CALCULATEGROUPMEANS a second time - once
    % to collapse each image's cells to a single scalar, keyed by row
    % name/image label instead of condition; once more to group those
    % per-image scalars by condition) instead of "one value per CELL".
    % groupedTable/meanGroupedTable (per-cell) above are left untouched.
    % Researchers must select the unit that represents independent
    % observations in their own design; filenames cannot establish that.
    if strcmp(config.stats.statisticalUnit, 'sample')
        [~, perImageTable] = calculateGroupMeans(dataTableForGrouping, ...
            dataTableForGrouping.Properties.RowNames, lowResIdCols);
        % Re-derive each image's group via a label->group map, in
        % perImageTable's own (sorted-unique) row order - calculateGroupMeans
        % sorts row names alphabetically, which need not match
        % groupIDsValid's original (dataTableForGrouping) row order.
        labelToGroupLowRes = containers.Map(dataTableForGrouping.Properties.RowNames, groupIDsValid);
        perImageGroupIDs = cellfun(@(lbl) labelToGroupLowRes(lbl), ...
            perImageTable.Properties.RowNames, 'UniformOutput', false);
        [statsGroupedTable, statsMeanGroupedTable] = calculateGroupMeans(perImageTable, ...
            perImageGroupIDs, {});
        saveResults(config.outputRoot, 'GroupedTable_SampleLevel.mat', ...
            struct('groupedTable', statsGroupedTable, 'meanGroupedTable', statsMeanGroupedTable));
        writetable(groupSummaryForExport(statsMeanGroupedTable, 'lowres', config), fullfile(config.outputRoot, 'Mean_GroupedTable_SampleLevel.xlsx'), ...
            'WriteRowNames', true, 'FileType', 'spreadsheet', 'UseExcel', false);
        statsVariableNames = statsGroupedTable.Properties.VariableNames;
    else
        statsGroupedTable = groupedTable;
        statsVariableNames = variableNames;
    end

else % 'highres'
    % PERFORMANCE (2026-08-30): accumulate each sample's raw cellRows
    % struct array in a cell array across the loop, then build
    % cellNetworkTable/imageToCellMap ONCE after the loop via a single
    % struct-array concatenation + struct2table/table call, instead of
    % growing both tables via repeated vertical concatenation on every
    % sample (an established MATLAB anti-pattern for accumulation).
    % Output is unchanged - same rows, same column types, same order
    % (verified bit-exact against the pre-optimization baseline on real
    % data, see VALIDATION_REPORT.md); [allCellRows{:}] correctly skips
    % any 0x0-empty entries from a sample with no valid cells, matching
    % the original loop's `if ~isempty(cellRows)` guard exactly.
    allCellRows = cell(nSamples, 1);
    for i = 1:nSamples
        label = dataset.labelDirs(i).label;
        cancellationCheckpoint = sprintf('beforeSample:%s', label);
        if shouldCancelFlimRun(config, cancellationCheckpoint, completedLabels)
            error('runFlimAnalysis:Cancelled', ...
                'Run cancelled cooperatively at checkpoint "%s".', cancellationCheckpoint);
        end
        logMessage(config, 'info', '  [%d/%d] %s', i, nSamples, label);
        [cellRows, segResult, nadh, fadImages, cellLabelIndices] = processHighResSample(dataset.labelDirs(i), label, ...
            scaleInfo.pixelSize_um, config);
        allCellRows{i} = cellRows;
        registrationRows{i} = buildChannelRegistrationRow(label, nadh, fadImages, scaleInfo.pixelSize_um, config);
        if saveLabelMasks
            saveSegmentationLabelMasks(config.outputRoot, label, segResult, 'highres', scaleInfo.pixelSize_um);
        end
        if isempty(cellRows)
            cellIDs = strings(0, 1);
        else
            cellIDs = string({cellRows.CellID})';
        end
        maskLinkParts{i} = sampleMaskLinks(label, cellIDs, cellLabelIndices, saveLabelMasks);
        if config.output.saveOverlays
            saveHighResOverlay(config.outputRoot, label, segResult, nadh, scaleInfo.pixelSize_um, config);
        end
        completedLabels{end + 1} = label; %#ok<SAGROW>
        emitFlimProgress(config, 'processing', i, nSamples, ...
            sprintf('Completed sample %s.', label), struct('sampleLabel', label));
        cancellationCheckpoint = sprintf('afterSample:%s', label);
        if shouldCancelFlimRun(config, cancellationCheckpoint, completedLabels)
            error('runFlimAnalysis:Cancelled', ...
                'Run cancelled cooperatively at checkpoint "%s".', cancellationCheckpoint);
        end
    end
    cancellationCheckpoint = 'beforeAggregate';
    if shouldCancelFlimRun(config, cancellationCheckpoint, completedLabels)
        error('runFlimAnalysis:Cancelled', ...
            'Run cancelled cooperatively at checkpoint "%s".', cancellationCheckpoint);
    end
    cancellationCheckpoint = '';
    allCellRowsFlat = [allCellRows{:}];
    if isempty(allCellRowsFlat)
        cellNetworkTable = table();
        imageToCellMap = table();
    else
        cellNetworkTable = struct2table(allCellRowsFlat);
        imageToCellMap = table({allCellRowsFlat.ImageLabel}', {allCellRowsFlat.CellID}', ...
            'VariableNames', {'ImageLabel', 'CellID'});
    end
    saveResults(config.outputRoot, 'CellNetworkTable.mat', struct('cellNetworkTable', cellNetworkTable));
    saveResults(config.outputRoot, 'ImageToCellMap.mat', struct('imageToCellMap', imageToCellMap));
    if height(cellNetworkTable) > 0
        writetable(cellNetworkTable, fullfile(config.outputRoot, 'CellNetworkTable.xlsx'), ...
            'FileType', 'spreadsheet', 'UseExcel', false);
    end

    analysisCellNetworkTable = cellNetworkTable;
    if config.qc.enabled && height(cellNetworkTable) > 0
        qcSummary = computeFitQualitySummary(cellNetworkTable, mode, config);
        if ~config.qc.flagOnly
            [analysisCellNetworkTable, exclusionDetails] = applyQcExclusions(cellNetworkTable, mode, qcSummary);
            qcSummary.exclusionApplied = true;
            qcSummary.nCellsExcluded = exclusionDetails.nCellsExcluded;
        end
        qcReportAttempted = true;
        qcSummary = runQualityControlReport(cellNetworkTable, mode, config, config.outputRoot, qcSummary);
        writeMethodsComplianceReport(config, mode, qcSummary, config.outputRoot);
    end

    [imageGroupIDs, groupWarnings] = groupSamplesByCondition(dataset.labels, config);
    reportGroupingWarnings(config, groupWarnings);
    groupAssignments = saveGroupAssignments(config.outputRoot, dataset.labels, imageGroupIDs);

    if height(cellNetworkTable) == 0
        logMessage(config, 'warning', 'run_flim_analysis:noValidCells', ...
            'No valid cells were segmented in any sample; skipping grouping/statistics.');
        groupedTable = table();
        variableNames = {};
        statsGroupedTable = table();
        statsVariableNames = {};
    else
        labelToGroup = containers.Map(dataset.labels, imageGroupIDs);
        % cellstr(...) makes this robust regardless of whether ImageLabel
        % is stored as char/cellstr/string in cellNetworkTable - cellfun
        % requires a cell array, and computeHighResMetrics.m stores this
        % field as `string` (see its BUG FIX comment) for table-vertcat
        % robustness, so a bare pass-through of a `string` column here
        % would error.
        rowGroupIDs = cellfun(@(lbl) labelToGroup(lbl), cellstr(cellNetworkTable.ImageLabel), 'UniformOutput', false);
        validMask = ~cellfun(@isempty, rowGroupIDs);
        analysisRowGroupIDs = cellfun(@(lbl) labelToGroup(lbl), ...
            cellstr(analysisCellNetworkTable.ImageLabel), 'UniformOutput', false);
        analysisValidMask = ~cellfun(@isempty, analysisRowGroupIDs);

        % BUG FIX (2026-08-30, found via a real full pipeline run - see
        % the matching low-res note above): SegmentationMethodUsed/
        % SegmentationFallbackReason are identifier/metadata columns, not
        % numeric statistics variables.
        idCols = {'CellID', 'ImageLabel', 'CentroidX_px', 'CentroidY_px', ...
            'CentroidX_um', 'CentroidY_um', 'SegmentationMethodUsed', 'SegmentationFallbackReason', ...
            'SegmentationAdapterName', 'SegmentationAdapterVersion', ...
            'SegmentationModelId', 'SegmentationModelSHA256', ...
            'LifetimeInputUnitResolved', 'LifetimeScaleToNanoseconds', ...
            'ColocalizationRegistrationVerified', 'MitoNetworkInvalidReason'};
        % Future text/categorical provenance fields must never enter
        % numerical aggregation or inference merely because a manual ID
        % list was not updated. Add every nonnumeric/nonlogical table
        % variable to the metadata set automatically.
        isNumericOrLogical = varfun(@(x) isnumeric(x) || islogical(x), ...
            analysisCellNetworkTable, 'OutputFormat', 'uniform');
        idCols = unique([idCols, ...
            analysisCellNetworkTable.Properties.VariableNames(~isNumericOrLogical)], ...
            'stable');
        [groupedTable, meanGroupedTable] = calculateGroupMeans(analysisCellNetworkTable(analysisValidMask, :), ...
            analysisRowGroupIDs(analysisValidMask), idCols);
        saveResults(config.outputRoot, 'GroupedCellTable.mat', ...
            struct('groupedTable', groupedTable, 'meanGroupedTable', meanGroupedTable));
        writetable(groupSummaryForExport(meanGroupedTable, 'highres', config), fullfile(config.outputRoot, 'Mean_GroupedCellTable.xlsx'), ...
            'WriteRowNames', true, 'FileType', 'spreadsheet', 'UseExcel', false);

        variableNames = setdiff(groupedTable.Properties.VariableNames, idCols);

        % STATISTICAL UNIT (see getDefaultConfig.m and the
        % matching low-res branch above for the same pattern): collapse
        % CELLNETWORKTABLE's per-CELL rows to one value per IMAGE first
        % (grouping by ImageLabel instead of condition), then group THAT
        % by condition - each group's vector becomes "one value per
        % image" for studies that select that inferential unit.
        % groupedTable/meanGroupedTable (per-cell) above are untouched.
        if strcmp(config.stats.statisticalUnit, 'sample')
            [~, perImageTable] = calculateGroupMeans(analysisCellNetworkTable(analysisValidMask, :), ...
                cellstr(analysisCellNetworkTable.ImageLabel(analysisValidMask)), idCols);
            % Re-derive each image's group via the SAME labelToGroup map
            % used above, in perImageTable's own (sorted-unique) row
            % order - validMask already guarantees every image here
            % matched a non-empty group (see labelToGroup construction
            % above), so this lookup cannot hit an empty/unmatched entry.
            perImageGroupIDs = cellfun(@(lbl) labelToGroup(lbl), ...
                perImageTable.Properties.RowNames, 'UniformOutput', false);
            [statsGroupedTable, statsMeanGroupedTable] = calculateGroupMeans(perImageTable, ...
                perImageGroupIDs, {});
            saveResults(config.outputRoot, 'GroupedCellTable_SampleLevel.mat', ...
                struct('groupedTable', statsGroupedTable, 'meanGroupedTable', statsMeanGroupedTable));
            writetable(groupSummaryForExport(statsMeanGroupedTable, 'highres', config), fullfile(config.outputRoot, 'Mean_GroupedCellTable_SampleLevel.xlsx'), ...
                'WriteRowNames', true, 'FileType', 'spreadsheet', 'UseExcel', false);
            statsVariableNames = statsGroupedTable.Properties.VariableNames;
        else
            statsGroupedTable = groupedTable;
            statsVariableNames = variableNames;
        end
    end
end

%% --- Inter-channel registration QC (2026-12) ------------------------------
channelRegistrationQC = writeChannelRegistrationQC(config.outputRoot, registrationRows);
if height(channelRegistrationQC) > 0
    logMessage(config, 'info', ['Channel registration: median shift %.2f px ' ...
        '(%d/%d acquisitions within %.2f px).'], ...
        median(channelRegistrationQC.ShiftMagnitude_px, 'omitnan'), ...
        nnz(channelRegistrationQC.RegistrationConsistent), height(channelRegistrationQC), ...
        config.registration.tolerance_px);
end

%% --- QC diagnostic columns excluded from the statistics variable panel ---
% BUG FIX (2026-08-31, found via a real disabled-vs-enabled comparison run
% while verifying the new QC feature, not assumed): SETDIFF's default
% alphabetical sort means any NEW column added to groupedTable (here, the
% QC feature's NADH_X2/FAD_X2/NADH_Events_mean/FAD_Events_mean/
% FitQualityDataAvailable columns, present only when config.qc.enabled)
% gets alphabetically INTERLEAVED into statsVariableNames - which silently
% SHIFTS every subsequent variable's index in the seeded bootstrap RNG
% stream (RUNSTATISTICALANALYSIS.m draws sequentially, once per variable,
% from ONE rng() call at the top), changing every OTHER, unrelated
% variable's reported bootstrap CI even though its underlying DATA is
% bit-exact identical to a disabled run - confirmed via
% CellNetworkTable.mat comparison (shared columns identical) vs.
% StatisticalResults.mat comparison (every pre-existing variable's result
% differed) on the same real dataset. Stripping exactly the NEW
% conditional columns here (nothing pre-existing) restores
% statsVariableNames to the SAME set, in the SAME order, a disabled run
% would have - QC diagnostics are not meant to be group-compared as
% scientific metrics anyway (Xi^2/Events are acquisition-quality
% indicators, not biological readouts). Branch-specific because low-res
% has ALWAYS unconditionally included NADH_X2/FAD_X2 in its statistics
% panel (computeLowResMetrics.m computes them regardless of config.qc -
% pre-existing, pre-this-session behavior, left untouched); only
% NADH_Events_mean/FAD_Events_mean are new-and-conditional there. High-res
% never had ANY of these five columns before this feature, so all five
% are new-and-conditional there.
if exist('statsVariableNames', 'var') && (config.qc.enabled || config.phasor.enabled)
    diagnosticStatsCols = {};
    if config.qc.enabled
        if strcmp(mode, 'lowres')
            diagnosticStatsCols = [diagnosticStatsCols, {'NADH_Events_mean', 'FAD_Events_mean'}];
        else % 'highres'
            diagnosticStatsCols = [diagnosticStatsCols, ...
                {'NADH_X2', 'FAD_X2', 'NADH_Events_mean', 'FAD_Events_mean', 'FitQualityDataAvailable'}];
        end
    end
    if config.phasor.enabled
        % Phasor (g,s) coordinates are a visualization/diagnostic
        % cross-check, not a scientific metric meant to be group-compared
        % as an ordinary variable - excluded from the statistics panel for
        % the SAME reason, and via the SAME RNG-stream-shift-avoidance
        % mechanism, as the QC diagnostic columns above (see that block's
        % comment for the full root-cause).
        diagnosticStatsCols = [diagnosticStatsCols, ...
            {'NADH_Phasor_G', 'NADH_Phasor_S', 'FAD_Phasor_G', 'FAD_Phasor_S'}];
    end
    statsVariableNames = setdiff(statsVariableNames, diagnosticStatsCols, 'stable');
end

if exist('statsVariableNames', 'var')
    statsVariableNames = selectStatisticsVariableNames(statsVariableNames, mode, config);
end

%% --- Statistics -----------------------------------------------------------
% Uses statsGroupedTable/statsVariableNames, NOT groupedTable/variableNames
% directly - identical (per-cell) when config.stats.statisticalUnit='cell'
% (legacy opt-in), but a separate per-IMAGE-collapsed table when 'sample'
% (see the STATISTICAL UNIT blocks above, both branches).
if exist('statsGroupedTable', 'var') && height(statsGroupedTable) >= 2 && ~isempty(statsVariableNames)
    logMessage(config, 'info', 'Running group-comparison statistics on %d variable(s)...', numel(statsVariableNames));
    statsResults = runStatisticalAnalysis(statsGroupedTable, statsVariableNames, config);
    saveResults(config.outputRoot, 'StatisticalResults.mat', struct('statsResults', statsResults));
    exportStatisticalResults(config.outputRoot, statsResults);
else
    logMessage(config, 'warning', 'run_flim_analysis:insufficientGroups', ...
        'Fewer than 2 groups (or no variables) available - skipping statistical analysis.');
    statsResults = struct();
end

%% --- Acquisition-aware statistics (2026-12) -------------------------------
% Cells from one field are not independent. This block refits every
% endpoint with the acquisition as a random effect and writes
% AcquisitionAwareStatistics.csv/.mat. It reads the same per-cell values as
% the legacy block and never modifies the legacy outputs. See
% runAcquisitionAwareContrast.m for the estimands.
acquisitionAwareResults = table();
if isfield(config.stats, 'acquisitionAware') && config.stats.acquisitionAware.enabled && ...
        exist('statsVariableNames', 'var') && ~isempty(statsVariableNames)
    aaVariables = unique([cellstr(statsVariableNames), ...
        {'ORR_RatioOfSums', 'MitoNetworkLength_perCellArea_um_inv', ...
         'MitoNetworkLength_perMitoArea_um_inv'}], 'stable');
    try
        if strcmp(mode, 'lowres') && exist('dataTableForGrouping', 'var') && height(dataTableForGrouping) > 0
            aaCells = buildAcquisitionAwareCellTable('lowres', dataTableForGrouping, groupIDsValid, aaVariables, config);
        elseif strcmp(mode, 'highres') && exist('analysisCellNetworkTable', 'var') && ...
                exist('analysisValidMask', 'var') && any(analysisValidMask)
            aaCells = buildAcquisitionAwareCellTable('highres', analysisCellNetworkTable(analysisValidMask, :), ...
                analysisRowGroupIDs(analysisValidMask), aaVariables, config);
        else
            aaCells = table();
        end
        if height(aaCells) > 0
            aaVariables = intersect(aaVariables, aaCells.Properties.VariableNames, 'stable');
            acquisitionAwareResults = runAcquisitionAwareStatistics(aaCells, aaVariables, config);
            if height(acquisitionAwareResults) > 0
                writetable(acquisitionAwareResults, fullfile(config.outputRoot, 'AcquisitionAwareStatistics.csv'));
                saveResults(config.outputRoot, 'AcquisitionAwareStatistics.mat', ...
                    struct('acquisitionAwareResults', acquisitionAwareResults));
                logMessage(config, 'info', 'Acquisition-aware statistics: %d contrast(s), median ICC %.2f.', ...
                    height(acquisitionAwareResults), median(acquisitionAwareResults.ICC, 'omitnan'));
            end
        end
    catch aaError
        logMessage(config, 'warning', 'run_flim_analysis:acquisitionAwareFailed', ...
            'Acquisition-aware statistics were not computed: %s', aaError.message);
    end
end

%% --- Single-cell table for other software (December 2026) -----------------
% One row per cell with identifiers, group, dish and repetition rate, then
% the per-cell measurements of the canonical table, written to
% SingleCellTable.csv with a data dictionary. The canonical tables and the
% statistics are not changed. Per-channel intensity columns follow the
% reporting policy of the run.
singleCellTableInfo = struct();
try
    maskLinks = vertcat(maskLinkParts{:});
    qcFlags = [];
    if exist('qcSummary', 'var') && isstruct(qcSummary) && isfield(qcSummary, 'flagVector')
        qcFlags = qcSummary.flagVector;
    end
    if strcmp(mode, 'lowres')
        [singleCells, singleCellDictionary] = buildSingleCellTable('lowres', mainTable, ...
            dataset.labels, groupIDs, scaleInfo.pixelSize_um, config, qcFlags, maskLinks);
    else
        [singleCells, singleCellDictionary] = buildSingleCellTable('highres', cellNetworkTable, ...
            dataset.labels, imageGroupIDs, scaleInfo.pixelSize_um, config, qcFlags, maskLinks);
    end
    singleCellTableInfo = writeSingleCellTable(config.outputRoot, singleCells, singleCellDictionary);
    singleCellTableInfo.state = 'completed';
    logMessage(config, 'info', 'Single-cell table: %d cell(s) from %d field(s), %d column(s).', ...
        singleCellTableInfo.nCells, singleCellTableInfo.nFields, singleCellTableInfo.nColumns);
catch singleCellError
    singleCellTableInfo = struct('state', 'failed', 'message', singleCellError.message);
    logMessage(config, 'warning', 'run_flim_analysis:singleCellTableFailed', ...
        'The single-cell table was not written: %s', singleCellError.message);
end

%% --- Phasor-coordinate analysis (optional) --------------------------------
% Opt-in (config.phasor.enabled = false by default - see getDefaultConfig.m) -
% never runs, and never changes any output above, unless explicitly turned
% on. Uses the SAME group-valid-filtered table/groupIDs pattern as the
% clustering block below (dataTableForGrouping/groupIDsValid for low-res,
% cellNetworkTable(validMask,:)/rowGroupIDs(validMask) for high-res) -
% RUNPHASORANALYSIS.m needs a valid GroupID per row to color/split the
% phasor plot by condition, unlike the QC block above (which reports on
% every processed sample/cell regardless of group validity).
if config.phasor.enabled
    if strcmp(mode, 'lowres') && height(optionalDataTableForGrouping) > 0
        runPhasorAnalysis(optionalDataTableForGrouping, mode, groupIDsValid, config, config.outputRoot);
    elseif strcmp(mode, 'highres') && height(cellNetworkTable) > 0 && any(validMask)
        runPhasorAnalysis(cellNetworkTable(validMask, :), mode, rowGroupIDs(validMask), config, config.outputRoot);
    end
end

%% --- Cell phenotype clustering & metric modularity (optional) -------------
% Opt-in (config.clustering.enabled = false by default - see
% getDefaultConfig.m) - never runs, and never changes any output above,
% unless explicitly turned on. Placed AFTER the shared statistics block
% (not duplicated inside each branch's own if/else, even though the
% clustering plan's integration snippet is written per-branch) because
% MATLAB script variables are NOT block-scoped: mainTable/
% dataTableForGrouping/groupIDsValid (set only in the 'lowres' branch
% above) and cellNetworkTable/validMask/rowGroupIDs (set only in the
% 'highres' branch, and only when it found >=1 valid cell) all remain
% readable here, gated by `mode` and short-circuited && so an
% unset-for-this-branch variable is never actually evaluated. Uses
% dataTableForGrouping/groupIDsValid (not the raw mainTable/groupIDs) for
% low-res, and cellNetworkTable(validMask,:)/rowGroupIDs(validMask) (not
% the raw, unfiltered versions) for high-res - i.e. exactly the
% ALREADY-group-valid-filtered table/groupIDs pair each branch already
% built for its own calculateGroupMeans/runStatisticalAnalysis calls
% above, since BUILDMETRICMATRIX.m's contract (like
% CALCULATEGROUPMEANS.m's) requires groupIDs to be non-empty/valid and
% row-aligned with the table it is given.
if config.clustering.enabled
    if strcmp(mode, 'lowres') && ismember('lowres', config.clustering.branches) && height(optionalDataTableForGrouping) > 0
        runCellPhenotypeClustering(optionalDataTableForGrouping, mode, groupIDsValid, config, config.outputRoot);
    elseif strcmp(mode, 'highres') && ismember('highres', config.clustering.branches) && ...
            height(cellNetworkTable) > 0 && any(validMask)
        runCellPhenotypeClustering(cellNetworkTable(validMask, :), mode, rowGroupIDs(validMask), config, config.outputRoot);
    end
end

%% --- Supervised classification / feature importance (optional) -----------
% Opt-in (config.classification.enabled = false by default - see
% getDefaultConfig.m) - never runs, and never changes any output above,
% unless explicitly turned on. Uses the SAME group-valid-filtered table/
% groupIDs pattern as the clustering block above (RUNCELLPHENOTYPECLASSIFICATION.m
% calls BUILDMETRICMATRIX.m internally, which has the identical contract
% CLUSTERCELLPHENOTYPES.m already relies on).
if config.classification.enabled
    if strcmp(mode, 'lowres') && height(optionalDataTableForGrouping) > 0
        runCellPhenotypeClassification(optionalDataTableForGrouping, mode, groupIDsValid, config, config.outputRoot);
    elseif strcmp(mode, 'highres') && height(cellNetworkTable) > 0 && any(validMask)
        runCellPhenotypeClassification(cellNetworkTable(validMask, :), mode, rowGroupIDs(validMask), config, config.outputRoot);
    end
end

%% --- Summary ---------------------------------------------------------------
results = struct();
results.config       = stripFlimRuntimeConfig(config);
results.schemaVersion = 1;
results.status       = 'completed';
results.cancelled    = false;
results.outputRoot   = config.outputRoot;
results.manifestPath = fullfile(config.outputRoot, 'RunManifest.json');
results.mode         = mode;
results.scaleInfo    = scaleInfo;
results.dataset      = dataset;
results.statsResults = statsResults;
if strcmp(mode, 'lowres')
    results.mainTable = mainTable;
else
    results.cellNetworkTable = cellNetworkTable;
    results.imageToCellMap = imageToCellMap;
end
if exist('groupedTable', 'var')
    results.groupedTable = groupedTable;
end
if exist('meanGroupedTable', 'var')
    results.meanGroupedTable = meanGroupedTable;
end
if exist('groupAssignments', 'var')
    results.groupAssignments = groupAssignments;
end
results.preflight = struct( ...
    'schemaVersion', 1, ...
    'backendApiVersion', backendCapabilities.apiVersion, ...
    'effectiveConfig', stripFlimRuntimeConfig(config), ...
    'dataset', dataset, ...
    'scaleInfo', scaleInfo, ...
    'spatialScaleValidation', scaleValidation, ...
    'modeInfo', modeInfo, ...
    'mode', mode, ...
    'inputReport', inputReport, ...
    'lifetimeUnitValidation', lifetimeUnitValidation, ...
    'segmentationDependencyDir', segmentationDependencyDir, ...
    'segmentationModel', segmentationModel, ...
    'inputInventory', inputInventory, ...
    'environment', runEnvironment, ...
    'sampleLabels', {dataset.labels}, ...
    'nSamples', nSamples);

logMessage(config, 'info', 'Done. Results saved to: %s', config.outputRoot);
fprintf('\n=== Run summary ===\n');
fprintf('Branch:          %s\n', mode);
fprintf('Samples:         %d\n', nSamples);
fprintf('Pixel size:      %.4g um/pixel (%s)\n', scaleInfo.pixelSize_um, scaleInfo.source);
if isfield(results, 'groupedTable') && height(results.groupedTable) > 0
    fprintf('Groups found:    %s\n', strjoin(results.groupedTable.Properties.RowNames, ', '));
end
fprintf('Output:          %s\n', config.outputRoot);

%% --- Run manifest: finalize on success ------------------------------------
% Segmentation-method summary (external review - "model hash, fallback
% events" - the model itself isn't independently versioned/hashed in this
% codebase, so method + fallback reason, already recorded per sample via
% item 8's fix, is what's actually available to summarize here).
methodsUsed = strings(0, 1);
fallbackReasonsAll = strings(0, 1);
adapterNamesAll = strings(0, 1);
adapterVersionsAll = strings(0, 1);
modelIdsAll = strings(0, 1);
modelSHA256sAll = strings(0, 1);
if strcmp(mode, 'lowres') && height(mainTable) > 0 && ismember('SegmentationMethodUsed', mainTable.Properties.VariableNames)
    methodsUsed = arrayfun(@(i) string(unwrapCellValue(mainTable.SegmentationMethodUsed{i})), (1:height(mainTable))');
    fallbackReasonsAll = arrayfun(@(i) string(unwrapCellValue(mainTable.SegmentationFallbackReason{i})), (1:height(mainTable))');
    adapterNamesAll = arrayfun(@(i) string(unwrapCellValue(mainTable.SegmentationAdapterName{i})), (1:height(mainTable))');
    adapterVersionsAll = arrayfun(@(i) string(unwrapCellValue(mainTable.SegmentationAdapterVersion{i})), (1:height(mainTable))');
    modelIdsAll = arrayfun(@(i) string(unwrapCellValue(mainTable.SegmentationModelId{i})), (1:height(mainTable))');
    modelSHA256sAll = arrayfun(@(i) string(unwrapCellValue(mainTable.SegmentationModelSHA256{i})), (1:height(mainTable))');
elseif strcmp(mode, 'highres') && height(cellNetworkTable) > 0 && ismember('SegmentationMethodUsed', cellNetworkTable.Properties.VariableNames)
    [~, ia] = unique(cellNetworkTable.ImageLabel, 'stable');  % one entry per sample, not per cell
    methodsUsed = string(cellNetworkTable.SegmentationMethodUsed(ia));
    fallbackReasonsAll = string(cellNetworkTable.SegmentationFallbackReason(ia));
    adapterNamesAll = string(cellNetworkTable.SegmentationAdapterName(ia));
    adapterVersionsAll = string(cellNetworkTable.SegmentationAdapterVersion(ia));
    modelIdsAll = string(cellNetworkTable.SegmentationModelId(ia));
    modelSHA256sAll = string(cellNetworkTable.SegmentationModelSHA256(ia));
end
segmentationSummary = summarizeSegmentationProvenance(methodsUsed, ...
    fallbackReasonsAll, adapterNamesAll, adapterVersionsAll, modelIdsAll, ...
    modelSHA256sAll);

runEndTime = datetime('now');
qcReportState = getQcReportManifestState(config.outputRoot, qcReportAttempted);
qcReportState.requestedByConfig = logical(config.qc.enabled);
runManifest.status = 'completed';
runManifest.completionState = 'complete';
runManifest.lastUpdatedTime = string(runEndTime);
runManifest.endTime = string(runEndTime);
runManifest.durationSeconds = seconds(runEndTime - runStartTime);
runManifest.segmentationSummary = segmentationSummary;
runManifest.qcReport = qcReportState;
runManifest.qcReportGenerated = qcReportState.generated;
runManifest.singleCellTable = singleCellTableInfo;
runManifest.artifacts = buildRunArtifactIndex(config.outputRoot, mode, config, dataset.labels);
if exist('groupAssignments', 'var')
    runManifest.groupAssignments = table2struct(groupAssignments);
end
saveRunManifest(config.outputRoot, runManifest);
emitFlimProgress(config, 'completed', 1, 1, 'Run completed.', ...
    struct('outputRoot', config.outputRoot));

catch ME
    if strcmp(ME.identifier, 'runFlimAnalysis:Cancelled')
        % Only fully completed samples are persisted. Grouping, inference,
        % and optional aggregate modules are never run for a partial run.
        try
            if exist('mode', 'var') && strcmp(mode, 'lowres') && exist('mainTable', 'var')
                saveResults(config.outputRoot, 'MainTable.mat', struct('MainTable', mainTable));
            elseif exist('mode', 'var') && strcmp(mode, 'highres') && exist('allCellRows', 'var')
                completedCellRows = [allCellRows{:}];
                if isempty(completedCellRows)
                    partialCellNetworkTable = table();
                    partialImageToCellMap = table();
                else
                    partialCellNetworkTable = struct2table(completedCellRows);
                    partialImageToCellMap = table({completedCellRows.ImageLabel}', ...
                        {completedCellRows.CellID}', ...
                        'VariableNames', {'ImageLabel', 'CellID'});
                end
                saveResults(config.outputRoot, 'CellNetworkTable.mat', ...
                    struct('cellNetworkTable', partialCellNetworkTable));
                saveResults(config.outputRoot, 'ImageToCellMap.mat', ...
                    struct('imageToCellMap', partialImageToCellMap));
            end
            if exist('mode', 'var')
                runManifest.artifacts = buildRunArtifactIndex(config.outputRoot, mode, config, completedLabels);
            end
            runManifest = markRunManifestCancelled(config.outputRoot, runManifest, ...
                cancellationCheckpoint, completedLabels, runStartTime);
        catch manifestME
            warning('run_flim_analysis:ManifestFailure', ...
                'Cancellation was requested, but its manifest could not be saved: %s', ...
                manifestME.message);
        end
        results = struct( ...
            'schemaVersion', 1, ...
            'status', 'cancelled', ...
            'cancelled', true, ...
            'config', stripFlimRuntimeConfig(config), ...
            'outputRoot', config.outputRoot, ...
            'manifestPath', fullfile(config.outputRoot, 'RunManifest.json'), ...
            'completedSampleLabels', {completedLabels});
        if exist('mode', 'var')
            results.mode = mode;
        end
        emitFlimProgress(config, 'cancelled', numel(completedLabels), ...
            max(1, numel(completedLabels)), 'Run cancelled safely.', ...
            struct('checkpoint', cancellationCheckpoint));
        return;
    end
    % Do not mask the scientific/processing exception if provenance itself
    % cannot be written (e.g., a storage failure). The started/running
    % manifest remains a non-completed state in that rare circumstance.
    try
        qcAttemptedOnFailure = exist('qcReportAttempted', 'var') && qcReportAttempted;
        qcReportState = getQcReportManifestState(config.outputRoot, qcAttemptedOnFailure);
        qcReportState.requestedByConfig = logical(config.qc.enabled);
        runManifest.qcReport = qcReportState;
        runManifest.qcReportGenerated = qcReportState.generated;
        if exist('mode', 'var')
            artifactLabels = strings(0, 1);
            if exist('completedLabels', 'var')
                artifactLabels = completedLabels;
            end
            runManifest.artifacts = buildRunArtifactIndex(config.outputRoot, mode, config, artifactLabels);
        end
        runManifest = markRunManifestFailed(config.outputRoot, runManifest, ME, runStartTime); %#ok<NASGU>
    catch manifestME
        warning('run_flim_analysis:ManifestFailure', ...
            'Pipeline failed with %s, and the failure manifest could not be saved: %s', ...
            ME.identifier, manifestME.message);
    end
    rethrow(ME);
end

%% ======================================================================
%  Local helper functions (thin glue - not exported, see functions/ for
%  the actual scientific/processing logic). Script-local functions must
%  be defined after all script-body code, which is why they appear here.
%  ======================================================================

function hash = getGitCommitHash(pipelineDir)
% Best-effort git commit hash for the run manifest (external review -
% "run manifest containing ... code revision"). Returns 'unknown' rather
% than erroring if this checkout is not a git repository, git is not on
% PATH, or any other failure - recording provenance must never be able to
% abort a real analysis run over a missing/misconfigured tool.
hash = 'unknown';
try
    [status, output] = system(sprintf('git -C %s rev-parse HEAD', escapeForShell(pipelineDir)));
    if status == 0
        hash = strtrim(output);
    end
catch
    % leave as 'unknown'
end
end

function fingerprint = getSourceFingerprint(pipelineDir)
% Best-effort executable source identity for dirty or unpackaged trees.
try
    fingerprint = computeBackendSourceFingerprint(pipelineDir);
catch ME
    fingerprint = struct('algorithm', 'SHA-256', 'sha256', '', ...
        'fileCount', 0, 'available', false, 'error', ME.message);
end
end

function escaped = escapeForShell(pathStr)
escaped = ['"', strrep(pathStr, '"', '\"'), '"'];
end

function v = unwrapCellValue(v)
% MAINTABLE (low-res) stores every field double-wrapped in a cell (see
% APPENDLOWRESROW) - unwrap however many layers deep a value is nested so
% callers get the plain underlying value.
while iscell(v) && isscalar(v)
    v = v{1};
end
end

function mainTable = appendLowResRow(mainTable, label, metricsRow)
fields = fieldnames(metricsRow);
rowTable = table('Size', [1, numel(fields)], ...
    'VariableTypes', repmat({'cell'}, 1, numel(fields)), ...
    'VariableNames', fields, 'RowNames', {label});
for i = 1:numel(fields)
    rowTable{1, fields{i}} = {metricsRow.(fields{i})};
end
if isempty(mainTable)
    mainTable = rowTable;
else
    mainTable = [mainTable; rowTable];
end
end

function reportGroupingWarnings(config, groupWarnings)
if isempty(groupWarnings)
    return;
end
for i = 1:numel(groupWarnings)
    logMessage(config, 'warning', 'groupSamplesByCondition:unmatchedLabel', '%s', groupWarnings{i});
end
end

function saveLowResOverlay(outputRoot, label, segResult, metricsRow, nadh, fad, pixelSize_um, config)
% Saves 3 artifacts per sample, matching the original low-resolution
% script's actual multi-file output convention: (1) a segmented-cell
% overlay (QC check), (2) a pseudocolor ORR map (via
% GENERATEPSEUDOCOLOROVERLAY) and (3) an OMI-index overlay (via
% GENERATEOMIOVERLAY). (2) and (3) are skipped for a sample with zero
% segmented cells (nothing meaningful to render).
%
% December 2026 (RESOLVEREPORTINGPOLICY): by default (1) shows the NAD(P)H
% tau_Av_Amp map inside the segmented cells with their outlines, and (2)
% and (3) use a neutral background. With display.channelIntensityViews
% true, the earlier photon-count (Events) backgrounds are restored. The
% choice, colour range and image sources are written to
% <sample>_Overlay_display.json.
sampleDir = fullfile(outputRoot, matlab.lang.makeValidName(label));
if ~isfolder(sampleDir)
    mkdir(sampleDir);
end
sanitizedLabel = matlab.lang.makeValidName(label);
policy = resolveReportingPolicy(config);
overlayRecords = {};

if policy.channelIntensityViews
    fig = figure('Visible', 'off');
    imshow(segResult.overlay);
    title(sprintf('%s - segmented cells (n=%d) over NAD(P)H photon counts (Events)', ...
        label, segResult.numCells), 'Interpreter', 'none');
    saveas(fig, fullfile(sampleDir, [sanitizedLabel, '_Segmented_area.tiff']));
    close(fig);
    overlayRecords{end + 1} = struct('file', [sanitizedLabel, '_Segmented_area.tiff'], ...
        'background', 'processed NAD(P)H photon counts (Events token), the segmentation input', ...
        'masks', 'cell labels');
else
    [fig, info] = renderLifetimeMaskFigure(nadh.tauAvAmp, ...
        struct('cellLabels', segResult.labeledMask), label, pixelSize_um, 'lowres', policy);
    exportgraphics(fig, fullfile(sampleDir, [sanitizedLabel, '_Segmented_area.tiff']), 'Resolution', 150);
    close(fig);
    info.file = [sanitizedLabel, '_Segmented_area.tiff'];
    overlayRecords{end + 1} = info;
end

if segResult.numCells == 0
    writeOverlayDisplayRecord(sampleDir, sanitizedLabel, label, 'lowres', policy, overlayRecords);
    return;
end

% ORR is the unbounded fitted NAD(P)H/FAD ratio. The qualitative view uses
% a per-field finite-cell range, recorded next to the image; it must not be
% compared as though colors have a shared calibration across acquisitions.
orrImage = safeRatio(double(nadh.iSum), double(fad.iSum));
orrRange = resolveOrrDisplayRange(orrImage, segResult.labeledMask);
if isempty(orrRange)
    warning('run_flim_analysis:NoOrrDisplaySupport', ...
        'No finite cell pixels for the ORR visualization: %s', label);
else
    if policy.channelIntensityViews
        backgroundIntensity = double(nadh.events) + double(fad.events);
        backgroundText = 'processed NAD(P)H + FAD photon counts (Events)';
    else
        backgroundIntensity = [];
        backgroundText = 'neutral: bright inside cells, dim outside';
    end
    orrRgb = generatePseudocolorOverlay(orrImage, backgroundIntensity, segResult.labeledMask, orrRange);
    % The image is an 8-bit rendered overlay, not a raw quantitative map.
    imwrite(im2uint8(orrRgb), fullfile(sampleDir, [sanitizedLabel, '_ORR.tiff']));
    displayMetadata = struct('metric', 'ORR', 'formula', 'NAD(P)H I_Sum / FAD I_Sum', ...
        'range', orrRange, 'rangeBasis', 'finite fitted values in segmented cells', ...
        'scope', 'qualitative per-field display; overlay also clips to cell-mean +/- 2 SD', ...
        'background', backgroundText);
    writeJsonFile(fullfile(sampleDir, [sanitizedLabel, '_ORR_display.json']), displayMetadata, ...
        'run_flim_analysis:OrrDisplayMetadataWriteFailed');
    overlayRecords{end + 1} = struct('file', [sanitizedLabel, '_ORR.tiff'], ...
        'metric', 'ORR = NAD(P)H I_Sum / FAD I_Sum (pixelwise)', 'range', orrRange, ...
        'background', backgroundText);
end

% OMI-index overlay. The legacy view uses the real NADH/FAD photon-count
% background (never fabricated); the default view uses a neutral one.
if policy.channelIntensityViews
    omiFig = generateOMIOverlay(segResult.labeledMask, metricsRow.OMI_Index, ...
        nadh.events, fad.events, pixelSize_um, config.lowRes.scaleBarLength_um);
    omiBackground = 'processed NAD(P)H + FAD photon counts (Events)';
else
    omiFig = generateOMIOverlay(segResult.labeledMask, metricsRow.OMI_Index, ...
        [], [], pixelSize_um, config.lowRes.scaleBarLength_um, 'neutral');
    omiBackground = 'neutral dark grey';
end
set(omiFig, 'Visible', 'off');
if policy.channelIntensityViews
    % Legacy view: unchanged historical export.
    saveas(omiFig, fullfile(sampleDir, [sanitizedLabel, '_OMI_Index.tiff']));
else
    % saveas writes at the size the session's screen gives the figure, so a
    % -batch run and a desktop (Workbench) run produced different rasters;
    % fix the figure size and resolution as for the lifetime overlay.
    omiFig.Position = [100 100 900 760];
    exportgraphics(omiFig, fullfile(sampleDir, [sanitizedLabel, '_OMI_Index.tiff']), 'Resolution', 150);
end
close(omiFig);
overlayRecords{end + 1} = struct('file', [sanitizedLabel, '_OMI_Index.tiff'], ...
    'metric', 'OMI index (within-image normalized; see getDefaultConfig)', ...
    'background', omiBackground);

writeOverlayDisplayRecord(sampleDir, sanitizedLabel, label, 'lowres', policy, overlayRecords);
end

function saveHighResOverlay(outputRoot, label, segResult, nadh, pixelSize_um, config)
% Saves <sample>_Masks.tiff. By default (December 2026, see
% RESOLVEREPORTINGPOLICY) it shows the NAD(P)H tau_Av_Amp map inside the
% measured cells and, beside it, the cell, nucleus and mitochondrial masks
% used for measurement (RENDERLIFETIMEMASKFIGURE). With
% display.channelIntensityViews true it is the earlier two-panel view of
% RENDERHIGHRESMASKOVERLAY, an exact port of the original
% CREATEMASKVISUALIZATIONNADH, whose background is the processed NAD(P)H
% photon-count image (Events), now titled as such.
if nargin < 6
    config = struct();
end
sampleDir = fullfile(outputRoot, matlab.lang.makeValidName(label));
if ~isfolder(sampleDir)
    mkdir(sampleDir);
end
sanitizedLabel = matlab.lang.makeValidName(label);
policy = resolveReportingPolicy(config);
if policy.channelIntensityViews
    fig = renderHighResMaskOverlay(nadh.events, segResult.cellMask, segResult.nucleiMask, ...
        segResult.mitoMask, label, pixelSize_um);
    record = struct('file', [sanitizedLabel, '_Masks.tiff'], ...
        'background', 'processed NAD(P)H photon counts (Events token), the segmentation input', ...
        'masks', 'cell (green), nucleus (blue), mitochondria (red), alpha 0.3');
else
    if isfield(segResult, 'instanceLabels') && ~isempty(segResult.instanceLabels)
        cellLabels = segResult.instanceLabels;
    else
        cellLabels = bwlabel(segResult.cellMask);
    end
    [fig, record] = renderLifetimeMaskFigure(nadh.tauAvAmp, struct('cellLabels', cellLabels, ...
        'nucleus', segResult.nucleiMask, 'mito', segResult.mitoMask), label, pixelSize_um, ...
        'highres', policy);
    record.file = [sanitizedLabel, '_Masks.tiff'];
end
if policy.channelIntensityViews
    saveas(fig, fullfile(sampleDir, [sanitizedLabel, '_Masks.tiff']));
else
    exportgraphics(fig, fullfile(sampleDir, [sanitizedLabel, '_Masks.tiff']), 'Resolution', 150);
end
close(fig);
writeOverlayDisplayRecord(sampleDir, sanitizedLabel, label, 'highres', policy, {record});
end

function tbl = groupSummaryForExport(tbl, mode, config)
% Group-summary workbooks (Mean_Grouped*.xlsx) are read by people, not
% by the pipeline. Unless config.stats.includeChannelIntensityEndpoints is
% true, drop the per-channel intensity and photon-count columns from them
% (CHANNELINTENSITYENDPOINTNAMES); the GroupedTable*.mat files and the
% per-cell tables keep every column.
policy = resolveReportingPolicy(config);
if policy.includeChannelIntensityEndpoints
    return;
end
drop = intersect(tbl.Properties.VariableNames, channelIntensityEndpointNames(mode), 'stable');
tbl(:, drop) = [];
end

function writeOverlayDisplayRecord(sampleDir, sanitizedLabel, label, mode, policy, overlayRecords)
% <sample>_Overlay_display.json: what each saved overlay of this sample
% shows, so a figure can be traced to its image source, masks and colour
% range. The masks themselves are the lossless <sample>_*Mask/Labels.tif
% files written by SAVESEGMENTATIONLABELMASKS.
record = struct( ...
    'schema', 1, ...
    'sampleLabel', char(label), ...
    'mode', mode, ...
    'channelIntensityViews', policy.channelIntensityViews, ...
    'segmentationInput', 'NAD(P)H photon counts (Events token) for the built-in segmenters; custom adapters receive a context with segmentationImage = NAD(P)H Events', ...
    'overlays', {overlayRecords});
writeJsonFile(fullfile(sampleDir, [sanitizedLabel, '_Overlay_display.json']), record, ...
    'run_flim_analysis:OverlayDisplayMetadataWriteFailed');
end

function links = sampleMaskLinks(label, cellIDs, labelIndices, masksSaved)
% Capture the label associated with each measurement while the instance
% ordering is still known. The link survives later table reordering.
n = numel(cellIDs);
if numel(labelIndices) ~= n
    error('run_flim_analysis:MaskLinkMismatch', 'Cell IDs and label indices do not agree.');
end
stem = matlab.lang.makeValidName(label);
relativePath = "";
if masksSaved
    relativePath = string(stem) + "/" + string(stem) + "_CellLabels.tif";
end
links = table(repmat(string(label), n, 1), string(cellIDs(:)), double(labelIndices(:)), ...
    repmat(relativePath, n, 1), 'VariableNames', {'image_name', 'cell_id', 'mask_label', 'mask_path'});
end

function writeJsonFile(filePath, value, errorId)
fid = fopen(filePath, 'w');
if fid < 0
    error(errorId, 'Cannot write %s.', filePath);
end
cleanup = onCleanup(@() fclose(fid));
encoded = jsonencode(value, 'PrettyPrint', true);
if fwrite(fid, encoded, 'char') ~= numel(encoded)
    error(errorId, 'Incomplete write of %s.', filePath);
end
clear cleanup;
end
